//! Probe: where does `fastq.qc`'s Rust leg spend its time?
//!
//! Role: the engineering experiment behind `docs/engine-evals/fastq-qc-branch-cost-2026-10-14.md`.
//! It isolates the per-base and per-quality byte loops of
//! `engine/crates/linxira-bio-core/src/fastq.rs` (`add_base`, `add_quality`) from record handling,
//! so the cost of a data-dependent branch can be separated from the cost of the work itself.
//! Direction of data flow: one FASTQ file in, one table of per-arm timings and tallies out.
//!
//! Build and run (std only):
//!   rustc -C opt-level=3 scripts/benchmark/analysis/profile-fastq-scan.rs -o /tmp/qscan
//!   /tmp/qscan <reads.fq> [more.fq ...]
//!
//! Arms, per input (each timed `REPEATS` times, minimum reported):
//!   read         - touch every byte of the sequence and quality lines
//!   base-branchy - `matches!(upper, b'G' | b'C')` per base, i.e. the shape being replaced
//!   base-table   - 256-entry class table, branchless accumulation, i.e. the candidate shape
//!   qual-branchy - four `>= threshold` comparisons per quality byte, i.e. the shape being replaced
//!   qual-table   - 256-entry bit class, branchless accumulation, i.e. the candidate shape
//!
//! The table arms assert equal tallies against the branchy arms before printing, so a probe run
//! that silently changes semantics fails instead of reporting a faster number.

use std::env;
use std::fs;
use std::hint::black_box;
use std::time::Instant;

const MAX_CYCLES: usize = 1000;
const REPEATS: usize = 7;

/// Same construction as `sequence.rs::BASE_CLASS`: bit0 canonical, bit1 G/C, bit2 N.
/// Only bits 1 and 2 are used here; they must stay in step with `fastq.rs`.
const BASE_CLASS: [u8; 256] = {
    let mut table = [0_u8; 256];
    let mut byte = 0_usize;
    while byte < 256 {
        let upper = (byte as u8).to_ascii_uppercase();
        let mut class = 0_u8;
        match upper {
            b'A' | b'C' | b'G' | b'T' | b'U' => class |= 0b0000_0001,
            _ => {}
        }
        if matches!(upper, b'G' | b'C') {
            class |= 0b0000_0010;
        }
        if upper == b'N' {
            class |= 0b0000_0100;
        }
        if matches!(upper, b'A' | b'C' | b'G' | b'T' | b'U' | b'N') {
            class |= 0b0000_1000;
        }
        table[byte] = class;
        byte += 1;
    }
    table
};

const Q20_PHRED33: u8 = 53;
const Q30_PHRED33: u8 = 63;
const Q20_PHRED64: u8 = 84;
const Q30_PHRED64: u8 = 94;

/// bit0 .. bit3 = the four thresholds of `add_quality`, in the same order.
const QUAL_CLASS: [u8; 256] = {
    let mut table = [0_u8; 256];
    let mut byte = 0_usize;
    while byte < 256 {
        let q = byte as u8;
        let mut class = 0_u8;
        if q >= Q20_PHRED33 {
            class |= 0b0000_0001;
        }
        if q >= Q30_PHRED33 {
            class |= 0b0000_0010;
        }
        if q >= Q20_PHRED64 {
            class |= 0b0000_0100;
        }
        if q >= Q30_PHRED64 {
            class |= 0b0000_1000;
        }
        table[byte] = class;
        byte += 1;
    }
    table
};

#[derive(Default, Clone, Copy, PartialEq, Eq, Debug)]
struct Tallies {
    base_count: u64,
    gc: u64,
    n: u64,
    cycle_gc_checksum: u64,
    cycle_n_checksum: u64,
    quality_count: u64,
    quality_sum: u128,
    minimum_quality: u8,
    q20_p33: u64,
    q30_p33: u64,
    q20_p64: u64,
    q30_p64: u64,
    cycle_quality_checksum: u128,
}

/// Splits the buffer into the sequence lines and quality lines of a FASTQ record.
/// Line 2 of every four is the sequence, line 4 is the quality string.
fn visit_lines<F: FnMut(bool, &[u8])>(buffer: &[u8], mut visit: F) {
    let mut line_index = 0_usize;
    let mut start = 0_usize;
    for (index, &byte) in buffer.iter().enumerate() {
        if byte == b'\n' {
            let line = &buffer[start..index];
            if line_index % 4 == 1 {
                visit(true, line);
            } else if line_index % 4 == 3 {
                visit(false, line);
            }
            line_index += 1;
            start = index + 1;
        }
    }
}

fn arm_read(buffer: &[u8]) -> u64 {
    let mut sum = 0_u64;
    for line in buffer.split(|&b| b == b'\n') {
        sum = sum.wrapping_add(line.len() as u64);
    }
    black_box(sum)
}

fn arm_base_branchy(buffer: &[u8]) -> Tallies {
    let mut t = Tallies::default();
    visit_lines(buffer, |is_sequence, line| {
        if !is_sequence {
            return;
        }
        let mut cycle = 0_usize;
        for &base in line {
            let upper = base.to_ascii_uppercase();
            if matches!(upper, b'G' | b'C') {
                t.gc += 1;
            } else if upper == b'N' {
                t.n += 1;
            }
            t.base_count += 1;
            if cycle < MAX_CYCLES {
                if matches!(upper, b'G' | b'C') {
                    t.cycle_gc_checksum += cycle as u64;
                } else if upper == b'N' {
                    t.cycle_n_checksum += cycle as u64;
                }
            }
            cycle += 1;
        }
    });
    t
}

fn arm_base_table(buffer: &[u8]) -> Tallies {
    let mut t = Tallies::default();
    visit_lines(buffer, |is_sequence, line| {
        if !is_sequence {
            return;
        }
        let mut cycle = 0_usize;
        for &base in line {
            let class = BASE_CLASS[base as usize];
            t.gc += u64::from((class & 0b0000_0010) >> 1);
            t.n += u64::from((class & 0b0000_0100) >> 2);
            t.base_count += 1;
            let in_window = u64::from(cycle < MAX_CYCLES);
            t.cycle_gc_checksum += in_window * u64::from((class & 0b0000_0010) >> 1) * cycle as u64;
            t.cycle_n_checksum += in_window * u64::from((class & 0b0000_0100) >> 2) * cycle as u64;
            cycle += 1;
        }
    });
    t
}

fn arm_qual_branchy(buffer: &[u8]) -> Tallies {
    let mut t = Tallies::default();
    t.minimum_quality = u8::MAX;
    visit_lines(buffer, |is_sequence, line| {
        if is_sequence {
            return;
        }
        let mut cycle = 0_usize;
        for &quality in line {
            t.quality_count += 1;
            t.quality_sum += u128::from(quality);
            t.minimum_quality = t.minimum_quality.min(quality);
            if quality >= Q20_PHRED33 {
                t.q20_p33 += 1;
            }
            if quality >= Q30_PHRED33 {
                t.q30_p33 += 1;
            }
            if quality >= Q20_PHRED64 {
                t.q20_p64 += 1;
            }
            if quality >= Q30_PHRED64 {
                t.q30_p64 += 1;
            }
            if cycle < MAX_CYCLES {
                t.cycle_quality_checksum += u128::from(quality) * cycle as u128;
            }
            cycle += 1;
        }
    });
    t
}

fn arm_qual_table(buffer: &[u8]) -> Tallies {
    let mut t = Tallies::default();
    t.minimum_quality = u8::MAX;
    visit_lines(buffer, |is_sequence, line| {
        if is_sequence {
            return;
        }
        let mut cycle = 0_usize;
        for &quality in line {
            let class = QUAL_CLASS[quality as usize];
            t.quality_count += 1;
            t.quality_sum += u128::from(quality);
            t.minimum_quality = t.minimum_quality.min(quality);
            t.q20_p33 += u64::from(class & 0b0000_0001);
            t.q30_p33 += u64::from((class & 0b0000_0010) >> 1);
            t.q20_p64 += u64::from((class & 0b0000_0100) >> 2);
            t.q30_p64 += u64::from((class & 0b0000_1000) >> 3);
            let in_window = u128::from(cycle < MAX_CYCLES);
            t.cycle_quality_checksum += in_window * u128::from(quality) * cycle as u128;
            cycle += 1;
        }
    });
    t
}

fn timed<T>(mut arm: impl FnMut() -> T) -> (f64, T) {
    let mut best = f64::INFINITY;
    let mut value = None;
    for _ in 0..REPEATS {
        let start = Instant::now();
        let produced = arm();
        let elapsed = start.elapsed().as_secs_f64() * 1e3;
        if elapsed < best {
            best = elapsed;
        }
        value = Some(produced);
    }
    (best, value.unwrap())
}

fn main() {
    let paths: Vec<String> = env::args().skip(1).collect();
    if paths.is_empty() {
        eprintln!("usage: profile-fastq-scan <reads.fq> [more.fq ...]");
        std::process::exit(2);
    }
    for path in paths {
        let buffer = fs::read(&path).expect("read input");
        let bytes = buffer.len();
        println!("== {path} ({bytes} B, {:.1} MiB)", bytes as f64 / 1048576.0);
        let (read_ms, _) = timed(|| arm_read(&buffer));
        let (base_branchy_ms, base_branchy) = timed(|| arm_base_branchy(&buffer));
        let (base_table_ms, base_table) = timed(|| arm_base_table(&buffer));
        let (qual_branchy_ms, qual_branchy) = timed(|| arm_qual_branchy(&buffer));
        let (qual_table_ms, qual_table) = timed(|| arm_qual_table(&buffer));
        assert_eq!(base_branchy, base_table, "base arms disagree on {path}");
        assert_eq!(qual_branchy, qual_table, "quality arms disagree on {path}");
        println!(
            "   read         {read_ms:8.2} ms  ({:.2} ns/base-equivalent)",
            read_ms * 1e6 / bytes as f64
        );
        println!(
            "   base-branchy {base_branchy_ms:8.2} ms   base-table {base_table_ms:7.2} ms   \
             delta {:+.2} ms  ({} bases)",
            base_table_ms - base_branchy_ms,
            base_branchy.base_count
        );
        println!(
            "   qual-branchy {qual_branchy_ms:8.2} ms   qual-table {qual_table_ms:7.2} ms   \
             delta {:+.2} ms  ({} quality bytes)",
            qual_table_ms - qual_branchy_ms,
            qual_branchy.quality_count
        );
        println!(
            "   branchy total {:8.2} ms  |  table total {:8.2} ms  |  floor {:8.2} ms",
            base_branchy_ms + qual_branchy_ms,
            base_table_ms + qual_table_ms,
            base_table_ms + qual_table_ms
        );
    }
}
