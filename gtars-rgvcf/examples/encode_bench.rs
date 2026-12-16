//! Encode a VCF at several zstd levels and thread counts, and print the time,
//! the file size and the time of a full scan (medians of 5).
//!
//!   cargo run --release -p gtars-rgvcf --example encode_bench -- \
//!       <names.tsv> <sites.vcf> <out.rgvcf> <levels> <threads>
//!
//! `names.tsv` holds `name<TAB>sha512t24u digest` lines; levels and thread
//! counts are comma-separated lists.

use std::collections::HashMap;
use std::path::Path;
use std::time::Instant;

use anyhow::{Result, ensure};
use gtars_rgvcf::{EncodeOptions, RgvcfReader, encode_vcf};

#[derive(Default)]
struct Run {
    encode: Vec<f64>,
    scan: Vec<f64>,
    bytes: u64,
}

fn median(mut seconds: Vec<f64>) -> f64 {
    seconds.sort_by(f64::total_cmp);
    seconds[seconds.len() / 2]
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    ensure!(args.len() == 5, "see the head of encode_bench.rs");
    let names: HashMap<String, String> = std::fs::read_to_string(&args[0])?
        .lines()
        .filter_map(|l| l.split_once('\t'))
        .map(|(name, digest)| (name.to_owned(), digest.to_owned()))
        .collect();
    let (vcf, out) = (Path::new(&args[1]), Path::new(&args[2]));
    let mut runs = Vec::new();
    for threads in args[4].split(',') {
        for level in args[3].split(',') {
            let (level, threads) = (level.parse()?, threads.parse()?);
            runs.push((EncodeOptions { level, threads }, Run::default()));
        }
    }
    // The settings take turns, so that a busy moment hits all of them.
    for _ in 0..5 {
        for (options, run) in &mut runs {
            let start = Instant::now();
            let stats = encode_vcf(vcf, &"A".repeat(32), &names, out, options)?;
            run.encode.push(start.elapsed().as_secs_f64());
            run.bytes = stats.bytes_total;

            let reader = RgvcfReader::open(out)?;
            let start = Instant::now();
            let mut sum = 0;
            for chrom in 0..reader.chromosomes().len() {
                reader.for_each_record(chrom, 0, u64::MAX, |rec| sum ^= rec.pos())?;
            }
            std::hint::black_box(sum);
            run.scan.push(start.elapsed().as_secs_f64());
        }
    }
    println!("| threads | level | encode, s | MB | full scan, ms |");
    println!("|---:|---:|---:|---:|---:|");
    for (EncodeOptions { level, threads }, run) in runs {
        let (encode, scan) = (median(run.encode), median(run.scan) * 1e3);
        let mb = run.bytes as f64 / 1e6;
        println!("| {threads} | {level} | {encode:.2} | {mb:.2} | {scan:.0} |");
    }
    Ok(())
}
