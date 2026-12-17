//! VCF-input baseline for the rgvcf VRS-ID bench. Same store setup, timing
//! phases and results row as `gnomad_vrs_store_rgvcf`, so the two can be
//! compared directly.
//!
//!   vrs_vcf_bench <store_dir> <vcf_path> <results_tsv> <variants_tsv>
//!       <serial|bgzf|encoded> <chroms: comma list or "primary"> [num_workers]
//!
//! Modes: `serial` is one thread; `bgzf` gives each worker its own BGZF blocks
//! to decompress (needs BGZF input); `encoded` has one reader thread feed
//! parsed records to the workers (any input).

#[cfg(target_os = "linux")]
#[global_allocator]
static GLOBAL: tikv_jemallocator::Jemalloc = tikv_jemallocator::Jemalloc;

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use anyhow::{bail, Context, Result};
use gtars_refget::store::RefgetStore;
use gtars_vrs::{
    compute_vrs_ids_parallel_bgzf_encoded_with_sink, compute_vrs_ids_parallel_encoded,
    compute_vrs_ids_streaming_readonly, VrsVersion,
};

fn max_rss_mb() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with("VmHWM:"))
                .and_then(|l| l.split_whitespace().nth(1))
                .and_then(|n| n.parse::<u64>().ok())
                .map(|kb| (kb as f64 / 1024.0 * 10.0).round() / 10.0)
        })
        .unwrap_or(0.0)
}

fn is_primary(name: &str) -> bool {
    match name.strip_prefix("chr") {
        Some(rest) => {
            matches!(rest, "X" | "Y" | "M") || rest.parse::<u8>().map(|n| (1..=22).contains(&n)).unwrap_or(false)
        }
        None => false,
    }
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    if !(7..=8).contains(&args.len()) {
        eprintln!(
            "Usage: {} <store_dir> <vcf_path> <results_tsv> <variants_tsv> <serial|bgzf|encoded> <chroms|primary> [num_workers]",
            args[0]
        );
        std::process::exit(2);
    }
    let (store_dir, vcf_path, results_tsv, variants_tsv, mode, chroms) =
        (&args[1], &args[2], &args[3], &args[4], args[5].as_str(), args[6].as_str());
    let workers_arg: usize = if args.len() == 8 { args[7].parse().unwrap_or(0) } else { 0 };
    let workers = if mode == "serial" {
        1
    } else if workers_arg == 0 {
        std::thread::available_parallelism().map(|n| n.get().saturating_sub(2).max(1)).unwrap_or(1)
    } else {
        workers_arg
    };

    let t0 = Instant::now();
    let mut store = RefgetStore::open_local(store_dir).context("open store")?;
    let t_open = t0.elapsed();

    let paged = store.list_collections(0, 10, &[]).context("list collections")?;
    if paged.results.is_empty() {
        bail!("no collections");
    }
    let collection_digest = paged.results[0].digest.clone();
    store.load_collection(collection_digest.as_str()).context("load_collection")?;

    let wanted: Option<Vec<&str>> = if chroms == "primary" { None } else { Some(chroms.split(',').collect()) };
    let collection = store.get_collection(collection_digest.as_str()).context("get collection")?;
    let mut name_to_digest: HashMap<String, String> = HashMap::new();
    for rec in &collection.sequences {
        let meta = rec.metadata();
        let keep = match &wanted {
            None => is_primary(&meta.name),
            Some(list) => list.contains(&meta.name.as_str()),
        };
        if keep {
            name_to_digest.insert(meta.name.clone(), meta.sha512t24u.clone());
        }
    }
    if name_to_digest.is_empty() {
        bail!("no chromosomes selected by {chroms:?}");
    }

    let t1 = Instant::now();
    for digest in name_to_digest.values() {
        store.load_sequence(digest.as_str())?;
    }
    let t_preload = t1.elapsed();
    let readonly = store.into_readonly();

    let mut vw = BufWriter::with_capacity(1 << 20, File::create(variants_tsv)?);
    writeln!(vw, "chrom\tpos\tref\talt\tvrs_id")?;

    let t2 = Instant::now();
    let sink = |r: gtars_vrs::VrsResult| {
        let _ = writeln!(vw, "{}\t{}\t{}\t{}\t{}", r.chrom, r.pos, r.ref_allele, r.alt_allele, r.vrs_id);
    };
    // Skip the lines on chromosomes that were not selected.
    let (label, summary) = match mode {
        "serial" => ("vcf_serial", compute_vrs_ids_streaming_readonly(&readonly, &name_to_digest, vcf_path, VrsVersion::default(), true, sink)?),
        "bgzf" => (
            "vcf_bgzf_parallel",
            compute_vrs_ids_parallel_bgzf_encoded_with_sink(&readonly, &name_to_digest, vcf_path, workers, VrsVersion::default(), true, sink)?,
        ),
        "encoded" => (
            "vcf_reader_parallel",
            compute_vrs_ids_parallel_encoded(&readonly, &name_to_digest, vcf_path, workers, VrsVersion::default(), true, sink)?,
        ),
        other => bail!("unknown mode {other:?}"),
    };
    let t_compute = t2.elapsed();
    let n = summary.results;
    if summary.skipped.total() > 0 {
        eprintln!("[{label}] {}", summary.skipped);
    }
    vw.flush()?;

    let (open_s, preload_s, compute_s) = (t_open.as_secs_f64(), t_preload.as_secs_f64(), t_compute.as_secs_f64());
    let vps = if compute_s > 0.0 { n as f64 / compute_s } else { 0.0 };
    let base = Path::new(vcf_path).file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let mut rw = BufWriter::new(File::create(results_tsv)?);
    writeln!(rw, "contestant\tvcf\tn_variants\tnum_workers\topen_s\tpreload_s\tcompute_s\ttotal_s\tvariants_per_sec\tmax_rss_mb")?;
    writeln!(
        rw,
        "{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.0}\t{:.1}",
        label, base, n, workers, open_s, preload_s, compute_s, open_s + preload_s + compute_s, vps, max_rss_mb()
    )?;
    rw.flush()?;
    eprintln!("[{label}] n={n} workers={workers} preload={preload_s:.2}s compute={compute_s:.2}s {vps:.0} v/s rss={:.1} MB", max_rss_mb());
    Ok(())
}
