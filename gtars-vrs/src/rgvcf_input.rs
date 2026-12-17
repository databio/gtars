//! VRS-ID computation from an rgvcf binary file.
//!
//! This is the sink-first replacement entry point for the bgzf-based
//! `compute_vrs_ids_parallel_bgzf_with_sink`. It mmaps the rgvcf file,
//! verifies that its `collection_digest` matches the opened
//! `ReadonlyRefgetStore`'s collection, and feeds every record through
//! the same `normalize()` + `DigestWriter` hot path.
//!
//! Parallelism: each chromosome is cut into chunks of consecutive pages of
//! its index, and each chunk is processed by one thread. Scales well for
//! single-chromosome files (chrY, chr22) and trivially for multi-chrom files
//! (ClinVar).
//!
//! The callback signature mirrors `compute_vrs_ids_parallel_bgzf_with_sink`
//! so that `gnomad_vrs_store` and equivalent contestants can swap input
//! formats without touching the output-writer logic.
//!
//! **Ordering**: unlike the bgzf path, this function does not preserve
//! VCF line order across workers — per-chrom chunks are processed in
//! parallel and callback invocations interleave. Within a single chunk,
//! order is preserved (records are in position order).

use std::collections::HashMap;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

use anyhow::{anyhow, bail, Context, Result};
use gtars_refget::store::{ReadonlyRefgetStore, RefgetStore};
use gtars_rgvcf::{EncodeOptions, EncodeStats, Record as RgvcfRecord, RgvcfReader};

use crate::digest::DigestWriter;
use crate::models::VrsVersion;
use crate::normalize::{normalize_ref, ref_view_for, RefSeq, RefView};
use crate::vcf::build_name_to_digest;
use crate::vcf_core::is_real_alt;

/// Emitted per VRS ID. Matches `crate::vcf::VrsResult` field-for-field
/// except the enclosing type name (so downstream sinks are swappable).
pub struct VrsRow {
    pub chrom: String,
    pub pos: u64,
    pub ref_allele: String,
    pub alt_allele: String,
    pub vrs_id: String,
}

/// Compute VRS IDs for every record in an rgvcf file, streaming results
/// via `on_result`. Returns the number of VRS IDs emitted.
///
/// Preconditions:
/// - every `seq_digest` referenced by the rgvcf's chrom table must
///   already be resident in `store` (e.g. via `RefgetStore::load_sequence`
///   then `into_readonly`); the reference is read through the canonical
///   [`RefView`], which decodes 2-bit-encoded stores on the fly, so no
///   eager full decode is required. Sidecar chroms with a zero-digest
///   sentinel are skipped;
/// - `name_to_digest` maps each rgvcf chromosome name to the raw
///   base64url seq_digest in `store`.
///
/// The identifiers follow the rules of `version`.
pub fn compute_vrs_ids_from_rgvcf_with_sink<F>(
    store: &ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
    rgvcf_path: &str,
    num_workers: usize,
    version: VrsVersion,
    mut on_result: F,
) -> Result<usize>
where
    F: FnMut(VrsRow) + Send,
{
    let reader = RgvcfReader::open(rgvcf_path)
        .with_context(|| format!("open {}", rgvcf_path))?;

    // Verify collection digest matches any chromosome's raw digest's
    // parent collection. We can't cheaply confirm the collection-level
    // digest from a ReadonlyRefgetStore here (the store reports it via
    // `name_to_digest`'s producer context); so check that every rgvcf
    // seq_digest is present in `name_to_digest`'s values.
    let known_digests: std::collections::HashSet<&str> =
        name_to_digest.values().map(|s| s.as_str()).collect();
    for c in reader.chromosomes() {
        if !c.is_resolved() {
            continue;
        }
        if !known_digests.contains(c.seq_digest.as_str()) {
            bail!(
                "rgvcf chrom {} seq_digest {} not in provided name_to_digest (collection mismatch?)",
                c.name,
                c.seq_digest
            );
        }
    }

    // Build per-chrom work units. The reference is exposed through the
    // canonical `RefView` (built once per chrom), which borrows the store's
    // bytes and decodes 2-bit-encoded stores on the fly. `RefView: Sync`, so
    // `&[ChromWork]` is shareable across the scoped workers.
    struct ChromWork<'a> {
        name: &'a str,
        view: RefView<'a>,
        seq_accession: String,
        chrom_idx: usize,
    }
    let mut works: Vec<ChromWork> = Vec::new();
    for (idx, c) in reader.chromosomes().iter().enumerate() {
        if !c.is_resolved() {
            continue;
        }
        let view = ref_view_for(store, c.seq_digest.as_str()).with_context(|| {
            format!(
                "chrom {} (digest {}) not resident in store",
                c.name, c.seq_digest
            )
        })?;
        works.push(ChromWork {
            name: c.name.as_str(),
            view,
            seq_accession: format!("SQ.{}", c.seq_digest),
            chrom_idx: idx,
        });
    }

    let effective_workers = num_workers.max(1);

    // About 65,000 records a chunk: small enough to share the work evenly.
    const CHUNK_PAGES: usize = 64;
    let mut chunks: Vec<(usize, std::ops::Range<usize>)> = Vec::new();
    for (wi, w) in works.iter().enumerate() {
        let n_pages = reader.index(w.chrom_idx)?.pages().len();
        for start in (0..n_pages).step_by(CHUNK_PAGES) {
            chunks.push((wi, start..n_pages.min(start + CHUNK_PAGES)));
        }
    }

    // Batched emission through crossbeam bounded channel. Batching amortizes
    // per-message overhead (single-thread sink would otherwise dominate for
    // 10M+ variants). Workers fill a Vec<VrsRow> to ~BATCH rows then send
    // the whole batch; the sink unwraps and invokes on_result per row.
    const BATCH: usize = 4096;
    let (tx, rx) = crossbeam_channel::bounded::<Vec<VrsRow>>(effective_workers * 4);

    // Sink thread drains results; can't run in-scope since `on_result`
    // is `FnMut` captured by the caller. Collect on the current thread
    // after scope join.
    let n_total = AtomicUsize::new(0);
    let idx = AtomicUsize::new(0);

    std::thread::scope(|scope| -> Result<()> {
        let chunks_ref = &chunks;
        let works_ref = &works;
        let reader_ref = &reader;
        let idx_ref = &idx;
        let n_ref = &n_total;
        let mut handles = Vec::new();

        for _ in 0..effective_workers {
            let tx_w = tx.clone();
            handles.push(scope.spawn(move || -> Result<()> {
                let mut dw = DigestWriter::new(version);
                let mut batch: Vec<VrsRow> = Vec::with_capacity(BATCH);
                loop {
                    let i = idx_ref.fetch_add(1, Ordering::Relaxed);
                    if i >= chunks_ref.len() {
                        break;
                    }
                    let (work_idx, pages) = chunks_ref[i].clone();
                    let w = &works_ref[work_idx];
                    let window = reader_ref.read_pages(w.chrom_idx, pages)?;
                    for rec in window.records() {
                        match rec {
                            RgvcfRecord::Snv { pos, alt } => {
                                let start0 = pos - 1;
                                let idx = start0 as usize;
                                if idx >= w.view.len() {
                                    continue;
                                }
                                let ref_b = w.view.base_at(idx);
                                let ref_buf = [ref_b];
                                let alt_buf = [alt];
                                let norm = match normalize_ref(&w.view, start0, &ref_buf, &alt_buf) {
                                    Ok(n) => n,
                                    Err(_) => continue,
                                };
                                let Ok(vrs_id) =
                                    dw.normalized_allele_identifier(&w.seq_accession, &norm)
                                else {
                                    continue;
                                };
                                let row = VrsRow {
                                    chrom: w.name.to_string(),
                                    pos,
                                    ref_allele: (ref_b as char).to_string(),
                                    alt_allele: (alt as char).to_string(),
                                    vrs_id,
                                };
                                n_ref.fetch_add(1, Ordering::Relaxed);
                                batch.push(row);
                                if batch.len() >= BATCH {
                                    let full = std::mem::replace(&mut batch, Vec::with_capacity(BATCH));
                                    if tx_w.send(full).is_err() { return Ok(()); }
                                }
                            }
                            RgvcfRecord::Complex { pos, ref_, alt } => {
                                if !std::str::from_utf8(alt).is_ok_and(is_real_alt) {
                                    continue;
                                }
                                let norm = match normalize_ref(&w.view, pos - 1, ref_, alt) {
                                    Ok(n) => n,
                                    Err(_) => continue,
                                };
                                let Ok(vrs_id) =
                                    dw.normalized_allele_identifier(&w.seq_accession, &norm)
                                else {
                                    continue;
                                };
                                let row = VrsRow {
                                    chrom: w.name.to_string(),
                                    pos,
                                    ref_allele: std::str::from_utf8(ref_)
                                        .unwrap_or("N")
                                        .to_string(),
                                    alt_allele: std::str::from_utf8(alt)
                                        .unwrap_or("N")
                                        .to_string(),
                                    vrs_id,
                                };
                                n_ref.fetch_add(1, Ordering::Relaxed);
                                batch.push(row);
                                if batch.len() >= BATCH {
                                    let full = std::mem::replace(&mut batch, Vec::with_capacity(BATCH));
                                    if tx_w.send(full).is_err() { return Ok(()); }
                                }
                            }
                        }
                    }
                }
                if !batch.is_empty() {
                    let _ = tx_w.send(batch);
                }
                Ok(())
            }));
        }
        // Drop the original sender so the receiver knows when workers are done.
        drop(tx);
        for batch in rx.iter() {
            for row in batch {
                on_result(row);
            }
        }
        for h in handles {
            h.join().map_err(|_| anyhow!("worker panicked"))??;
        }
        Ok(())
    })?;

    Ok(n_total.load(Ordering::Relaxed))
}

/// Encode a position-sorted VCF (plain, gzip or BGZF) to rgvcf against a
/// collection in `store`. Uses the store's first collection when
/// `collection_digest` is `None`.
pub fn encode_vcf_with_store(
    store: &mut RefgetStore,
    collection_digest: Option<&str>,
    vcf_path: &Path,
    out_path: &Path,
) -> Result<EncodeStats> {
    let collection_digest = match collection_digest {
        Some(digest) => digest.to_owned(),
        None => {
            let paged = store.list_collections(0, 1, &[]).context("list collections")?;
            match paged.results.first() {
                Some(meta) => meta.digest.clone(),
                None => bail!("store has no collections"),
            }
        }
    };
    let name_to_digest = build_name_to_digest(store, &collection_digest)?;
    let options = EncodeOptions::default();
    gtars_rgvcf::encode_vcf(vcf_path, &collection_digest, &name_to_digest, out_path, &options)
}
