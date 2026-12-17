//! VCF parsing and VRS ID computation.
//!
//! Reads a VCF file (plain text or gzipped/bgzf), normalizes each variant,
//! and computes GA4GH VRS Allele identifiers using a fast zero-allocation
//! digest path (no serde_json per variant).

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::sync::mpsc;

use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use gtars_refget::store::{ReadonlyRefgetStore, RefgetStore};

use crate::digest::DigestWriter;
use crate::models::VrsVersion;
use crate::normalize::RefView;
// WASM-safe VCF primitives live in `vcf_core` so they compile for the wasm
// build too; this filesystem-only module reuses them.
// Re-export the public VCF primitives at `crate::vcf::` so existing callers
// (examples, downstream crates) keep their import paths after the wasm carve-out.
pub use crate::vcf_core::{
    ParsedRecord, SkippedLines, VcfSummary, VrsResult, is_real_alt, parse_vcf_record,
};
use crate::vcf_core::{
    BadLine, at_line, compute_vrs_ids_streaming_readonly_from_reader, for_each_vcf_line,
    process_vcf_line, process_vcf_record, read_vcf_line, ref_view_for,
};

/// Detect a BGZF stream by inspecting the first gzip member's header for the
/// BGZF `BC` extra subfield. Reads 18 bytes and rewinds to the start. If the
/// read is short or the bytes don't match, we assume plain gzip.
fn is_bgzf(file: &mut File) -> Result<bool> {
    let mut buf = [0u8; 18];
    let n = file.read(&mut buf)?;
    file.seek(SeekFrom::Start(0))?;
    if n < 18 {
        return Ok(false);
    }
    // gzip magic
    if buf[0] != 0x1f || buf[1] != 0x8b {
        return Ok(false);
    }
    // FEXTRA flag + BC subfield id
    let fextra = (buf[3] & 0x04) != 0;
    Ok(fextra && buf[12] == b'B' && buf[13] == b'C')
}

/// Open a VCF file, auto-detecting gzip/bgzf compression by byte-sniffing the
/// gzip magic bytes (`0x1f 0x8b`) rather than the file extension. This matches
/// the detection used elsewhere (see [`is_bgzf`]) and correctly handles
/// gzip-compressed files that lack a `.gz`/`.bgz` extension (and plain files
/// that carry one).
fn open_vcf(path: &str) -> Result<Box<dyn BufRead>> {
    let mut file = File::open(path).context(format!("Failed to open VCF: {}", path))?;
    let capacity = 256 * 1024; // 256KB buffer for large VCF files

    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    file.seek(SeekFrom::Start(0))?;
    let is_gzip = n == 2 && magic[0] == 0x1f && magic[1] == 0x8b;

    if is_gzip {
        Ok(Box::new(BufReader::with_capacity(
            capacity,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(capacity, file)))
    }
}

/// Build the name→digest mapping for a collection.
pub(crate) fn build_name_to_digest(
    store: &mut RefgetStore,
    collection_digest: &str,
) -> Result<HashMap<String, String>> {
    if !store.is_collection_loaded(collection_digest) {
        store
            .load_collection(collection_digest)
            .context("Failed to get sequence collection")?;
    }
    Ok(store
        .collection_members(collection_digest)?
        .map(|m| (m.name().to_string(), m.seq().sha512t24u().to_string()))
        .collect())
}

/// Ensure a sequence's bytes are resident (Full) without decoding. For on-disk
/// stores this loads the encoded `.seq`; for in-memory stores it is a no-op.
pub(crate) fn ensure_resident(store: &mut RefgetStore, raw_digest: &str) -> Result<()> {
    if !store.is_sequence_loaded(raw_digest) {
        store.load_sequence(raw_digest)?;
    }
    Ok(())
}

// ── Streaming APIs (primary) ────────────────────────────────────────────

/// Stream VRS results via callback. Lazily decodes chromosomes, clears cache when done.
/// A line that cannot be used is an error, or is skipped if `skip_bad_lines`.
pub fn compute_vrs_ids_streaming(
    store: &mut RefgetStore,
    collection_digest: &str,
    vcf_path: &str,
    version: VrsVersion,
    skip_bad_lines: bool,
    mut on_result: impl FnMut(VrsResult),
) -> Result<VcfSummary> {
    let name_to_digest = build_name_to_digest(store, collection_digest)?;
    let mut chrom_accessions: HashMap<String, String> = HashMap::new();
    let mut digest_writer = DigestWriter::new(version);
    let mut results = 0;
    let skipped = for_each_vcf_line(open_vcf(vcf_path)?, skip_bad_lines, |line| {
        process_vcf_line(
            line,
            |chrom| {
                let Some(digest) = name_to_digest.get(chrom) else {
                    return Ok(None);
                };
                if !chrom_accessions.contains_key(chrom) {
                    // Ensure the encoded bytes are resident (no decode); in-memory is a no-op.
                    ensure_resident(store, digest.as_str())?;
                    chrom_accessions.insert(chrom.to_string(), format!("SQ.{}", digest));
                }
                let view = ref_view_for(store, digest.as_str())
                    .with_context(|| format!("Chromosome {} not available in store", chrom))?;
                Ok(Some((chrom_accessions[chrom].as_str(), view)))
            },
            &mut digest_writer,
            &mut |r| {
                on_result(r);
                results += 1;
            },
        )
    })?;
    Ok(VcfSummary { results, skipped })
}

/// Stream VRS results via callback using a pre-loaded read-only store, reading
/// the VCF from a filesystem path (plain/gzip/bgzf). All referenced sequences
/// must already be decodable from the store.
///
/// This is a thin filesystem wrapper around the reader-generic core
/// [`compute_vrs_ids_streaming_readonly_from_reader`]; it opens the path and
/// delegates the per-record loop. The wasm build calls the core directly with a
/// `std::io::Cursor` over the dropped VCF bytes.
pub fn compute_vrs_ids_streaming_readonly(
    store: &ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
    vcf_path: &str,
    version: VrsVersion,
    skip_bad_lines: bool,
    on_result: impl FnMut(VrsResult),
) -> Result<VcfSummary> {
    let reader = open_vcf(vcf_path)?;
    compute_vrs_ids_streaming_readonly_from_reader(
        store,
        name_to_digest,
        reader,
        version,
        skip_bad_lines,
        on_result,
    )
}

// ── Parallel, encoded-on-the-fly API ────────────────────────────────────

/// A unit of work handed to a worker: one VCF record's parsed fields plus the
/// index of the sequence (digest) it maps to.
struct WorkItem {
    /// Monotonic index of this record among accepted records (for reordering).
    record_index: u64,
    /// Line of the file the record is on, for errors.
    line_number: usize,
    /// Index into the shared `seqs` table identifying the reference sequence.
    seq_index: usize,
    /// 0-based interbase start.
    pos: u64,
    /// Original chromosome name (carried through to the result).
    chrom: String,
    /// Reference allele bytes.
    ref_allele: String,
    /// The ALT column as written.
    alts: String,
}

/// Per-record output: the results for one VCF record, or the error to stop with,
/// tagged with its index so the collector can take records in input order
/// regardless of worker timing.
struct OrderedOutput {
    record_index: u64,
    results: Result<Vec<VrsResult>>,
}

/// Immutable per-sequence entry shared (by `&`) with every worker. Pairs the
/// `SQ.<digest>` accession with the canonical [`RefView`] built once up front via
/// [`crate::normalize::ref_view_for`]. The `RefView` borrows the readonly store's
/// bytes and decodes on the fly when the store is encoded; nothing is decoded up
/// front. `RefView<'a>: Sync`, so `&[SeqEntry]` is freely shareable across the
/// scoped worker threads.
struct SeqEntry<'a> {
    /// `SQ.<digest>` accession used in the VRS identifier.
    accession: String,
    /// Canonical reference view (decoded or encoded), built once via the shared builder.
    view: RefView<'a>,
}

/// Compute VRS Allele identifiers for every variant in a VCF using an in-process
/// pool of `threads` workers, reading the reference directly from the immutable
/// 2-bit-encoded readonly store (decode-on-the-fly, no decoded cache, no mmap).
///
/// One reader thread parses the VCF (plain or gzip/bgzf via [`open_vcf`]) and
/// dispatches per-record [`WorkItem`]s round-robin to the workers. Each worker
/// owns its own [`DigestWriter`] (which is not `Sync`) and borrows the shared
/// [`RefView`] for its record's sequence (built once up front). Mode-awareness
/// (decoded vs 2-bit-encoded) derives from the shared length-based builder
/// [`crate::normalize::ref_view_for`], so a Raw-mode store works here too (the
/// dedicated equivalence test is owned by a separate test-driven plan). Results
/// are tagged with the record's input index and reordered by a collector so the
/// callback observes records in exact input order. Within a record, alts are
/// emitted in VCF order.
///
/// The caller must make all referenced sequences resident first (e.g. via
/// `RefgetStore::load_sequence` for each needed digest, then `into_readonly`).
/// Workers only read; the `RefView` borrows are kept valid by scoped threads.
///
/// Output is identical to [`compute_vrs_ids_streaming_readonly`], for every choice
/// of `skip_bad_lines`.
pub fn compute_vrs_ids_parallel_encoded(
    store: &ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
    vcf_path: &str,
    threads: usize,
    version: VrsVersion,
    skip_bad_lines: bool,
    mut on_result_ordered: impl FnMut(VrsResult),
) -> Result<VcfSummary> {
    let n_workers = threads.max(1);

    // Build the shared per-sequence entries once via the canonical builder,
    // borrowing the store's bytes. The builder asks the store for its mode, so
    // the worker does not need to know it. We index records by sequence
    // position to avoid per-record hashing in the workers and to give each
    // entry a stable index.
    let mut seq_index_of_digest: HashMap<String, usize> = HashMap::new();
    let mut seqs: Vec<SeqEntry> = Vec::new();
    // Map chrom name -> seq_index, lazily filled as the reader sees new chroms.
    let mut chrom_to_seq_index: HashMap<String, usize> = HashMap::new();
    for (name, digest) in name_to_digest.iter() {
        let idx = if let Some(&i) = seq_index_of_digest.get(digest) {
            i
        } else {
            let view = ref_view_for(store, digest.as_str()).with_context(|| {
                format!("sequence {digest} not resident/encoded in readonly store")
            })?;
            let seq = store
                .sequence_view(digest)
                .with_context(|| format!("sequence {digest} not found"))?;
            let accession = format!("SQ.{}", seq.sha512t24u());
            let i = seqs.len();
            seqs.push(SeqEntry { accession, view });
            seq_index_of_digest.insert(digest.clone(), i);
            i
        };
        chrom_to_seq_index.insert(name.clone(), idx);
    }

    let seqs = &seqs; // share by reference with the scoped workers

    let mut summary = VcfSummary::default();

    std::thread::scope(|scope| -> Result<()> {

        // Work channels: one per worker (round-robin keeps per-worker order, and
        // the collector restores global order via record_index).
        let mut work_txs: Vec<mpsc::Sender<WorkItem>> = Vec::with_capacity(n_workers);
        let (out_tx, out_rx) = mpsc::channel::<OrderedOutput>();

        let mut worker_handles = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            let (work_tx, work_rx) = mpsc::channel::<WorkItem>();
            work_txs.push(work_tx);
            let out_tx = out_tx.clone();
            let handle = scope.spawn(move || {
                let mut writer = DigestWriter::new(version);
                let mut skipped = SkippedLines::default();
                for item in work_rx.iter() {
                    let entry = &seqs[item.seq_index];
                    let rec = ParsedRecord {
                        chrom: &item.chrom,
                        pos: item.pos,
                        ref_allele: &item.ref_allele,
                        alts: &item.alts,
                    };
                    let mut results = Vec::new();
                    let outcome = process_vcf_record(
                        &rec,
                        &entry.accession,
                        &entry.view,
                        &mut writer,
                        &mut |r| results.push(r),
                    )
                    .and_then(|bad| skipped.check(bad, skip_bad_lines));
                    // Send even empty result sets so the collector can advance the
                    // expected index without stalling.
                    if out_tx.send(OrderedOutput {
                        record_index: item.record_index,
                        results: outcome
                            .map(|()| results)
                            .map_err(|e| at_line(item.line_number, e)),
                    }).is_err()
                    {
                        break;
                    }
                }
                skipped
            });
            worker_handles.push(handle);
        }

        // Reader thread: parse the VCF and dispatch work round-robin.
        let reader_handle = scope.spawn(move || -> Result<SkippedLines> {
            let mut reader = open_vcf(vcf_path)?;
            let mut line_buf = Vec::new();
            let mut record_index: u64 = 0;
            let mut next_worker = 0usize;
            let mut skipped = SkippedLines::default();

            for line_number in 1.. {
                let more = read_vcf_line(&mut *reader, &mut line_buf)
                    .map_err(|e| at_line(line_number, e))?;
                if !more {
                    break;
                }
                let bad = match parse_vcf_record(&line_buf) {
                    Ok(None) => continue,
                    Ok(Some(rec)) => match chrom_to_seq_index.get(rec.chrom) {
                        Some(&seq_index) => {
                            let item = WorkItem {
                                record_index,
                                line_number,
                                seq_index,
                                pos: rec.pos,
                                chrom: rec.chrom.to_string(),
                                ref_allele: rec.ref_allele.to_string(),
                                alts: rec.alts.to_string(),
                            };
                            record_index += 1;
                            // A worker hangs up once the collector has stopped.
                            if work_txs[next_worker].send(item).is_err() {
                                break;
                            }
                            next_worker = (next_worker + 1) % n_workers;
                            continue;
                        }
                        None => BadLine::UnknownChromosome(rec.chrom.to_string()),
                    },
                    Err(reason) => BadLine::Unparseable(reason),
                };
                if let Err(e) = skipped.check(Some(bad), skip_bad_lines) {
                    // Through the collector, so that a bad line before this one
                    // is the one reported.
                    let _ = out_tx.send(OrderedOutput {
                        record_index,
                        results: Err(at_line(line_number, e)),
                    });
                    break;
                }
            }
            // Dropping all work senders signals workers to finish.
            Ok(skipped)
        });

        // Collector: take records in input order, buffering those that arrive
        // early in a HashMap keyed by index, and stop at the first error.
        let mut pending: HashMap<u64, Result<Vec<VrsResult>>> = HashMap::new();
        let mut next_emit: u64 = 0;
        let mut outcome = Ok(());
        'collect: for out in out_rx.iter() {
            pending.insert(out.record_index, out.results);
            while let Some(results) = pending.remove(&next_emit) {
                match results {
                    Ok(results) => {
                        summary.results += results.len();
                        results.into_iter().for_each(&mut on_result_ordered);
                    }
                    Err(e) => {
                        outcome = Err(e);
                        break 'collect;
                    }
                }
                next_emit += 1;
            }
        }
        // After an error, hang up on the workers, which hang up on the reader.
        drop(out_rx);

        let read = reader_handle
            .join()
            .map_err(|_| anyhow::anyhow!("VCF reader thread panicked"))?;
        for h in worker_handles {
            summary.skipped += h
                .join()
                .map_err(|_| anyhow::anyhow!("VRS worker thread panicked"))?;
        }
        outcome?;
        summary.skipped += read?;
        Ok(())
    })?;

    Ok(summary)
}

// ── BGZF-block-parallel, encoded-on-the-fly API ─────────────────────────
//
// The single-reader path above (`compute_vrs_ids_parallel_encoded`) is bound
// by one thread that decompresses + parses the whole (B)GZF stream and feeds
// workers; it does not scale past the reader. This path goes one level deeper:
// the reader thread does *only* raw block I/O (no decompression). It reads raw
// compressed BGZF *blocks* (~64 KB each), tags each with a monotonic batch_id,
// and hands them to workers. Each worker decompresses its own block, finds line
// boundaries by byte search, and parses + normalizes + digests the complete
// lines inside the block, returning per-block results plus the two "fragment"
// byte slices at each boundary (bytes before the first `\n` and after the last
// `\n`). The collector sorts blocks by id, stitches each block's tail with the
// next block's head to form the cross-boundary lines, and emits final VRS
// results in VCF order. All decompression + parsing happens on workers, so the
// expensive work is fully parallel.
//
// Crucially, the workers compute VRS via the canonical ENCODED `RefView` path
// (decode-on-the-fly against the 2-bit store) -- NOT an eager full-collection
// decode. The store stays resident as encoded bytes, so peak RSS is in the tens
// of MB while throughput scales with worker count.

/// Bounded-channel depth between the reader, workers, and collector. Caps the
/// number of in-flight raw blocks / per-block results so a slow stage applies
/// backpressure instead of letting the queue grow without bound.
const PARALLEL_CHANNEL_CAPACITY: usize = 64;

/// Results for a run of VCF lines, accumulated into `items` by the caller's
/// `add` function (on the worker for block interiors).
#[derive(Default)]
struct BlockOut<B> {
    items: B,
    summary: VcfSummary,
    /// Lines read, headers and skipped ones included.
    lines: usize,
    /// The error that ended the run, which is about the last of `lines`.
    err: Option<anyhow::Error>,
}

/// Per-block processing output from a worker.
#[derive(Default)]
struct BgzfBlockResult<B> {
    /// Bytes before the first `\n` in the decompressed block. Only meaningful
    /// when `had_newline == true` -- in that case these bytes belong to the line
    /// that started in a previous block and finishes here. Empty otherwise.
    head_fragment: Vec<u8>,
    /// Bytes after the last `\n` in the decompressed block if `had_newline ==
    /// true`. If `had_newline == false` the entire decompressed block is stored
    /// here; the collector accumulates it into `prev_tail` verbatim.
    tail_fragment: Vec<u8>,
    /// What came of every complete line fully inside this block, in line order.
    /// Empty when `had_newline == false`.
    out: BlockOut<B>,
    /// Whether this block's decompressed payload contained at least one `\n`.
    /// `false` means the block is entirely interior to a single VCF line that
    /// spans multiple BGZF blocks (e.g. a very long INFO field in gnomAD).
    had_newline: bool,
}

/// Read the next raw BGZF block from `reader`. Returns `Ok(None)` at EOF,
/// `Ok(Some(bytes))` with the full block (header + deflate + trailer) --
/// possibly the zero-length EOF block at the end of a BGZF stream. A file that
/// ends inside a block is cut short, which is an error. No decompression happens
/// here; this is raw I/O only.
fn read_raw_bgzf_block<R: std::io::Read>(reader: &mut R) -> Result<Option<Vec<u8>>> {
    // BGZF header is 18 bytes: 12 bytes of fixed gzip/FEXTRA, then a 6-byte
    // "extra subfield" where bytes 12-13 are the `BC` subfield id and bytes
    // 16-17 are BSIZE (u16 little-endian). Total block size is `BSIZE + 1`.
    const CUT_SHORT: &str = "the bgzip file is cut short: it ends inside a block";
    let mut header = Vec::with_capacity(18);
    reader.take(18).read_to_end(&mut header)?;
    // Some BGZF files (notably gnomAD VCFs) append non-BGZF trailing bytes after
    // the stream's EOF marker. Match flate2::MultiGzDecoder's behavior (used by
    // open_vcf) and treat non-BGZF content as end-of-stream. Fewer bytes than a
    // header are such content only if they do not start like a gzip block.
    let starts_like_gzip = header.iter().zip([0x1f, 0x8b, 0x08]).all(|(&b, magic)| b == magic);
    if header.is_empty() || !starts_like_gzip {
        return Ok(None);
    }
    if header.len() < 18 {
        return Err(anyhow::anyhow!(CUT_SHORT));
    }
    if (header[3] & 0x04) == 0
        || header[12] != b'B'
        || header[13] != b'C'
    {
        return Ok(None);
    }
    let bsize = u16::from_le_bytes([header[16], header[17]]) as usize;
    let total = bsize + 1;
    // A valid BGZF block has at minimum: 18-byte header + 8-byte gzip trailer
    // (CRC32 + ISIZE) = 26 bytes. Anything shorter is malformed.
    if total < 26 {
        return Err(anyhow::anyhow!("Invalid BGZF block size: {}", bsize));
    }
    let mut block = Vec::with_capacity(total);
    block.extend_from_slice(&header);
    block.resize(total, 0);
    reader.read_exact(&mut block[18..]).context(CUT_SHORT)?;
    Ok(Some(block))
}

/// Decompress one complete BGZF block into its payload bytes. Each BGZF block
/// is a complete gzip member, so `MultiGzDecoder` handles it directly.
fn decompress_bgzf_block(block: &[u8]) -> Result<Vec<u8>> {
    let mut out = Vec::with_capacity(64 * 1024);
    MultiGzDecoder::new(block).read_to_end(&mut out)?;
    Ok(out)
}

/// Process one complete VCF line (bytes, no trailing newline) into `out`, handing
/// one `VrsResult` per sequence ALT allele to `add`. An error goes to `out.err`,
/// and the caller must then stop.
///
/// Computes VRS via the canonical encoded `RefView` path: the chromosome is
/// looked up in `chrom_to_seq_index` to find its shared [`SeqEntry`], and each
/// allele is normalized against that entry's [`RefView`] (decode-on-the-fly).
fn process_block_line<B>(
    line: &[u8],
    seqs: &[SeqEntry<'_>],
    chrom_to_seq_index: &HashMap<String, usize>,
    digest_writer: &mut DigestWriter,
    skip_bad_lines: bool,
    add: &impl Fn(&mut B, VrsResult),
    out: &mut BlockOut<B>,
) {
    let BlockOut { items, summary, lines, err } = out;
    *lines += 1;
    let find_sequence = |chrom: &str| {
        Ok(chrom_to_seq_index.get(chrom).map(|&i| {
            let entry = &seqs[i];
            (entry.accession.as_str(), &entry.view)
        }))
    };
    *err = process_vcf_line(line, find_sequence, digest_writer, &mut |r| {
        add(items, r);
        summary.results += 1;
    })
    .and_then(|bad| summary.skipped.check(bad, skip_bad_lines))
    .err();
}

/// Decompress one block, split into head_fragment / complete_lines /
/// tail_fragment, and process the complete lines via the encoded `RefView`
/// path. All CPU-heavy work (inflate + normalize + digest) happens here, on a
/// worker thread.
fn process_bgzf_block<B: Default>(
    raw_block: &[u8],
    seqs: &[SeqEntry<'_>],
    chrom_to_seq_index: &HashMap<String, usize>,
    digest_writer: &mut DigestWriter,
    skip_bad_lines: bool,
    add: &impl Fn(&mut B, VrsResult),
) -> Result<BgzfBlockResult<B>> {
    let decompressed = decompress_bgzf_block(raw_block)?;

    let first_nl = decompressed.iter().position(|&b| b == b'\n');
    let last_nl = decompressed.iter().rposition(|&b| b == b'\n');

    // If the block has no newline at all, it sits entirely inside a single VCF
    // line that spans multiple BGZF blocks (common with very long INFO fields),
    // or it is the empty BGZF EOF block. Emit nothing; stash the whole
    // decompressed payload in `tail_fragment` so the collector accumulates it
    // into `prev_tail` without treating it as a complete line.
    let (Some(first), Some(last)) = (first_nl, last_nl) else {
        return Ok(BgzfBlockResult {
            tail_fragment: decompressed,
            ..Default::default()
        });
    };

    // Block has >=1 newline: split head / middle / tail. There is no middle when
    // `first == last` (single newline).
    let mut out = BlockOut::default();
    if first < last {
        for line in decompressed[first + 1..last].split(|&b| b == b'\n') {
            process_block_line(
                line,
                seqs,
                chrom_to_seq_index,
                digest_writer,
                skip_bad_lines,
                add,
                &mut out,
            );
            if out.err.is_some() {
                break;
            }
        }
    }

    Ok(BgzfBlockResult {
        head_fragment: decompressed[..first].to_vec(),
        tail_fragment: decompressed[last + 1..].to_vec(),
        out,
        had_newline: true,
    })
}

/// Build the shared per-sequence table (accession + canonical [`RefView`]) and
/// the chrom-name -> table-index map, once, borrowing the readonly store's
/// bytes. The [`RefView`] decodes on the fly when the store is encoded; nothing
/// is decoded up front. Shared by `&` with every worker (RefView is Sync).
fn build_seq_table<'a>(
    store: &'a ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
) -> Result<(Vec<SeqEntry<'a>>, HashMap<String, usize>)> {
    let mut seq_index_of_digest: HashMap<String, usize> = HashMap::new();
    let mut seqs: Vec<SeqEntry<'a>> = Vec::new();
    let mut chrom_to_seq_index: HashMap<String, usize> = HashMap::new();
    for (name, digest) in name_to_digest.iter() {
        let idx = if let Some(&i) = seq_index_of_digest.get(digest) {
            i
        } else {
            let view = ref_view_for(store, digest.as_str()).with_context(|| {
                format!("sequence {digest} not resident/encoded in readonly store")
            })?;
            let seq = store
                .sequence_view(digest)
                .with_context(|| format!("sequence {digest} not found"))?;
            let accession = format!("SQ.{}", seq.sha512t24u());
            let i = seqs.len();
            seqs.push(SeqEntry { accession, view });
            seq_index_of_digest.insert(digest.clone(), i);
            i
        };
        chrom_to_seq_index.insert(name.clone(), idx);
    }
    Ok((seqs, chrom_to_seq_index))
}

/// BGZF-block-parallel VRS computation with encoded-on-the-fly workers.
///
/// Requires BGZF input (gnomAD-style `.bgz`). The reader thread reads raw BGZF
/// blocks (no decompression); `num_workers` worker threads each decompress +
/// parse + normalize + digest their own blocks against the shared encoded
/// [`RefView`]s; a streaming collector reorders blocks by id, stitches
/// cross-block boundary lines, and invokes `on_result` for each `VrsResult` in
/// exact VCF order. Only one block's tail fragment plus the current reorder gap
/// sit in memory, so peak RSS stays in the tens of MB.
///
/// Output is byte-identical to [`compute_vrs_ids_streaming_readonly`], for every
/// choice of `skip_bad_lines`.
///
/// The caller must make all referenced sequences resident (encoded) first, then
/// `into_readonly()`.
pub fn compute_vrs_ids_parallel_bgzf_encoded_with_sink<F: FnMut(VrsResult)>(
    store: &ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
    vcf_path: &str,
    num_workers: usize,
    version: VrsVersion,
    skip_bad_lines: bool,
    mut on_result: F,
) -> Result<VcfSummary> {
    bgzf_encoded_pipeline(
        store,
        name_to_digest,
        vcf_path,
        num_workers,
        version,
        skip_bad_lines,
        |b: &mut Vec<VrsResult>, r| b.push(r),
        |b| b.into_iter().for_each(&mut on_result),
    )
}

/// The BGZF-block pipeline behind [`compute_vrs_ids_parallel_bgzf_encoded_with_sink`],
/// generic over what a block's results become. Workers fold each result into a
/// per-block `B` with `add` (so per-result work such as output formatting runs
/// in parallel); the collector hands each `B` to `on_block` in VCF order.
#[allow(clippy::too_many_arguments)]
fn bgzf_encoded_pipeline<B, A, S>(
    store: &ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
    vcf_path: &str,
    num_workers: usize,
    version: VrsVersion,
    skip_bad_lines: bool,
    add: A,
    mut on_block: S,
) -> Result<VcfSummary>
where
    B: Default + Send,
    A: Fn(&mut B, VrsResult) + Sync,
    S: FnMut(B),
{
    let add = &add;
    let mut file = File::open(vcf_path).context(format!("Failed to open VCF: {}", vcf_path))?;
    if !is_bgzf(&mut file)? {
        return Err(anyhow::anyhow!(
            "compute_vrs_ids_parallel_bgzf_encoded_with_sink requires BGZF input; \
             use compute_vrs_ids_parallel_encoded for plain gzip / uncompressed"
        ));
    }

    let num_workers = num_workers.max(1);

    // Build the shared encoded-view table once; workers borrow it by `&`.
    let (seqs, chrom_to_seq_index) = build_seq_table(store, name_to_digest)?;
    let seqs = &seqs;
    let chrom_to_seq_index = &chrom_to_seq_index;

    std::thread::scope(|s| -> Result<VcfSummary> {
        let (block_tx, block_rx) =
            crossbeam_channel::bounded::<(usize, Vec<u8>)>(PARALLEL_CHANNEL_CAPACITY);
        let (result_tx, result_rx) =
            crossbeam_channel::bounded::<(usize, Result<BgzfBlockResult<B>>)>(
                PARALLEL_CHANNEL_CAPACITY,
            );

        // Reader thread: raw block I/O only. No decompression, no parsing.
        let reader_handle = s.spawn(move || -> Result<()> {
            let mut reader = BufReader::with_capacity(1 << 20, file);
            let mut batch_id: usize = 0;
            while let Some(block) = read_raw_bgzf_block(&mut reader)? {
                if block_tx.send((batch_id, block)).is_err() {
                    return Ok(());
                }
                batch_id += 1;
            }
            Ok(())
        });

        // Workers decompress + parse + normalize + digest their blocks.
        let mut worker_handles = Vec::with_capacity(num_workers);
        for _ in 0..num_workers {
            let block_rx = block_rx.clone();
            let result_tx = result_tx.clone();
            let handle = s.spawn(move || {
                let mut digest_writer = DigestWriter::new(version);
                while let Ok((batch_id, raw_block)) = block_rx.recv() {
                    let block = process_bgzf_block(
                        &raw_block,
                        seqs,
                        chrom_to_seq_index,
                        &mut digest_writer,
                        skip_bad_lines,
                        add,
                    );
                    if result_tx.send((batch_id, block)).is_err() {
                        break;
                    }
                }
            });
            worker_handles.push(handle);
        }

        drop(block_rx);
        drop(result_tx);

        // Streaming collector. Blocks arrive in arbitrary order; buffer
        // out-of-order ones in a HashMap by batch_id and process the contiguous
        // run starting at `next_batch_id`. Each processed block's results are
        // emitted through the sink and dropped, so only one block's
        // tail_fragment and the current reorder gap sit in memory.
        let mut summary = VcfSummary::default();
        let mut lines_read: usize = 0;
        let mut prev_tail: Vec<u8> = Vec::new();
        let mut stitch_writer = DigestWriter::new(version);
        let mut pending: HashMap<usize, Result<BgzfBlockResult<B>>> = HashMap::new();
        let mut next_batch_id: usize = 0;

        // Hand one run of results to the sink, then stop if an error ended it.
        let mut emit = |out: BlockOut<B>| -> Result<()> {
            on_block(out.items);
            summary.results += out.summary.results;
            summary.skipped += out.summary.skipped;
            lines_read += out.lines;
            match out.err {
                Some(e) => Err(at_line(lines_read, e)),
                None => Ok(()),
            }
        };
        // Process the line whose pieces were stitched together from several blocks.
        let mut process_stitched = |line: &[u8]| {
            let mut out = BlockOut::default();
            process_block_line(
                line,
                seqs,
                chrom_to_seq_index,
                &mut stitch_writer,
                skip_bad_lines,
                add,
                &mut out,
            );
            out
        };

        let mut outcome = Ok(());
        'collect: while let Ok((batch_id, block)) = result_rx.recv() {
            pending.insert(batch_id, block);
            while let Some(block) = pending.remove(&next_batch_id) {
                next_batch_id += 1;
                outcome = block.and_then(|block| {
                    if !block.had_newline {
                        // Block sits entirely inside a single VCF line that spans
                        // multiple BGZF blocks. Accumulate bytes into prev_tail; the
                        // line completes when a later block produces its first `\n`.
                        prev_tail.extend_from_slice(&block.tail_fragment);
                        return Ok(());
                    }
                    // Block contains >=1 newline. Stitch prev.tail + this.head into
                    // the line that straddles the boundary and process it first.
                    prev_tail.extend_from_slice(&block.head_fragment);
                    emit(process_stitched(&prev_tail))?;
                    prev_tail = block.tail_fragment;
                    emit(block.out)
                });
                if outcome.is_err() {
                    break 'collect;
                }
            }
        }
        // After an error, hang up on the workers, which hang up on the reader.
        drop(result_rx);

        let read = reader_handle
            .join()
            .unwrap_or_else(|_| Err(anyhow::anyhow!("BGZF reader thread panicked")));
        for h in worker_handles {
            h.join()
                .map_err(|_| anyhow::anyhow!("VRS worker thread panicked"))?;
        }
        outcome?;
        read?;

        // Final unterminated line (if any).
        if !prev_tail.is_empty() {
            emit(process_stitched(&prev_tail))?;
        }
        Ok(summary)
    })
}

/// Append one `chrom\tpos\tref\talt\tvrs_id\n` TSV row to `buf`.
fn push_tsv_row(buf: &mut Vec<u8>, r: &VrsResult) {
    buf.extend_from_slice(r.chrom.as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(itoa::Buffer::new().format(r.pos).as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(r.ref_allele.as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(r.alt_allele.as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(r.vrs_id.as_bytes());
    buf.push(b'\n');
}

/// Parallel VRS computation for any VCF, streamed to `out` as TSV.
///
/// Makes every sequence of `collection_digest` resident (encoded bytes, no
/// decode), writes a `chrom\tpos\tref\talt\tvrs_id` header, then one row per
/// result in exact VCF order. BGZF input uses the BGZF-block pipeline with rows
/// formatted on the workers (a single collector formatting every row starves
/// the workers); plain or gzip input uses [`compute_vrs_ids_parallel_encoded`],
/// which is bound by its single reader. After an error, `out` holds the rows of
/// the lines before it.
pub fn compute_vrs_ids_parallel_to_tsv(
    store: &mut RefgetStore,
    collection_digest: &str,
    vcf_path: &str,
    threads: usize,
    version: VrsVersion,
    skip_bad_lines: bool,
    out: impl Write,
) -> Result<VcfSummary> {
    let name_to_digest = build_name_to_digest(store, collection_digest)?;
    for digest in name_to_digest.values() {
        ensure_resident(store, digest)?;
    }
    let mut file = File::open(vcf_path).context(format!("Failed to open VCF: {}", vcf_path))?;
    let bgzf = is_bgzf(&mut file)?;
    let store: &ReadonlyRefgetStore = store;

    let mut w = BufWriter::with_capacity(1 << 20, out);
    w.write_all(b"chrom\tpos\tref\talt\tvrs_id\n")?;
    let mut write_err: Option<std::io::Error> = None;
    let mut write = |bytes: &[u8]| {
        if write_err.is_none() {
            write_err = w.write_all(bytes).err();
        }
    };
    let summary = if bgzf {
        bgzf_encoded_pipeline(
            store,
            &name_to_digest,
            vcf_path,
            threads,
            version,
            skip_bad_lines,
            |b: &mut Vec<u8>, r| push_tsv_row(b, &r),
            |b| write(&b),
        )?
    } else {
        let mut row = Vec::new();
        compute_vrs_ids_parallel_encoded(
            store,
            &name_to_digest,
            vcf_path,
            threads,
            version,
            skip_bad_lines,
            |r| {
                row.clear();
                push_tsv_row(&mut row, &r);
                write(&row);
            },
        )?
    };
    if let Some(e) = write_err {
        return Err(e.into());
    }
    w.flush()?;
    Ok(summary)
}

// ── Vec-collecting APIs (convenience wrappers) ──────────────────────────

/// Convenience wrapper: collects all VRS results into a Vec, and returns the
/// lines skipped with it.
pub fn compute_vrs_ids_from_vcf(
    store: &mut RefgetStore,
    collection_digest: &str,
    vcf_path: &str,
    version: VrsVersion,
    skip_bad_lines: bool,
) -> Result<(Vec<VrsResult>, SkippedLines)> {
    let mut results = Vec::new();
    let on_result = |r| results.push(r);
    let summary =
        compute_vrs_ids_streaming(store, collection_digest, vcf_path, version, skip_bad_lines, on_result)?;
    Ok((results, summary.skipped))
}

/// Collect all VRS results from a pre-loaded read-only store, with the lines
/// skipped.
pub fn compute_vrs_ids_from_vcf_readonly(
    store: &ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
    vcf_path: &str,
    version: VrsVersion,
    skip_bad_lines: bool,
) -> Result<(Vec<VrsResult>, SkippedLines)> {
    let mut results = Vec::new();
    let on_result = |r| results.push(r);
    let summary = compute_vrs_ids_streaming_readonly(
        store,
        name_to_digest,
        vcf_path,
        version,
        skip_bad_lines,
        on_result,
    )?;
    Ok((results, summary.skipped))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_line_is_none() {
        assert!(parse_vcf_record("##fileformat=VCFv4.2").unwrap().is_none());
        assert!(parse_vcf_record("#CHROM\tPOS\tID\tREF\tALT").unwrap().is_none());
    }

    #[test]
    fn blank_line_is_none() {
        assert!(parse_vcf_record("").unwrap().is_none());
        assert!(parse_vcf_record("\n").unwrap().is_none());
        assert!(parse_vcf_record("\r\n").unwrap().is_none());
    }

    #[test]
    fn too_few_fields_is_an_error() {
        assert!(parse_vcf_record("chr1\t100\t.\tA").is_err());
        assert!(parse_vcf_record("chr1\t100").is_err());
    }

    #[test]
    fn non_numeric_pos_is_an_error() {
        assert!(parse_vcf_record("chr1\tNOPE\t.\tA\tG").is_err());
    }

    #[test]
    fn pos_zero_is_an_error() {
        // POS is 1-based; POS=0 is malformed and must NOT be saturated to
        // interbase 0.
        assert!(parse_vcf_record("chr1\t0\t.\tA\tG").is_err());
    }

    #[test]
    fn normal_line_parses() {
        let rec = parse_vcf_record("chr1\t100\trs1\tA\tG\t.\tPASS\tINFO").unwrap().unwrap();
        assert_eq!(rec.chrom, "chr1");
        assert_eq!(rec.pos, 99); // 1-based 100 -> 0-based interbase 99
        assert_eq!(rec.ref_allele, "A");
        let alts: Vec<&str> = rec.real_alts().collect();
        assert_eq!(alts, vec!["G"]);
    }

    #[test]
    fn pos_one_saturates() {
        let rec = parse_vcf_record("chr1\t1\t.\tA\tG").unwrap().unwrap();
        assert_eq!(rec.pos, 0);
    }

    #[test]
    fn multi_alt_filters_symbolic_and_missing() {
        let rec = parse_vcf_record("chr1\t100\t.\tA\tG,<DEL>,*,.,T").unwrap().unwrap();
        let alts: Vec<&str> = rec.real_alts().collect();
        assert_eq!(alts, vec!["G", "T"]);
    }

    #[test]
    fn is_real_alt_truth_table() {
        assert!(is_real_alt("A"));
        assert!(!is_real_alt("<DEL>"));
        assert!(!is_real_alt("*"));
        assert!(!is_real_alt("."));
        assert!(!is_real_alt(""));
    }
}
