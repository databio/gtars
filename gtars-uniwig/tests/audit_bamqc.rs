//! Audit tests for `gtars_uniwig::bamqc`.
//!
//! These tests synthesize tiny coordinate-sorted, BGZF-compressed BAM files
//! WITH a real BAI index (built via noodles' `csi::binning_index::Indexer`),
//! because `compute_bam_qc` queries the BAM by region per-chromosome and
//! therefore REQUIRES a valid index plus `@SQ` header entries.
//!
//! They are regression tests guarding the fixes for two audited bugs:
//!
//!   BUG 1 (bamqc.rs `compute_bam_qc` / `compute_bam_qc_parallel`): the
//!     REPORTED `m2` field was forced to `m2.max(1)`. `m2` is the count of
//!     positions/read-pairs observed EXACTLY twice. The `.max(1)` floor is
//!     only needed for the pbc2 *denominator* (handled separately via
//!     `m2_f`); forcing the reported value to >= 1 made the "Two_read_pairs"
//!     column show 1 even when the true count was 0. FIXED: the struct now
//!     emits the true `m2`, so these tests assert `result.m2 == 0`.
//!
//!   BUG 4 (bamqc.rs `process_chromosome`): the NRF denominator
//!     (`total_pairs`) was derived from `paired_read_count / 2`, counting ALL
//!     segmented reads — including reads whose mate lies on another chromosome
//!     — while the M1 / M_distinct numerators are built only from
//!     within-chromosome read1+read2 joins. Inter-chromosomal / orphan pairs
//!     therefore inflated the denominator without contributing to
//!     M1/M_distinct, understating NRF. FIXED: `num_pairs` now counts only
//!     successful within-chromosome read1/read2 joins, so the denominator
//!     counts the SAME population as the numerator. The test below asserts the
//!     corrected invariant (split pairs do not change `total_reads` or NRF).
//!
//! The `min_mapq` tests at the end check the MAPQ prefilter: the default 0
//! counts every read (as PEPATAC's `bamQC.py` does), and 30 gives the ENCODE
//! "uniquely mapping" prefilter. MAPQ 255 ("not available") always passes.
//! The other tests leave MAPQ unset (255), so their reads pass any filter.

use std::num::NonZeroUsize;
use std::path::PathBuf;

use noodles::bam;
use noodles::bam::bai;
use noodles::core::Position;
use noodles::csi::binning_index::Indexer;
use noodles::sam::alignment::record::cigar::{op::Kind, Op};
use noodles::sam::alignment::record::{Flags, MappingQuality};
use noodles::sam::alignment::io::Write as AlignmentWrite;
// `Record` trait brings `alignment_end()`/`alignment_start()`/etc. into scope
// for the concrete `bam::Record` used while building the BAI index.
use noodles::sam::alignment::Record as _;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::header::record::value::map::ReferenceSequence;
use noodles::sam::header::record::value::Map;
use noodles::sam::Header;

use gtars_uniwig::bamqc::{compute_bam_qc, compute_bam_qc_parallel};

// --- SAM flag bit constants (from the SAM spec) ---
const FLAG_PAIRED: u16 = 0x1;
const FLAG_READ1: u16 = 0x40; // first segment
const FLAG_READ2: u16 = 0x80; // last segment

/// A minimal record description used by the test harness to build records.
struct ReadSpec {
    name: &'static str,
    ref_id: usize,
    pos: usize,
    flags: u16,
    /// (mate_ref_id, mate_pos) when this is a paired read.
    mate: Option<(usize, usize)>,
    template_length: i32,
}

/// Build a `RecordBuf` from a `ReadSpec`. All records get a 4bp Match CIGAR
/// and a 4bp sequence so `alignment_end` is well-defined for indexing.
fn build_record(spec: &ReadSpec) -> RecordBuf {
    let mut builder = RecordBuf::builder()
        .set_name(spec.name)
        .set_flags(Flags::from(spec.flags))
        .set_reference_sequence_id(spec.ref_id)
        .set_alignment_start(Position::try_from(spec.pos).unwrap())
        .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
        .set_sequence(b"ACGT".as_slice().into())
        .set_template_length(spec.template_length);

    if let Some((mref, mpos)) = spec.mate {
        builder = builder
            .set_mate_reference_sequence_id(mref)
            .set_mate_alignment_start(Position::try_from(mpos).unwrap());
    }

    builder.build()
}

/// Serialize a header + records to an in-memory BGZF BAM byte buffer.
fn write_bam_bytes(header: &Header, records: &[RecordBuf]) -> Vec<u8> {
    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(header).expect("write header");
    for record in records {
        writer
            .write_alignment_record(header, record)
            .expect("write record");
    }
    // `into_inner()` returns the bgzf::Writer; `finish()` flushes the BGZF EOF.
    writer.into_inner().finish().expect("finish bgzf")
}

/// Build a BAI index for an in-memory BAM byte buffer by re-reading it and
/// recording each record's BGZF virtual-position chunk. This mirrors noodles'
/// own internal `index()` test helper.
fn build_bai_index(bam_bytes: &[u8]) -> bai::Index {
    use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;

    let mut reader = bam::io::Reader::new(bam_bytes);
    let header = reader.read_header().expect("read header for indexing");

    let mut indexer = Indexer::default();
    let mut chunk_start = reader.get_ref().virtual_position();

    let mut record = bam::Record::default();
    while reader.read_record(&mut record).expect("read record") != 0 {
        let chunk_end = reader.get_ref().virtual_position();

        let alignment_context = match (
            record.reference_sequence_id().transpose().unwrap(),
            record.alignment_start().transpose().unwrap(),
            record.alignment_end().transpose().unwrap(),
        ) {
            (Some(id), Some(start), Some(end)) => {
                let is_mapped = !record.flags().is_unmapped();
                Some((id, start, end, is_mapped))
            }
            _ => None,
        };

        let chunk = Chunk::new(chunk_start, chunk_end);
        indexer.add_record(alignment_context, chunk).expect("add record");

        chunk_start = chunk_end;
    }

    indexer.build(header.reference_sequences().len())
}

/// Write a coordinate-sorted BGZF BAM + its `.bai` index into a temp dir and
/// return the path to the BAM (the temp dir is returned too so it lives long
/// enough). Records MUST already be sorted by (ref_id, pos).
fn write_indexed_bam(header: &Header, records: &[RecordBuf]) -> (tempfile::TempDir, PathBuf) {
    let dir = tempfile::tempdir().expect("tempdir");
    let bam_path = dir.path().join("audit.bam");
    let bai_path = dir.path().join("audit.bam.bai");

    let bytes = write_bam_bytes(header, records);
    std::fs::write(&bam_path, &bytes).expect("write bam file");

    let index = build_bai_index(&bytes);
    bai::write(&bai_path, &index).expect("write bai");

    (dir, bam_path)
}

/// Two-chromosome header (sq0, sq1), each 1000bp long.
fn two_chrom_header() -> Header {
    Header::builder()
        .add_reference_sequence(
            "sq0",
            Map::<ReferenceSequence>::new(NonZeroUsize::try_from(1000).unwrap()),
        )
        .add_reference_sequence(
            "sq1",
            Map::<ReferenceSequence>::new(NonZeroUsize::try_from(1000).unwrap()),
        )
        .build()
}

/// Sanity check that we really did write a queryable, indexed BAM and the
/// public API can read it. If THIS fails, the index-writing approach is
/// blocked and the bug verdicts below are unreliable.
#[ignore = "audit reproduction (PR #256) — run with --ignored"]
#[test]
fn test_harness_indexed_bam_is_queryable() {
    let header = two_chrom_header();
    // Two distinct single-end reads on sq0 -> m1 == 2, m2 == 0 expected
    // (but we only check the harness reads *something* here).
    let records = vec![
        build_record(&ReadSpec {
            name: "r1",
            ref_id: 0,
            pos: 10,
            flags: 0,
            mate: None,
            template_length: 0,
        }),
        build_record(&ReadSpec {
            name: "r2",
            ref_id: 0,
            pos: 200,
            flags: 0,
            mate: None,
            template_length: 0,
        }),
    ];

    let (_dir, bam_path) = write_indexed_bam(&header, &records);
    let result = compute_bam_qc(&bam_path, 0).expect("compute_bam_qc on indexed BAM");
    assert!(
        result.total_reads > 0,
        "harness produced an unreadable/empty BAM: {result:?}"
    );
    eprintln!("[harness] result = {result:?}");
}

/// Helper: build a BAM where NO position is observed exactly twice, using
/// single-end reads only.
///
/// Position key for an unpaired read is `(pos, qlen, 0, 0)` where qlen is the
/// sequence length (always 4 here). So multiplicity is controlled purely by
/// `pos`. We create:
///   - one distinct position  (multiplicity 1)
///   - one position seen 3 times (multiplicity 3)
/// No position has multiplicity 2 -> true m2 == 0.
fn no_multiplicity_two_records() -> (Header, Vec<RecordBuf>) {
    let header = two_chrom_header();
    let mut specs: Vec<ReadSpec> = Vec::new();

    // multiplicity 1 at pos 10
    specs.push(ReadSpec { name: "a", ref_id: 0, pos: 10, flags: 0, mate: None, template_length: 0 });

    // multiplicity 3 at pos 100 (three reads share identical (pos,qlen))
    specs.push(ReadSpec { name: "b1", ref_id: 0, pos: 100, flags: 0, mate: None, template_length: 0 });
    specs.push(ReadSpec { name: "b2", ref_id: 0, pos: 100, flags: 0, mate: None, template_length: 0 });
    specs.push(ReadSpec { name: "b3", ref_id: 0, pos: 100, flags: 0, mate: None, template_length: 0 });

    // records must be coordinate-sorted by (ref_id, pos): 10 then 100,100,100
    let records: Vec<RecordBuf> = specs.iter().map(build_record).collect();
    (header, records)
}

/// BUG 1: reported `m2` should be the TRUE count of multiplicity-2 positions
/// (here 0), but the code returns `m2.max(1)`.
#[test]
fn test_bug1_m2_forced_to_one_serial() {
    let (header, records) = no_multiplicity_two_records();
    let (_dir, bam_path) = write_indexed_bam(&header, &records);

    let result = compute_bam_qc(&bam_path, 0).expect("compute_bam_qc");
    eprintln!("[bug1 serial] result = {result:?}");

    // Sanity: we engineered distinct positions {pos=10 (x1), pos=100 (x3)}.
    // distinct == 2, m1 == 1 (only pos=10 has count 1), and NO position has
    // count == 2.
    assert_eq!(result.distinct, 2, "expected 2 distinct positions");
    assert_eq!(result.m1, 1, "expected exactly one multiplicity-1 position");

    // The TRUE number of positions seen exactly twice is 0.
    assert_eq!(
        result.m2, 0,
        "BUG 1 CONFIRMED if this fails: reported m2 should be 0 (no \
         multiplicity-2 positions) but code returns m2.max(1) == 1"
    );
}

/// BUG 1, parallel path (bamqc.rs:212).
#[test]
fn test_bug1_m2_forced_to_one_parallel() {
    let (header, records) = no_multiplicity_two_records();
    let (_dir, bam_path) = write_indexed_bam(&header, &records);

    let result = compute_bam_qc_parallel(&bam_path, 2, 0).expect("compute_bam_qc_parallel");
    eprintln!("[bug1 parallel] result = {result:?}");

    assert_eq!(result.distinct, 2, "expected 2 distinct positions");
    assert_eq!(result.m1, 1, "expected exactly one multiplicity-1 position");
    assert_eq!(
        result.m2, 0,
        "BUG 1 CONFIRMED if this fails (parallel path, bamqc.rs:212): \
         reported m2 should be 0 but code returns m2.max(1) == 1"
    );
}

/// Build a control BAM with N within-chromosome proper pairs (all on sq0),
/// each pair at a distinct position so every pair is multiplicity-1.
/// Returns (header, sorted records).
///
/// Each pair contributes:
///   - read1 (FLAG_PAIRED|FLAG_READ1) at pos p
///   - read2 (FLAG_PAIRED|FLAG_READ2) at pos p+50
/// joined by qname into key (p, tlen1, p+50, tlen2) with multiplicity 1.
fn paired_records(within_chrom_pairs: usize, split_pairs: usize) -> (Header, Vec<RecordBuf>) {
    let header = two_chrom_header();
    let mut specs: Vec<ReadSpec> = Vec::new();

    for i in 0..within_chrom_pairs {
        let p1 = 10 + i * 100;
        let p2 = p1 + 50;
        let tlen = 54i32; // arbitrary but consistent
        specs.push(ReadSpec {
            name: leak_name(&format!("pair{i}")),
            ref_id: 0,
            pos: p1,
            flags: FLAG_PAIRED | FLAG_READ1,
            mate: Some((0, p2)),
            template_length: tlen,
        });
        specs.push(ReadSpec {
            name: leak_name(&format!("pair{i}")),
            ref_id: 0,
            pos: p2,
            flags: FLAG_PAIRED | FLAG_READ2,
            mate: Some((0, p1)),
            template_length: -tlen,
        });
    }

    // Inter-chromosomal pairs: read1 on sq0, read2 (mate) on sq1. Both reads
    // are mapped and segmented, so each increments `paired_read_count` on ITS
    // OWN chromosome -> total_pairs grows. But the read1/read2 qname join only
    // happens WITHIN a chromosome, so these never match and contribute NOTHING
    // to m1/m_distinct.
    //
    // NOTE: total_pairs is summed per-chromosome as `paired_read_count / 2`
    // (integer division). A *single* split pair adds one orphan segmented read
    // per chromosome, which truncation hides. We therefore add split pairs in
    // even multiples per chromosome so the inflation actually surfaces.
    for i in 0..split_pairs {
        let p = 800 + i * 20;
        specs.push(ReadSpec {
            name: leak_name(&format!("split{i}")),
            ref_id: 0,
            pos: p,
            flags: FLAG_PAIRED | FLAG_READ1,
            mate: Some((1, p)),
            template_length: 0,
        });
        specs.push(ReadSpec {
            name: leak_name(&format!("split{i}")),
            ref_id: 1,
            pos: p,
            flags: FLAG_PAIRED | FLAG_READ2,
            mate: Some((0, p)),
            template_length: 0,
        });
    }

    // Sort by (ref_id, pos) for coordinate-sorted output.
    specs.sort_by_key(|s| (s.ref_id, s.pos));
    let records: Vec<RecordBuf> = specs.iter().map(build_record).collect();
    (header, records)
}

/// `set_name` takes anything Into<Vec<u8>> but our ReadSpec holds a &'static
/// str. We synthesize unique names at runtime, so leak them to get 'static.
/// (Only used in tests; the small leak is acceptable.)
fn leak_name(s: &str) -> &'static str {
    Box::leak(s.to_string().into_boxed_str())
}

/// BUG 4 (regression): inter-chromosomal / orphan pairs must be EXCLUDED from
/// the NRF denominator. The denominator (`total_pairs`/`num_pairs`) now counts
/// only successful within-chromosome read1/read2 joins — the same population
/// that feeds m1/distinct. So adding split pairs that never join changes
/// neither the numerator nor the denominator, and NRF is unchanged.
#[test]
fn test_bug4_interchromosomal_pair_excluded_from_denominator() {
    // Control: 2 within-chromosome pairs, no split pairs.
    let (h_ctrl, r_ctrl) = paired_records(2, 0);
    let (_d1, p_ctrl) = write_indexed_bam(&h_ctrl, &r_ctrl);
    let ctrl = compute_bam_qc(&p_ctrl, 0).expect("ctrl qc");
    eprintln!("[bug4 control]   = {ctrl:?}");

    // Treatment: same 2 within-chromosome pairs PLUS two inter-chromosomal
    // pairs (even per-chromosome so the old `/2` truncation didn't mask them).
    let (h_tx, r_tx) = paired_records(2, 2);
    let (_d2, p_tx) = write_indexed_bam(&h_tx, &r_tx);
    let tx = compute_bam_qc(&p_tx, 0).expect("tx qc");
    eprintln!("[bug4 treatment] = {tx:?}");

    // The within-chromosome joins are identical between control and treatment,
    // so m1 and distinct must be unchanged.
    assert_eq!(ctrl.m1, tx.m1, "m1 should be unchanged by the split pair");
    assert_eq!(
        ctrl.distinct, tx.distinct,
        "distinct should be unchanged by the split pair"
    );
    assert_eq!(ctrl.m1, 2, "expected 2 multiplicity-1 within-chrom pairs");

    // total_reads (== effective_total == total_pairs for paired data) is the
    // NRF denominator. With the fix, `num_pairs` counts only within-chromosome
    // read1/read2 joins, so the split pairs (which never join) do NOT inflate
    // the denominator: total_reads is identical between control and treatment.
    assert_eq!(
        tx.total_reads, ctrl.total_reads,
        "FIXED: inter-chromosomal pairs must NOT inflate total_pairs (denominator). \
         ctrl.total_reads={}, tx.total_reads={}",
        ctrl.total_reads, tx.total_reads
    );

    // Pin the absolute denominator: only the two within-chromosome joined pairs
    // count, proving split pairs are fully excluded.
    assert_eq!(
        tx.total_reads, 2,
        "only the two within-chromosome joined pairs should count toward the \
         denominator; got total_reads={}",
        tx.total_reads
    );

    // Numerator and denominator are both unchanged, so NRF is unchanged.
    assert!(
        (tx.nrf - ctrl.nrf).abs() < 1e-12,
        "NRF should be unchanged by split pairs (neither numerator nor \
         denominator counts them): ctrl.nrf={}, tx.nrf={}",
        ctrl.nrf,
        tx.nrf
    );
}

/// Like `build_record`, but with MAPQ set to `mapq` (255 means "not
/// available", which noodles stores as `None`).
fn build_record_with_mapq(spec: &ReadSpec, mapq: u8) -> RecordBuf {
    let mut record = build_record(spec);
    *record.mapping_quality_mut() = MappingQuality::new(mapq);
    record
}

/// Header with one nuclear chromosome (sq0) and a mitochondrial one (chrM).
fn nuclear_and_mito_header() -> Header {
    Header::builder()
        .add_reference_sequence(
            "sq0",
            Map::<ReferenceSequence>::new(NonZeroUsize::try_from(1000).unwrap()),
        )
        .add_reference_sequence(
            "chrM",
            Map::<ReferenceSequence>::new(NonZeroUsize::try_from(1000).unwrap()),
        )
        .build()
}

/// Single-end reads, each at its own position. On sq0 the MAPQs are
/// 0, 10, 29, 30, 60 and 255; on chrM they are 5 and 40.
fn mixed_mapq_single_end() -> (Header, Vec<RecordBuf>) {
    let header = nuclear_and_mito_header();
    let reads: [(usize, usize, u8); 8] = [
        (0, 10, 0),
        (0, 20, 10),
        (0, 30, 29),
        (0, 40, 30),
        (0, 50, 60),
        (0, 60, 255),
        (1, 10, 5),
        (1, 20, 40),
    ];
    let records = reads
        .iter()
        .enumerate()
        .map(|(i, &(ref_id, pos, mapq))| {
            let spec = ReadSpec {
                name: leak_name(&format!("se{i}")),
                ref_id,
                pos,
                flags: 0,
                mate: None,
                template_length: 0,
            };
            build_record_with_mapq(&spec, mapq)
        })
        .collect();
    (header, records)
}

/// Three proper pairs on sq0, each at its own position. In pair "low" the
/// read2 mate has MAPQ 5; every other read has MAPQ 60.
fn mixed_mapq_pairs() -> (Header, Vec<RecordBuf>) {
    let header = two_chrom_header();
    let pairs: [(&str, usize, u8); 3] = [("a", 10, 60), ("low", 200, 5), ("b", 400, 60)];
    let mut records = Vec::new();
    for (name, p1, read2_mapq) in pairs {
        let p2 = p1 + 50;
        let read1 = ReadSpec {
            name,
            ref_id: 0,
            pos: p1,
            flags: FLAG_PAIRED | FLAG_READ1,
            mate: Some((0, p2)),
            template_length: 54,
        };
        let read2 = ReadSpec {
            name,
            ref_id: 0,
            pos: p2,
            flags: FLAG_PAIRED | FLAG_READ2,
            mate: Some((0, p1)),
            template_length: -54,
        };
        records.push(build_record_with_mapq(&read1, 60));
        records.push(build_record_with_mapq(&read2, read2_mapq));
    }
    // Pairs are 200bp apart and each spans 50bp, so this order is sorted.
    (header, records)
}

/// The default `min_mapq = 0` counts every read, matching PEPATAC's
/// bamQC.py. `min_mapq = 30` is the ENCODE "uniquely mapping" prefilter:
/// MAPQ 0, 10 and 29 are dropped; 30, 60 and 255 pass. The filter applies to
/// chrM reads too. Single-end total = all reads minus chrM reads.
#[test]
fn test_min_mapq_single_end() {
    let (header, records) = mixed_mapq_single_end();
    let (_dir, bam_path) = write_indexed_bam(&header, &records);

    for (min_mapq, total, mito) in [(0, 6, 2), (30, 3, 1)] {
        let serial = compute_bam_qc(&bam_path, min_mapq).expect("compute_bam_qc");
        let parallel =
            compute_bam_qc_parallel(&bam_path, 2, min_mapq).expect("compute_bam_qc_parallel");
        for result in [serial, parallel] {
            assert_eq!(result.total_reads, total, "min_mapq={min_mapq}: {result:?}");
            assert_eq!(result.distinct, total, "min_mapq={min_mapq}: {result:?}");
            assert_eq!(result.m1, total, "min_mapq={min_mapq}: {result:?}");
            assert_eq!(result.mito_reads, mito, "min_mapq={min_mapq}: {result:?}");
        }
    }
}

/// In paired-end data a pair counts only when both mates pass. With
/// `min_mapq = 30` the low-MAPQ mate is dropped, so its pair no longer joins.
#[test]
fn test_min_mapq_paired_end() {
    let (header, records) = mixed_mapq_pairs();
    let (_dir, bam_path) = write_indexed_bam(&header, &records);

    let all = compute_bam_qc(&bam_path, 0).expect("compute_bam_qc");
    assert_eq!(all.total_reads, 3, "{all:?}");
    assert_eq!(all.m1, 3, "{all:?}");

    let encode = compute_bam_qc(&bam_path, 30).expect("compute_bam_qc");
    assert_eq!(encode.total_reads, 2, "{encode:?}");
    assert_eq!(encode.m1, 2, "{encode:?}");
}

/// Single-end reads are copies when they share a start, as `preseq -B` counts
/// them: primary mapped reads, on every chromosome, at any MAPQ.
#[test]
fn test_duplicate_counts_single_end_by_start() {
    let header = nuclear_and_mito_header();
    let read = |ref_id, pos, flags| ReadSpec {
        name: leak_name(&format!("r{ref_id}_{pos}_{flags}")),
        ref_id,
        pos,
        flags,
        mate: None,
        template_length: 0,
    };
    let specs = [
        read(0, 10, 0),
        read(0, 10, 0),
        read(0, 10, 0x10), // reverse strand, same start: a copy to preseq
        read(0, 10, 0x100), // secondary
        read(0, 20, 0),
        read(1, 20, 0),
        read(1, 20, 0),
    ];
    let records: Vec<RecordBuf> = specs.iter().map(|s| build_record_with_mapq(s, 5)).collect();
    let (_dir, bam_path) = write_indexed_bam(&header, &records);

    let expected = [(1, 1), (2, 1), (3, 1)].into_iter().collect();
    let serial = compute_bam_qc(&bam_path, 30).expect("compute_bam_qc");
    let parallel = compute_bam_qc_parallel(&bam_path, 2, 30).expect("compute_bam_qc_parallel");
    assert_eq!(serial.duplicate_counts, expected);
    assert_eq!(parallel.duplicate_counts, expected);
}

/// Paired reads; a build_record read spans 4 bases.
fn paired_reads(specs: &[(&str, usize, u16, i32)]) -> Vec<RecordBuf> {
    specs
        .iter()
        .map(|&(name, pos, flags, template_length)| {
            build_record(&ReadSpec { name: leak_name(name), ref_id: 0, pos, flags, mate: Some((0, 1)), template_length })
        })
        .collect()
}

/// Two pairs are copies only when both ends match, as `preseq -B -P` counts
/// them. All three pairs here share the start of read 1.
#[test]
fn test_duplicate_counts_paired_end_needs_both_ends() {
    let records = paired_reads(&[
        ("a", 100, 99, 200), ("b", 100, 99, 200), ("c", 100, 99, 150),
        ("c", 246, 147, -150), ("a", 296, 147, -200), ("b", 296, 147, -200),
    ]);
    let (_dir, bam_path) = write_indexed_bam(&two_chrom_header(), &records);
    let expected = [(1, 1), (2, 1)].into_iter().collect();
    let serial = compute_bam_qc(&bam_path, 0).expect("compute_bam_qc");
    let parallel = compute_bam_qc_parallel(&bam_path, 2, 0).expect("compute_bam_qc_parallel");
    assert_eq!(serial.duplicate_counts, expected);
    assert_eq!(parallel.duplicate_counts, expected);
}

/// One fragment read in both orientations (99/147 and 163/83) is two copies,
/// and each pair counts once.
#[test]
fn test_duplicate_counts_ignore_which_mate_is_read_1() {
    let records = paired_reads(&[
        ("a", 100, 99, 200), ("b", 100, 163, 200), ("a", 296, 147, -200), ("b", 296, 83, -200),
    ]);
    let (_dir, bam_path) = write_indexed_bam(&two_chrom_header(), &records);
    let result = compute_bam_qc(&bam_path, 0).expect("compute_bam_qc");
    assert_eq!(result.duplicate_counts, [(2, 1)].into_iter().collect());
}

/// A mate outside a proper pair stands alone.
#[test]
fn test_duplicate_counts_lone_mates_stand_alone() {
    let records = paired_reads(&[("a", 100, 65, 0), ("b", 100, 65, 0), ("c", 400, 65, 0), ("a", 700, 129, 0)]);
    let (_dir, bam_path) = write_indexed_bam(&two_chrom_header(), &records);
    let result = compute_bam_qc(&bam_path, 0).expect("compute_bam_qc");
    assert_eq!(result.duplicate_counts, [(1, 2), (2, 1)].into_iter().collect());
}
