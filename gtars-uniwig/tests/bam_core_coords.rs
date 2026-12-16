//! Coordinate tests for uniwig's BAM core paths.
//!
//! Each BAM read is given as (1-based alignment start, length) with an
//! all-match CIGAR, so it covers 1-based positions `start ..= start+len-1`
//! (`alignment_end` is inclusive), which are 0-based bases
//! `start-1 ..= start+len-2`. Every check expands the output to one value per
//! 0-based base on a 30-base chromosome.

use std::fs;
use std::io::Read;
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use noodles::bam;
use noodles::bam::bai;
use noodles::core::Position;
use noodles::csi::binning_index::Indexer;
use noodles::sam::Header;
use noodles::sam::alignment::Record as _;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::io::Write as AlignmentWrite;
use noodles::sam::alignment::record::Flags;
use noodles::sam::alignment::record::cigar::{Op, op::Kind};
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::ReferenceSequence;

use gtars_uniwig::counting::{fixed_core_counts_bam_to_bw, variable_core_counts_bam_to_bw};
use gtars_uniwig::uniwig_main;

const CHROM_SIZE: usize = 30;

/// One read at 1-based start 11, length 5: positions 11..=15, so 0-based
/// bases 10..=14 are 1 and everything else 0.
const ONE_READ: &[(usize, usize)] = &[(11, 5)];

fn one_read_expected() -> Vec<u32> {
    let mut want = vec![0u32; CHROM_SIZE];
    want[10..=14].fill(1);
    want
}

/// Read A at 1-based start 6, length 12: positions 6..=17, bases 5..=16.
/// Read B at 1-based start 9, length 3: positions 9..=11, bases 8..=10.
/// B sits inside A and ends first, so the ends come in the opposite order to
/// the starts: 1 on bases 5..=7, 2 on 8..=10, 1 on 11..=16.
const NESTED_READS: &[(usize, usize)] = &[(6, 12), (9, 3)];

fn nested_expected() -> Vec<u32> {
    let mut want = vec![0u32; CHROM_SIZE];
    want[5..=16].fill(1);
    want[8..=10].fill(2);
    want
}

/// Write a coordinate-sorted, indexed BAM of `reads` on chr1 and return its
/// path. `reads` must be sorted by start.
fn write_bam(dir: &Path, reads: &[(usize, usize)]) -> PathBuf {
    let header = Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZeroUsize::try_from(CHROM_SIZE).unwrap()),
        )
        .build();

    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for (i, &(start, len)) in reads.iter().enumerate() {
        let record = RecordBuf::builder()
            .set_name(format!("r{i}"))
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(start).unwrap())
            .set_cigar([Op::new(Kind::Match, len)].into_iter().collect())
            .set_sequence(vec![b'A'; len].into())
            .build();
        writer.write_alignment_record(&header, &record).unwrap();
    }
    let bytes = writer.into_inner().finish().unwrap();

    let bam_path = dir.join("reads.bam");
    fs::write(&bam_path, &bytes).unwrap();
    bai::write(dir.join("reads.bam.bai"), &bai_index(&bytes)).unwrap();
    bam_path
}

/// Build a BAI index for in-memory BAM bytes (as in `audit_bamqc.rs`).
fn bai_index(bam_bytes: &[u8]) -> bai::Index {
    use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;

    let mut reader = bam::io::Reader::new(bam_bytes);
    let header = reader.read_header().unwrap();
    let mut indexer = Indexer::default();
    let mut chunk_start = reader.get_ref().virtual_position();
    let mut record = bam::Record::default();
    while reader.read_record(&mut record).unwrap() != 0 {
        let chunk_end = reader.get_ref().virtual_position();
        let context = Some((
            record.reference_sequence_id().unwrap().unwrap(),
            record.alignment_start().unwrap().unwrap(),
            record.alignment_end().unwrap().unwrap(),
            true,
        ));
        indexer
            .add_record(context, Chunk::new(chunk_start, chunk_end))
            .unwrap();
        chunk_start = chunk_end;
    }
    indexer.build(header.reference_sequences().len())
}

/// Expand bedGraph text (0-based half-open rows) to one value per base,
/// failing on rows that are empty, unsorted or past the chromosome end.
fn bedgraph_per_base(text: &str) -> Vec<u32> {
    let mut out = vec![0u32; CHROM_SIZE];
    let mut prev_end = 0usize;
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let (start, end): (usize, usize) = (f[1].parse().unwrap(), f[2].parse().unwrap());
        let value: u32 = f[3].parse().unwrap();
        assert!(start < end, "empty or reversed row {start}-{end}:\n{text}");
        assert!(
            start >= prev_end,
            "rows overlap or are unsorted at {start}:\n{text}"
        );
        assert!(
            end <= CHROM_SIZE,
            "row {start}-{end} runs past {CHROM_SIZE}:\n{text}"
        );
        out[start..end].fill(value);
        prev_end = end;
    }
    out
}

type CoreFn = fn(
    &mut Box<bam::io::reader::Query<'_, noodles::bgzf::reader::Reader<fs::File>>>,
    i32,
    i32,
    &String,
    Arc<Mutex<os_pipe::PipeWriter>>,
) -> Result<(), gtars_uniwig::counting::BAMRecordError>;

/// Run a BAM core counting function on `reads` and return the bedGraph text
/// it writes.
fn core_bedgraph_text(count: CoreFn, reads: &[(usize, usize)]) -> String {
    let dir = tempfile::tempdir().unwrap();
    let bam_path = write_bam(dir.path(), reads);
    let mut reader = bam::io::indexed_reader::Builder::default()
        .build_from_path(&bam_path)
        .unwrap();
    let header = reader.read_header().unwrap();
    let region = "chr1".parse().unwrap();
    let mut records = Box::new(reader.query(&header, &region).unwrap());

    let (mut pipe_out, pipe_in) = os_pipe::pipe().unwrap();
    // The writer is dropped when the function returns, which closes the pipe.
    count(
        &mut records,
        CHROM_SIZE as i32,
        1,
        &"chr1".to_string(),
        Arc::new(Mutex::new(pipe_in)),
    )
    .unwrap();
    let mut text = String::new();
    pipe_out.read_to_string(&mut text).unwrap();
    text
}

/// Run uniwig BAM -> bigWig (core, no shift) on `reads` and return the
/// bigWig's value per base.
fn core_bigwig(reads: &[(usize, usize)]) -> Vec<u32> {
    use bigtools::BigWigRead;

    let dir = tempfile::tempdir().unwrap();
    let bam_path = write_bam(dir.path(), reads);
    let sizes_path = dir.path().join("chrom.sizes");
    fs::write(&sizes_path, format!("chr1\t{CHROM_SIZE}\n")).unwrap();
    let header = format!("{}/run", dir.path().to_str().unwrap());

    uniwig_main(
        vec!["core"],
        1,
        bam_path.to_str().unwrap(),
        sizes_path.to_str().unwrap(),
        &header,
        "bw",
        "bam",
        1,
        false,
        1,
        0,
        false,
        false, // no shift, so uniwig makes the core track
        1.0,
        "fixed",
    )
    .unwrap();

    let mut bw = BigWigRead::open_file(&format!("{header}_core.bw"))
        .expect("uniwig wrote no readable core bigWig");
    let mut got = vec![0u32; CHROM_SIZE];
    for iv in bw.get_interval("chr1", 0, CHROM_SIZE as u32).unwrap() {
        let iv = iv.unwrap();
        assert!(
            iv.end as usize <= CHROM_SIZE,
            "interval past the chromosome end"
        );
        got[iv.start as usize..iv.end as usize].fill(iv.value as u32);
    }
    got
}

#[test]
#[ignore = "fixed_core_counts_bam_to_bw writes 1-based positions as bedGraph starts"]
fn fixed_core_bam_covers_exactly_the_read() {
    let text = core_bedgraph_text(fixed_core_counts_bam_to_bw, ONE_READ);
    assert_eq!(
        bedgraph_per_base(&text),
        one_read_expected(),
        "bedGraph:\n{text}"
    );
}

#[test]
#[ignore = "variable_core_counts_bam_to_bw writes 1-based rows holding the next row's count"]
fn variable_core_bam_covers_exactly_the_read() {
    let text = core_bedgraph_text(variable_core_counts_bam_to_bw, ONE_READ);
    assert_eq!(
        bedgraph_per_base(&text),
        one_read_expected(),
        "bedGraph:\n{text}"
    );
}

#[test]
#[ignore = "variable_core_counts_bam_to_bw takes read ends in read order, not sorted"]
fn variable_core_bam_nested_reads() {
    let text = core_bedgraph_text(variable_core_counts_bam_to_bw, NESTED_READS);
    assert_eq!(
        bedgraph_per_base(&text),
        nested_expected(),
        "bedGraph:\n{text}"
    );
}

#[test]
#[ignore = "BAM core bigWig is written by variable_core_counts_bam_to_bw (see above)"]
fn bam_core_bigwig_covers_exactly_the_read() {
    assert_eq!(core_bigwig(ONE_READ), one_read_expected());
}
