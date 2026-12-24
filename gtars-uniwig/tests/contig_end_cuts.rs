//! The Tn5 shift knows nothing of the chromosome, so a read at the very start or end of a contig
//! can give a cut before base 0 or at or past the contig's length. Such a cut sits on no real
//! base. It must be left out of the cut BED, which would otherwise hold a row off the
//! chromosome, so that the BED and the bigWig of the same cuts agree.

use std::fs;
use std::path::Path;

use bigtools::BigWigRead;
use gtars_uniwig::counting::{cut_is_placeable, get_shifted_pos};
use gtars_uniwig::uniwig_main;
use noodles::bam;
use noodles::core::Position;
use noodles::csi::binning_index::{Indexer, index::reference_sequence::bin::Chunk};
use noodles::sam::Header;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::Flags;
use noodles::sam::alignment::record::cigar::{Op, op::Kind};
use noodles::sam::alignment::{Record as _, RecordBuf};
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::ReferenceSequence;

const CHROM: &str = "chrUn_short";
const SIZE: usize = 100;
const SMOOTH: usize = 5;

/// (0-based start, exclusive end, flags), sorted by start.
/// A reverse read is cut 5 bases back from its end, a forward one 4 bases in.
const READS: [(usize, usize, u16); 4] = [
    (0, 3, 16),   // cut at -2: before the contig
    (10, 40, 0),  // cut at 14
    (50, 80, 16), // cut at 75
    (97, 100, 0), // cut at 101: past the contig
];
const PLACED_CUTS: [usize; 2] = [14, 75];

fn write_bam(path: &Path) {
    let header = Header::builder()
        .add_reference_sequence(
            CHROM,
            Map::<ReferenceSequence>::new(SIZE.try_into().unwrap()),
        )
        .build();
    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for (start, end, flags) in READS {
        let record = RecordBuf::builder()
            .set_flags(Flags::from(flags))
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(start + 1).unwrap())
            .set_cigar([Op::new(Kind::Match, end - start)].into_iter().collect())
            .set_sequence(vec![b'A'; end - start].into())
            .build();
        writer.write_alignment_record(&header, &record).unwrap();
    }
    let bytes = writer.into_inner().finish().unwrap();
    fs::write(path, &bytes).unwrap();

    let mut reader = bam::io::Reader::new(&bytes[..]);
    reader.read_header().unwrap();
    let mut indexer = Indexer::default();
    let mut chunk_start = reader.get_ref().virtual_position();
    let mut record = bam::Record::default();
    while reader.read_record(&mut record).unwrap() != 0 {
        let chunk_end = reader.get_ref().virtual_position();
        let id = record.reference_sequence_id().unwrap().unwrap();
        let start = record.alignment_start().unwrap().unwrap();
        let end = record.alignment_end().unwrap().unwrap();
        indexer
            .add_record(
                Some((id, start, end, true)),
                Chunk::new(chunk_start, chunk_end),
            )
            .unwrap();
        chunk_start = chunk_end;
    }
    bam::bai::write(path.with_extension("bam.bai"), &indexer.build(1)).unwrap();
}

/// Run `uniwig -u shift` on the reads and return the output file's path.
fn run(dir: &Path, smooth: usize, output: &str) -> String {
    let bam = dir.join("reads.bam");
    let sizes = dir.join("chrom.sizes");
    write_bam(&bam);
    fs::write(&sizes, format!("{CHROM}\t{SIZE}\n")).unwrap();
    let prefix = dir.join(format!("shift_{smooth}_{output}"));
    let prefix = prefix.to_str().unwrap();
    uniwig_main(
        vec!["shift"],
        smooth as i32,
        bam.to_str().unwrap(),
        sizes.to_str().unwrap(),
        prefix,
        output,
        "bam",
        1,
        false,
        1,
        1,
        false,
        true,
        1.0,
        "fixed",
    )
    .unwrap();
    format!("{prefix}_shift.{output}")
}

#[test]
fn the_shift_really_can_leave_the_contig() {
    let size = SIZE as i32;
    let cut = get_shifted_pos(&Flags::from(0u16), size - 3, size);
    assert_eq!(cut, size + 1);
    assert!(!cut_is_placeable(cut, size));

    let cut = get_shifted_pos(&Flags::from(16u16), 0, 3);
    assert_eq!(cut, -2);
    assert!(!cut_is_placeable(cut, size));

    assert!(cut_is_placeable(0, size));
    assert!(cut_is_placeable(size - 1, size));
    assert!(!cut_is_placeable(size, size));
}

#[test]
fn a_cut_off_the_contig_is_not_written_to_the_bed() {
    let dir = tempfile::tempdir().unwrap();
    let bed = fs::read_to_string(run(dir.path(), SMOOTH, "bed")).unwrap();
    let cuts: Vec<usize> = bed
        .lines()
        .filter(|line| !line.is_empty())
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            assert_eq!(f[0], CHROM);
            // Each row is the cut with SMOOTH bases on either side, written whole
            let (start, end): (i64, i64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
            assert_eq!(end - start, 2 * SMOOTH as i64);
            (end - SMOOTH as i64) as usize
        })
        .collect();
    assert_eq!(cuts, PLACED_CUTS);
}

#[test]
fn the_bed_and_the_bigwig_hold_the_same_cuts() {
    let dir = tempfile::tempdir().unwrap();
    let bed = fs::read_to_string(run(dir.path(), SMOOTH, "bed")).unwrap();
    let rows = bed.lines().filter(|line| !line.is_empty()).count();

    let path = run(dir.path(), 0, "bw");
    let mut bigwig = BigWigRead::open_file(&path).unwrap();
    let total: f32 = bigwig
        .get_interval(CHROM, 0, SIZE as u32)
        .unwrap()
        .map(|interval| {
            let interval = interval.unwrap();
            interval.value * (interval.end - interval.start) as f32
        })
        .sum();
    assert_eq!(total, rows as f32);
}
