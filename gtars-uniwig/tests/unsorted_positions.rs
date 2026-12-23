//! Reads are sorted by alignment start, but the positions that uniwig counts are not:
//! a reverse read is cut near its end, and alignment ends move with the read length.
//! Every read must still be counted once, on the right bases.
//!
//! The expected tracks are made by adding each read to a plain per-base array, which
//! does not depend on the order of the reads.

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use bigtools::BigWigRead;
use gtars_uniwig::stream::{CountType, OutputFormat, uniwig_streaming};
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

const CHROMS: [(&str, usize); 2] = [("chr1", 3000), ("chr2", 900)];

struct Read {
    chrom: usize,
    start: usize, // 0-based
    end: usize,   // exclusive
    intron: usize,
    flags: u16,
}

/// Reads of 20 to 75 bases on both strands, single and paired, piled up and spread out,
/// a few of them spliced, so a cut can lie hundreds of bases past the next one.
fn reads() -> Vec<Read> {
    let mut state = 7u64;
    let mut random = |below: usize| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) as usize % below
    };
    let mut reads = Vec::new();
    for (chrom, &(_, size)) in CHROMS.iter().enumerate() {
        for i in 0..400 {
            let intron = if i % 20 == 0 { 300 } else { 0 };
            let span = 20 + random(56) + intron;
            let start = if i % 2 == 0 {
                1 + random(size - span - 1)
            } else {
                200 + random(40)
            };
            let flags = [
                0,
                16,
                1 | 2 | 64,
                1 | 2 | 64 | 16,
                1 | 2 | 128,
                1 | 2 | 128 | 16,
            ][random(6)];
            reads.push(Read {
                chrom,
                start,
                end: start + span,
                intron,
                flags,
            });
        }
    }
    reads.sort_by_key(|r| (r.chrom, r.start));
    reads
}

/// Per-base counts: each read adds 1 to the bases within `smooth` of its position.
fn pile(reads: &[Read], smooth: usize, position: impl Fn(&Read) -> usize) -> Vec<Vec<f32>> {
    let mut tracks: Vec<Vec<f32>> = CHROMS.iter().map(|c| vec![0.0; c.1]).collect();
    for read in reads {
        let track = &mut tracks[read.chrom];
        let p = position(read);
        for base in p.saturating_sub(smooth)..(p + smooth + 1).min(track.len()) {
            track[base] += 1.0;
        }
    }
    tracks
}

fn write_bam(path: &Path, reads: &[Read]) {
    let mut header = Header::builder();
    for (name, size) in CHROMS {
        header = header.add_reference_sequence(
            name,
            Map::<ReferenceSequence>::new(size.try_into().unwrap()),
        );
    }
    let header = header.build();
    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for read in reads {
        let bases = read.end - read.start - read.intron;
        let mut cigar = vec![Op::new(Kind::Match, 10)];
        if read.intron > 0 {
            cigar.push(Op::new(Kind::Skip, read.intron));
        }
        cigar.push(Op::new(Kind::Match, bases - 10));
        let record = RecordBuf::builder()
            .set_flags(Flags::from(read.flags))
            .set_reference_sequence_id(read.chrom)
            .set_alignment_start(Position::try_from(read.start + 1).unwrap())
            .set_cigar(cigar.into_iter().collect())
            .set_sequence(vec![b'A'; bases].into())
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
    bam::bai::write(path.with_extension("bam.bai"), &indexer.build(CHROMS.len())).unwrap();
}

/// Run uniwig on `reads` as a BAM file and return the output file's path.
fn run(
    dir: &Path,
    reads: &[Read],
    count: &str,
    smooth: usize,
    output: &str,
    threads: i32,
) -> String {
    run_scaled(dir, reads, count, smooth, output, threads, 1.0)
}

/// `run`, with every count divided by `scale`.
fn run_scaled(
    dir: &Path,
    reads: &[Read],
    count: &str,
    smooth: usize,
    output: &str,
    threads: i32,
    scale: f32,
) -> String {
    let bam = dir.join("reads.bam");
    let sizes = dir.join("chrom.sizes");
    write_bam(&bam, reads);
    fs::write(&sizes, CHROMS.map(|(c, l)| format!("{c}\t{l}\n")).concat()).unwrap();
    let prefix = dir.join(format!("{count}_{smooth}_{threads}"));
    let prefix = prefix.to_str().unwrap();
    uniwig_main(
        vec![count],
        smooth as i32,
        bam.to_str().unwrap(),
        sizes.to_str().unwrap(),
        prefix,
        output,
        "bam",
        threads,
        false,
        1,
        1,
        false,
        count == "shift",
        scale,
        "fixed",
    )
    .unwrap();
    let extension = if output == "bedgraph" {
        "bedGraph"
    } else {
        output
    };
    format!("{prefix}_{count}.{extension}")
}

fn read_bigwig(path: &str) -> Vec<Vec<f32>> {
    let mut bigwig = BigWigRead::open_file(path).unwrap();
    CHROMS
        .iter()
        .map(|&(chrom, size)| {
            let mut track = vec![0.0; size];
            for interval in bigwig.get_interval(chrom, 0, size as u32).unwrap() {
                let interval = interval.unwrap();
                track[interval.start as usize..interval.end as usize].fill(interval.value);
            }
            track
        })
        .collect()
}

fn read_bedgraph(text: &str) -> Vec<Vec<f32>> {
    let mut tracks: HashMap<&str, Vec<f32>> = CHROMS
        .iter()
        .map(|&(c, size)| (c, vec![0.0; size + 100]))
        .collect();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (start, end): (usize, usize) = (f[1].parse().unwrap(), f[2].parse().unwrap());
        tracks.get_mut(f[0]).unwrap()[start..end].fill(f[3].parse().unwrap());
    }
    CHROMS
        .iter()
        .map(|&(c, size)| tracks[c][..size].to_vec())
        .collect()
}

/// Where Tn5 cut: 4 bases into a forward read, 5 bases back from the end of a reverse one.
fn cut(read: &Read) -> usize {
    if read.flags & 16 != 0 {
        read.end - 5
    } else {
        read.start + 4
    }
}

#[test]
fn every_shifted_cut_is_counted() {
    let reads = reads();
    let out_of_order = reads
        .windows(2)
        .filter(|w| w[0].chrom == w[1].chrom && cut(&w[1]) < cut(&w[0]))
        .count();
    assert!(out_of_order > 100, "the reads must put cuts out of order");

    let dir = tempfile::tempdir().unwrap();
    for smooth in [0, 25] {
        for threads in [1, 3] {
            let track = read_bigwig(&run(dir.path(), &reads, "shift", smooth, "bw", threads));
            if smooth == 0 {
                assert_eq!(track.concat().iter().sum::<f32>(), reads.len() as f32);
            }
            // bigtools' merge leaves out base 0 of a chromosome
            for (got, want) in track.iter().zip(pile(&reads, smooth, cut)) {
                assert_eq!(got[1..], want[1..], "smooth {smooth}, {threads} threads");
            }
        }
    }
}

/// PEPATAC calls peaks on the BED of cuts and shows the bigWig of the same cuts, so the
/// two must hold the same cuts. The bigWig used to lose the ones that came out of order.
#[test]
fn cut_bed_and_bigwig_hold_the_same_cuts() {
    let reads = reads();
    let dir = tempfile::tempdir().unwrap();
    let bed = fs::read_to_string(run(dir.path(), &reads, "shift", 25, "bed", 3)).unwrap();
    let mut from_bed: Vec<Vec<f32>> = CHROMS.iter().map(|c| vec![0.0; c.1]).collect();
    for line in bed.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let chrom = CHROMS.iter().position(|c| c.0 == f[0]).unwrap();
        // Each row is the cut with 25 bases on either side
        from_bed[chrom][f[2].parse::<usize>().unwrap() - 25] += 1.0;
    }
    assert_eq!(bed.lines().count(), reads.len());

    let track = read_bigwig(&run(dir.path(), &reads, "shift", 0, "bw", 3));
    assert_eq!(track, from_bed);
}

/// Scaling divides every count and must not drop or merge any.
#[test]
fn scaled_track_keeps_every_cut() {
    let reads = reads();
    let dir = tempfile::tempdir().unwrap();
    let track = read_bigwig(&run_scaled(dir.path(), &reads, "shift", 0, "bw", 3, 4.0));
    let mut want = pile(&reads, 0, cut);
    want.iter_mut().flatten().for_each(|count| *count /= 4.0);
    assert_eq!(track, want);
}

#[test]
fn every_bam_end_is_counted() {
    let reads = reads();
    let dir = tempfile::tempdir().unwrap();
    for smooth in [0, 25] {
        let path = run(dir.path(), &reads, "end", smooth, "bedgraph", 1);
        let track = read_bedgraph(&fs::read_to_string(path).unwrap());
        assert_eq!(
            track,
            pile(&reads, smooth, |r| r.end - 1),
            "bedGraph, smooth {smooth}"
        );

        // This bigWig lies one base to the right of the bedGraph
        let track = read_bigwig(&run(dir.path(), &reads, "end", smooth, "bw", 1));
        for (got, want) in track.iter().zip(pile(&reads, smooth, |r| r.end - 1)) {
            assert_eq!(got[2..], want[1..want.len() - 1], "bigWig, smooth {smooth}");
        }
    }
}

#[test]
fn every_streamed_end_is_counted() {
    let reads = reads();
    let bed: String = reads
        .iter()
        .map(|r| format!("{}\t{}\t{}\n", CHROMS[r.chrom].0, r.start, r.end))
        .collect();
    for smooth in [0, 25] {
        let mut out = Vec::new();
        uniwig_streaming(
            bed.as_bytes(),
            &mut out,
            HashMap::new(),
            smooth as i32,
            1,
            CountType::End,
            OutputFormat::BedGraph,
            0,
        )
        .unwrap();
        let track = read_bedgraph(std::str::from_utf8(&out).unwrap());
        assert_eq!(
            track,
            pile(&reads, smooth, |r| r.end - 1),
            "smooth {smooth}"
        );
    }
}
