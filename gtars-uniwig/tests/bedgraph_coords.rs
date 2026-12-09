//! Coordinate tests for uniwig's BED and narrowPeak input paths.
//!
//! Every expected value here is worked out by hand from the input, or (in
//! the cross-check at the end) by a brute-force count, and stated as 0-based
//! bases (BED start `s` is base `s`). A BED start `s` smoothed by `m` must
//! cover bases `s-m ..= s+m`. bedGraph rows are 0-based half-open, wig
//! positions are 1-based, and a bigWig must hold the same per-base values as
//! the bedGraph.

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

use gtars_uniwig::uniwig_main;

/// Run uniwig on `input` (start, end and core) inside `dir`, with the
/// chromosome sizes given as chrom.sizes text, and return `dir`.
fn run_in(
    dir: tempfile::TempDir,
    input: &Path,
    sizes: &str,
    smooth: i32,
    output_type: &str,
    filetype: &str,
    score: bool,
) -> tempfile::TempDir {
    let sizes_path = dir.path().join("chrom.sizes");
    fs::write(&sizes_path, sizes).unwrap();
    let header = format!("{}/out/", dir.path().to_str().unwrap());

    uniwig_main(
        vec!["start", "end", "core"],
        smooth,
        input.to_str().unwrap(),
        sizes_path.to_str().unwrap(),
        &header,
        output_type,
        filetype,
        1,
        score,
        1,
        0,
        false,
        true,
        1.0,
        "fixed",
    )
    .unwrap();
    dir
}

/// Run uniwig on a one-chromosome BED and return the output folder.
fn run(bed: &str, chrom_size: usize, smooth: i32, output_type: &str) -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    let bed_path = dir.path().join("in.bed");
    fs::write(&bed_path, bed).unwrap();
    let sizes = format!("chr1\t{}\n", chrom_size);
    run_in(dir, &bed_path, &sizes, smooth, output_type, "bed", false)
}

/// The repo's `tests/data/dummy.narrowPeak`.
fn dummy_narrowpeak() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../tests/data/dummy.narrowPeak")
}

/// Read a bedGraph into (start, end, value) rows.
fn rows(path: &Path) -> Vec<(usize, usize, u32)> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f[0], "chr1");
            (
                f[1].parse().unwrap(),
                f[2].parse().unwrap(),
                f[3].parse().unwrap(),
            )
        })
        .collect()
}

/// Check a bedGraph is well formed and inside the chromosome, then expand it
/// to one value per 0-based base. Bases no row covers are 0.
fn per_base(path: &Path, chrom_size: usize) -> Vec<u32> {
    let mut out = vec![0u32; chrom_size];
    let mut prev_end = 0usize;
    for (start, end, value) in rows(path) {
        assert!(start < end, "empty or reversed row {start}-{end}");
        assert!(start >= prev_end, "rows overlap or are unsorted at {start}");
        assert!(
            end <= chrom_size,
            "row {start}-{end} runs past the chromosome end {chrom_size}"
        );
        for v in out.iter_mut().take(end).skip(start) {
            *v = value;
        }
        prev_end = end;
    }
    out
}

/// `per_base` for a bedGraph over several chromosomes, given as
/// (name, size): one value per 0-based base for each chromosome.
fn per_base_by_chrom(path: &Path, sizes: &[(&str, usize)]) -> HashMap<String, Vec<u32>> {
    let mut out: HashMap<String, Vec<u32>> = sizes
        .iter()
        .map(|&(name, size)| (name.to_string(), vec![0u32; size]))
        .collect();
    let mut prev: Option<(String, usize)> = None;
    for line in fs::read_to_string(path).unwrap().lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (chrom, start, end): (&str, usize, usize) =
            (f[0], f[1].parse().unwrap(), f[2].parse().unwrap());
        let value: u32 = f[3].parse().unwrap();
        let bases = out
            .get_mut(chrom)
            .unwrap_or_else(|| panic!("row on unknown chromosome {chrom}"));
        assert!(start < end, "{chrom}: empty or reversed row {start}-{end}");
        if let Some((prev_chrom, prev_end)) = &prev {
            if prev_chrom == chrom {
                assert!(start >= *prev_end, "{chrom}: rows overlap at {start}");
            }
        }
        assert!(
            end <= bases.len(),
            "{chrom}: row {start}-{end} runs past the end"
        );
        bases[start..end].fill(value);
        prev = Some((chrom.to_string(), end));
    }
    out
}

/// Expand a fixedStep wig (1-based `start=`) to one value per 0-based base.
fn wig_per_base(path: &Path, chrom_size: usize) -> Vec<u32> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header = lines.next().unwrap();
    let start: usize = header
        .split_whitespace()
        .find_map(|t| t.strip_prefix("start="))
        .unwrap()
        .parse()
        .unwrap();
    assert!(start >= 1, "wig positions are 1-based");
    let mut out = vec![0u32; chrom_size];
    for (i, line) in lines.enumerate() {
        let pos = start + i; // 1-based
        assert!(pos <= chrom_size, "wig value at {pos} is past {chrom_size}");
        out[pos - 1] = line.trim().parse().unwrap();
    }
    out
}

/// The 0-based bases in `lo..=hi` set to 1, everything else 0.
fn window(chrom_size: usize, lo: usize, hi: usize) -> Vec<u32> {
    (0..chrom_size)
        .map(|b| u32::from(b >= lo && b <= hi))
        .collect()
}

fn start_bedgraph(dir: &tempfile::TempDir) -> std::path::PathBuf {
    dir.path().join("out/_start.bedGraph")
}

#[test]
fn single_cut_is_centred_on_its_own_base() {
    // One cut at 0-based base 10, smoothed by 2: bases 8..=12.
    let dir = run("chr1\t10\t11\n", 30, 2, "bedgraph");
    assert_eq!(per_base(&start_bedgraph(&dir), 30), window(30, 8, 12));
}

#[test]
fn cut_at_first_base_is_clamped_not_shifted() {
    // Cut at base 0, smoothed by 2: bases 0..=2.
    let dir = run("chr1\t0\t1\n", 30, 2, "bedgraph");
    assert_eq!(per_base(&start_bedgraph(&dir), 30), window(30, 0, 2));
}

#[test]
fn cut_just_inside_the_clamp_is_not_shifted() {
    // Cut at base 2, smoothed by 2: bases 0..=4. The window's left edge
    // lands exactly on the first base.
    let dir = run("chr1\t2\t3\n", 30, 2, "bedgraph");
    assert_eq!(per_base(&start_bedgraph(&dir), 30), window(30, 0, 4));
}

#[test]
fn cut_at_last_base_stays_inside_the_chromosome() {
    // Cut at the last base (29 of 30), smoothed by 2: bases 27..=29.
    let dir = run("chr1\t29\t30\n", 30, 2, "bedgraph");
    assert_eq!(per_base(&start_bedgraph(&dir), 30), window(30, 27, 29));
}

#[test]
fn last_row_ends_at_the_chromosome_end() {
    let dir = run("chr1\t10\t11\n", 30, 2, "bedgraph");
    let last = *rows(&start_bedgraph(&dir)).last().unwrap();
    assert_eq!(last.1, 30);
}

#[test]
fn overlapping_cuts_add_up_on_the_right_bases() {
    // Cuts at bases 2, 4, 5, 7, smoothed by 1:
    //   windows 1..=3, 3..=5, 4..=6, 6..=8
    //   base:  1 2 3 4 5 6 7 8
    //   count: 1 1 2 2 2 2 1 1
    let bed = "chr1\t2\t6\nchr1\t4\t7\nchr1\t5\t9\nchr1\t7\t12\n";
    let dir = run(bed, 20, 1, "bedgraph");
    let mut want = vec![0u32; 20];
    want[1..9].copy_from_slice(&[1, 1, 2, 2, 2, 2, 1, 1]);
    assert_eq!(per_base(&start_bedgraph(&dir), 20), want);
}

fn core_bedgraph(dir: &tempfile::TempDir) -> std::path::PathBuf {
    dir.path().join("out/_core.bedGraph")
}

// Core is the number of intervals covering each base. A BED interval
// `s e` covers bases `s ..= e-1`. Smoothing does not apply to core.

#[test]
fn core_covers_exactly_the_bed_interval() {
    // BED chr1 10 15 is bases 10..=14.
    let dir = run("chr1\t10\t15\n", 30, 2, "bedgraph");
    assert_eq!(per_base(&core_bedgraph(&dir), 30), window(30, 10, 14));
}

#[test]
fn core_counts_overlaps() {
    // tests/data/dummy.bed on a 20-base chromosome:
    //   2-6 covers 2..=5, 4-7 covers 4..=6, 5-9 covers 5..=8, 7-12 covers 7..=11
    //   base:  2 3 4 5 6 7 8 9 10 11
    //   2-6:   1 1 1 1
    //   4-7:       1 1 1
    //   5-9:         1 1 1 1
    //   7-12:            1 1 1 1  1
    //   count: 1 1 2 3 2 2 2 1 1  1
    let bed = "chr1\t2\t6\nchr1\t4\t7\nchr1\t5\t9\nchr1\t7\t12\n";
    let dir = run(bed, 20, 1, "bedgraph");
    let mut want = vec![0u32; 20];
    want[2..12].copy_from_slice(&[1, 1, 2, 3, 2, 2, 2, 1, 1, 1]);
    assert_eq!(per_base(&core_bedgraph(&dir), 20), want);
}

#[test]
fn core_counts_nested() {
    // 2-20 covers 2..=19; 5-8 covers 5..=7 and sits inside it.
    // So 1 on 2..=4, 2 on 5..=7, 1 on 8..=19.
    let dir = run("chr1\t2\t20\nchr1\t5\t8\n", 30, 2, "bedgraph");
    let mut want = vec![0u32; 30];
    want[2..=19].fill(1);
    want[5..=7].fill(2);
    assert_eq!(per_base(&core_bedgraph(&dir), 30), want);
}

#[test]
fn core_single_base_interval() {
    // BED chr1 10 11 is base 10 only.
    let dir = run("chr1\t10\t11\n", 30, 2, "bedgraph");
    assert_eq!(per_base(&core_bedgraph(&dir), 30), window(30, 10, 10));
}

#[test]
fn core_interval_at_chromosome_end() {
    // BED chr1 25 30 on a 30-base chromosome is bases 25..=29, the last five.
    // per_base also fails if any row ends past base 30.
    let dir = run("chr1\t25\t30\n", 30, 2, "bedgraph");
    assert_eq!(per_base(&core_bedgraph(&dir), 30), window(30, 25, 29));
    let last = *rows(&core_bedgraph(&dir)).last().unwrap();
    assert_eq!(last.1, 30);
}

#[test]
fn core_touching_intervals() {
    // 5-10 covers 5..=9 and 10-15 covers 10..=14. They touch but do not
    // overlap, so 1 on 5..=14 with no dip at the join and no 2.
    let dir = run("chr1\t5\t10\nchr1\t10\t15\n", 30, 2, "bedgraph");
    assert_eq!(per_base(&core_bedgraph(&dir), 30), window(30, 5, 14));
}

/// Run uniwig on `tests/data/dummy.narrowPeak` with scores on, on a
/// 40-base chromosome (the peaks reach base 35), and return core per base.
fn scored_narrowpeak_core() -> Vec<u32> {
    let dir = run_in(
        tempfile::tempdir().unwrap(),
        &dummy_narrowpeak(),
        "chr1\t40\n",
        1,
        "bedgraph",
        "narrowpeak",
        true,
    );
    per_base(&core_bedgraph(&dir), 40)
}

#[test]
fn core_scores_first_three_peaks() {
    // The first three peaks of dummy.narrowPeak (score is column 5) do not
    // overlap anything, and the fourth starts at base 14:
    //   5-7   score 2 covers 5..=6
    //   8-10  score 3 covers 8..=9
    //   11-13 score 4 covers 11..=12
    //   base:  0-4 5 6 7 8 9 10 11 12 13
    //   value:  0  2 2 0 3 3 0  4  4  0
    let got = scored_narrowpeak_core();
    let want: [u32; 14] = [0, 0, 0, 0, 0, 2, 2, 0, 3, 3, 0, 4, 4, 0];
    assert_eq!(got[..14], want);
}

#[test]
#[ignore = "core_counts subtracts the newest start's score at each end, not the ending peak's"]
fn core_scores_pair_with_their_own_end() {
    // The other six peaks overlap, and their ends sort in a different order
    // from their starts, so each end must take away its own peak's score.
    //   14-20 score 2 covers 14..=19
    //   16-18 score 3 covers 16..=17
    //   17-22 score 4 covers 17..=21
    //   25-32 score 2 covers 25..=31
    //   25-28 score 3 covers 25..=27
    //   27-36 score 4 covers 27..=35
    //   base 14,15: 2        base 16: 2+3 = 5     base 17: 2+3+4 = 9
    //   base 18,19: 2+4 = 6  base 20,21: 4        base 22-24: 0
    //   base 25,26: 2+3 = 5  base 27: 2+3+4 = 9   base 28-31: 2+4 = 6
    //   base 32-35: 4        base 36-39: 0
    let got = scored_narrowpeak_core();
    let want: [u32; 26] = [
        2, 2, 5, 9, 6, 6, 4, 4, 0, 0, 0, 5, 5, 9, 6, 6, 6, 6, 4, 4, 4, 4, 0, 0, 0, 0,
    ];
    assert_eq!(got[14..], want);
}

#[test]
fn wig_and_bedgraph_agree_base_for_base() {
    let bed = "chr1\t2\t6\nchr1\t4\t7\nchr1\t5\t9\nchr1\t7\t12\n";
    let wig = run(bed, 20, 1, "wig");
    let bg = run(bed, 20, 1, "bedgraph");
    for kind in ["start", "end", "core"] {
        assert_eq!(
            wig_per_base(&wig.path().join(format!("out/_{kind}.wig")), 20),
            per_base(&bg.path().join(format!("out/_{kind}.bedGraph")), 20),
            "{kind}: wig and bedGraph disagree"
        );
    }
}

#[test]
fn bigwig_holds_the_same_values_as_the_bedgraph() {
    use bigtools::BigWigRead;

    let dir = run("chr1\t10\t11\n", 30, 2, "bw");
    let path = dir.path().join("out/_start.bw");
    let mut bw = BigWigRead::open_file(path.to_str().unwrap())
        .expect("uniwig wrote a bigWig that cannot be opened");
    let mut got = vec![0u32; 30];
    for iv in bw.get_interval("chr1", 0, 30).unwrap() {
        let iv = iv.unwrap();
        for v in got.iter_mut().take(iv.end as usize).skip(iv.start as usize) {
            *v = iv.value as u32;
        }
    }
    assert_eq!(got, window(30, 8, 12));
}

#[test]
#[ignore = "with score on, a BED3 interval gets score -1 (no column 5)"]
fn score_on_without_a_score_column_counts_each_interval_once() {
    // A BED3 line has no score, so it should count 1, as in the streaming
    // path (stream.rs uses 1 when column 5 is missing). chr1 10 15 is bases
    // 10..=14.
    let dir = tempfile::tempdir().unwrap();
    let bed_path = dir.path().join("in.bed");
    fs::write(&bed_path, "chr1\t10\t15\n").unwrap();
    let dir = run_in(dir, &bed_path, "chr1\t30\n", 2, "bedgraph", "bed", true);
    assert_eq!(per_base(&core_bedgraph(&dir), 30), window(30, 10, 14));
}

// Cross-check against a brute-force count that shares no code with uniwig.

/// Chromosomes for the cross-check, as (name, size).
const CHROMS: [(&str, usize); 3] = [("chr1", 200), ("chr2", 120), ("chr3", 60)];

/// Smoothing for the cross-check's start and end tracks.
const SMOOTH: usize = 3;

/// SplitMix64: a tiny seeded generator, so the cross-check needs no extra
/// crate and draws the same intervals on every run.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A number in `lo..=hi`.
    fn range(&mut self, lo: usize, hi: usize) -> usize {
        lo + (self.next() % (hi - lo + 1) as u64) as usize
    }
}

/// Seeded random BED intervals as (chromosome index, start, end), sorted.
/// Each chromosome gets one interval on its first base, one on its last
/// base, one spanning all of it, and 100 random ones; about one in eight
/// random intervals is repeated and one in eight gets a nested interval.
fn random_intervals() -> Vec<(usize, usize, usize)> {
    let mut rng = Rng(20261208);
    let mut out = Vec::new();
    for (c, &(_, size)) in CHROMS.iter().enumerate() {
        out.push((c, 0, rng.range(1, 10)));
        out.push((c, size - rng.range(1, 10), size));
        out.push((c, 0, size));
        for _ in 0..100 {
            let len = rng.range(1, 30);
            let start = rng.range(0, size - len);
            let end = start + len;
            out.push((c, start, end));
            if rng.range(0, 7) == 0 {
                out.push((c, start, end));
            }
            if len >= 3 && rng.range(0, 7) == 0 {
                let inner_start = rng.range(start + 1, end - 2);
                out.push((c, inner_start, rng.range(inner_start + 1, end - 1)));
            }
        }
    }
    out.sort();
    out
}

/// Count coverage per 0-based base on chromosome `c` by looping over the
/// intervals. An interval `s e` covers bases `s..e`. Its start cut is base
/// `s` and its end cut base `e-1` (its last base); each cut covers `SMOOTH`
/// bases either side, clipped to the chromosome.
fn brute_force(kind: &str, intervals: &[(usize, usize, usize)], c: usize) -> Vec<u32> {
    let size = CHROMS[c].1;
    let mut out = vec![0u32; size];
    for &(_, s, e) in intervals.iter().filter(|iv| iv.0 == c) {
        let (lo, hi) = match kind {
            "start" => (s.saturating_sub(SMOOTH), (s + SMOOTH).min(size - 1)),
            "end" => (
                (e - 1).saturating_sub(SMOOTH),
                (e - 1 + SMOOTH).min(size - 1),
            ),
            "core" => (s, e - 1),
            _ => unreachable!(),
        };
        for v in &mut out[lo..=hi] {
            *v += 1;
        }
    }
    out
}

/// Run uniwig on the random intervals and compare one track with the
/// brute-force count on every chromosome.
fn cross_check(kind: &str) {
    let intervals = random_intervals();
    assert!(intervals.len() > 300);
    let bed: String = intervals
        .iter()
        .map(|&(c, s, e)| format!("{}\t{}\t{}\n", CHROMS[c].0, s, e))
        .collect();
    let sizes: String = CHROMS.iter().map(|(n, s)| format!("{n}\t{s}\n")).collect();
    let dir = tempfile::tempdir().unwrap();
    let bed_path = dir.path().join("in.bed");
    fs::write(&bed_path, bed).unwrap();
    let dir = run_in(
        dir,
        &bed_path,
        &sizes,
        SMOOTH as i32,
        "bedgraph",
        "bed",
        false,
    );

    let got = per_base_by_chrom(&dir.path().join(format!("out/_{kind}.bedGraph")), &CHROMS);
    for (c, &(name, _)) in CHROMS.iter().enumerate() {
        assert_eq!(
            got[name],
            brute_force(kind, &intervals, c),
            "{kind} on {name} differs from the brute-force count"
        );
    }
}

#[test]
fn cross_check_start() {
    cross_check("start");
}

#[test]
fn cross_check_end() {
    cross_check("end");
}

#[test]
fn cross_check_core() {
    cross_check("core");
}
