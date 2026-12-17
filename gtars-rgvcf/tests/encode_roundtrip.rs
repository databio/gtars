//! Encode VCFs and check what the reader gives back.

use std::borrow::Cow;
use std::collections::{BTreeSet, HashMap};
use std::ops::Range;

use gtars_rgvcf::{
    ByteSource, EncodeOptions, EncodeStats, PAGE_RECORDS, Record, RgvcfReader,
    encode_vcf_from_reader, resolve_chrom,
};

const COLLECTION: &str = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
const CHR1: &str = "Ya6Rs7DHhDeg7YaOSg1EoNi3U_nQ9SvO";
const CHR21: &str = "5ZUqxCmDDgN4xTRbaSjN8LwgZironmB8";
const CHRM: &str = "k3grVkjY-hoWcCUojHw6VU6GE3MZ8Sct";

fn encode_with(vcf: &str, options: &EncodeOptions) -> anyhow::Result<(EncodeStats, Vec<u8>)> {
    let digests = HashMap::from([
        ("chr1".to_string(), CHR1.to_string()),
        ("chr21".to_string(), format!("SQ.{CHR21}")),
        ("chrM".to_string(), CHRM.to_string()),
    ]);
    let mut out = Vec::new();
    let stats = encode_vcf_from_reader(vcf.as_bytes(), COLLECTION, &digests, &mut out, options)?;
    assert_eq!(stats.bytes_total, out.len() as u64);
    Ok((stats, out))
}

fn encode(vcf: &str) -> anyhow::Result<(EncodeStats, Vec<u8>)> {
    encode_with(vcf, &EncodeOptions::default())
}

/// `(pos, REF, ALT)`; REF is empty for an SNV, which is stored without it.
type Row = (u64, String, String);

fn row(rec: Record<'_>) -> Row {
    let text = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
    match rec {
        Record::Snv { pos, alt } => (pos, String::new(), text(&[alt])),
        Record::Complex { pos, ref_, alt } => (pos, text(ref_), text(alt)),
    }
}

fn scan<S: ByteSource>(reader: &RgvcfReader<S>, chrom: usize) -> anyhow::Result<Vec<Row>> {
    let mut rows = Vec::new();
    reader.for_each_record(chrom, 0, u64::MAX, |rec| rows.push(row(rec)))?;
    Ok(rows)
}

fn window<S: ByteSource>(reader: &RgvcfReader<S>, chrom: usize, range: Range<u64>) -> Vec<Row> {
    let w = reader.read_window(chrom, range.start, range.end).unwrap();
    let rows: Vec<Row> = w.records().map(row).collect();

    let mut grouped = Vec::new();
    let mut positions = Vec::new();
    for site in w.sites() {
        assert!(site.records.iter().all(|r| r.pos() == site.pos));
        grouped.extend(site.records.iter().map(|&r| row(r)));
        positions.push(site.pos);
    }
    assert_eq!(grouped, rows);
    assert!(positions.is_sorted_by(|a, b| a < b), "a site came twice");
    let mut seen = Vec::new();
    reader
        .for_each_pos(chrom, range.start, range.end, |p| seen.push(p))
        .unwrap();
    assert_eq!(seen, positions);
    rows
}

fn rows(list: &[(u64, &str, &str)]) -> Vec<Row> {
    list.iter()
        .map(|&(p, r, a)| (p, r.to_string(), a.to_string()))
        .collect()
}

const SMALL: &str = "##fileformat=VCFv4.2\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
    chr1\t1\t.\tA\tC\t30\tPASS\tDP=10\n\
    chr1\t5\trs1\tA\tG\t.\t.\t.\n\
    chr1\t5\t.\tACG\tA\t.\t.\t.\n\
    chr1\t5\t.\tA\tAT\t.\t.\t.\n\
    chr1\t5\t.\tA\tG\t.\t.\t.\n\
    chr1\t12\t.\tT\tG,A,<DEL>\t.\t.\t.\n\
    chr1\t300\t.\tg\tt\t.\t.\t.\r\n\
    chr21\t9\t.\tC\tG]chrUn_a:7]\t.\t.\t.\n\
    chrUn\t7\t.\tA\tC\n\
    chrUn\t8\t.\tA\tC\n";

#[test]
fn every_pair_comes_back_as_written() {
    let (stats, bytes) = encode(SMALL).unwrap();
    let reader = RgvcfReader::from_source(bytes).unwrap();
    assert_eq!(reader.collection_digest(), COLLECTION);
    assert_eq!(
        scan(&reader, 0).unwrap(),
        rows(&[
            (1, "", "C"),
            (5, "A", "AT"),
            (5, "", "G"),
            (5, "ACG", "A"),
            (12, "T", "<DEL>"),
            (12, "", "A"),
            (12, "", "G"),
            (300, "", "T"),
        ])
    );
    assert_eq!(scan(&reader, 1).unwrap(), rows(&[(9, "C", "G]chrUn_a:7]")]));
    // Not in the collection: REF cannot come from it, so it is stored.
    assert_eq!(
        scan(&reader, 2).unwrap(),
        rows(&[(7, "A", "C"), (8, "A", "C")])
    );
    let chroms = reader.chromosomes();
    assert_eq!(chroms[1].name, "chr21");
    assert_eq!(chroms[1].seq_digest, CHR21);
    assert!(chroms[1].is_resolved() && !chroms[2].is_resolved());
    assert_eq!(chroms[0].variant_count, 8);
    assert_eq!(stats.n_records_in, 10);
    assert_eq!(stats.n_alleles_in, 12);
    assert_eq!(stats.n_duplicates, 1);
    assert_eq!((stats.n_snv, stats.n_complex), (5, 6));
    assert_eq!(stats.unresolved, ["chrUn"]);
    assert_eq!(stats.n_chrom_unresolved, 2);
}

/// A VCF with all kinds of records, and per chromosome the distinct
/// (pos, REF, ALT) in it, in order.
fn sample() -> (String, Vec<BTreeSet<Row>>) {
    let mut random = random();
    let mut vcf = String::new();
    let mut pairs = Vec::new();
    for (chrom, n) in [("chr1", 5000), ("chr21", 600), ("chrUn", 1500)] {
        let mut seen = BTreeSet::new();
        let mut pos = 0;
        while seen.len() < n {
            pos += match random(20) {
                0 => 1 + random(100_000),
                1..=4 => 1,
                _ => 1 + random(90),
            };
            // Many rows at one position over the edge of each page.
            let left = PAGE_RECORDS - seen.len() % PAGE_RECORDS;
            let repeats = if left < 8 { 120 } else { 1 + random(12) / 10 };
            let base = |n: u64| ["A", "C", "G", "T"][n as usize % 4].to_string();
            // The genome's base at this position.
            let r = random(4);
            for _ in 0..repeats {
                let (ref_, alts) = match random(8) {
                    0 => (base(r) + "CATG", base(r)),
                    1 => (base(r), base(r) + &"TTG".repeat(1 + random(40) as usize)),
                    2 => (base(r), format!("{},{}", base(r + 1), base(r + 2))),
                    3 => (base(r), "*".to_string()),
                    _ => (base(r), base(r + 1 + random(3))),
                };
                vcf.push_str(&format!("{chrom}\t{pos}\t.\t{ref_}\t{alts}\t.\t.\t.\n"));
                for alt in alts.split(',') {
                    seen.insert((pos, ref_.clone(), alt.to_string()));
                }
            }
        }
        pairs.push(seen);
    }
    (vcf, pairs)
}

/// Pseudo-random numbers below `n`, the same in every run.
fn random() -> impl FnMut(u64) -> u64 {
    let mut seed = 7u64;
    move |n| {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 33) % n
    }
}

#[test]
fn a_full_scan_gives_the_vcf_back() {
    let (vcf, pairs) = sample();
    let (stats, bytes) = encode(&vcf).unwrap();
    assert_eq!(stats.unresolved, ["chrUn"]);
    let reader = RgvcfReader::from_source(bytes).unwrap();
    for (chrom, pairs) in pairs.into_iter().enumerate() {
        let resolved = reader.chromosomes()[chrom].is_resolved();
        let want: Vec<Row> = pairs
            .into_iter()
            .map(|(p, r, a)| {
                let snv = resolved && r.len() == 1 && "ACGT".contains(&a);
                (p, if snv { String::new() } else { r }, a)
            })
            .collect();
        assert_eq!(scan(&reader, chrom).unwrap(), want);
    }
}

#[test]
fn windows_equal_a_filtered_scan() {
    let (vcf, _) = sample();
    let reader = RgvcfReader::from_source(encode(&vcf).unwrap().1).unwrap();
    for chrom in 0..reader.chromosomes().len() {
        let all = scan(&reader, chrom).unwrap();
        let index = reader.index(chrom).unwrap();
        let last = all.last().unwrap().0;
        assert_eq!(index.last_pos(), last);
        let n: u64 = index.pages().iter().map(|p| p.n_records as u64).sum();
        assert_eq!(n, reader.chromosomes()[chrom].variant_count);
        // The sample has a position on both sides of a page edge.
        let across = |p: usize| all[p * PAGE_RECORDS - 1].0 == index.pages()[p].first_pos;
        assert!((1..index.pages().len()).all(across));

        let mut windows = vec![
            0..u64::MAX,
            0..0,
            0..1,
            last..last + 1,
            last + 1..u64::MAX,
            last + 1000..last + 2000,
        ];
        for page in index.pages() {
            let p = page.first_pos;
            windows.extend([
                p..p,
                p..p + 1,
                p - 1..p,
                p - 1..p + 1,
                p + 1..p + 2,
                p..p + 5000,
                p.saturating_sub(5000)..p,
                p + 40..p + 90,
            ]);
        }
        // Windows that start and end on a complex record.
        let complex: Vec<u64> = all
            .iter()
            .filter(|r| !r.1.is_empty())
            .map(|r| r.0)
            .collect();
        for pair in complex.windows(30).step_by(37) {
            windows.extend([pair[0]..pair[29], pair[0]..pair[29] + 1]);
        }
        for w in windows {
            let want: Vec<Row> = all.iter().filter(|r| w.contains(&r.0)).cloned().collect();
            assert_eq!(window(&reader, chrom, w.clone()), want, "{w:?}");
        }

        let half = index.pages().len() / 2;
        let mut halves = Vec::new();
        for part in [0..half, half..index.pages().len()] {
            halves.extend(reader.read_pages(chrom, part).unwrap().records().map(row));
        }
        assert_eq!(halves, all);
    }
    assert!(reader.read_window(99, 0, 10).is_err());
    assert!(reader.read_pages(0, 0..100_000).is_err());
}

#[test]
fn options_do_not_change_the_records() {
    // Enough pages for several threads.
    let mut random = random();
    let mut vcf = String::new();
    for pos in 1..150_000 {
        let alt = ["A", "C", "G", "TT"][random(4) as usize];
        vcf.push_str(&format!("chr1\t{}\t.\tT\t{alt}\n", pos * 3 + random(3)));
    }
    let run = |level, threads| encode_with(&vcf, &EncodeOptions { level, threads }).unwrap();
    let (stats, bytes) = run(19, 1);
    assert_eq!(run(19, 4), (stats.clone(), bytes.clone()));
    let (light_stats, light) = run(1, 3);
    assert_eq!(light_stats.identity_digest, stats.identity_digest);
    let read = |bytes| scan(&RgvcfReader::from_source(bytes).unwrap(), 0).unwrap();
    assert!(read(light) == read(bytes));
    for level in [0, 23] {
        assert!(encode_with(SMALL, &EncodeOptions { level, threads: 1 }).is_err());
    }
}

/// The same sites through qtl-browser's `pipeline.qtlstore.catalog_identity`
/// (SPEC.md section 5 there) give the digests below.
#[test]
fn identity_digest_matches_qtlstore() {
    let identity = |vcf: &str| encode(vcf).unwrap().0.identity_digest;
    // The example in qtl-browser's SPEC.md.
    let spec = "chr1\t10177\t.\tA\tAC\nchr1\t10352\t.\tT\tTA\nchr1\t11012\t.\tC\tG\n";
    let want = "uTMqNy84_Lfiat_iu8W7UfLNxVOSbehb";
    assert_eq!(identity(spec).as_deref(), Some(want));
    // chr21's digest sorts before chr1's; one row has two ALTs.
    let chr1 = format!("{spec}chr1\t11012\t.\tCT\tC\nchr1\t11012\t.\tC\tA\n");
    let chr21 = "chr21\t9\t.\tG\tT\nchr21\t5030578\t.\tC\tT,<DEL>\n";
    for vcf in [format!("{chr1}{chr21}"), format!("{chr21}{chr1}")] {
        let (stats, bytes) = encode(&vcf).unwrap();
        let want = Some("PV6fyM-31IfcjllSgDCViFffRZvryLWq");
        assert_eq!(stats.identity_digest.as_deref(), want);
        let reader = RgvcfReader::from_source(bytes).unwrap();
        assert_eq!(reader.identity_digest(), want);
    }
    // No digest for a sequence that the collection lacks, or that two
    // chromosomes of the VCF name.
    assert_eq!(identity(&format!("{spec}chrUn\t1\t.\tA\tC\n")), None);
    let twice = HashMap::from([
        ("chr1".to_string(), CHR1.to_string()),
        ("1".to_string(), CHR1.to_string()),
    ]);
    let vcf = format!("{spec}1\t1\t.\tA\tC\n");
    let options = EncodeOptions::default();
    let stats = encode_vcf_from_reader(vcf.as_bytes(), COLLECTION, &twice, Vec::new(), &options);
    assert_eq!(stats.unwrap().identity_digest, None);
}

/// A VCF's chromosome is the genome's only under the genome's own name:
/// `1` is not `chr1`, and `MT` is not `chrM`.
#[test]
fn chromosome_names_must_match_exactly() {
    let genome = |names: &[&str]| -> HashMap<String, String> {
        names
            .iter()
            .map(|n| (n.to_string(), format!("of {n}")))
            .collect()
    };
    let ucsc = genome(&["chr1", "chr22", "chrM", "chrUn_KI270302v1"]);
    let ensembl = genome(&["1", "22", "MT", "KI270302.1"]);
    for (vcf, in_ucsc, in_ensembl) in [
        ("chr1", Some("chr1"), None),
        ("1", None, Some("1")),
        ("chr22", Some("chr22"), None),
        ("22", None, Some("22")),
        ("chrM", Some("chrM"), None),
        ("MT", None, Some("MT")),
        ("M", None, None),
        ("chrMT", None, None),
        ("chr2", None, None),
        ("KI270302.1", None, Some("KI270302.1")),
        ("NC_000022.11", None, None),
    ] {
        let found = |genome| {
            resolve_chrom(vcf, None, genome).map(|(name, digest)| {
                assert_eq!(digest, format!("of {name}"));
                name
            })
        };
        assert_eq!(found(&ucsc), in_ucsc, "{vcf}");
        assert_eq!(found(&ensembl), in_ensembl, "{vcf}");
    }

    // A VCF that says `MT` on a genome that says `chrM` is not in it.
    let (stats, bytes) = encode("MT\t73\t.\tA\tG\n").unwrap();
    let reader = RgvcfReader::from_source(bytes).unwrap();
    assert_eq!(reader.chromosomes()[0].name, "MT");
    assert!(!reader.chromosomes()[0].is_resolved());
    assert_eq!(stats.unresolved, ["MT"]);
    assert_eq!(stats.identity_digest, None);
}

/// `chrM` is NC_012920.1 in GRCh38 and NC_001807.4 in UCSC's hg19. Taking one
/// for the other gives wrong REF bases.
#[test]
fn the_two_mitochondria_are_kept_apart() {
    const OLD: &str = "0OuoW5TtYDY1wRpMuLRWJbm53fqreyy5";
    let genome = |name: &str, digest: &str| HashMap::from([(name.to_string(), digest.to_string())]);
    let hg38 = genome("chrM", &format!("SQ.{CHRM}"));
    let grch37 = genome("MT", CHRM);
    let hg19 = genome("chrM", OLD);
    let (new, old) = (Some(16_569), Some(16_571));
    for (vcf, length, genome, matches) in [
        ("MT", None, &grch37, true),
        ("MT", new, &grch37, true),
        ("MT", old, &grch37, false),
        ("MT", new, &hg38, false),
        ("chrM", new, &grch37, false),
        ("chrM", None, &hg38, true),
        ("chrM", new, &hg38, true),
        ("chrM", old, &hg38, false),
        ("chrM", None, &hg19, true),
        ("chrM", old, &hg19, true),
        ("chrM", new, &hg19, false),
    ] {
        assert_eq!(
            resolve_chrom(vcf, length, genome).is_some(),
            matches,
            "{vcf} {length:?} {genome:?}"
        );
    }

    // The encoder reads the length from the header.
    let row = "chrM\t73\t.\tA\tG\n";
    for (length, unresolved) in [(16_569, 0), (16_571, 1)] {
        let vcf = format!("##contig=<ID=chrM,length={length},assembly=x>\n{row}");
        assert_eq!(
            encode(&vcf).unwrap().0.unresolved.len(),
            unresolved,
            "{length}"
        );
    }
}

#[test]
fn bad_input_is_an_error() {
    for vcf in [
        "chr1\t10\t.\tA\tC\nchr1\t5\t.\tA\tC\n",
        "chr1\t10\t.\tA\tC\nchr21\t5\t.\tA\tC\nchr1\t20\t.\tA\tC\n",
        "chr1\t0\t.\tA\tC\n",
        "chr1\t+1\t.\tA\tC\n",
        "chr1\t1\t.\tA\tC,,G\n",
        "chr1\t1\t.\t\tC\n",
        "chr1\t1\t.\tA\n",
    ] {
        assert!(encode(vcf).is_err(), "{vcf:?}");
    }
}

#[test]
fn an_empty_vcf_gives_an_empty_file() {
    let (_, bytes) = encode("#CHROM\tPOS\tID\tREF\tALT\n").unwrap();
    let reader = RgvcfReader::from_source(bytes).unwrap();
    assert!(reader.chromosomes().is_empty());
}

/// Everything in a file as text, or the first error.
fn read_all(bytes: Vec<u8>) -> anyhow::Result<String> {
    let reader = RgvcfReader::from_source(bytes)?;
    let mut all = format!(
        "{} {:?}",
        reader.collection_digest(),
        reader.identity_digest()
    );
    for (i, c) in reader.chromosomes().iter().enumerate() {
        all += &format!("{} {} {:?}", c.name, c.seq_digest, scan(&reader, i)?);
    }
    Ok(all)
}

#[test]
fn a_cut_file_is_an_error() {
    let (_, bytes) = encode(SMALL).unwrap();
    assert!(read_all(bytes.clone()).is_ok());
    for n in 0..bytes.len() {
        assert!(read_all(bytes[..n].to_vec()).is_err(), "cut at {n}");
    }
}

/// Damage must give an error. A few bits of a zstd frame do not matter to the
/// decoder, so the right records are fine too. Wrong ones never are.
fn check_flip(bytes: &[u8], good: &str, bit: usize) -> bool {
    let mut bad = bytes.to_vec();
    bad[bit / 8] ^= 1 << (bit % 8);
    match read_all(bad) {
        Ok(got) => {
            assert!(got == good, "bit {bit} changed the records");
            false
        }
        Err(_) => true,
    }
}

#[test]
fn a_flipped_bit_never_gives_a_wrong_record() {
    let (_, bytes) = encode(SMALL).unwrap();
    let good = read_all(bytes.clone()).unwrap();
    let n_bits = bytes.len() * 8;
    let caught = (0..n_bits)
        .filter(|&bit| check_flip(&bytes, &good, bit))
        .count();
    assert!(
        caught * 100 > n_bits * 95,
        "{caught} of {n_bits} flips caught"
    );

    // Bits all over a file with many pages.
    let (_, bytes) = encode(&sample().0).unwrap();
    let good = read_all(bytes.clone()).unwrap();
    let mut random = random();
    for _ in 0..300 {
        check_flip(&bytes, &good, random(bytes.len() as u64 * 8) as usize);
    }
}

#[test]
fn other_files_are_refused_by_name() {
    let error = |bytes: Vec<u8>| format!("{:#}", RgvcfReader::from_source(bytes).err().unwrap());
    // A version 1 file with no chromosomes.
    let mut v1 = b"RGVC\x01\x01\0\0\x20".to_vec();
    v1.extend_from_slice(COLLECTION.as_bytes());
    v1.extend_from_slice(&[0; 2 + 4]);
    v1.extend_from_slice(&43u64.to_le_bytes());
    v1.extend_from_slice(b"CFGR");
    assert!(error(v1).contains("encode the VCF again"));
    assert!(error(vec![b'x'; 500]).contains("not an rgvcf file"));
    assert!(error(Vec::new()).contains("not an rgvcf file"));
    let (_, bytes) = encode(SMALL).unwrap();
    assert!(error(bytes[..bytes.len() - 9].to_vec()).contains("cut short"));
}

/// Gives back one byte less than it was asked for.
struct Short(Vec<u8>);

impl ByteSource for Short {
    fn len(&self) -> u64 {
        self.0.len() as u64
    }
    fn read(&self, offset: u64, len: usize) -> std::io::Result<Cow<'_, [u8]>> {
        let at_end = offset + len as u64 == self.len();
        self.0.read(offset, if at_end { len } else { len - 1 })
    }
}

#[test]
fn a_short_read_is_an_error() {
    let mut random = random();
    let mut vcf = String::new();
    for pos in 1..10_000 {
        let alt: String = (0..60)
            .map(|_| ["A", "C", "G", "T"][random(4) as usize])
            .collect();
        vcf.push_str(&format!("chr1\t{pos}\t.\tA\t{alt}\n"));
    }
    let (_, bytes) = encode(&vcf).unwrap();
    assert!(
        bytes.len() > 70_000,
        "the tail read must not cover the file"
    );
    let reader = RgvcfReader::from_source(Short(bytes)).unwrap();
    let error = scan(&reader, 0).unwrap_err();
    assert!(format!("{error:#}").contains("asked for"), "{error:#}");
}
