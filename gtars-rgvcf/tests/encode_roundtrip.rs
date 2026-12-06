//! Encode a VCF with the Rust encoder, read it back with `RgvcfReader`.

use std::collections::HashMap;
use std::io::{Cursor, Write};

use gtars_rgvcf::{EncodeStats, Record, RgvcfReader, encode_vcf_from_reader};

const COLLECTION: &str = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";

fn digests() -> HashMap<String, String> {
    HashMap::from([
        ("chr1".to_string(), "B".repeat(32)),
        ("chr2".to_string(), "C".repeat(32)),
    ])
}

fn encode(vcf: &str) -> anyhow::Result<(EncodeStats, Vec<u8>)> {
    let mut out = Cursor::new(Vec::new());
    let stats = encode_vcf_from_reader(vcf.as_bytes(), COLLECTION, &digests(), &mut out)?;
    Ok((stats, out.into_inner()))
}

/// One decoded site. REF is `None` for an inline SNV (it is not stored).
type Site = (String, u64, Option<String>, Vec<String>);

fn decode(bytes: &[u8]) -> Vec<Site> {
    let mut tmp = tempfile::NamedTempFile::new().unwrap();
    tmp.write_all(bytes).unwrap();
    tmp.flush().unwrap();
    let reader = RgvcfReader::open(tmp.path()).unwrap();
    assert_eq!(reader.collection_digest(), COLLECTION);
    let mut sites = Vec::new();
    for chrom in reader.chromosomes() {
        let mut n = 0;
        for rec in reader.iter_chrom(&chrom.name).unwrap() {
            n += 1;
            match rec.unwrap() {
                Record::Snv { pos, alt, .. } => {
                    sites.push((chrom.name.clone(), pos, None, vec![(alt as char).to_string()]));
                }
                Record::Complex { chrom_idx, pos, ref_, alts } => {
                    assert_eq!(reader.chromosomes()[chrom_idx as usize].name, chrom.name);
                    sites.push((
                        chrom.name.clone(),
                        pos,
                        Some(String::from_utf8(ref_.to_vec()).unwrap()),
                        alts.iter().map(|a| String::from_utf8(a.to_vec()).unwrap()).collect(),
                    ));
                }
            }
        }
        assert_eq!(n, chrom.variant_count);
    }
    sites
}

fn snv(chrom: &str, pos: u64, alt: &str) -> Site {
    (chrom.to_string(), pos, None, vec![alt.to_string()])
}

fn complex(chrom: &str, pos: u64, ref_: &str, alts: &[&str]) -> Site {
    (chrom.to_string(), pos, Some(ref_.to_string()), alts.iter().map(|a| a.to_string()).collect())
}

#[test]
fn round_trip() {
    let vcf = "##fileformat=VCFv4.2\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr1\t1\t.\tA\tC\t30\tPASS\tDP=10\n\
        chr1\t5\trs1\tA\tG\t.\t.\t.\n\
        chr1\t5\t.\tACG\tA\t.\t.\t.\n\
        chr1\t5\t.\tA\tAT\t.\t.\t.\n\
        chr1\t10\t.\tCG\tC\t.\t.\t.\n\
        chr1\t12\t.\tT\tA,G\t.\t.\t.\n\
        chr1\t300\t.\tg\tt\t.\t.\t.\n\
        chr2\t9\t.\tC\tT\t.\t.\t.\n\
        chrUn\t7\t.\tA\tC\t.\t.\t.\n";
    let (stats, bytes) = encode(vcf).unwrap();
    assert_eq!(
        decode(&bytes),
        vec![
            snv("chr1", 1, "C"),
            complex("chr1", 5, "ACG", &["GCG", "A", "ATCG"]),
            complex("chr1", 10, "CG", &["C"]),
            complex("chr1", 12, "T", &["A", "G"]),
            snv("chr1", 300, "T"),
            snv("chr2", 9, "T"),
            complex("chrUn", 7, "A", &["C"]),
        ]
    );
    assert_eq!(stats.n_records_in, 9);
    assert_eq!(stats.n_alleles_in, 10);
    assert_eq!(stats.n_snv_inline, 3);
    assert_eq!(stats.n_sidecar_sites, 4);
    assert_eq!(stats.n_merged_sites, 1);
    assert_eq!(stats.n_chrom_unresolved, 1);
    assert_eq!(stats.n_chroms, 3);
    assert_eq!(stats.bytes_total, bytes.len() as u64);
    assert_eq!(stats.bytes_header + stats.bytes_main + stats.bytes_sidecar + 12, stats.bytes_total);
}

#[test]
fn wide_site_keeps_all_alts() {
    // 300 single-ALT records at one position, each a different insertion.
    let alts: Vec<String> = (0..300).map(|i| format!("A{}", "C".repeat(i + 1))).collect();
    let mut vcf = String::from("#CHROM\tPOS\tID\tREF\tALT\n");
    for alt in &alts {
        vcf.push_str(&format!("chr1\t50\t.\tA\t{alt}\n"));
    }
    let (stats, bytes) = encode(&vcf).unwrap();
    assert_eq!(stats.n_alleles_in, 300);
    let expected: Vec<&str> = alts.iter().map(|a| a.as_str()).collect();
    assert_eq!(decode(&bytes), vec![complex("chr1", 50, "A", &expected)]);

    // The same 300 ALTs on one multi-allelic line.
    let vcf = format!("chr1\t50\t.\tA\t{}\n", alts.join(","));
    let (_, bytes) = encode(&vcf).unwrap();
    assert_eq!(decode(&bytes), vec![complex("chr1", 50, "A", &expected)]);
}

#[test]
fn unsorted_or_non_contiguous_input_is_an_error() {
    assert!(encode("chr1\t10\t.\tA\tC\nchr1\t5\t.\tA\tC\n").is_err());
    assert!(encode("chr1\t10\t.\tA\tC\nchr2\t5\t.\tA\tC\nchr1\t20\t.\tA\tC\n").is_err());
}
