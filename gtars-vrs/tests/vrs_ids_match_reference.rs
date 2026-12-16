//! VRS IDs must equal those of independent implementations.
//!
//! The expected IDs come from vrs-python and from gnomAD v4.1.1's published
//! records, never from gtars. See `tests/fixtures/vrs_python/generate.py`.

use std::collections::HashMap;
use std::path::PathBuf;

use gtars_refget::digest::sha512t24u;
use gtars_refget::store::{FastaImportOptions, RefgetStore};
use gtars_vrs::VrsVersion;
use gtars_vrs::digest::DigestWriter;
use gtars_vrs::normalize::normalize;
use gtars_vrs::rgvcf_input::{compute_vrs_ids_from_rgvcf_with_sink, encode_vcf_with_store};
use gtars_vrs::vcf::{
    VrsResult, compute_vrs_ids_parallel_bgzf_encoded_with_sink, compute_vrs_ids_parallel_encoded,
    compute_vrs_ids_streaming, compute_vrs_ids_streaming_readonly,
};

mod common;

/// One test per named example in `examples.tsv` and VRS version. VRS 1.1 IDs are
/// the same as 1.0 IDs, and 1.2 the same as 1.3.
macro_rules! examples {
    ($($name:ident)*) => {
        mod example {
            use gtars_vrs::VrsVersion::{self, *};
            use rstest::rstest;

            $(
                #[rstest]
                fn $name(#[values(V1_0, V1_3, V2_0, V2_1)] version: VrsVersion) {
                    super::check_example(stringify!($name), version);
                }
            )*
        }

        #[test]
        fn every_example_is_tested() {
            let names: Vec<String> = rows("examples.tsv").into_iter().map(|r| r[0].clone()).collect();
            assert_eq!(names, [$(stringify!($name)),*]);
        }
    };
}

examples! {
    substitution_one_base
    substitution_three_bases
    substitution_with_shared_ends
    replacement_of_another_length
    reference_allele
    deletion_of_unique_base
    deletion_in_homopolymer
    deletion_of_one_repeat_unit
    deletion_of_whole_repeat
    insertion_of_unique_bases
    insertion_that_shifts_but_is_no_repeat
    insertion_of_one_repeat_unit
    insertion_of_two_bases_in_homopolymer
    insertion_longer_than_the_repeat
    duplication
}

fn check_example(name: &str, version: VrsVersion) {
    let row = rows("examples.tsv")
        .into_iter()
        .find(|r| r[0] == name)
        .unwrap();
    let (seq, pos) = (&row[1], row[2].parse::<u64>().unwrap());
    let norm = normalize(
        seq.as_bytes(),
        pos - 1,
        row[3].as_bytes(),
        row[4].as_bytes(),
    )
    .unwrap();
    let got = (
        norm.start.to_string(),
        norm.end.to_string(),
        String::from_utf8(norm.allele.to_vec()).unwrap(),
    );
    assert_eq!(got, (row[5].clone(), row[6].clone(), row[7].clone()));

    let accession = format!("SQ.{}", sha512t24u(seq.as_bytes()));
    let id = DigestWriter::new(version)
        .normalized_allele_identifier(&accession, &norm)
        .unwrap();
    let column = match version {
        VrsVersion::V2_0 => 8,
        VrsVersion::V2_1 => 9,
        VrsVersion::V1_3 => 10,
        VrsVersion::V1_0 => 11,
    };
    assert_eq!(id, row[column]);
}

/// rs7412, the example GA4GH publishes with the VRS specification itself.
#[test]
fn official_ga4gh_example() {
    for (version, id) in [
        (
            VrsVersion::V1_0,
            "ga4gh:VA.EgHPXXhULTwoP4-ACfs-YCXaeUQJBjH_",
        ),
        (
            VrsVersion::V1_3,
            "ga4gh:VA.CxiA_hvYbkD8Vqwjhx5AYuyul4mtlkpD",
        ),
        (
            VrsVersion::V2_0,
            "ga4gh:VA.0AePZIWZUNsUlQTamyLrjm2HWUw2opLt",
        ),
        (
            VrsVersion::V2_1,
            "ga4gh:VA.0AePZIWZUNsUlQTamyLrjm2HWUw2opLt",
        ),
    ] {
        let got = DigestWriter::new(version).allele_identifier_literal(
            "SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl",
            44908821,
            44908822,
            "T",
        );
        assert_eq!(got, id, "{version:?}");
    }
}

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/vrs_python")
        .join(name)
}

/// Data rows of a fixture TSV, split into fields.
fn rows(name: &str) -> Vec<Vec<String>> {
    let text = std::fs::read_to_string(fixture(name)).unwrap();
    let rows: Vec<Vec<String>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect();
    assert!(!rows.is_empty(), "{name} has no rows");
    rows
}

#[test]
fn every_vcf_path_matches_vrs_python_2_0() {
    check_every_vcf_path(VrsVersion::V2_0, 4);
}

#[test]
fn every_vcf_path_matches_vrs_python_2_1() {
    check_every_vcf_path(VrsVersion::V2_1, 5);
}

#[test]
fn every_vcf_path_matches_vrs_python_1_3() {
    check_every_vcf_path(VrsVersion::V1_3, 6);
}

#[test]
fn every_vcf_path_matches_vrs_python_1_0() {
    check_every_vcf_path(VrsVersion::V1_0, 7);
}

/// Run `small.tsv` through each VCF entry point and compare the IDs with those
/// in column `id_column`.
fn check_every_vcf_path(version: VrsVersion, id_column: usize) {
    let expected = rows("small.tsv");

    let dir = tempfile::tempdir().unwrap();
    let vcf_text = |rows: &[&Vec<String>]| {
        let mut text = String::from(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        for r in rows {
            text.push_str(&format!(
                "{}\t{}\t.\t{}\t{}\t.\t.\t.\n",
                r[0], r[1], r[2], r[3]
            ));
        }
        text
    };
    let text = vcf_text(&expected.iter().collect::<Vec<_>>());
    let vcf = dir.path().join("small.vcf");
    let bgz = dir.path().join("small.vcf.bgz");
    std::fs::write(&vcf, &text).unwrap();
    common::write_bgzf_file(&bgz, text.as_bytes(), 1000);
    let (vcf, bgz) = (vcf.to_str().unwrap(), bgz.to_str().unwrap());

    let mut store = RefgetStore::in_memory();
    store.set_quiet(true);
    store
        .add_sequence_collection_from_fasta(fixture("small.fa"), FastaImportOptions::new())
        .unwrap();
    let collection = store.list_collections(0, 1, &[]).unwrap().results[0]
        .digest
        .clone();
    let names: HashMap<String, String> = store
        .get_collection(&collection)
        .unwrap()
        .sequences
        .iter()
        .map(|s| (s.metadata().name.clone(), s.metadata().sha512t24u.clone()))
        .collect();

    let check = |path: &str, got: Vec<VrsResult>| {
        assert_eq!(got.len(), expected.len(), "{path}: row count");
        let wrong: Vec<String> = got
            .iter()
            .zip(&expected)
            .filter(|(g, e)| g.vrs_id != e[id_column])
            .map(|(g, e)| format!("{}:{} {}>{}", g.chrom, e[1], g.ref_allele, g.alt_allele))
            .collect();
        assert!(
            wrong.is_empty(),
            "{path}: {} of {} IDs differ from vrs-python, e.g. {:?}",
            wrong.len(),
            expected.len(),
            &wrong[..wrong.len().min(5)]
        );
    };

    let mut out = Vec::new();
    compute_vrs_ids_streaming(&mut store, &collection, vcf, version, |r| out.push(r)).unwrap();
    check("streaming", out);

    // rgvcf rewrites the alleles at one position to share a REF. That changes
    // which allele an ALT equal to REF describes, so leave those out.
    let variants: Vec<&Vec<String>> = expected.iter().filter(|r| r[2] != r[3]).collect();
    let variants_vcf = dir.path().join("variants.vcf");
    let rgvcf = dir.path().join("variants.rgvcf");
    std::fs::write(&variants_vcf, vcf_text(&variants)).unwrap();
    encode_vcf_with_store(&mut store, Some(&collection), &variants_vcf, &rgvcf).unwrap();

    let store = store.into_readonly();
    let mut out = Vec::new();
    compute_vrs_ids_streaming_readonly(&store, &names, vcf, version, |r| out.push(r)).unwrap();
    check("streaming_readonly", out);

    let mut out = Vec::new();
    compute_vrs_ids_parallel_encoded(&store, &names, vcf, 4, version, |r| out.push(r)).unwrap();
    check("parallel", out);

    let mut out = Vec::new();
    compute_vrs_ids_parallel_bgzf_encoded_with_sink(&store, &names, bgz, 4, version, |r| {
        out.push(r)
    })
    .unwrap();
    check("parallel_bgzf", out);

    // rgvcf does not keep the VCF's order or spelling, so compare the IDs found
    // at each position.
    let mut got = Vec::new();
    let rgvcf = rgvcf.to_str().unwrap();
    compute_vrs_ids_from_rgvcf_with_sink(&store, &names, rgvcf, 4, version, |r| {
        got.push([r.chrom, r.pos.to_string(), r.vrs_id]);
    })
    .unwrap();
    let mut want: Vec<[String; 3]> = variants
        .iter()
        .map(|e| [e[0].clone(), e[1].clone(), e[id_column].clone()])
        .collect();
    got.sort();
    want.sort();
    assert_eq!(got.len(), want.len(), "rgvcf: row count");
    let wrong = got.iter().zip(&want).filter(|(g, w)| g != w).count();
    assert_eq!(wrong, 0, "rgvcf: IDs that differ from vrs-python");
}

#[test]
fn ids_match_those_published_by_gnomad() {
    let mut wrong = Vec::new();
    for r in rows("gnomad.tsv") {
        let [
            kind,
            accession,
            window_start,
            window,
            pos,
            ref_allele,
            alt,
            expected,
        ] = &r[..]
        else {
            panic!("malformed row {r:?}");
        };
        let window_start: u64 = window_start.parse().unwrap();
        let pos: u64 = pos.parse().unwrap();
        // Normalize within the window of chr21, then shift back to chr21.
        let mut norm = normalize(
            window.as_bytes(),
            pos - window_start,
            ref_allele.as_bytes(),
            alt.as_bytes(),
        )
        .unwrap();
        norm.start += window_start;
        norm.end += window_start;
        let id = DigestWriter::new(VrsVersion::V2_0)
            .normalized_allele_identifier(accession, &norm)
            .unwrap();
        if id != *expected {
            wrong.push(format!("{kind} {pos} {ref_allele}>{alt}"));
        }
    }
    assert!(wrong.is_empty(), "IDs differ from gnomAD's: {wrong:#?}");
}
