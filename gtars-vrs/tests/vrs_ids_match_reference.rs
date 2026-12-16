//! VRS IDs must equal those of independent implementations.
//!
//! The expected IDs come from vrs-python and from gnomAD v4.1.1's published
//! records, never from gtars. See `tests/fixtures/vrs_python/generate.py`.

use std::collections::HashMap;
use std::path::PathBuf;

use gtars_refget::store::{FastaImportOptions, RefgetStore};
use gtars_vrs::VrsVersion;
use gtars_vrs::digest::DigestWriter;
use gtars_vrs::normalize::normalize;
use gtars_vrs::vcf::{
    VrsResult, compute_vrs_ids_parallel_bgzf_encoded_with_sink, compute_vrs_ids_parallel_encoded,
    compute_vrs_ids_streaming, compute_vrs_ids_streaming_readonly,
};

mod common;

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

/// Run `small.tsv` through each VCF entry point and compare the IDs with those
/// in column `id_column`.
fn check_every_vcf_path(version: VrsVersion, id_column: usize) {
    let expected = rows("small.tsv");

    let dir = tempfile::tempdir().unwrap();
    let mut text =
        String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    for r in &expected {
        text.push_str(&format!(
            "{}\t{}\t.\t{}\t{}\t.\t.\t.\n",
            r[0], r[1], r[2], r[3]
        ));
    }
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

    let store = store.into_readonly();
    let mut out = Vec::new();
    compute_vrs_ids_streaming_readonly(&store, &names, vcf, version, |r| out.push(r)).unwrap();
    check("streaming_readonly", out);

    let mut out = Vec::new();
    compute_vrs_ids_parallel_encoded(&store, &names, vcf, 4, version, |r| out.push(r)).unwrap();
    check("parallel", out);

    let mut out = Vec::new();
    compute_vrs_ids_parallel_bgzf_encoded_with_sink(&store, &names, bgz, 4, version, |r| out.push(r))
        .unwrap();
    check("parallel_bgzf", out);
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
