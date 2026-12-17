//! Free functions exposed at the `gtars.vrs` top level.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use gtars_vrs::digest::{allele_digest, allele_identifier, sequence_location_digest};
use gtars_vrs::models::{Allele, AlleleState, SequenceLocation, SequenceReference, VrsVersion};
use gtars_vrs::normalize::normalize;

/// `allele` in uppercase, refused if vrs-python would refuse it: a sequence holds
/// only letters, `*` and `-`. That rules out `<DEL>`, `.` and breakends.
fn check_allele(allele: &str) -> PyResult<String> {
    let upper = allele.to_ascii_uppercase();
    if upper
        .bytes()
        .all(|b| b.is_ascii_uppercase() || b == b'*' || b == b'-')
    {
        Ok(upper)
    } else {
        Err(PyValueError::new_err(format!(
            "allele {allele:?} is not a sequence: only letters, \"*\" and \"-\" are allowed"
        )))
    }
}

/// Build a SequenceLocation, refusing a `seq_digest` that is not a full refget
/// accession. The accession is hashed as text, so a digest without its `SQ.`
/// prefix would give a well-formed identifier that is wrong.
fn build_location(seq_digest: &str, start: u64, end: u64) -> PyResult<SequenceLocation> {
    let is_accession = seq_digest.strip_prefix("SQ.").is_some_and(|digest| {
        digest.len() == 32
            && digest
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
    });
    if !is_accession {
        return Err(PyValueError::new_err(format!(
            "seq_digest must be \"SQ.\" followed by 32 base64url characters, such as \
             \"SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl\"; got {seq_digest:?}"
        )));
    }
    if start > end {
        return Err(PyValueError::new_err(format!(
            "start {start} is after end {end}"
        )));
    }
    Ok(SequenceLocation {
        sequence_reference: SequenceReference {
            refget_accession: seq_digest.to_string(),
        },
        start,
        end,
    })
}

/// Build an Allele from the values `normalize_allele` returns.
fn build_allele(
    seq_digest: &str,
    start: u64,
    end: u64,
    alt: &str,
    repeat_subunit_length: Option<u64>,
) -> PyResult<Allele> {
    let alt = check_allele(alt)?;
    Ok(Allele {
        location: build_location(seq_digest, start, end)?,
        state: match repeat_subunit_length {
            Some(repeat_subunit_length) => AlleleState::ReferenceLengthExpression {
                length: alt.len() as u64,
                repeat_subunit_length,
                sequence: None,
            },
            None => AlleleState::LiteralSequenceExpression { sequence: alt },
        },
    })
}

/// Compute the VRS digest for a single allele (without "ga4gh:VA." prefix).
///
/// Takes the same arguments as `vrs_id`.
#[pyfunction]
#[pyo3(signature = (seq_digest, start, end, alt, repeat_subunit_length))]
pub fn vrs_digest(
    seq_digest: &str,
    start: u64,
    end: u64,
    alt: &str,
    repeat_subunit_length: Option<u64>,
) -> PyResult<String> {
    Ok(allele_digest(&build_allele(
        seq_digest,
        start,
        end,
        alt,
        repeat_subunit_length,
    )?))
}

/// Compute the full VRS 2.x identifier for a single allele ("ga4gh:VA.<digest>").
///
/// Pass what `normalize_allele` returns:
///
///     n = normalize_allele(sequence, start, ref, alt)
///     vrs_id(seq_digest, n["start"], n["end"], n["allele"], n["repeat_subunit_length"])
///
/// `seq_digest` is the sequence's full refget accession: "SQ." followed by its
/// 32-character sha512t24u digest. Most other gtars calls return the digest
/// alone, so add the prefix: `f"SQ.{metadata.sha512t24u}"`. Anything else
/// raises ValueError.
///
/// `repeat_subunit_length` has no default because leaving it out would give a
/// wrong identifier for deletions and repeat insertions. `None` means the
/// allele's state is a LiteralSequenceExpression.
///
/// `alt` is read as uppercase. ValueError is raised for an `alt` that is not a
/// sequence (`<DEL>`, `.`, a breakend) and for a `start` after `end`.
#[pyfunction]
#[pyo3(signature = (seq_digest, start, end, alt, repeat_subunit_length))]
pub fn vrs_id(
    seq_digest: &str,
    start: u64,
    end: u64,
    alt: &str,
    repeat_subunit_length: Option<u64>,
) -> PyResult<String> {
    Ok(allele_identifier(&build_allele(
        seq_digest,
        start,
        end,
        alt,
        repeat_subunit_length,
    )?))
}

/// Normalize an allele against a reference sequence.
///
/// Returns a dict with `start`, `end`, `allele` (the alternate sequence over
/// that interval), and `repeat_subunit_length`: an int if VRS writes the allele
/// as a ReferenceLengthExpression, None if as a LiteralSequenceExpression.
///
/// The sequence and alleles are read as uppercase, so a soft-masked sequence
/// gives the same result, and `allele` is uppercase. ValueError is raised for an
/// allele that is not a sequence (`<DEL>`, `.`, a breakend), and for a
/// `ref_allele` that is not what the sequence has at `start`.
///
/// `vrs_version` is "2.0" (the default) or "2.1". They differ only in the
/// `repeat_subunit_length` of some insertions into repeats. VRS 1.x is refused,
/// because `vrs_id` computes VRS 2.x identifiers: for 1.x, use
/// `RefgetStore.compute_vrs_ids` or `hgvs_to_vrs_id`.
#[pyfunction]
#[pyo3(signature = (sequence, start, ref_allele, alt_allele, vrs_version = "2.0"))]
pub fn normalize_allele<'py>(
    py: Python<'py>,
    sequence: &str,
    start: u64,
    ref_allele: &str,
    alt_allele: &str,
    vrs_version: &str,
) -> PyResult<Bound<'py, PyDict>> {
    let version = super::parse_vrs_version(vrs_version)?;
    if matches!(version, VrsVersion::V1_0 | VrsVersion::V1_3) {
        return Err(PyValueError::new_err(
            "normalize_allele and vrs_id support VRS 2.x only; for VRS 1.x IDs use \
             RefgetStore.compute_vrs_ids or hgvs_to_vrs_id",
        ));
    }
    let result = normalize(
        sequence.as_bytes(),
        start,
        check_allele(ref_allele)?.as_bytes(),
        check_allele(alt_allele)?.as_bytes(),
    )
    .map_err(|e| PyValueError::new_err(format!("{}", e)))?;
    let repeat_subunit_length = result.repeat_subunit_length(version);
    let dict = PyDict::new(py);
    dict.set_item("start", result.start)?;
    dict.set_item("end", result.end)?;
    dict.set_item(
        "allele",
        String::from_utf8(result.allele).map_err(|e| {
            PyValueError::new_err(format!("Invalid UTF-8 in allele: {}", e))
        })?,
    )?;
    dict.set_item("repeat_subunit_length", repeat_subunit_length)?;
    Ok(dict)
}

/// Compute the VRS SequenceLocation digest.
///
/// `seq_digest` is the sequence's full refget accession, as for `vrs_id`, and a
/// `start` after `end` raises ValueError.
#[pyfunction]
#[pyo3(signature = (seq_digest, start, end))]
pub fn location_digest(seq_digest: &str, start: u64, end: u64) -> PyResult<String> {
    Ok(sequence_location_digest(&build_location(
        seq_digest, start, end,
    )?))
}
