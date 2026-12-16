//! Free functions exposed at the `gtars.vrs` top level.

use pyo3::prelude::*;
use pyo3::types::PyDict;

use gtars_vrs::digest::{allele_digest, allele_identifier, sequence_location_digest};
use gtars_vrs::models::{Allele, AlleleState, SequenceLocation, SequenceReference, VrsVersion};
use gtars_vrs::normalize::normalize;

/// Build an Allele from the values `normalize_allele` returns.
fn build_allele(
    seq_digest: &str,
    start: u64,
    end: u64,
    alt: &str,
    repeat_subunit_length: Option<u64>,
) -> Allele {
    Allele {
        location: SequenceLocation {
            sequence_reference: SequenceReference {
                refget_accession: seq_digest.to_string(),
            },
            start,
            end,
        },
        state: match repeat_subunit_length {
            Some(repeat_subunit_length) => AlleleState::ReferenceLengthExpression {
                length: alt.len() as u64,
                repeat_subunit_length,
                sequence: None,
            },
            None => AlleleState::LiteralSequenceExpression {
                sequence: alt.to_string(),
            },
        },
    }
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
    )))
}

/// Compute the full VRS 2.x identifier for a single allele ("ga4gh:VA.<digest>").
///
/// Pass what `normalize_allele` returns:
///
///     n = normalize_allele(sequence, start, ref, alt)
///     vrs_id(seq_digest, n["start"], n["end"], n["allele"], n["repeat_subunit_length"])
///
/// `repeat_subunit_length` has no default because leaving it out would give a
/// wrong identifier for deletions and repeat insertions. `None` means the
/// allele's state is a LiteralSequenceExpression.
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
    )))
}

/// Normalize an allele against a reference sequence.
///
/// Returns a dict with `start`, `end`, `allele` (the alternate sequence over
/// that interval), and `repeat_subunit_length`: an int if VRS writes the allele
/// as a ReferenceLengthExpression, None if as a LiteralSequenceExpression.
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
        return Err(pyo3::exceptions::PyValueError::new_err(
            "normalize_allele and vrs_id support VRS 2.x only; for VRS 1.x IDs use \
             RefgetStore.compute_vrs_ids or hgvs_to_vrs_id",
        ));
    }
    let result = normalize(
        sequence.as_bytes(),
        start,
        ref_allele.as_bytes(),
        alt_allele.as_bytes(),
    )
    .map_err(|e| pyo3::exceptions::PyValueError::new_err(format!("{}", e)))?;
    let repeat_subunit_length = result.repeat_subunit_length(version);
    let dict = PyDict::new(py);
    dict.set_item("start", result.start)?;
    dict.set_item("end", result.end)?;
    dict.set_item(
        "allele",
        String::from_utf8(result.allele).map_err(|e| {
            pyo3::exceptions::PyValueError::new_err(format!("Invalid UTF-8 in allele: {}", e))
        })?,
    )?;
    dict.set_item("repeat_subunit_length", repeat_subunit_length)?;
    Ok(dict)
}

/// Compute the VRS SequenceLocation digest.
#[pyfunction]
#[pyo3(signature = (seq_digest, start, end))]
pub fn location_digest(seq_digest: &str, start: u64, end: u64) -> PyResult<String> {
    let loc = SequenceLocation {
        sequence_reference: SequenceReference {
            refget_accession: seq_digest.to_string(),
        },
        start,
        end,
    };
    Ok(sequence_location_digest(&loc))
}
