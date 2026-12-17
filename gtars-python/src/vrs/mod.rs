//! Python bindings for `gtars-vrs`.
//!
//! Top-level free functions live in `funcs.rs`; the HGVS submodule lives in
//! `hgvs.rs` and is registered as `gtars.vrs.hgvs` from `lib.rs`.

use gtars_vrs::SkippedLines;
use pyo3::prelude::*;

pub mod funcs;
pub mod hgvs;

/// Parse a Python `vrs_version` argument ("1.0" to "1.3", "2.0" or "2.1").
pub(crate) fn parse_vrs_version(s: &str) -> PyResult<gtars_vrs::VrsVersion> {
    s.parse().map_err(pyo3::exceptions::PyValueError::new_err)
}

/// Give one Python warning with the number of VCF lines skipped for each reason,
/// or none if nothing was skipped.
pub(crate) fn warn_skipped(py: Python<'_>, skipped: &SkippedLines) -> PyResult<()> {
    if skipped.total() == 0 {
        return Ok(());
    }
    let category = py.get_type::<pyo3::exceptions::PyUserWarning>();
    let message = std::ffi::CString::new(skipped.to_string())?;
    PyErr::warn(py, &category, &message, 1)
}

#[pymodule]
pub fn vrs(_py: Python, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(funcs::vrs_digest, m)?)?;
    m.add_function(wrap_pyfunction!(funcs::vrs_id, m)?)?;
    m.add_function(wrap_pyfunction!(funcs::normalize_allele, m)?)?;
    m.add_function(wrap_pyfunction!(funcs::location_digest, m)?)?;
    Ok(())
}
