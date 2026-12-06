//! Python bindings for the rgvcf encoder (`gtars.rgvcf`).

use std::path::Path;

use pyo3::prelude::*;
use pyo3::types::PyDict;

use gtars_refget::store::RefgetStore;
use gtars_vrs::rgvcf_input::encode_vcf_with_store;

/// Encode a position-sorted VCF (plain, gzip or BGZF) to an rgvcf file.
///
/// `store_path` is a local RefgetStore directory. `collection` is the digest
/// of the sequence collection to anchor to; the store's first collection is
/// used when it is omitted. Returns the encoder's counts as a dict.
#[pyfunction]
#[pyo3(signature = (vcf, store_path, out, collection=None))]
pub fn encode_vcf<'py>(
    py: Python<'py>,
    vcf: &str,
    store_path: &str,
    out: &str,
    collection: Option<&str>,
) -> PyResult<Bound<'py, PyDict>> {
    let stats = py.detach(|| -> anyhow::Result<_> {
        let mut store = RefgetStore::open_local(store_path)?;
        encode_vcf_with_store(&mut store, collection, Path::new(vcf), Path::new(out))
    })?;
    let dict = PyDict::new(py);
    for (name, value) in stats.fields() {
        dict.set_item(name, value)?;
    }
    Ok(dict)
}

#[pymodule]
pub fn rgvcf(_py: Python, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(encode_vcf, m)?)?;
    Ok(())
}
