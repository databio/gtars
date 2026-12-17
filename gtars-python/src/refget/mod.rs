// This mode provides Python bindings to the `refget rust module of gtars.
// It will allow computing ga4gh digests, creating sequence store objects,
// and sequence collection objects from Python.

use std::io::Read;
use std::path::PathBuf;
use std::sync::{Mutex, MutexGuard, TryLockError};

use pyo3::exceptions::{PyIndexError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{IntoPyDict, PyBytes, PyDict, PyString, PyType};

use gtars_refget::collection::SequenceCollectionExt;
use gtars_refget::digest::{
    CollectionNameMatch, FaiMetadata, SeqColDigestLvl1, SequenceCollection,
    SequenceCollectionMetadata, SequenceMetadata, SequenceNameMatch, SequenceRecord,
};
use gtars_refget::digest::{md5, sha512t24u, strip_sq_prefix, AlphabetType};
use gtars_refget::fasta::FaiRecord;
use gtars_refget::store::{CacheReport, CompactOptions, ExportOptions, ExportSelection, ExportSummary, FastaImportOptions, ImportReport, LabelError, LabelTemplate, Layout, Molecule, ReadonlyRefgetStore, RefgetStore, StorageMode, SyncStrategy, VerifyFailure, VerifyOptions, VerifyReport};
use gtars_refget::{expand_fasta_inputs, FastaInputs};
// use gtars::refget::store::RetrievedSequence; // This is the Rust-native struct

fn name_match_to_python(py: Python<'_>, result: &CollectionNameMatch) -> PyResult<Py<PyAny>> {
    fn groups(py: Python<'_>, values: &[SequenceNameMatch]) -> PyResult<Vec<Py<PyAny>>> {
        values
            .iter()
            .map(|value| {
                let item = pyo3::types::PyDict::new(py);
                item.set_item("digest", &value.digest)?;
                item.set_item("length", value.length)?;
                item.set_item("names_a", &value.names_a)?;
                item.set_item("names_b", &value.names_b)?;
                Ok(item.into())
            })
            .collect()
    }

    let dict = pyo3::types::PyDict::new(py);
    dict.set_item("collection_a", &result.collection_a)?;
    dict.set_item("collection_b", &result.collection_b)?;
    dict.set_item("matches", groups(py, &result.matches)?)?;
    dict.set_item("a_only", groups(py, &result.a_only)?)?;
    dict.set_item("b_only", groups(py, &result.b_only)?)?;
    Ok(dict.into())
}

/// Compute the GA4GH SHA-512/24u digest for a sequence.
///
/// Accepts either a string or bytes and returns the truncated SHA-512 digest
/// as a 32-character base64url string.
#[pyfunction]
pub fn sha512t24u_digest(readable: &Bound<'_, PyAny>) -> PyResult<String> {
    let py = readable.py();
    if let Ok(s) = readable.cast::<PyString>() {
        let encoded = s.encode_utf8()?;
        let data = encoded.as_bytes();
        Ok(detach_if_large(py, data.len(), || sha512t24u(data)))
    } else if let Ok(b) = readable.cast::<PyBytes>() {
        let data = b.as_bytes();
        Ok(detach_if_large(py, data.len(), || sha512t24u(data)))
    } else {
        Err(PyTypeError::new_err("Expected str or bytes"))
    }
}

/// Compute the MD5 digest for a sequence.
///
/// Accepts either a string or bytes and returns the MD5 hash as a 32-character
/// hexadecimal string. Supported for backward compatibility with legacy systems.
#[pyfunction]
pub fn md5_digest(readable: &Bound<'_, PyAny>) -> PyResult<String> {
    let py = readable.py();
    if let Ok(s) = readable.cast::<PyString>() {
        let encoded = s.encode_utf8()?;
        let data = encoded.as_bytes();
        Ok(detach_if_large(py, data.len(), || md5(data)))
    } else if let Ok(b) = readable.cast::<PyBytes>() {
        let data = b.as_bytes();
        Ok(detach_if_large(py, data.len(), || md5(data)))
    } else {
        Err(PyTypeError::new_err("Expected str or bytes"))
    }
}

/// Compare two level-2 sequence collections given as dicts.
///
/// No store or digest is needed. Returns the seqcol spec comparison dict
/// (digests, attributes, array_elements); `digests.a`/`digests.b` echo
/// `digest_a`/`digest_b` (None when not given).
#[pyfunction]
#[pyo3(signature = (a, b, digest_a=None, digest_b=None))]
pub fn compare_seqcols(
    py: Python<'_>,
    a: &Bound<'_, PyDict>,
    b: &Bound<'_, PyDict>,
    digest_a: Option<String>,
    digest_b: Option<String>,
) -> PyResult<Py<PyAny>> {
    let json = py.import("json")?;
    let to_value = |d: &Bound<'_, PyDict>| -> PyResult<serde_json::Value> {
        let text: String = json.call_method1("dumps", (d,))?.extract()?;
        serde_json::from_str(&text).map_err(|e| PyValueError::new_err(e.to_string()))
    };
    let comparison =
        gtars_refget::compare_level2_json(&to_value(a)?, &to_value(b)?, digest_a, digest_b)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let text =
        serde_json::to_string(&comparison).map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(json.call_method1("loads", (text,))?.unbind())
}

/// Read a FASTA file and compute GA4GH digests for all sequences.
///
/// Returns a SequenceCollection with computed sequence-level and collection-level
/// digests following the GA4GH refget specification.
#[pyfunction]
pub fn digest_fasta(py: Python<'_>, fasta: &Bound<'_, PyAny>) -> PyResult<PySequenceCollection> {
    let fasta = fasta.to_string();
    match py.detach(|| gtars_refget::fasta::digest_fasta(&fasta)) {
        Ok(sequence_collection) => Ok(PySequenceCollection::from(sequence_collection)),
        Err(e) => Err(PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
            "Error processing FASTA file: {}",
            e
        ))),
    }
}

/// Compute FASTA index (FAI) metadata for all sequences in a FASTA file.
///
/// Returns a list of FAI records compatible with samtools faidx format.
/// Only works with uncompressed FASTA files.
#[pyfunction]
pub fn compute_fai(py: Python<'_>, fasta: &Bound<'_, PyAny>) -> PyResult<Vec<PyFaiRecord>> {
    let fasta = fasta.to_string();
    match py.detach(|| gtars_refget::fasta::compute_fai(&fasta)) {
        Ok(fai_records) => Ok(fai_records.into_iter().map(PyFaiRecord::from).collect()),
        Err(e) => Err(PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
            "Error computing FAI: {}",
            e
        ))),
    }
}

/// Load a FASTA file with sequence data into a SequenceCollection.
///
/// Unlike digest_fasta(), this loads the actual sequence data into memory,
/// not just metadata and digests.
#[pyfunction]
pub fn load_fasta(py: Python<'_>, fasta: &Bound<'_, PyAny>) -> PyResult<PySequenceCollection> {
    let fasta = fasta.to_string();
    match py.detach(|| gtars_refget::fasta::load_fasta(&fasta)) {
        Ok(sequence_collection) => Ok(PySequenceCollection::from(sequence_collection)),
        Err(e) => Err(PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
            "Error loading FASTA file: {}",
            e
        ))),
    }
}

/// Create a SequenceRecord from raw data, computing all metadata.
///
/// This is the sequence-level parallel to `digest_fasta()` for collections.
/// It computes the GA4GH sha512t24u digest, MD5 digest, detects the alphabet,
/// and returns a SequenceRecord with the computed metadata and original data.
///
/// Args:
///     data: The raw sequence bytes (e.g., b"ACGTACGT")
///     name: Optional sequence name (e.g., "chr1"). Defaults to "" if not provided.
///     description: Optional description text
///
/// Returns:
///     A SequenceRecord with computed metadata and the original data (uppercased)
///
/// Example:
///     >>> from gtars.refget import digest_sequence
///     >>> seq = digest_sequence(b"ACGTACGT")
///     >>> seq = digest_sequence(b"ACGT", name="chr1")
#[pyfunction]
#[pyo3(signature = (data, name=None, description=None))]
pub fn digest_sequence(
    py: Python<'_>,
    data: &[u8],
    name: Option<&str>,
    description: Option<&str>,
) -> PySequenceRecord {
    let name = name.unwrap_or("");
    let seq_record = detach_if_large(py, data.len(), || match description {
        Some(desc) => {
            gtars_refget::digest::digest_sequence_with_description(name, Some(desc), data)
        }
        None => gtars_refget::digest::digest_sequence(name, data),
    });
    PySequenceRecord::from(seq_record)
}

/// Run `f` with the GIL released if the input is at least 64 KiB. For smaller
/// inputs, releasing and retaking the GIL costs more than it saves.
fn detach_if_large<T: Send>(py: Python<'_>, len: usize, f: impl FnOnce() -> T + Send) -> T {
    if len >= 64 * 1024 {
        py.detach(f)
    } else {
        f()
    }
}

/// The type of alphabet for a biological sequence.
///
/// Used to determine encoding strategy and validation rules.
///
/// Variants:
///     Dna2bit: Standard DNA (A, C, G, T only) - can use 2-bit encoding.
///     Dna3bit: DNA with A, C, G, T, N, R, Y, X - requires 3-bit encoding.
///     DnaIupac: Full IUPAC DNA/RNA alphabet with ambiguity codes (and U).
///     Protein: Amino acid sequences, including U, O, B, Z, J, X, *, -, .
///     Ascii: Generic ASCII text.
///     Unknown: Alphabet could not be determined.
#[pyclass(name = "AlphabetType", module = "gtars.refget")]
#[derive(Clone)]
pub enum PyAlphabetType {
    Dna2bit,
    Dna3bit,
    DnaIupac,
    Protein,
    Ascii,
    Unknown,
}

/// Metadata for a biological sequence.
///
/// Contains identifying information and computed digests for a sequence,
/// without the actual sequence data.
///
/// Attributes:
///     name (str): Sequence name (first word of FASTA header).
///     description (str | None): Description from FASTA header (text after first whitespace).
///     length (int): Length of the sequence in bases.
///     sha512t24u (str): GA4GH SHA-512/24u digest (32-char base64url).
///     md5 (str): MD5 digest (32-char hex string).
///     alphabet (AlphabetType): Detected alphabet type (DNA, protein, etc.).
///     fai (FaiMetadata | None): FASTA index metadata if available.
#[pyclass(name = "SequenceMetadata", module = "gtars.refget")]
#[derive(Clone)]
pub struct PySequenceMetadata {
    #[pyo3(get, set)]
    pub name: String,
    #[pyo3(get, set)]
    pub description: Option<String>,
    #[pyo3(get, set)]
    pub length: usize,
    #[pyo3(get, set)]
    pub sha512t24u: String,
    #[pyo3(get, set)]
    pub md5: String,
    #[pyo3(get, set)]
    pub alphabet: PyAlphabetType,
    #[pyo3(get, set)]
    pub fai: Option<PyFaiMetadata>,
}

/// FASTA index (FAI) metadata for a sequence.
///
/// Contains the information needed to quickly seek to a sequence
/// in a FASTA file, compatible with samtools faidx format.
///
/// Attributes:
///     offset (int): Byte offset of the first base in the FASTA file.
///     line_bases (int): Number of bases per line.
///     line_bytes (int): Number of bytes per line (including newline).
#[pyclass(name = "FaiMetadata", module = "gtars.refget")]
#[derive(Clone)]
pub struct PyFaiMetadata {
    #[pyo3(get, set)]
    pub offset: u64,
    #[pyo3(get, set)]
    pub line_bases: u32,
    #[pyo3(get, set)]
    pub line_bytes: u32,
}

/// A FASTA index record for a single sequence.
///
/// Represents one line of a .fai index file with sequence name,
/// length, and FAI metadata for random access.
///
/// Attributes:
///     name (str): Sequence name.
///     length (int): Sequence length in bases.
///     fai (FaiMetadata | None): FAI metadata (None for gzipped files).
#[pyclass(name = "FaiRecord", module = "gtars.refget")]
#[derive(Clone)]
pub struct PyFaiRecord {
    #[pyo3(get, set)]
    pub name: String,
    #[pyo3(get, set)]
    pub length: usize,
    #[pyo3(get, set)]
    pub fai: Option<PyFaiMetadata>,
}

/// A record representing a biological sequence with metadata and optional data.
///
/// SequenceRecord can be either a "stub" (metadata only) or "full" (metadata + data).
/// Stubs are used for lazy-loading where sequence data is fetched on demand.
///
/// Attributes:
///     metadata (SequenceMetadata): Sequence metadata (name, length, digests).
///     sequence (bytes | None): The letters of the sequence, one byte each, if
///         loaded. None for stubs. Never packed bytes, whatever the storage
///         mode of the store the record came from.
#[pyclass(name = "SequenceRecord", module = "gtars.refget")]
#[derive(Clone)]
pub struct PySequenceRecord {
    #[pyo3(get, set)]
    pub metadata: PySequenceMetadata,
    #[pyo3(get, set)]
    pub sequence: Option<Vec<u8>>,
}

/// Level 1 digests for a sequence collection.
///
/// These are intermediate digests computed over the arrays of sequence
/// properties, used in the GA4GH seqcol specification.
///
/// Attributes:
///     sequences_digest (str): Digest of the array of sequence digests.
///     names_digest (str): Digest of the array of sequence names.
///     lengths_digest (str): Digest of the array of sequence lengths.
#[pyclass(name = "SeqColDigestLvl1", module = "gtars.refget")]
#[derive(Clone)]
pub struct PySeqColDigestLvl1 {
    #[pyo3(get, set)]
    pub sequences_digest: String,
    #[pyo3(get, set)]
    pub names_digest: String,
    #[pyo3(get, set)]
    pub lengths_digest: String,
}

/// Metadata for a sequence collection.
///
/// Contains the collection digest and level 1 digests for names, sequences, and lengths.
/// This is a lightweight representation of a collection without the actual sequence list.
///
/// Attributes:
///     digest (str): The collection's SHA-512/24u digest.
///     n_sequences (int): Number of sequences in the collection.
///     names_digest (str): Level 1 digest of the names array.
///     sequences_digest (str): Level 1 digest of the sequences array.
///     lengths_digest (str): Level 1 digest of the lengths array.
#[pyclass(name = "SequenceCollectionMetadata", module = "gtars.refget")]
#[derive(Clone)]
pub struct PySequenceCollectionMetadata {
    #[pyo3(get, set)]
    pub digest: String,
    #[pyo3(get, set)]
    pub n_sequences: usize,
    #[pyo3(get, set)]
    pub names_digest: String,
    #[pyo3(get, set)]
    pub sequences_digest: String,
    #[pyo3(get, set)]
    pub lengths_digest: String,
    #[pyo3(get)]
    pub name_length_pairs_digest: Option<String>,
    #[pyo3(get)]
    pub sorted_name_length_pairs_digest: Option<String>,
    #[pyo3(get)]
    pub sorted_sequences_digest: Option<String>,
}

#[pymethods]
impl PySequenceCollectionMetadata {
    fn __repr__(&self) -> String {
        format!(
            "SequenceCollectionMetadata(digest='{}', n_sequences={})",
            self.digest, self.n_sequences
        )
    }

    fn __str__(&self) -> String {
        format!(
            "SequenceCollectionMetadata:\n  digest: {}\n  n_sequences: {}\n  names_digest: {}\n  sequences_digest: {}\n  lengths_digest: {}",
            self.digest, self.n_sequences, self.names_digest, self.sequences_digest, self.lengths_digest
        )
    }
}

impl From<SequenceCollectionMetadata> for PySequenceCollectionMetadata {
    fn from(value: SequenceCollectionMetadata) -> Self {
        PySequenceCollectionMetadata {
            digest: value.digest,
            n_sequences: value.n_sequences,
            names_digest: value.names_digest,
            sequences_digest: value.sequences_digest,
            lengths_digest: value.lengths_digest,
            name_length_pairs_digest: value.name_length_pairs_digest,
            sorted_name_length_pairs_digest: value.sorted_name_length_pairs_digest,
            sorted_sequences_digest: value.sorted_sequences_digest,
        }
    }
}

/// Result of importing one or more FASTA files.
///
/// These are genuine per-run counters describing what the import actually did,
/// unlike `RefgetStore.stats()`, which is a snapshot of current RAM residency.
///
/// `n_sequences_written + n_sequences_deduped` equals the total number of
/// sequence records seen across all *processed* files. Files short-circuited as
/// already-present collections (before their FASTA is ever opened) contribute
/// nothing to either counter.
///
/// Attributes:
///     collections (list[tuple[SequenceCollectionMetadata, bool]]): Per-file
///         results in expanded-input order; the bool is True if the collection
///         was newly added.
///     n_sequences_written (int): Sequences whose bytes were written this run
///         (genuinely new content).
///     n_sequences_deduped (int): Sequences already present by content digest,
///         so no bytes were written.
///     n_collections_new (int): Number of collections newly added this run.
#[pyclass(name = "ImportReport", module = "gtars.refget")]
#[derive(Clone)]
pub struct PyImportReport {
    #[pyo3(get)]
    pub collections: Vec<(PySequenceCollectionMetadata, bool)>,
    #[pyo3(get)]
    pub n_sequences_written: usize,
    #[pyo3(get)]
    pub n_sequences_deduped: usize,
    #[pyo3(get)]
    pub n_collections_new: usize,
}

#[pymethods]
impl PyImportReport {
    fn __repr__(&self) -> String {
        format!(
            "ImportReport(n_files={}, n_collections_new={}, n_sequences_written={}, n_sequences_deduped={})",
            self.collections.len(),
            self.n_collections_new,
            self.n_sequences_written,
            self.n_sequences_deduped
        )
    }

    /// Number of files processed (length of `collections`).
    fn __len__(&self) -> usize {
        self.collections.len()
    }
}

impl From<ImportReport> for PyImportReport {
    fn from(value: ImportReport) -> Self {
        PyImportReport {
            collections: value
                .collections
                .into_iter()
                .map(|(metadata, was_new)| {
                    (PySequenceCollectionMetadata::from(metadata), was_new)
                })
                .collect(),
            n_sequences_written: value.n_sequences_written,
            n_sequences_deduped: value.n_sequences_deduped,
            n_collections_new: value.n_collections_new,
        }
    }
}

/// Result of `RefgetStore.cache_sequences()`.
///
/// Attributes:
///     requested (int): Digests asked for, duplicates and unknown ones included.
///     distinct (int): Distinct sequences they resolved to.
///     already_cached (int): Of those, already on local disk before the call.
///     cached (int): Of those, downloaded by this call.
///     cached_bytes (int): Bytes written by this call.
///     failed (list[tuple[str, str]]): (digest, reason) for each digest that
///         was not found or not downloaded, sorted by digest.
#[pyclass(name = "CacheReport", module = "gtars.refget")]
#[derive(Clone)]
pub struct PyCacheReport {
    #[pyo3(get)]
    pub requested: usize,
    #[pyo3(get)]
    pub distinct: usize,
    #[pyo3(get)]
    pub already_cached: usize,
    #[pyo3(get)]
    pub cached: usize,
    #[pyo3(get)]
    pub cached_bytes: u64,
    #[pyo3(get)]
    pub failed: Vec<(String, String)>,
}

#[pymethods]
impl PyCacheReport {
    fn __repr__(&self) -> String {
        format!(
            "CacheReport(requested={}, distinct={}, already_cached={}, cached={}, cached_bytes={}, failed={})",
            self.requested,
            self.distinct,
            self.already_cached,
            self.cached,
            self.cached_bytes,
            self.failed.len()
        )
    }

    /// True when every requested digest is now on local disk.
    fn is_ok(&self) -> bool {
        self.failed.is_empty()
    }
}

impl From<CacheReport> for PyCacheReport {
    fn from(r: CacheReport) -> Self {
        PyCacheReport {
            requested: r.requested,
            distinct: r.distinct,
            already_cached: r.already_cached,
            cached: r.cached,
            cached_bytes: r.cached_bytes,
            failed: r.failed.into_iter().map(|f| (f.digest, f.reason)).collect(),
        }
    }
}

/// One sequence that failed `RefgetStore.verify()` / `ReadonlyRefgetStore.verify()`.
///
/// Attributes:
///     digest (str): Stored sha512t24u digest of the sequence.
///     name (str): Sequence name.
///     alphabet (AlphabetType): Detected alphabet.
///     length (int): Stored sequence length in bases.
///     kind (str): One of "digest_mismatch", "md5_mismatch", "length_mismatch",
///         "read_error". Precedence when a sequence has multiple problems:
///         read_error > length_mismatch > digest_mismatch > md5_mismatch (only
///         one failure is ever reported per sequence).
///     bases_read (int): Number of bytes actually streamed/hashed before the
///         check stopped.
///     computed_sha512t24u (str | None): Recomputed digest. None only for a
///         "read_error" where zero bytes were read.
///     stored_md5 (str): The md5 recorded in the store (may be empty).
///     computed_md5 (str | None): Recomputed md5. None when md5 was not
///         checked, or for a "read_error".
///     error (str | None): The underlying I/O error, set for "read_error".
#[pyclass(name = "VerifyFailure", module = "gtars.refget")]
#[derive(Clone)]
pub struct PyVerifyFailure {
    #[pyo3(get)]
    pub digest: String,
    #[pyo3(get)]
    pub name: String,
    #[pyo3(get)]
    pub alphabet: PyAlphabetType,
    #[pyo3(get)]
    pub length: usize,
    #[pyo3(get)]
    pub kind: String,
    #[pyo3(get)]
    pub bases_read: u64,
    #[pyo3(get)]
    pub computed_sha512t24u: Option<String>,
    #[pyo3(get)]
    pub stored_md5: String,
    #[pyo3(get)]
    pub computed_md5: Option<String>,
    #[pyo3(get)]
    pub error: Option<String>,
}

#[pymethods]
impl PyVerifyFailure {
    fn __repr__(&self) -> String {
        format!(
            "VerifyFailure(digest='{}', name='{}', kind='{}')",
            self.digest, self.name, self.kind
        )
    }
}

impl From<VerifyFailure> for PyVerifyFailure {
    fn from(value: VerifyFailure) -> Self {
        PyVerifyFailure {
            digest: value.digest,
            name: value.name,
            alphabet: PyAlphabetType::from(value.alphabet),
            length: value.length,
            kind: value.kind.as_str().to_string(),
            bases_read: value.bases_read,
            computed_sha512t24u: value.computed_sha512t24u,
            stored_md5: value.stored_md5,
            computed_md5: value.computed_md5,
            error: value.error,
        }
    }
}

/// Result of `RefgetStore.verify()` / `ReadonlyRefgetStore.verify()`.
///
/// Attributes:
///     n_checked (int): Number of sequences verified.
///     n_ok (int): Number that verified clean.
///     n_failed (int): Number that failed (equal to len(failures)).
///     by_alphabet (dict[str, tuple[int, int]]): Per-alphabet (checked,
///         failed) counts, keyed by the alphabet's string form (e.g.
///         "dna2bit", "dnaio", "protein", "ASCII").
///     failures (list[VerifyFailure]): One entry per failing sequence,
///         sorted by digest.
#[pyclass(name = "VerifyReport", module = "gtars.refget")]
#[derive(Clone)]
pub struct PyVerifyReport {
    #[pyo3(get)]
    pub n_checked: usize,
    #[pyo3(get)]
    pub n_ok: usize,
    #[pyo3(get)]
    pub n_failed: usize,
    #[pyo3(get)]
    pub by_alphabet: std::collections::HashMap<String, (usize, usize)>,
    #[pyo3(get)]
    pub failures: Vec<PyVerifyFailure>,
}

#[pymethods]
impl PyVerifyReport {
    /// True when no sequence failed verification.
    #[getter]
    fn ok(&self) -> bool {
        self.n_failed == 0
    }

    /// Convert to a plain (JSON-serializable) dict.
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Py<PyAny>> {
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("n_checked", self.n_checked)?;
        dict.set_item("n_ok", self.n_ok)?;
        dict.set_item("n_failed", self.n_failed)?;
        let by_alphabet = pyo3::types::PyDict::new(py);
        for (k, (checked, failed)) in &self.by_alphabet {
            by_alphabet.set_item(k, (checked, failed))?;
        }
        dict.set_item("by_alphabet", by_alphabet)?;
        let failures: Vec<Py<PyAny>> = self
            .failures
            .iter()
            .map(|f| -> PyResult<Py<PyAny>> {
                let d = pyo3::types::PyDict::new(py);
                d.set_item("digest", &f.digest)?;
                d.set_item("name", &f.name)?;
                d.set_item("length", f.length)?;
                d.set_item("kind", &f.kind)?;
                d.set_item("bases_read", f.bases_read)?;
                d.set_item("computed_sha512t24u", &f.computed_sha512t24u)?;
                d.set_item("stored_md5", &f.stored_md5)?;
                d.set_item("computed_md5", &f.computed_md5)?;
                d.set_item("error", &f.error)?;
                Ok(d.into())
            })
            .collect::<PyResult<_>>()?;
        dict.set_item("failures", failures)?;
        Ok(dict.into())
    }

    fn __repr__(&self) -> String {
        format!(
            "VerifyReport(n_checked={}, n_ok={}, n_failed={})",
            self.n_checked, self.n_ok, self.n_failed
        )
    }

    /// Number of failing sequences.
    fn __len__(&self) -> usize {
        self.n_failed
    }

    /// True when no sequence failed verification (same as `.ok`).
    fn __bool__(&self) -> bool {
        self.n_failed == 0
    }
}

impl From<VerifyReport> for PyVerifyReport {
    fn from(value: VerifyReport) -> Self {
        PyVerifyReport {
            n_checked: value.n_checked,
            n_ok: value.n_ok,
            n_failed: value.n_failed,
            by_alphabet: value
                .by_alphabet
                .into_iter()
                .map(|(k, v)| (k, (v.checked, v.failed)))
                .collect(),
            failures: value
                .failures
                .into_iter()
                .map(PyVerifyFailure::from)
                .collect(),
        }
    }
}

/// A collection of biological sequences (e.g., a genome assembly).
///
/// SequenceCollection represents a set of sequences with collection-level
/// digests following the GA4GH seqcol specification. Supports iteration
/// and indexing.
///
/// Attributes:
///     sequences (list[SequenceRecord]): List of sequence records.
///     digest (str): Collection-level SHA-512/24u digest (Level 2).
///     lvl1 (SeqColDigestLvl1): Level 1 digests for names, lengths, sequences.
///     file_path (str | None): Source file path if loaded from FASTA.
///
/// Examples:
///     Iterate over sequences::
///
///         for seq in collection:
///             print(f"{seq.metadata.name}: {seq.metadata.length} bp")
///
///     Access by index::
///
///         first_seq = collection[0]
///         last_seq = collection[-1]
#[derive(Clone)]
#[pyclass(name = "SequenceCollection", module = "gtars.refget")]
pub struct PySequenceCollection {
    #[pyo3(get, set)]
    pub sequences: Vec<PySequenceRecord>,
    #[pyo3(get, set)]
    pub digest: String,
    #[pyo3(get, set)]
    pub lvl1: PySeqColDigestLvl1,
    #[pyo3(get, set)]
    pub file_path: Option<String>,
}

/// A retrieved sequence segment with its genomic coordinates.
///
/// Returned by methods that extract subsequences from specific regions,
/// such as substrings_from_regions().
///
/// Attributes:
///     sequence (str): The extracted sequence string.
///     chrom_name (str): Chromosome/sequence name (e.g., "chr1").
///     start (int): Start position (0-based, inclusive).
///     end (int): End position (0-based, exclusive).
#[pyclass(name = "RetrievedSequence", module = "gtars.refget")]
#[derive(Debug, Clone, PartialEq)]
pub struct PyRetrievedSequence {
    #[pyo3(get, set)]
    pub sequence: String,
    #[pyo3(get, set)]
    pub chrom_name: String,
    #[pyo3(get, set)]
    pub start: u32,
    #[pyo3(get, set)]
    pub end: u32,
}

// This `From` implementation converts the Rust-native `RetrievedSequence`
// into the Python-exposed `PyRetrievedSequence`.
impl From<gtars_refget::store::RetrievedSequence> for PyRetrievedSequence {
    fn from(value: gtars_refget::store::RetrievedSequence) -> Self {
        PyRetrievedSequence {
            sequence: value.sequence,
            chrom_name: value.chrom_name,
            start: value.start,
            end: value.end,
        }
    }
}

#[pymethods]
impl PyRetrievedSequence {
    #[new]
    fn new(sequence: String, chrom_name: String, start: u32, end: u32) -> Self {
        PyRetrievedSequence {
            sequence,
            chrom_name,
            start,
            end,
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "RetrievedSequence(chrom_name='{}', start={}, end={}, sequence='{}')",
            self.chrom_name, self.start, self.end, self.sequence
        )
    }

    fn __str__(&self) -> String {
        format!(
            "{}|{}-{}: {}",
            self.chrom_name, self.start, self.end, self.sequence
        )
    }
}

#[pymethods]
impl PyAlphabetType {
    fn __str__(&self) -> String {
        match self {
            PyAlphabetType::Dna2bit => "dna2bit".to_string(),
            PyAlphabetType::Dna3bit => "dna3bit".to_string(),
            PyAlphabetType::DnaIupac => "dnaio".to_string(),
            PyAlphabetType::Protein => "protein".to_string(),
            PyAlphabetType::Ascii => "ASCII".to_string(),
            PyAlphabetType::Unknown => "Unknown".to_string(),
        }
    }
}

#[pymethods]
impl PySequenceMetadata {
    fn __repr__(&self) -> String {
        format!(
            "SequenceMetadata(name='{}', length={}, sha512t24u='{}', md5='{}', alphabet={})",
            self.name,
            self.length,
            self.sha512t24u,
            self.md5,
            self.alphabet.__str__()
        )
    }

    fn __str__(&self) -> PyResult<String> {
        Ok(format!(
            "SequenceMetadata for sequence {}\n  length: {}\n  sha512t24u: {}\n  md5: {}\n  alphabet: {}",
            self.name, self.length, self.sha512t24u, self.md5, self.alphabet.__str__()
        ))
    }
}

#[pymethods]
impl PyFaiMetadata {
    fn __repr__(&self) -> String {
        format!(
            "<FaiMetadata offset={} line_bases={} line_bytes={}>",
            self.offset, self.line_bases, self.line_bytes
        )
    }

    fn __str__(&self) -> String {
        format!(
            "FaiMetadata:\n  offset: {}\n  line_bases: {}\n  line_bytes: {}",
            self.offset, self.line_bases, self.line_bytes
        )
    }
}

#[pymethods]
impl PyFaiRecord {
    fn __repr__(&self) -> String {
        format!("<FaiRecord name='{}' length={}>", self.name, self.length)
    }

    fn __str__(&self) -> String {
        let fai_str = if let Some(ref fai) = self.fai {
            format!(
                "\n  FAI offset: {}\n  FAI line_bases: {}\n  FAI line_bytes: {}",
                fai.offset, fai.line_bases, fai.line_bytes
            )
        } else {
            "\n  FAI: None (gzipped file)".to_string()
        };
        format!(
            "FaiRecord:\n  name: {}\n  length: {}{}",
            self.name, self.length, fai_str
        )
    }
}

#[pymethods]
impl PySequenceRecord {
    fn __repr__(&self) -> String {
        format!(
            "SequenceRecord(name='{}', length={}, sha512t24u='{}', is_loaded={})",
            self.metadata.name,
            self.metadata.length,
            self.metadata.sha512t24u,
            self.sequence.is_some()
        )
    }

    fn __str__(&self) -> String {
        format!("SequenceRecord for {}", self.metadata.name)
    }

    /// Whether sequence data is loaded (true) or just metadata (false).
    #[getter]
    fn is_loaded(&self) -> bool {
        self.sequence.is_some()
    }

    /// The letters of the sequence as a string.
    ///
    /// Returns:
    ///     Optional[str]: The sequence if data is loaded, None otherwise.
    ///
    /// Example:
    ///     >>> record = store.get_sequence_by_name(digest, "chr1")
    ///     >>> sequence = record.decode()
    ///     >>> if sequence:
    ///     ...     print(f"First 50 bases: {sequence[:50]}")
    pub fn decode(&self) -> Option<String> {
        String::from_utf8(self.sequence.clone()?).ok()
    }
}

#[pymethods]
impl PySeqColDigestLvl1 {
    fn __repr__(&self) -> String {
        format!(
            "SeqColDigestLvl1(sequences='{}', names='{}', lengths='{}')",
            self.sequences_digest, self.names_digest, self.lengths_digest
        )
    }

    fn __str__(&self) -> String {
        format!(
            "SeqColDigestLvl1:\n  sequences_digest: {}\n  names_digest: {}\n  lengths_digest: {}",
            self.sequences_digest, self.names_digest, self.lengths_digest
        )
    }
}

#[pymethods]
impl PySequenceCollection {
    fn __repr__(&self) -> String {
        format!(
            "SequenceCollection(n_sequences={}, digest='{}')",
            self.sequences.len(),
            self.digest
        )
    }

    fn __str__(&self) -> String {
        format!(
            "SequenceCollection with {} sequences, digest: {}",
            self.sequences.len(),
            self.digest
        )
    }
    fn __len__(&self) -> PyResult<usize> {
        Ok(self.sequences.len())
    }
    fn __getitem__(&self, idx: isize) -> PyResult<PySequenceRecord> {
        let len = self.sequences.len() as isize;

        // Handle negative indexing like Python lists do
        let index = if idx < 0 { len + idx } else { idx };

        if index >= 0 && (index as usize) < self.sequences.len() {
            // Convert the PySequenceRecord to a PyObject before returning
            let record = self.sequences[index as usize].clone();
            Ok(record)
        } else {
            Err(PyIndexError::new_err(
                "SequenceCollection index out of range",
            ))
        }
    }

    /// Write the collection to a FASTA file.
    ///
    /// Args:
    ///     file_path (str): Path to the output FASTA file
    ///     line_width (int, optional): Number of bases per line (default: 70)
    ///
    /// Raises:
    ///     IOError: If any sequence doesn't have data loaded
    ///
    /// Example:
    ///     >>> collection = load_fasta("genome.fa")
    ///     >>> collection.write_fasta("output.fa")
    ///     >>> collection.write_fasta("output.fa", line_width=60)
    fn write_fasta(&self, py: Python<'_>, file_path: &str, line_width: Option<usize>) -> PyResult<()> {
        let rust_collection = SequenceCollection::from(self.clone());
        py.detach(|| rust_collection.write_fasta(file_path, line_width))
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to write FASTA: {}",
                    e
                ))
            })
    }

    /// Write the collection to an RGSI file.
    ///
    /// The RGSI file is a TSV index containing collection-level digest headers
    /// and per-sequence metadata (name, length, alphabet, sha512t24u, md5, description).
    ///
    /// Args:
    ///     file_path (str): Path to the output .rgsi file
    ///
    /// Raises:
    ///     IOError: If the file cannot be written
    ///
    /// Example:
    ///     >>> collection = digest_fasta("genome.fa")
    ///     >>> collection.write_rgsi("genome.rgsi")
    fn write_rgsi(&self, py: Python<'_>, file_path: &str) -> PyResult<()> {
        let rust_collection = SequenceCollection::from(self.clone());
        py.detach(|| rust_collection.write_collection_rgsi(file_path))
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to write RGSI: {}",
                    e
                ))
            })
    }

    /// Get the collection metadata including all digests.
    ///
    /// Returns:
    ///     SequenceCollectionMetadata: Full metadata with digest, n_sequences,
    ///         and all level 1 digests (including ancillary digests).
    #[getter]
    fn metadata(&self) -> PySequenceCollectionMetadata {
        let mut rust_collection = SequenceCollection::from(self.clone());
        rust_collection
            .metadata
            .compute_ancillary_digests(&rust_collection.sequences);
        PySequenceCollectionMetadata::from(rust_collection.metadata)
    }

    /// Iterate over sequences in the collection.
    ///
    /// Allows Pythonic iteration: `for seq in collection:`
    ///
    /// Yields:
    ///     SequenceRecord: Each sequence record in the collection.
    ///
    /// Example:
    ///     >>> collection = digest_fasta("genome.fa")
    ///     >>> for seq in collection:
    ///     ...     print(f"{seq.metadata.name}: {seq.metadata.length} bp")
    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PySequenceCollectionIterator>> {
        let py = slf.py();
        Py::new(
            py,
            PySequenceCollectionIterator {
                iter: slf.sequences.clone().into_iter(),
            },
        )
    }
}

/// Iterator for SequenceCollection - simple wrapper around Vec iterator.
#[pyclass]
pub struct PySequenceCollectionIterator {
    iter: std::vec::IntoIter<PySequenceRecord>,
}

#[pymethods]
impl PySequenceCollectionIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(mut slf: PyRefMut<'_, Self>) -> Option<PySequenceRecord> {
        slf.iter.next()
    }
}

// Conversion from Rust AlphabetType to Python PyAlphabetType
impl From<AlphabetType> for PyAlphabetType {
    fn from(value: AlphabetType) -> Self {
        match value {
            AlphabetType::Dna2bit => PyAlphabetType::Dna2bit,
            AlphabetType::Dna3bit => PyAlphabetType::Dna3bit,
            AlphabetType::DnaIupac => PyAlphabetType::DnaIupac,
            AlphabetType::Protein => PyAlphabetType::Protein,
            AlphabetType::Ascii => PyAlphabetType::Ascii,
            AlphabetType::Unknown => PyAlphabetType::Unknown,
        }
    }
}

// Conversion from Rust FaiMetadata to Python PyFaiMetadata
impl From<FaiMetadata> for PyFaiMetadata {
    fn from(value: FaiMetadata) -> Self {
        PyFaiMetadata {
            offset: value.offset,
            line_bases: value.line_bases,
            line_bytes: value.line_bytes,
        }
    }
}

// Conversion from Rust FaiRecord to Python PyFaiRecord
impl From<FaiRecord> for PyFaiRecord {
    fn from(value: FaiRecord) -> Self {
        PyFaiRecord {
            name: value.name,
            length: value.length,
            fai: value.fai.map(PyFaiMetadata::from),
        }
    }
}

// Conversion from Rust SequenceMetadata to Python PySequenceMetadata
impl From<SequenceMetadata> for PySequenceMetadata {
    fn from(value: SequenceMetadata) -> Self {
        PySequenceMetadata {
            name: value.name,
            description: value.description,
            length: value.length,
            sha512t24u: value.sha512t24u,
            md5: value.md5,
            alphabet: PyAlphabetType::from(value.alphabet),
            fai: value.fai.map(PyFaiMetadata::from),
        }
    }
}

// Conversion from Rust SequenceRecord to Python PySequenceRecord
impl From<SequenceRecord> for PySequenceRecord {
    fn from(value: SequenceRecord) -> Self {
        match value {
            SequenceRecord::Stub(metadata) => PySequenceRecord {
                metadata: PySequenceMetadata::from(metadata),
                sequence: None,
            },
            SequenceRecord::Full { metadata, sequence } => PySequenceRecord {
                metadata: PySequenceMetadata::from(metadata),
                // Unwrap the Arc if uniquely held (zero-copy), otherwise clone.
                sequence: Some(std::sync::Arc::try_unwrap(sequence).unwrap_or_else(|arc| (*arc).clone())),
            },
        }
    }
}

// Conversion from Python PyAlphabetType to Rust AlphabetType
impl From<PyAlphabetType> for AlphabetType {
    fn from(value: PyAlphabetType) -> Self {
        match value {
            PyAlphabetType::Dna2bit => AlphabetType::Dna2bit,
            PyAlphabetType::Dna3bit => AlphabetType::Dna3bit,
            PyAlphabetType::DnaIupac => AlphabetType::DnaIupac,
            PyAlphabetType::Protein => AlphabetType::Protein,
            PyAlphabetType::Ascii => AlphabetType::Ascii,
            PyAlphabetType::Unknown => AlphabetType::Unknown,
        }
    }
}

// Conversion from Python PySequenceMetadata to Rust SequenceMetadata
impl From<PySequenceMetadata> for SequenceMetadata {
    fn from(value: PySequenceMetadata) -> Self {
        SequenceMetadata {
            name: value.name,
            description: value.description,
            length: value.length,
            sha512t24u: value.sha512t24u,
            md5: value.md5,
            alphabet: AlphabetType::from(value.alphabet),
            fai: value.fai.map(|f| FaiMetadata {
                offset: f.offset,
                line_bases: f.line_bases,
                line_bytes: f.line_bytes,
            }),
        }
    }
}

// Conversion from Python PySequenceRecord to Rust SequenceRecord
impl From<PySequenceRecord> for SequenceRecord {
    fn from(value: PySequenceRecord) -> Self {
        let metadata = SequenceMetadata::from(value.metadata);
        match value.sequence {
            Some(sequence) => SequenceRecord::Full { metadata, sequence: std::sync::Arc::new(sequence) },
            None => SequenceRecord::Stub(metadata),
        }
    }
}

// Conversion from Python PySequenceCollection to Rust SequenceCollection
impl From<PySequenceCollection> for SequenceCollection {
    fn from(value: PySequenceCollection) -> Self {
        let n_sequences = value.sequences.len();
        let sequences: Vec<SequenceRecord> = value
            .sequences
            .into_iter()
            .map(SequenceRecord::from)
            .collect();
        SequenceCollection {
            sequences,
            metadata: SequenceCollectionMetadata {
                digest: value.digest,
                n_sequences,
                sequences_digest: value.lvl1.sequences_digest,
                names_digest: value.lvl1.names_digest,
                lengths_digest: value.lvl1.lengths_digest,
                name_length_pairs_digest: None,
                sorted_name_length_pairs_digest: None,
                sorted_sequences_digest: None,
                file_path: value.file_path.map(PathBuf::from),
            },
        }
    }
}

// Conversion from Rust SeqColDigestLvl1 to Python PySeqColDigestLvl1
impl From<SeqColDigestLvl1> for PySeqColDigestLvl1 {
    fn from(value: SeqColDigestLvl1) -> Self {
        PySeqColDigestLvl1 {
            sequences_digest: value.sequences_digest,
            names_digest: value.names_digest,
            lengths_digest: value.lengths_digest,
        }
    }
}

// Conversion from Rust SequenceCollection to Python PySequenceCollection
impl From<SequenceCollection> for PySequenceCollection {
    fn from(value: SequenceCollection) -> Self {
        let metadata = value.metadata;
        PySequenceCollection {
            sequences: value
                .sequences
                .into_iter()
                .map(PySequenceRecord::from)
                .collect(),
            digest: metadata.digest,
            lvl1: PySeqColDigestLvl1 {
                names_digest: metadata.names_digest,
                sequences_digest: metadata.sequences_digest,
                lengths_digest: metadata.lengths_digest,
            },
            file_path: metadata.file_path.map(|p| p.to_string_lossy().to_string()),
        }
    }
}

/// Defines how sequence data is stored in the RefgetStore.
///
/// StorageMode.Encoded uses 2-bit packing for DNA sequences (A=00, C=01, G=10, T=11),
/// reducing memory usage by 75% compared to raw storage. StorageMode.Raw stores
/// sequences as plain bytes.
///
/// Variants:
///     Raw: Store sequences as raw bytes (1 byte per base).
///     Encoded: Store sequences with 2-bit encoding (4 bases per byte).
///     Zstd: Each record compressed whole with zstd. Reported for stores
///         built by other tools; cannot be set from Python.
#[pyclass(name = "StorageMode", module = "gtars.refget")]
#[derive(Clone)]
pub enum PyStorageMode {
    Raw,
    Encoded,
    Zstd,
}

impl From<StorageMode> for PyStorageMode {
    fn from(mode: StorageMode) -> Self {
        match mode {
            StorageMode::Raw => PyStorageMode::Raw,
            StorageMode::Encoded => PyStorageMode::Encoded,
            StorageMode::Zstd => PyStorageMode::Zstd,
        }
    }
}

impl From<PyStorageMode> for StorageMode {
    fn from(mode: PyStorageMode) -> Self {
        match mode {
            PyStorageMode::Raw => StorageMode::Raw,
            PyStorageMode::Encoded => StorageMode::Encoded,
            PyStorageMode::Zstd => StorageMode::Zstd,
        }
    }
}

// =========================================================================
// FHR Metadata
// =========================================================================

/// FAIR Headers metadata for a sequence collection.
#[pyclass(name = "FhrMetadata", module = "gtars.refget")]
#[derive(Clone)]
pub struct PyFhrMetadata {
    inner: gtars_refget::FhrMetadata,
}

#[pymethods]
impl PyFhrMetadata {
    #[new]
    #[pyo3(signature = (**kwargs))]
    fn new(kwargs: Option<&Bound<'_, pyo3::types::PyDict>>) -> PyResult<Self> {
        match kwargs {
            Some(dict) => {
                // Convert kwargs dict to JSON string, then deserialize
                let json_str = dict_to_json_string(dict)?;
                let metadata: gtars_refget::FhrMetadata =
                    serde_json::from_str(&json_str).map_err(|e| {
                        PyErr::new::<pyo3::exceptions::PyValueError, _>(e.to_string())
                    })?;
                Ok(Self { inner: metadata })
            }
            None => Ok(Self {
                inner: gtars_refget::FhrMetadata::default(),
            }),
        }
    }

    #[staticmethod]
    fn from_json(path: &str) -> PyResult<Self> {
        let json = std::fs::read_to_string(path)
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(e.to_string()))?;
        let metadata: gtars_refget::FhrMetadata =
            serde_json::from_str(&json)
                .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(e.to_string()))?;
        Ok(Self { inner: metadata })
    }

    /// Return the metadata as a dictionary.
    fn to_dict(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let json_str = serde_json::to_string(&self.inner)
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(e.to_string()))?;
        json_string_to_py(py, &json_str)
    }

    /// Write the metadata to a JSON file.
    fn to_json(&self, path: &str) -> PyResult<()> {
        let json = serde_json::to_string_pretty(&self.inner)
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(e.to_string()))?;
        std::fs::write(path, json)
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(e.to_string()))
    }

    #[getter]
    fn genome(&self) -> Option<String> {
        self.inner.genome.clone()
    }
    #[getter]
    fn version(&self) -> Option<String> {
        self.inner.version.clone()
    }
    #[getter]
    fn masking(&self) -> Option<String> {
        self.inner.masking.clone()
    }
    #[getter]
    fn genome_synonym(&self) -> Option<Vec<String>> {
        self.inner.genome_synonym.clone()
    }
    #[getter]
    fn voucher_specimen(&self) -> Option<String> {
        self.inner.voucher_specimen.clone()
    }
    #[getter]
    fn documentation(&self) -> Option<String> {
        self.inner.documentation.clone()
    }
    #[getter]
    fn identifier(&self) -> Option<Vec<String>> {
        self.inner.identifier.clone()
    }
    #[getter]
    fn scholarly_article(&self) -> Option<String> {
        self.inner.scholarly_article.clone()
    }
    #[getter]
    fn funding(&self) -> Option<String> {
        self.inner.funding.clone()
    }

    #[setter]
    fn set_genome(&mut self, value: Option<String>) {
        self.inner.genome = value;
    }
    #[setter]
    fn set_version(&mut self, value: Option<String>) {
        self.inner.version = value;
    }
    #[setter]
    fn set_masking(&mut self, value: Option<String>) {
        self.inner.masking = value;
    }

    fn __repr__(&self) -> String {
        let genome = self.inner.genome.as_deref().unwrap_or("?");
        let version = self.inner.version.as_deref().unwrap_or("?");
        format!("FhrMetadata(genome='{}', version='{}')", genome, version)
    }
}

/// Convert a Python dict to a JSON string for serde deserialization.
fn dict_to_json_string(dict: &Bound<'_, pyo3::types::PyDict>) -> PyResult<String> {
    let py = dict.py();
    let json_mod = py.import("json")?;
    let json_str = json_mod.call_method1("dumps", (dict,))?;
    json_str.extract::<String>()
}

/// Convert a JSON string to a Python object (dict/list/scalar).
fn json_string_to_py(py: Python<'_>, json_str: &str) -> PyResult<Py<PyAny>> {
    let json_mod = py.import("json")?;
    let result = json_mod.call_method1("loads", (json_str,))?;
    Ok(result.into())
}

/// Lazy, O(1)-memory stream over a (sub)sequence's decoded ASCII bases (flow 2).
///
/// Produced by `RefgetStore.stream_sequence()` / `ReadonlyRefgetStore.stream_sequence()`.
/// Iterating yields `str` chunks of decoded bases as they are read from the
/// backing source (resident bytes, a local `.seq`, or a remote HTTP byte-range),
/// so peak memory stays bounded regardless of region length. Use `read_all()` to
/// collect the remaining bases into a single string.
///
/// Example:
///     >>> stream = store.stream_sequence("chr1_digest", 0, 1_000_000)
///     >>> total = 0
///     >>> for chunk in stream:
///     ...     total += len(chunk)
// `unsendable`: the boxed reader is `Send` but not `Sync`, and a streaming
// cursor is inherently single-owner anyway. `unsendable` lets pyo3 hold a
// non-`Sync` payload (it panics only if touched from a foreign thread).
#[pyclass(name = "SequenceStream", module = "gtars.refget", unsendable)]
pub struct PySequenceStream {
    reader: Option<Box<dyn std::io::Read + Send>>,
    chunk_size: usize,
}

#[pymethods]
impl PySequenceStream {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<String>> {
        let reader = match self.reader.as_mut() {
            Some(r) => r,
            None => return Ok(None),
        };
        // Fill a chunk; Read::read may return short, so loop until the buffer is
        // full or EOF. The decoded stream emits only ASCII bases, so a chunk
        // boundary never splits a multi-byte UTF-8 character.
        let mut buf = vec![0u8; self.chunk_size];
        let filled = py
            .detach(|| {
                let mut filled = 0;
                while filled < buf.len() {
                    match reader.read(&mut buf[filled..])? {
                        0 => break,
                        n => filled += n,
                    }
                }
                Ok::<_, std::io::Error>(filled)
            })
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("stream read error: {}", e))
            })?;
        if filled == 0 {
            self.reader = None;
            return Ok(None);
        }
        buf.truncate(filled);
        // SAFETY-adjacent: bytes are guaranteed ASCII bases by the decoder.
        String::from_utf8(buf)
            .map(Some)
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(format!("{}", e)))
    }

    /// Read and return all remaining bases as a single string, exhausting the
    /// stream. Defeats the O(1)-memory guarantee for the size of the result.
    fn read_all(&mut self, py: Python<'_>) -> PyResult<String> {
        let mut reader = self.reader.take().ok_or_else(|| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>("stream already exhausted")
        })?;
        let mut s = String::new();
        py.detach(|| reader.read_to_string(&mut s))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))?;
        Ok(s)
    }
}

/// A global store for GA4GH refget sequences with lazy-loading support.
///
/// RefgetStore provides content-addressable storage for reference genome
/// sequences following the GA4GH refget specification. Supports both local and
/// remote stores with on-demand sequence loading.
///
/// Attributes:
///     cache_path (str | None): Local directory path where the store is located or cached.
///         None for in-memory stores.
///     remote_url (str | None): Remote URL of the store if loaded remotely, None otherwise.
///     quiet (bool): Whether the store suppresses progress output.
///     storage_mode (StorageMode): Current storage mode (Raw, Encoded, or Zstd).
///
/// Note:
///     Boolean evaluation follows Python container semantics: an empty store is
///     false. Use `store is not None` to test whether a variable is initialized.
///
///     Slow calls (disk, network, FASTA import, export) release the GIL, so
///     other Python threads keep running. Threads may share one store; their
///     calls on it run one at a time.
///
/// Examples:
///     Create a new in-memory store and import sequences::
///
///         from gtars.refget import RefgetStore
///         store = RefgetStore.in_memory()
///         store.add_sequence_collection_from_fasta("genome.fa")
///
///     Open an existing local store::
///
///         store = RefgetStore.open_local("/data/hg38")
///         seq = store.get_substring("chr1_digest", 0, 1000)
///
///     Open a remote store with caching::
///
///         store = RefgetStore.open_remote(
///             "/local/cache",
///             "https://example.com/hg38"
///         )
//
// Locking rules. The store sits behind a Mutex so the GIL can be released
// during slow calls. No thread waits for the mutex while holding the GIL:
// `with_store` releases the GIL before locking, and `lock` waits without the
// GIL when the store is busy. While holding a guard, do not create Python
// objects or call another store method: either could re-enter the mutex.
#[pyclass(name = "RefgetStore", module = "gtars.refget", frozen)]
pub struct PyRefgetStore {
    pub(crate) inner: Mutex<RefgetStore>,
}

impl PyRefgetStore {
    /// Lock the store for quick in-memory work, keeping the GIL.
    fn lock(&self, py: Python<'_>) -> MutexGuard<'_, RefgetStore> {
        loop {
            match self.inner.try_lock() {
                Ok(guard) => return guard,
                Err(TryLockError::Poisoned(e)) => return e.into_inner(),
                Err(TryLockError::WouldBlock) => py.detach(|| drop(lock_unpoisoned(&self.inner))),
            }
        }
    }

    /// Run slow work on the store with the GIL released.
    pub(crate) fn with_store<R: Send>(
        &self,
        py: Python<'_>,
        f: impl FnOnce(&mut RefgetStore) -> R + Send,
    ) -> R {
        py.detach(|| f(&mut lock_unpoisoned(&self.inner)))
    }
}

/// The exception for a failed read: KeyError if the store does not have the
/// sequence, OSError if it does but its bytes could not be read or unpacked.
fn read_error(in_store: bool, what: &str, e: anyhow::Error) -> PyErr {
    if in_store {
        pyo3::exceptions::PyIOError::new_err(format!("Could not read sequence {what}: {e:#}"))
    } else {
        pyo3::exceptions::PyKeyError::new_err(format!("Sequence not found: {what} ({e:#})"))
    }
}

/// The sequence an alias names, or `None` if the store has no such alias or
/// sequence.
fn sequence_by_alias(
    store: &ReadonlyRefgetStore,
    namespace: &str,
    alias: &str,
) -> PyResult<Option<PySequenceRecord>> {
    if store.get_sequence_metadata_by_alias(namespace, alias).is_none() {
        return Ok(None);
    }
    store
        .get_sequence_by_alias(namespace, alias)
        .map(|r| Some(PySequenceRecord::from(r)))
        .map_err(|e| read_error(true, &format!("{namespace}/{alias}"), e))
}

/// Lock a mutex, recovering the data if an earlier holder panicked.
fn lock_unpoisoned<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

#[pymethods]
impl PyRefgetStore {
    /// Check whether a valid RefgetStore exists at the given path.
    ///
    /// Returns True if the path contains a store manifest file,
    /// indicating the store has been initialized. Returns False if the
    /// path does not exist or does not contain a store.
    ///
    /// This avoids hardcoding knowledge of the store's internal file format
    /// (e.g., "rgstore.json") in calling code.
    ///
    /// Args:
    ///     path (str or Path): Path to the store directory.
    ///
    /// Returns:
    ///     bool: True if a store exists at the path, False otherwise.
    ///
    /// Example:
    ///     >>> from gtars.refget import RefgetStore
    ///     >>> RefgetStore.store_exists("/data/hg38_store")
    ///     True
    ///     >>> RefgetStore.store_exists("/tmp/empty")
    ///     False
    #[classmethod]
    fn store_exists(_cls: &Bound<'_, PyType>, path: &Bound<'_, PyAny>) -> bool {
        let path = path.to_string();
        RefgetStore::store_exists(path)
    }

    /// Check if this store exists on disk.
    ///
    /// Returns True if the store has a local path and the store metadata file exists there.
    /// Returns False for memory-only stores or if the store directory is missing.
    ///
    /// Example:
    ///     >>> store = RefgetStore.on_disk("/data/hg38_store")
    ///     >>> store.exists()
    ///     True
    fn exists(&self, py: Python<'_>) -> bool {
        let path = self.lock(py).local_path().cloned();
        match path {
            Some(path) => RefgetStore::store_exists(path),
            None => false,
        }
    }

    /// Create a disk-backed RefgetStore, or open the one already at the path.
    ///
    /// Sequences are written to disk immediately and loaded on-demand (lazy loading).
    /// Only metadata is kept in memory.
    ///
    /// Args:
    ///     cache_path (str or Path): Directory for storing sequences and metadata
    ///     packed (bool, optional): Create the store with the packed layout
    ///         (alpha): sequences are written into a few large pack files
    ///         under ``packs/`` instead of one ``.seq`` file each. A store's
    ///         layout is fixed when it is created; opening an existing
    ///         standalone store with ``packed=True`` is an error. The packed
    ///         format may change before it is declared stable.
    ///
    /// Returns:
    ///     RefgetStore: A configured disk-backed store
    ///
    /// Example:
    ///     >>> from gtars.refget import RefgetStore
    ///     >>> store = RefgetStore.on_disk("/data/store")
    ///     >>> store.add_sequence_collection_from_fasta("genome.fa")
    ///     >>> packed = RefgetStore.on_disk("/data/packed_store", packed=True)
    #[classmethod]
    #[pyo3(signature = (cache_path, packed=false))]
    fn on_disk(_cls: &Bound<'_, PyType>, cache_path: &Bound<'_, PyAny>, packed: bool) -> PyResult<Self> {
        let cache_path = cache_path.to_string();
        let store = _cls.py().detach(|| {
            if packed {
                RefgetStore::on_disk_packed(cache_path)
            } else {
                RefgetStore::on_disk(cache_path)
            }
        });
        let store = store.map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Error with disk-backed store: {}",
                e
            ))
        })?;
        Ok(Self { inner: Mutex::new(store) })
    }

    /// Create an in-memory RefgetStore.
    ///
    /// All sequences kept in RAM for fast access.
    /// Defaults to Encoded storage mode (2-bit packing for space efficiency).
    /// Use set_encoding_mode() to change storage mode after creation.
    ///
    /// Returns:
    ///     RefgetStore: A new in-memory store
    ///
    /// Example:
    ///     >>> from gtars.refget import RefgetStore
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> store.add_sequence_collection_from_fasta("genome.fa")
    #[classmethod]
    fn in_memory(_cls: &Bound<'_, PyType>) -> Self {
        Self {
            inner: Mutex::new(RefgetStore::in_memory()),
        }
    }

    /// Change the storage mode, re-encoding/decoding existing sequences as needed.
    ///
    /// When switching from Raw to Encoded:
    /// - All Full sequences in memory are encoded (2-bit packed)
    ///
    /// When switching from Encoded to Raw:
    /// - All Full sequences in memory are decoded back to raw bytes
    ///
    /// Args:
    ///     mode: The storage mode to switch to (StorageMode.Raw or StorageMode.Encoded)
    ///
    /// Example:
    ///     >>> from gtars.refget import RefgetStore, StorageMode
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> store.set_encoding_mode(StorageMode.Raw)
    ///
    /// Raises:
    ///     ValueError: If the store is on disk and holds sequences. Choose the
    ///         mode when you create the store, before adding sequences.
    ///     ValueError: If a sequence cannot be encoded with its stored
    ///         alphabet. The store's alphabet metadata is wrong and the store
    ///         must be re-imported. The store is left unchanged.
    ///     ValueError: If mode is StorageMode.Zstd, which cannot be set from Python.
    fn set_encoding_mode(&self, py: Python<'_>, mode: PyStorageMode) -> PyResult<()> {
        if matches!(mode, PyStorageMode::Zstd) {
            return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(
                "StorageMode.Zstd cannot be set from Python",
            ));
        }
        self.with_store(py, |s| s.set_encoding_mode(mode.into()))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(format!("{e:#}")))
    }

    /// Enable 2-bit encoding for space efficiency.
    /// Re-encodes any existing Raw sequences in memory.
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> store.disable_encoding()  # Switch to Raw
    ///     >>> store.enable_encoding()   # Back to Encoded
    ///
    /// Raises:
    ///     ValueError: If the store is on disk and holds sequences, or a
    ///         sequence cannot be encoded with its stored alphabet (see
    ///         set_encoding_mode).
    fn enable_encoding(&self, py: Python<'_>) -> PyResult<()> {
        self.with_store(py, |s| s.enable_encoding())
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(format!("{e:#}")))
    }

    /// Disable encoding, use raw byte storage.
    /// Decodes any existing Encoded sequences in memory.
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> store.disable_encoding()  # Switch to Raw mode
    ///
    /// Raises:
    ///     ValueError: If the store is on disk and holds sequences (see
    ///         set_encoding_mode).
    fn disable_encoding(&self, py: Python<'_>) -> PyResult<()> {
        self.with_store(py, |s| s.disable_encoding())
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(format!("{e:#}")))
    }

    /// Set whether to suppress progress output.
    ///
    /// When quiet is True, operations like add_sequence_collection_from_fasta
    /// will not print progress messages.
    ///
    /// Args:
    ///     quiet (bool): Whether to suppress progress output.
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> store.set_quiet(True)  # Suppress output
    ///     >>> store.add_sequence_collection_from_fasta("genome.fa")  # No output
    fn set_quiet(&self, py: Python<'_>, quiet: bool) {
        self.lock(py).set_quiet(quiet);
    }

    /// Returns whether the store is in quiet mode.
    ///
    /// Returns:
    ///     bool: True if quiet mode is enabled.
    #[getter]
    fn quiet(&self, py: Python<'_>) -> bool {
        self.lock(py).is_quiet()
    }

    /// Returns whether the store is currently persisting to disk.
    ///
    /// Returns:
    ///     bool: True if the store is writing sequences to disk.
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> print(store.is_persisting)  # False
    ///     >>> store.enable_persistence("/data/store")
    ///     >>> print(store.is_persisting)  # True
    #[getter]
    fn is_persisting(&self, py: Python<'_>) -> bool {
        self.lock(py).is_persisting()
    }

    /// Enable disk persistence for this store.
    ///
    /// Sets up the store to write sequences to disk. Any in-memory Full sequences
    /// are flushed to disk and converted to Stubs.
    ///
    /// Args:
    ///     path (str or Path): Directory for storing sequences and metadata
    ///
    /// Raises:
    ///     IOError: If the directory cannot be created or written to.
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> store.add_sequence_collection_from_fasta("genome.fa")
    ///     >>> store.enable_persistence("/data/store")  # Flush to disk
    #[pyo3(signature = (path))]
    fn enable_persistence(&self, py: Python<'_>, path: &Bound<'_, PyAny>) -> PyResult<()> {
        let path = path.to_string();
        self.with_store(py, |s| s.enable_persistence(path)).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Error enabling persistence: {}",
                e
            ))
        })
    }

    /// Disable disk persistence for this store.
    ///
    /// New sequences will be kept in memory only. Existing Stub sequences
    /// can still be loaded from disk if local_path is set.
    ///
    /// Example:
    ///     >>> store = RefgetStore.load_remote("/cache", "https://example.com")
    ///     >>> store.disable_persistence()  # Stop caching new sequences
    fn disable_persistence(&self, py: Python<'_>) {
        self.lock(py).disable_persistence();
    }

    /// Add a sequence to the store without associating it with a collection.
    ///
    /// The sequence can be created using `digest_sequence()` and later retrieved
    /// by its digest via `get_sequence()`.
    ///
    /// Args:
    ///     sequence (SequenceRecord): A SequenceRecord created by `digest_sequence()`.
    ///     force (bool, optional): If True, overwrite existing sequences.
    ///                            If False (default), skip duplicates.
    ///
    /// Example:
    ///     >>> from gtars.refget import RefgetStore, digest_sequence
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> seq = digest_sequence(b"ACGTACGT")
    ///     >>> store.add_sequence(seq)
    #[pyo3(signature = (sequence, force=false))]
    fn add_sequence(&self, py: Python<'_>, sequence: PySequenceRecord, force: bool) -> PyResult<()> {
        let sr = SequenceRecord::from(sequence);
        self.with_store(py, |s| s.add_sequence_record(sr, force))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{:#}", e)))
    }

    /// Add a sequence collection from a FASTA file.
    ///
    /// Reads a FASTA file, digests the sequences, creates a SequenceCollection,
    /// and adds it to the store along with all its sequences.
    ///
    /// Args:
    ///     file_path (str or Path): Path to the FASTA file to import.
    ///     force (bool, optional): If True, overwrite existing collections/sequences.
    ///                            If False (default), skip duplicates.
    ///     namespaces (list[str], optional): Namespace prefixes to extract aliases from headers.
    ///     collection_alias (str, optional): Register the imported collection under
    ///         this collection alias, as "NAMESPACE:ALIAS" (e.g. "ucsc:hg38").
    ///         Errors if the alias already names a different collection, unless
    ///         ``force`` is set.
    ///     standalone_file_limit (int, optional): Most ``.seq`` files a standard
    ///         on-disk store may hold after the import (default 500,000). The
    ///         import stops before writing anything if it would go over. 0 is
    ///         not special; pass a large number to lift the limit. ``force``
    ///         does not skip it. Packed stores ignore it.
    ///
    /// Returns:
    ///     tuple[SequenceCollectionMetadata, bool]: A tuple containing:
    ///         - SequenceCollectionMetadata: Metadata for the collection (digest, n_sequences, level 1 digests)
    ///         - bool: True if the collection was newly added, False if it already existed
    ///
    /// Raises:
    ///     IOError: If the file cannot be read or processed, or the import
    ///         would go over ``standalone_file_limit``.
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> metadata, was_new = store.add_sequence_collection_from_fasta("genome.fa")
    ///     >>> print(f"{'Added' if was_new else 'Skipped'}: {metadata.digest} ({metadata.n_sequences} seqs)")
    #[pyo3(signature = (file_path, force=false, namespaces=None, collection_alias=None, standalone_file_limit=None))]
    fn add_sequence_collection_from_fasta(
        &self,
        py: Python<'_>,
        file_path: &Bound<'_, PyAny>,
        force: bool,
        namespaces: Option<Vec<String>>,
        collection_alias: Option<String>,
        standalone_file_limit: Option<usize>,
    ) -> PyResult<(PySequenceCollectionMetadata, bool)> {
        let file_path = file_path.to_string();
        let ns_refs: Vec<&str> = namespaces
            .as_ref()
            .map(|v| v.iter().map(|s| s.as_str()).collect())
            .unwrap_or_default();
        let alias_parts: Option<(&str, &str)> = match collection_alias.as_deref() {
            None => None,
            Some(raw) => match raw.split_once(':') {
                Some((ns, alias)) if !ns.is_empty() && !alias.is_empty() => Some((ns, alias)),
                _ => {
                    return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
                        "collection_alias expects 'NAMESPACE:ALIAS' (e.g. 'ucsc:hg38'), got '{}'",
                        raw
                    )))
                }
            },
        };
        let mut opts = FastaImportOptions::new()
            .force(force)
            .namespaces(&ns_refs);
        if let Some((ns, alias)) = alias_parts {
            opts = opts.collection_alias(ns, alias);
        }
        if let Some(limit) = standalone_file_limit {
            opts = opts.standalone_file_limit(limit);
        }
        let result =
            self.with_store(py, |s| s.add_sequence_collection_from_fasta(file_path, opts));
        result
            .map(|(metadata, was_new)| (PySequenceCollectionMetadata::from(metadata), was_new))
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Error importing FASTA: {}",
                    e
                ))
            })
    }

    /// Import multiple FASTA files into the store.
    ///
    /// `fastas` accepts a single path, a glob pattern (e.g. "fasta/*.fa.gz"),
    /// a directory of FASTAs, or a list mixing any of these. `file_list` points
    /// at a file-of-filenames (one path per line; blank lines and #-comments
    /// ignored; may itself contain globs/directories). Inputs are expanded by
    /// gtars into a de-duplicated, deterministic order (explicit paths first,
    /// then file_list lines; directory/glob matches sorted lexicographically).
    /// `jobs` is the number of files imported concurrently (0 = auto, 1 =
    /// serial); it does not affect ordering or the resulting store.
    ///
    /// Args:
    ///     fastas: A path, glob, directory, or list of any of these.
    ///     file_list (str or Path, optional): Path to a file-of-filenames.
    ///     jobs (int, optional): Files imported concurrently (0 = auto, 1 = serial).
    ///     force (bool, optional): If True, overwrite existing collections/sequences.
    ///     namespaces (list[str], optional): Namespace prefixes to extract aliases from headers.
    ///     standalone_file_limit (int, optional): Most ``.seq`` files a standard
    ///         on-disk store may hold after the import (default 500,000). The
    ///         import stops before writing anything if it would go over. 0 is
    ///         not special; pass a large number to lift the limit. ``force``
    ///         does not skip it. Packed stores ignore it.
    ///
    /// Returns:
    ///     ImportReport: `.collections` holds the per-file
    ///         `(SequenceCollectionMetadata, was_new)` results in
    ///         expanded-input order; `.n_sequences_written`,
    ///         `.n_sequences_deduped`, and `.n_collections_new` are per-run
    ///         ingest counters. Use these — not `store.stats()` — to report
    ///         what an import actually added.
    ///
    /// Raises:
    ///     ValueError: If the inputs cannot be expanded (e.g. glob matches nothing).
    ///     IOError: If a file cannot be read or processed.
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> report = store.add_sequence_collections_from_fastas("data/*.fa.gz", jobs=4)
    ///     >>> print(report.n_collections_new, report.n_sequences_written)
    #[pyo3(signature = (fastas, file_list=None, jobs=0, force=false, namespaces=None, standalone_file_limit=None))]
    #[allow(clippy::too_many_arguments)]
    fn add_sequence_collections_from_fastas(
        &self,
        py: Python<'_>,
        fastas: &Bound<'_, PyAny>,
        file_list: Option<String>,
        jobs: usize,
        force: bool,
        namespaces: Option<Vec<String>>,
        standalone_file_limit: Option<usize>,
    ) -> PyResult<PyImportReport> {
        // Normalize `fastas` into a Vec<PathBuf>. Accept a single str/PathLike
        // or a list/tuple of them. `expand_fasta_inputs` handles glob/dir/file
        // classification, so we just stringify each entry here.
        let paths: Vec<std::path::PathBuf> = if let Ok(seq) = fastas.try_iter() {
            // Strings are iterable (over chars); guard against that by checking
            // for a str first.
            if fastas.is_instance_of::<pyo3::types::PyString>() {
                vec![std::path::PathBuf::from(fastas.to_string())]
            } else {
                let mut out = Vec::new();
                for item in seq {
                    out.push(std::path::PathBuf::from(item?.to_string()));
                }
                out
            }
        } else {
            vec![std::path::PathBuf::from(fastas.to_string())]
        };

        let inputs = FastaInputs {
            paths,
            file_list: file_list.map(std::path::PathBuf::from),
        };
        let expanded = expand_fasta_inputs(&inputs).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
                "Failed to expand FASTA inputs: {}",
                e
            ))
        })?;

        let ns_refs: Vec<&str> = namespaces
            .as_ref()
            .map(|v| v.iter().map(|s| s.as_str()).collect())
            .unwrap_or_default();
        let mut opts = FastaImportOptions::new()
            .force(force)
            .namespaces(&ns_refs)
            .jobs(jobs);
        if let Some(limit) = standalone_file_limit {
            opts = opts.standalone_file_limit(limit);
        }

        self.with_store(py, |s| s.add_sequence_collections_from_fastas(&expanded, opts))
            .map(PyImportReport::from)
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Error importing FASTA files: {}",
                    e
                ))
            })
    }

    /// Add a pre-built SequenceCollection to the store.
    ///
    /// Adds a SequenceCollection (created via `digest_fasta()` or programmatically)
    /// directly to the store without reading from a FASTA file.
    ///
    /// Args:
    ///     collection (SequenceCollection): A SequenceCollection to add.
    ///     force (bool, optional): If True, overwrite existing collections/sequences.
    ///                            If False (default), skip duplicates.
    ///
    /// Raises:
    ///     IOError: If the collection cannot be stored.
    ///
    /// Example:
    ///     >>> from gtars.refget import RefgetStore, digest_fasta
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> collection = digest_fasta("genome.fa")
    ///     >>> store.add_sequence_collection(collection)
    #[pyo3(signature = (collection, force=false))]
    fn add_sequence_collection(
        &self,
        py: Python<'_>,
        collection: PySequenceCollection,
        force: bool,
    ) -> PyResult<()> {
        let rust_collection = SequenceCollection::from(collection);
        self.with_store(py, |s| {
            if force {
                s.add_sequence_collection_force(rust_collection)
            } else {
                s.add_sequence_collection(rust_collection)
            }
        })
        .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    /// Retrieve a sequence record by its digest (SHA-512/24u or MD5).
    ///
    /// Searches for a sequence by its GA4GH SHA-512/24u digest. If not found
    /// and the input looks like an MD5 digest (32 hex characters), tries MD5 lookup.
    /// Automatically strips "SQ." prefix if present (case-insensitive).
    ///
    /// Args:
    ///     digest: Sequence digest (SHA-512/24u), optionally with "SQ." prefix.
    ///
    /// Returns:
    ///     SequenceRecord: The sequence record with data.
    ///
    /// Raises:
    ///     KeyError: If the sequence is not found.
    ///
    /// Example:
    ///     >>> record = store.get_sequence("aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2")
    ///     >>> print(f"Found: {record.metadata.name}")
    ///     >>> # Also works with SQ. prefix
    ///     >>> record = store.get_sequence("SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2")
    fn get_sequence(&self, py: Python<'_>, digest: &str) -> PyResult<PySequenceRecord> {
        let digest = strip_sq_prefix(digest);
        self.with_store(py, |s| {
            s.get_sequence(digest)
                .map_err(|e| read_error(s.sequence_view(digest).is_some(), digest, e))
        })
        .map(PySequenceRecord::from)
    }

    /// Retrieve a sequence by collection digest and sequence name.
    ///
    /// Looks up a sequence within a specific collection using its name
    /// (e.g., "chr1", "chrM"). Loads sequence data if needed.
    /// Automatically strips "SQ." prefix from collection digest if present.
    ///
    /// Args:
    ///     collection_digest: The collection's SHA-512/24u digest, optionally with "SQ." prefix.
    ///     sequence_name: Name of the sequence within that collection.
    ///
    /// Returns:
    ///     SequenceRecord: The sequence record with data.
    ///
    /// Raises:
    ///     KeyError: If the sequence is not found.
    ///
    /// Example:
    ///     >>> record = store.get_sequence_by_name(
    ///     ...     "uC_UorBNf3YUu1YIDainBhI94CedlNeH",
    ///     ...     "chr1"
    ///     ... )
    fn get_sequence_by_name(
        &self,
        py: Python<'_>,
        collection_digest: &str,
        sequence_name: &str,
    ) -> PyResult<PySequenceRecord> {
        let collection_digest = strip_sq_prefix(collection_digest);
        self.with_store(py, |s| {
            s.get_sequence_by_name(collection_digest, sequence_name).map_err(|e| {
                let known = s.member_by_name(collection_digest, sequence_name).is_ok();
                read_error(known, &format!("'{sequence_name}' in collection {collection_digest}"), e)
            })
        })
        .map(PySequenceRecord::from)
    }

    /// Get metadata for a single sequence by digest (no sequence data).
    ///
    /// Use this for lightweight lookups when you don't need the actual sequence.
    /// Automatically strips "SQ." prefix from digest if present.
    ///
    /// Args:
    ///     digest: Sequence digest (SHA-512/24u), optionally with "SQ." prefix.
    ///
    /// Returns:
    ///     Optional[SequenceMetadata]: Sequence metadata if found, None otherwise.
    fn get_sequence_metadata(&self, py: Python<'_>, digest: &str) -> PyResult<Option<PySequenceMetadata>> {
        let digest = strip_sq_prefix(digest);
        self.with_store(py, |s| {
            s.load_sequence_index()?;
            Ok(s.get_sequence_metadata(digest.as_bytes()))
        })
        .map(|meta| meta.map(PySequenceMetadata::from))
        .map_err(|e: anyhow::Error| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    /// Extract a substring from a sequence (flow 1: lean partial read).
    ///
    /// Retrieves a specific region using 0-based, half-open coordinates
    /// [start, end), reading only the bytes that cover the region. Source
    /// resolution is resident -> local `.seq` -> remote HTTP byte-range, so a
    /// remote-backed store is served directly without any manual preload and
    /// without downloading or caching the whole sequence. For repeat-heavy
    /// access, call `load_sequence()` (flow 3) first to cache the sequence.
    /// Automatically strips "SQ." prefix from digest if present.
    ///
    /// Args:
    ///     seq_digest: Sequence digest (SHA-512/24u), optionally with "SQ." prefix.
    ///     start: Start position (0-based, inclusive).
    ///     end: End position (0-based, exclusive).
    ///
    /// Returns:
    ///     str: The substring sequence.
    ///
    /// Raises:
    ///     KeyError: If the sequence is not found.
    ///
    /// Example:
    ///     >>> # Get first 1000 bases of chr1
    ///     >>> seq = store.get_substring("chr1_digest", 0, 1000)
    ///     >>> print(f"First 50bp: {seq[:50]}")
    fn get_substring(&self, py: Python<'_>, seq_digest: &str, start: usize, end: usize) -> PyResult<String> {
        let seq_digest = strip_sq_prefix(seq_digest);
        self.with_store(py, |s| {
            // Ensure the sequence index (metadata stubs) is loaded so a remote
            // sequence is locatable. Cheap and a no-op once loaded; does NOT
            // download sequence bytes (those come via the lean byte-range path).
            s.load_sequence_index().map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error loading index: {}", e))
            })?;
            s.get_substring(seq_digest, start, end).map_err(|e| {
                pyo3::exceptions::PyKeyError::new_err(format!(
                    "Sequence not found: {} ({})",
                    seq_digest, e
                ))
            })
        })
    }

    /// Extract many substrings from ONE sequence in a single call.
    ///
    /// `ranges` is a list of `(start, end)` tuples. Returns the decoded
    /// substrings in the same order. Each range is partial-read (flow 1) from
    /// the same source resolution as `get_substring` — resident -> local `.seq`
    /// -> remote HTTP byte-range — so this works on remote-backed stores with no
    /// manual preload and without downloading whole sequences. Output is
    /// identical to calling `get_substring` per range, but amortizes record
    /// lookup and FFI overhead. For repeat-heavy access call `load_sequence()`
    /// (flow 3) first.
    fn get_substrings(
        &self,
        py: Python<'_>,
        seq_digest: &str,
        ranges: Vec<(usize, usize)>,
    ) -> PyResult<Vec<String>> {
        let seq_digest = strip_sq_prefix(seq_digest);
        self.with_store(py, |s| {
            s.load_sequence_index().map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error loading index: {}", e))
            })?;
            s.get_substrings(seq_digest, &ranges).map_err(|e| {
                pyo3::exceptions::PyKeyError::new_err(format!(
                    "Sequence not found: {} ({})",
                    seq_digest, e
                ))
            })
        })
    }

    /// Stream a (sub)sequence as decoded bases without loading it into memory (flow 2).
    ///
    /// Returns a `SequenceStream` that yields `str` chunks lazily, reading from
    /// resident bytes, a local `.seq` (seek), or a remote HTTP byte-range as
    /// needed. Peak memory is O(1) in the region length. Omit `start`/`end` to
    /// stream the whole sequence.
    ///
    /// Args:
    ///     seq_digest: Sequence digest (SHA-512/24u), optionally with "SQ." prefix.
    ///     start: Start position (0-based, inclusive). Defaults to 0.
    ///     end: End position (0-based, exclusive). Defaults to the sequence length.
    ///     chunk_size: Bytes read per chunk (default 64 KiB).
    ///
    /// Returns:
    ///     SequenceStream: An iterator of decoded base chunks.
    #[pyo3(signature = (seq_digest, start=None, end=None, chunk_size=65536))]
    fn stream_sequence(
        &self,
        py: Python<'_>,
        seq_digest: &str,
        start: Option<u64>,
        end: Option<u64>,
        chunk_size: usize,
    ) -> PyResult<PySequenceStream> {
        let seq_digest = strip_sq_prefix(seq_digest);
        let reader = self.with_store(py, |s| {
            s.load_sequence_index().map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error loading index: {}", e))
            })?;
            s.stream_sequence(seq_digest, start, end).map_err(|e| {
                pyo3::exceptions::PyKeyError::new_err(format!(
                    "Sequence not found: {} ({})",
                    seq_digest, e
                ))
            })
        })?;
        Ok(PySequenceStream {
            reader: Some(reader),
            chunk_size: chunk_size.max(1),
        })
    }

    /// Local directory where the store is located or cached.
    #[getter]
    fn cache_path(&self, py: Python<'_>) -> Option<String> {
        self.lock(py).local_path().map(|p| p.display().to_string())
    }

    /// Remote store URL, or None when the store has no remote source.
    #[getter]
    fn remote_url(&self, py: Python<'_>) -> Option<String> {
        self.lock(py).remote_source().map(|s| s.to_string())
    }

    /// Current storage mode (Raw, Encoded, or Zstd).
    #[getter]
    fn storage_mode(&self, py: Python<'_>) -> PyStorageMode {
        self.lock(py).storage_mode().into()
    }

    /// On-disk layout of sequence bytes: "packed" or "standalone".
    #[getter]
    fn layout(&self, py: Python<'_>) -> &'static str {
        match self.lock(py).layout() {
            Layout::Packed => "packed",
            Layout::Standalone => "standalone",
        }
    }

    /// Reclaim dead bytes in a packed store (alpha).
    ///
    /// Removing collections leaves their bytes inside pack files. This
    /// rewrites the live sequences into fresh packs and deletes the old ones.
    /// Reads return the same bases before and after.
    ///
    /// Args:
    ///     prune_unreferenced: Also delete pack files that no index entry
    ///         points to, such as packs left by a crashed writer. Only use
    ///         this when no other process is writing to the store: a pack
    ///         another writer has sealed but not committed yet is deleted too.
    ///
    /// Returns:
    ///     dict: ``packs_before``, ``packs_after``, ``bytes_reclaimed`` and
    ///     ``packs_pruned`` (pack files deleted by ``prune_unreferenced``).
    ///
    /// Raises:
    ///     IOError: If the store is not a packed disk-backed store, or the
    ///         rewrite fails.
    ///
    /// Example:
    ///     >>> store = RefgetStore.open_local("/data/packed_store")
    ///     >>> store.compact()["bytes_reclaimed"]
    #[pyo3(signature = (prune_unreferenced=false))]
    fn compact<'py>(
        &self,
        py: Python<'py>,
        prune_unreferenced: bool,
    ) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
        let opts = CompactOptions { prune_unreferenced };
        let report = self.with_store(py, |s| s.compact_with(opts)).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error compacting store: {}", e))
        })?;
        let d = pyo3::types::PyDict::new(py);
        d.set_item("packs_before", report.packs_before)?;
        d.set_item("packs_after", report.packs_after)?;
        d.set_item("bytes_reclaimed", report.bytes_reclaimed)?;
        d.set_item("packs_pruned", report.packs_pruned)?;
        Ok(d)
    }

    /// Turn the pack block cache on or off (alpha).
    ///
    /// Off by default. When on, reads from a packed store's local pack files
    /// go through a cache of 1 MiB blocks. It helps clustered reads (for
    /// example a sorted BED) on a cold network file system, and hurts
    /// scattered reads on stores larger than the cache.
    ///
    /// Args:
    ///     megabytes: Cache size in megabytes; 0 turns the cache off.
    ///
    /// Example:
    ///     >>> store = RefgetStore.open_local("/scratch/packed_store")
    ///     >>> store.set_pack_cache(128)
    fn set_pack_cache(&self, py: Python<'_>, megabytes: usize) {
        self.lock(py).set_pack_cache_mb(megabytes);
    }

    /// Eagerly load all Stub collections to Full.
    ///
    /// After this call, read methods like get_collection(), get_collection_level2(),
    /// compare(), get_attribute(), and get_sequence_by_name() work without
    /// requiring mutable access.
    ///
    /// For the seqcol API use case, this is sufficient -- sequence BYTES
    /// are not needed (only names, lengths, digest strings).
    ///
    /// Example:
    ///     >>> store = RefgetStore.open_remote(cache, url)
    ///     >>> store.load_all_collections()
    ///     >>> coll = store.get_collection("abc123")  # now works without mutation
    fn load_all_collections(&self, py: Python<'_>) -> PyResult<()> {
        self.with_store(py, |s| s.load_all_collections()).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Error loading collections: {}",
                e
            ))
        })
    }

    /// Eagerly load all Stub sequences to Full (fetches actual byte data).
    ///
    /// After this call, get_substring() and export_fasta()
    /// work without requiring mutable access. For large stores with many
    /// sequences, prefer load_sequence() for specific sequences.
    ///
    /// Example:
    ///     >>> store.load_all_sequences()
    ///     >>> seq = store.get_substring("digest", 0, 100)
    fn load_all_sequences(&self, py: Python<'_>) -> PyResult<()> {
        self.with_store(py, |s| s.load_all_sequences()).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Error loading sequences: {}",
                e
            ))
        })
    }

    /// Load a single collection by digest (Stub -> Full).
    ///
    /// After this, get_collection() works for this specific digest.
    ///
    /// Args:
    ///     digest: The collection's SHA-512/24u digest.
    fn load_collection(&self, py: Python<'_>, digest: &str) -> PyResult<()> {
        self.with_store(py, |s| s.load_collection(digest)).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Error loading collection: {}",
                e
            ))
        })
    }

    /// Download sequences from the remote into the local cache directory, in
    /// parallel, without loading them into memory.
    ///
    /// Run this once before starting workers that read these sequences: after
    /// it returns, their reads make no remote requests. Duplicates are
    /// collapsed, sequences already cached are skipped, and the largest
    /// downloads start first. Works with standalone and packed remotes.
    ///
    /// Unknown digests and failed downloads are listed in the report's
    /// `failed`, not raised. On a store with no remote this does nothing and
    /// counts every known digest as `already_cached`. Byte counts are checked;
    /// digests are not (use `verify()`). Safe to run in several processes on
    /// one cache: files are published by rename, so no reader sees a partial
    /// file.
    ///
    /// Args:
    ///     digests: Sequence digests: SHA-512/24u (with or without "SQ."
    ///         prefix) or MD5.
    ///     jobs: Parallel downloads. 0 (default) = auto (8).
    ///
    /// Returns:
    ///     CacheReport: Counts plus (digest, reason) for each failure.
    ///
    /// Raises:
    ///     IOError: If the sequence index cannot be loaded or a remote store
    ///         has no cache directory.
    #[pyo3(signature = (digests, jobs = 0))]
    fn cache_sequences(
        &self,
        py: Python<'_>,
        digests: Vec<String>,
        jobs: usize,
    ) -> PyResult<PyCacheReport> {
        // Plan under the store mutex, then download with it released, so
        // other threads can keep using this store meanwhile.
        let job = self
            .with_store(py, |s| s.plan_cache_sequences(&digests))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{e:#}")))?;
        let report = py.detach(|| job.run(jobs));
        Ok(report.into())
    }

    /// Load a single sequence's byte data by digest (Stub -> Full).
    ///
    /// After this, get_substring() works for this specific digest.
    ///
    /// Args:
    ///     digest: The sequence's SHA-512/24u digest (with or without "SQ."
    ///         prefix) or MD5 digest.
    fn load_sequence(&self, py: Python<'_>, digest: &str) -> PyResult<()> {
        self.with_store(py, |s| s.load_sequence(digest)).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Error loading sequence: {}",
                e
            ))
        })
    }

    /// List all sequences in the store (metadata only, no sequence data).
    ///
    /// Returns metadata for all sequences without loading sequence data.
    /// Use this for browsing/inventory operations.
    ///
    /// Returns:
    ///     list[SequenceMetadata]: List of sequence metadata objects.
    ///
    /// Example:
    ///     >>> for meta in store.list_sequences():
    ///     ...     print(f"{meta.name}: {meta.length} bp")
    fn list_sequences(&self, py: Python<'_>) -> PyResult<Vec<PySequenceMetadata>> {
        self.with_store(py, |s| s.list_sequences())
            .map(|metadata| {
                metadata
                    .into_iter()
                    .map(PySequenceMetadata::from)
                    .collect()
            })
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    /// List collections with pagination and optional attribute filtering.
    ///
    /// Args:
    ///     page (int): 0-indexed page number. Defaults to 0.
    ///     page_size (int): Number of results per page. Defaults to 100.
    ///     filters (dict[str, str], optional): Attribute filters with AND logic.
    ///         Keys are attribute names (names, lengths, sequences, etc.),
    ///         values are attribute digests.
    ///
    /// Returns:
    ///     dict: {"results": list[SequenceCollectionMetadata], "pagination": {"page": int, "page_size": int, "total": int}}
    #[pyo3(signature = (page=0, page_size=100, filters=None))]
    fn list_collections(
        &self,
        py: Python<'_>,
        page: usize,
        page_size: usize,
        filters: Option<std::collections::HashMap<String, String>>,
    ) -> PyResult<Py<PyAny>> {
        let filter_pairs: Vec<(String, String)> = filters
            .unwrap_or_default()
            .into_iter()
            .collect();
        let filter_refs: Vec<(&str, &str)> = filter_pairs
            .iter()
            .map(|(k, v)| (k.as_str(), v.as_str()))
            .collect();

        let result = self.lock(py)
            .list_collections(page, page_size, &filter_refs)
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))?;

        Python::attach(|py| {
            let dict = pyo3::types::PyDict::new(py);
            let results: Vec<PySequenceCollectionMetadata> = result.results
                .into_iter()
                .map(PySequenceCollectionMetadata::from)
                .collect();
            dict.set_item("results", results.into_pyobject(py).map_err(|e| PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!("{}", e)))?)?;
            let pagination = pyo3::types::PyDict::new(py);
            pagination.set_item("page", result.pagination.page)?;
            pagination.set_item("page_size", result.pagination.page_size)?;
            pagination.set_item("total", result.pagination.total)?;
            dict.set_item("pagination", pagination)?;
            Ok(dict.into())
        })
    }

    /// Get a collection with all its sequences loaded.
    ///
    /// This loads the collection metadata and all sequence data, returning
    /// a complete `SequenceCollection` ready for use.
    ///
    /// Args:
    ///     collection_digest: The collection's SHA-512/24u digest.
    ///
    /// Returns:
    ///     SequenceCollection: The loaded collection with sequence data.
    ///
    /// Example:
    ///     >>> collection = store.get_collection("abc123")
    ///     >>> for seq in collection.sequences:
    ///     ...     print(f"{seq.metadata.name}: {seq.decode()[:20]}...")
    fn get_collection(&self, py: Python<'_>, collection_digest: &str) -> PyResult<PySequenceCollection> {
        let collection = self.with_store(py, |s| s.get_collection(collection_digest)).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error loading collection: {}", e))
        })?;
        Ok(PySequenceCollection::from(collection))
    }

    /// Remove a collection from the store.
    ///
    /// Removes the collection record, its name lookup, FHR metadata, and any
    /// collection aliases pointing to it. Optionally removes orphaned sequences
    /// (sequences no longer referenced by any remaining collection).
    ///
    /// Args:
    ///     digest: The collection's SHA-512/24u digest string.
    ///     remove_orphan_sequences: If True, also remove sequences that are no
    ///         longer referenced by any remaining collection. Default: False.
    ///
    /// Returns:
    ///     bool: True if the collection was found and removed, False if not found.
    ///
    /// Example:
    ///     >>> removed = store.remove_collection("abc123")
    ///     >>> removed_with_cleanup = store.remove_collection("abc123", remove_orphan_sequences=True)
    #[pyo3(signature = (digest, remove_orphan_sequences=false))]
    fn remove_collection(&self, py: Python<'_>, digest: &str, remove_orphan_sequences: bool) -> PyResult<bool> {
        self.with_store(py, |s| s.remove_collection(digest, remove_orphan_sequences))
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Error removing collection: {}",
                    e
                ))
            })
    }

    /// Preview which sequences remove_collection would delete, without deleting.
    ///
    /// Uses the same disk-derived live set as the real removal, so it raises the
    /// same error if the store is not in a state where orphan cleanup is safe
    /// (e.g. a collection listed in the index whose .rgsi file is unreadable).
    ///
    /// ADVISORY. This takes no lock -- it is meant for confirmation prompts, and
    /// blocking every concurrent writer for the length of a full-store scan to
    /// answer a question the user may decline would be absurd. The authoritative
    /// scan runs again inside remove_collection() under the lock, and the two may
    /// legitimately differ: a collection committed in between makes some planned
    /// orphan live again, and the real removal correctly spares it. Treat a
    /// shortfall as ordinary concurrency, not corruption.
    ///
    /// Args:
    ///     digest: The collection's SHA-512/24u digest string.
    ///
    /// Returns:
    ///     list[str]: Sequence digests that would be unlinked.
    ///
    /// Example:
    ///     >>> doomed = store.plan_orphan_removal("abc123")
    ///     >>> print(f"{len(doomed)} sequences would be deleted")
    fn plan_orphan_removal(&self, py: Python<'_>, digest: &str) -> PyResult<Vec<String>> {
        self.lock(py).plan_orphan_removal(digest).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Error planning orphan removal: {}",
                e
            ))
        })
    }

    /// Hold this store's exclusive writer lock across several mutations.
    ///
    /// Individual mutations already commit under the lock, so this is only needed
    /// when a sequence of them must be atomic with respect to other processes
    /// writing the same store directory.
    ///
    /// Args:
    ///     operation: A short label recorded in the lock file, shown to whoever
    ///         is blocked waiting for it (e.g. "build_aliases").
    ///
    /// Example:
    ///     >>> store.lock_for_batch("build_aliases")
    ///     >>> try:
    ///     ...     for ns, alias, digest in rows:
    ///     ...         store.add_collection_alias(ns, alias, digest)
    ///     ... finally:
    ///     ...     store.release_batch_lock()
    #[pyo3(signature = (operation="batch"))]
    fn lock_for_batch(&self, py: Python<'_>, operation: &str) -> PyResult<()> {
        self.with_store(py, |s| s.lock_for_batch(operation)).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error acquiring store lock: {}", e))
        })
    }

    /// Release a lock taken by lock_for_batch().
    fn release_batch_lock(&self, py: Python<'_>) {
        self.lock(py).release_batch_lock();
    }

    /// Whether this store currently holds a batch write lock.
    fn holds_batch_lock(&self, py: Python<'_>) -> bool {
        self.lock(py).holds_batch_lock()
    }

    /// Set how long commits wait for another process's write lock.
    ///
    /// Args:
    ///     timeout_seconds: Seconds to wait before giving up. 0 = wait forever.
    fn set_lock_timeout(&self, py: Python<'_>, timeout_seconds: u64) {
        let opts = gtars_refget::store::LockOptions::default().timeout_secs(timeout_seconds);
        self.lock(py).set_lock_options(opts);
    }

    /// Allow re-pointing an existing alias (in memory, or one another writer
    /// already published) to a different digest, instead of raising on the
    /// conflict. A load that maps one alias to two digests still raises.
    fn set_force_alias(&self, py: Python<'_>, force: bool) {
        self.lock(py).set_force_alias(force);
    }

    /// Import a collection from another store, including sequences, aliases, and FHR metadata.
    ///
    /// Args:
    ///     source: The source RefgetStore to import from.
    ///     digest: The collection digest to import.
    fn import_collection(&self, py: Python<'_>, source: &PyRefgetStore, digest: &str) -> PyResult<()> {
        if std::ptr::eq(self, source) {
            return Err(PyValueError::new_err(
                "Cannot import a collection from a store into itself",
            ));
        }
        py.detach(|| {
            // Lock both stores in address order, so two threads importing in
            // opposite directions cannot deadlock.
            let (mut dst, mut src) = if (self as *const Self) < (source as *const Self) {
                let dst = lock_unpoisoned(&self.inner);
                (dst, lock_unpoisoned(&source.inner))
            } else {
                let src = lock_unpoisoned(&source.inner);
                (lock_unpoisoned(&self.inner), src)
            };
            dst.import_collection(&mut src, digest)
        })
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Error importing collection: {}",
                    e
                ))
            })
    }

    /// Get metadata for a collection by digest.
    ///
    /// Returns lightweight metadata without loading the full collection.
    /// Use this for quick lookups of collection information.
    ///
    /// Args:
    ///     collection_digest: The collection's SHA-512/24u digest.
    ///
    /// Returns:
    ///     Optional[SequenceCollectionMetadata]: Collection metadata if found, None otherwise.
    ///
    /// Example:
    ///     >>> meta = store.get_collection_metadata("uC_UorBNf3YUu1YIDainBhI94CedlNeH")
    ///     >>> if meta:
    ///     ...     print(f"Collection has {meta.n_sequences} sequences")
    fn get_collection_metadata(
        &self,
        py: Python<'_>,
        collection_digest: &str,
    ) -> Option<PySequenceCollectionMetadata> {
        self.lock(py)
            .get_collection_metadata(collection_digest)
            .map(|meta| PySequenceCollectionMetadata::from(meta.clone()))
    }

    /// Check if a collection is fully loaded.
    ///
    /// Returns True if the collection's sequence list is loaded in memory,
    /// False if it's only metadata (stub).
    ///
    /// Args:
    ///     collection_digest: The collection's SHA-512/24u digest.
    ///
    /// Returns:
    ///     bool: True if loaded, False otherwise.
    fn is_collection_loaded(&self, py: Python<'_>, collection_digest: &str) -> bool {
        self.lock(py).is_collection_loaded(collection_digest)
    }

    /// Iterate over all collections with their sequences loaded.
    ///
    /// This loads all collection data upfront and returns a list of
    /// SequenceCollection objects with full sequence data.
    ///
    /// For browsing without loading data, use list_collections() instead.
    ///
    /// Returns:
    ///     list[SequenceCollection]: All collections with loaded sequences.
    ///
    /// Example:
    ///     >>> for coll in store.iter_collections():
    ///     ...     print(f"{coll.digest}: {len(coll.sequences)} sequences")
    fn iter_collections(&self, py: Python<'_>) -> PyResult<Vec<PySequenceCollection>> {
        self.with_store(py, |s| s.iter_collections().map(|c| c.map(PySequenceCollection::from)).collect::<anyhow::Result<_>>())
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{e:#}")))
    }

    /// Iterate over all sequences with their data loaded.
    ///
    /// This ensures all sequence data is loaded and returns a list of
    /// SequenceRecord objects with full sequence data.
    ///
    /// For browsing without loading data, use list_sequences() instead.
    ///
    /// Returns:
    ///     list[SequenceRecord]: All sequences with loaded data.
    ///
    /// Example:
    ///     >>> for seq in store.iter_sequences():
    ///     ...     print(f"{seq.metadata.name}: {seq.decode()[:20]}...")
    fn iter_sequences(&self, py: Python<'_>) -> PyResult<Vec<PySequenceRecord>> {
        self.with_store(py, |s| s.iter_sequences().map(|r| r.map(PySequenceRecord::from)).collect::<anyhow::Result<_>>())
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{e:#}")))
    }

    /// Returns statistics about the store.
    ///
    /// Returns:
    ///     dict: Dictionary with keys 'n_sequences', 'n_sequences_in_memory',
    ///         'n_collections', 'n_collections_in_memory', 'storage_mode',
    ///         'logical_sequence_bytes'.
    ///
    /// Note:
    ///     These are a snapshot of CURRENT RAM residency, not a record of what
    ///     an import run did. n_sequences and n_collections are the totals
    ///     (stubs included). n_sequences_in_memory counts only sequences whose
    ///     bytes are held in RAM; it is structurally always 0 for a disk-backed
    ///     store, because importing writes bytes to disk and keeps only a stub.
    ///     n_collections_in_memory counts collections whose sequence list is in
    ///     RAM; it resets on process start and also counts collections merely
    ///     touched by a read, so it is NOT a count of collections ingested.
    ///     For per-run ingest counts, use the report returned by
    ///     add_sequence_collections_from_fastas.
    ///
    /// Example:
    ///     >>> stats = store.stats()
    ///     >>> print(f"Store has {stats['n_sequences']} sequences")
    ///     >>> print(f"Collections: {stats['n_collections']} total, {stats['n_collections_in_memory']} in memory")
    fn stats(&self, py: Python<'_>) -> std::collections::HashMap<String, String> {
        let extended_stats = self.lock(py).stats();
        let mut stats = std::collections::HashMap::new();
        stats.insert(
            "n_sequences".to_string(),
            extended_stats.n_sequences.to_string(),
        );
        stats.insert(
            "n_sequences_in_memory".to_string(),
            extended_stats.n_sequences_in_memory.to_string(),
        );
        stats.insert(
            "n_collections".to_string(),
            extended_stats.n_collections.to_string(),
        );
        stats.insert(
            "n_collections_in_memory".to_string(),
            extended_stats.n_collections_in_memory.to_string(),
        );
        stats.insert("storage_mode".to_string(), extended_stats.storage_mode);
        stats.insert(
            "logical_sequence_bytes".to_string(),
            extended_stats.logical_sequence_bytes.to_string(),
        );
        stats
    }

    /// Get store state metadata (digests and modified timestamp) from rgstore.json.
    ///
    /// Returns:
    ///     dict: Keys include 'modified', 'collections_digest', 'sequences_digest',
    ///         'aliases_digest', 'fhr_digest'. Missing values are omitted.
    fn store_metadata(&self, py: Python<'_>) -> PyResult<std::collections::HashMap<String, String>> {
        self.with_store(py, |s| s.store_metadata()).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e))
        })
    }

    /// Get level 1 representation (attribute digests) for a collection.
    ///
    /// Returns a dict with spec-compliant field names (names, lengths, sequences,
    /// plus optional ancillary digests).
    fn get_collection_level1(&self, py: Python<'_>, digest: &str) -> PyResult<Py<PyAny>> {
        let lvl1 = self.lock(py).get_collection_level1(digest).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e))
        })?;
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("names", &lvl1.names)?;
        dict.set_item("lengths", &lvl1.lengths)?;
        dict.set_item("sequences", &lvl1.sequences)?;
        if let Some(ref v) = lvl1.name_length_pairs {
            dict.set_item("name_length_pairs", v)?;
        }
        if let Some(ref v) = lvl1.sorted_name_length_pairs {
            dict.set_item("sorted_name_length_pairs", v)?;
        }
        if let Some(ref v) = lvl1.sorted_sequences {
            dict.set_item("sorted_sequences", v)?;
        }
        Ok(dict.into())
    }

    /// Get level 2 representation (full arrays, spec format) for a collection.
    ///
    /// Returns a dict with names (list[str]), lengths (list[int]), sequences (list[str]).
    fn get_collection_level2(&self, py: Python<'_>, digest: &str) -> PyResult<Py<PyAny>> {
        let lvl2 = self.with_store(py, |s| s.get_collection_level2(digest)).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e))
        })?;
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("names", &lvl2.names)?;
        dict.set_item("lengths", &lvl2.lengths)?;
        dict.set_item("sequences", &lvl2.sequences)?;
        Ok(dict.into())
    }

    /// Match collection-local sequence names by identical content digest.
    fn match_sequence_names(
        &self,
        py: Python<'_>,
        digest_a: &str,
        digest_b: &str,
    ) -> PyResult<Py<PyAny>> {
        let result = self
            .with_store(py, |s| s.match_sequence_names(digest_a, digest_b))
            .map_err(|e| pyo3::exceptions::PyKeyError::new_err(format!("{}", e)))?;
        name_match_to_python(py, &result)
    }

    /// Compare two collections by digest.
    ///
    /// Returns a dict following the seqcol spec comparison format with keys:
    /// digests, attributes, array_elements.
    fn compare(&self, py: Python<'_>, digest_a: &str, digest_b: &str) -> PyResult<Py<PyAny>> {
        let comparison = self.with_store(py, |s| s.compare(digest_a, digest_b)).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e))
        })?;
        let digests = pyo3::types::PyDict::new(py);
        digests.set_item("a", &comparison.digests.a)?;
        digests.set_item("b", &comparison.digests.b)?;

        let attributes = pyo3::types::PyDict::new(py);
        attributes.set_item("a_only", &comparison.attributes.a_only)?;
        attributes.set_item("b_only", &comparison.attributes.b_only)?;
        attributes.set_item("a_and_b", &comparison.attributes.a_and_b)?;

        let elements = pyo3::types::PyDict::new(py);
        elements.set_item("a_count", comparison.array_elements.a_count.into_py_dict(py)?)?;
        elements.set_item("b_count", comparison.array_elements.b_count.into_py_dict(py)?)?;
        elements.set_item("a_and_b_count", comparison.array_elements.a_and_b_count.into_py_dict(py)?)?;
        elements.set_item("a_and_b_same_order", comparison.array_elements.a_and_b_same_order.into_py_dict(py)?)?;

        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("digests", digests)?;
        dict.set_item("attributes", attributes)?;
        dict.set_item("array_elements", elements)?;
        Ok(dict.into())
    }

    /// Find collections by attribute digest.
    ///
    /// Args:
    ///     attr_name: Attribute name (names, lengths, sequences,
    ///         name_length_pairs, sorted_name_length_pairs, sorted_sequences).
    ///     attr_digest: The digest to search for.
    ///
    /// Returns:
    ///     list[str]: Collection digests that have the matching attribute.
    fn find_collections_by_attribute(
        &self,
        py: Python<'_>,
        attr_name: &str,
        attr_digest: &str,
    ) -> PyResult<Vec<String>> {
        self.lock(py)
            .find_collections_by_attribute(attr_name, attr_digest)
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e))
            })
    }

    /// Get attribute array by digest.
    ///
    /// Returns the raw array for a given attribute, or None if not found.
    fn get_attribute(
        &self,
        py: Python<'_>,
        attr_name: &str,
        attr_digest: &str,
    ) -> PyResult<Option<Py<PyAny>>> {
        let result = self
            .with_store(py, |s| s.get_attribute(attr_name, attr_digest))
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyValueError, _>(format!("{}", e))
            })?;

        match result {
            None => Ok(None),
            Some(value) => {
                let json_str = serde_json::to_string(&value).map_err(|e| {
                    PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
                        "Failed to serialize attribute value: {}",
                        e
                    ))
                })?;
                let py_obj = json_string_to_py(py, &json_str)?;
                Ok(Some(py_obj))
            }
        }
    }

    /// Enable computation of ancillary digests.
    fn enable_ancillary_digests(&self, py: Python<'_>) {
        self.lock(py).enable_ancillary_digests();
    }

    /// Disable computation of ancillary digests.
    fn disable_ancillary_digests(&self, py: Python<'_>) {
        self.lock(py).disable_ancillary_digests();
    }

    /// Returns whether ancillary digests are enabled.
    fn has_ancillary_digests(&self, py: Python<'_>) -> bool {
        self.lock(py).has_ancillary_digests()
    }

    /// Returns whether the on-disk attribute index is enabled.
    fn has_attribute_index(&self, py: Python<'_>) -> bool {
        self.lock(py).has_attribute_index()
    }

    /// Enable indexed attribute lookup (not yet implemented).
    fn enable_attribute_index(&self, py: Python<'_>) {
        self.lock(py).enable_attribute_index();
    }

    /// Disable indexed attribute lookup, using brute-force scan instead.
    fn disable_attribute_index(&self, py: Python<'_>) {
        self.lock(py).disable_attribute_index();
    }

    /// Write the store using its configured paths.
    ///
    /// Convenience method for disk-backed stores.
    /// Uses the store's own local_path and seqdata_path_template.
    fn write(&self, py: Python<'_>) -> PyResult<()> {
        self.with_store(py, |s| s.write()).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error writing store: {}", e))
        })
    }

    /// Write the store to a directory on disk.
    ///
    /// Persists all sequences and metadata using the RefgetStore directory
    /// format.
    ///
    /// Args:
    ///     root_path (str or Path): Directory path to write the store to.
    ///     seqdata_path_template (str, optional): Path template for sequence
    ///         files. Uses the default template when omitted.
    ///
    /// Example:
    ///     >>> store.write_store_to_dir("/data/my_store")
    ///     >>> store.write_store_to_dir("/data/my_store", "sequences/%s2/%s.seq")
    #[pyo3(signature = (root_path, seqdata_path_template=None))]
    fn write_store_to_dir(
        &self,
        py: Python<'_>,
        root_path: &Bound<'_, PyAny>,
        seqdata_path_template: Option<&str>,
    ) -> PyResult<()> {
        let root_path = root_path.to_string();
        self.with_store(py, |s| s.write_store_to_dir(root_path, seqdata_path_template))
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error writing store: {}", e))
            })
    }

    /// Load a local RefgetStore from a directory.
    ///
    /// Loads metadata from the local store immediately; sequence data is loaded
    /// on-demand when first accessed. This is efficient for large genomes where
    /// you may only need specific sequences.
    ///
    /// Args:
    ///     path (str or Path): Local directory containing the refget store (must have
    ///         rgstore.json; sequences.rgsi and collections.rgci are read if present).
    ///
    /// Returns:
    ///         RefgetStore: Store with metadata loaded, sequences lazy-loaded.
    ///
    /// Raises:
    ///     IOError: If the store directory or index files cannot be read.
    ///
    /// Example:
    ///     >>> from gtars.refget import RefgetStore
    ///     >>> store = RefgetStore.open_local("/data/hg38_store")
    ///     >>> seq = store.get_substring("chr1_digest", 0, 1000)
    #[classmethod]
    fn open_local(_cls: &Bound<'_, PyType>, path: &Bound<'_, PyAny>) -> PyResult<Self> {
        let path = path.to_string();
        let store = _cls.py().detach(|| RefgetStore::open_local(path)).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Error opening local store: {}",
                e
            ))
        })?;
        Ok(Self { inner: Mutex::new(store) })
    }

    /// Open a remote RefgetStore with local caching.
    ///
    /// Fetches the store manifest (rgstore.json) and collection index
    /// (collections.rgci) immediately. The sequence index (sequences.rgsi) is
    /// fetched on first sequence access, and sequence data (.seq files) are
    /// fetched on demand and cached locally. This is ideal for working with large
    /// remote genomes where you only need specific sequences.
    ///
    /// By default, persistence is enabled (sequences are cached to disk).
    /// Call `disable_persistence()` after loading to keep only in memory.
    ///
    /// Args:
    ///     cache_path (str or Path): Local directory to cache downloaded metadata and sequences.
    ///         Created if it doesn't exist.
    ///     remote_url (str): Base URL of the remote refget store (e.g.,
    ///         "https://example.com/hg38" or "s3://bucket/hg38").
    ///
    /// Returns:
    ///     RefgetStore: Store with metadata loaded, sequences fetched on-demand.
    ///
    /// Raises:
    ///     IOError: If remote metadata cannot be fetched or cache cannot be written.
    ///
    /// Example:
    ///     >>> from gtars.refget import RefgetStore
    ///     >>> # With disk caching (default)
    ///     >>> store = RefgetStore.open_remote(
    ///     ...     "/data/cache/hg38",
    ///     ...     "https://refget-server.com/hg38"
    ///     ... )
    ///     >>> # Memory-only mode (no sequence data caching to disk)
    ///     >>> store = RefgetStore.open_remote(
    ///     ...     "/tmp/cache",
    ///     ...     "https://refget-server.com/hg38"
    ///     ... )
    ///     >>> store.disable_persistence()
    #[classmethod]
    fn open_remote(
        _cls: &Bound<'_, PyType>,
        cache_path: &Bound<'_, PyAny>,
        remote_url: &Bound<'_, PyAny>,
    ) -> PyResult<Self> {
        let cache_path_str = cache_path.to_string();
        let remote_url = remote_url.to_string();

        // Validate cache_path is not empty
        if cache_path_str.trim().is_empty() {
            return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(
                "cache_path cannot be empty",
            ));
        }

        // Expand tilde in path (Python users often pass paths with ~)
        let cache_path_expanded = if cache_path_str.starts_with("~/") {
            if let Some(home) = std::env::var_os("HOME") {
                let home_str = home.to_string_lossy();
                cache_path_str.replacen("~", &home_str, 1)
            } else {
                cache_path_str
            }
        } else if cache_path_str == "~" {
            if let Some(home) = std::env::var_os("HOME") {
                home.to_string_lossy().to_string()
            } else {
                return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(
                    "Cannot expand '~': HOME environment variable not set",
                ));
            }
        } else {
            cache_path_str
        };

        let store = _cls
            .py()
            .detach(|| RefgetStore::open_remote(&cache_path_expanded, remote_url))
            .map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                "Error opening remote store: {}",
                e
            ))
        })?;
        Ok(Self { inner: Mutex::new(store) })
    }

    /// Export sequences from BED file regions to a FASTA file.
    ///
    /// Reads a BED file defining genomic regions and writes one record per
    /// region, labeled by `label` with `:start-end` appended. The default
    /// label is the sequence name, so headers look like `>chr1:0-10`.
    ///
    /// Args:
    ///     collection_digest: The collection's SHA-512/24u digest.
    ///     bed_file_path: Path to BED file defining regions.
    ///     output_file_path: Path to write the output FASTA file; "-" writes to stdout.
    ///     label: Label template (default "{name}"); see `export_fasta`.
    ///         Pass "{seq}" to label regions by sequence digest.
    ///
    /// Returns:
    ///     dict: Summary counts (n_records, n_bases, n_fallbacks, n_deduplicated).
    ///
    /// Raises:
    ///     ValueError: If the label template is invalid.
    ///     IOError: If files cannot be read/written or sequences not found.
    ///
    /// Example:
    ///     >>> store.export_fasta_from_regions(
    ///     ...     "uC_UorBNf3YUu1YIDainBhI94CedlNeH",
    ///     ...     "regions.bed",
    ///     ...     "output.fa",
    ///     ... )
    #[pyo3(signature = (collection_digest, bed_file_path, output_file_path, label="{name}"))]
    fn export_fasta_from_regions<'py>(
        &self,
        py: Python<'py>,
        collection_digest: &str,
        bed_file_path: &Bound<'_, PyAny>,
        output_file_path: &Bound<'_, PyAny>,
        label: &str,
    ) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
        let bed_file_path = bed_file_path.to_string();
        let output_file_path = output_file_path.to_string();
        let label = LabelTemplate::parse(label).map_err(export_err)?;
        let summary = self
            .with_store(py, |s| {
                s.export_fasta_from_regions(collection_digest, &bed_file_path, &output_file_path, &label)
            })
            .map_err(export_err)?;
        summary_dict(py, &summary)
    }

    /// Get substrings for BED file regions as a list.
    ///
    /// Reads a BED file and returns a list of sequences for each region.
    /// This is a convenience wrapper around the iterator for cases where
    /// you want all results in memory at once.
    ///
    /// Note: For large BED files, consider using the Rust API's iterator
    /// directly to avoid loading all results into memory.
    ///
    /// Args:
    ///     collection_digest: The collection's SHA-512/24u digest.
    ///     bed_file_path: Path to BED file defining regions.
    ///
    /// Returns:
    ///     list[RetrievedSequence]: List of sequences with region metadata.
    ///
    /// Raises:
    ///     IOError: If files cannot be read or sequences not found.
    ///
    /// Example:
    ///     >>> sequences = store.substrings_from_regions(
    ///     ...     "uC_UorBNf3YUu1YIDainBhI94CedlNeH",
    ///     ...     "regions.bed"
    ///     ... )
    ///     >>> for seq in sequences:
    ///     ...     print(f"{seq.chrom_name}:{seq.start}-{seq.end}")
    fn substrings_from_regions(
        &self,
        py: Python<'_>,
        collection_digest: &str,
        bed_file_path: &Bound<'_, PyAny>,
    ) -> PyResult<Vec<PyRetrievedSequence>> {
        let bed_file_path = bed_file_path.to_string();
        self.with_store(py, |s| {
            // Load the collection and the sequence index (metadata stubs) so each
            // region resolves; bodies stay lazy because get_substring reads ranges.
            if !s.is_collection_loaded(collection_digest) {
                s.load_collection(collection_digest).map_err(|e| {
                    pyo3::exceptions::PyKeyError::new_err(format!("{}", e))
                })?;
            }
            s.load_sequence_index().map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error loading index: {}", e))
            })?;
            let iter = s
                .substrings_from_regions(collection_digest, &bed_file_path)
                .map_err(|e| {
                    PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                        "Error getting substrings from regions: {}",
                        e
                    ))
                })?;

            // Collect results, logging errors to stderr (matches Rust export_fasta_from_regions behavior)
            let mut py_results: Vec<PyRetrievedSequence> = Vec::new();
            for item in iter {
                match item {
                    Ok(retrieved) => py_results.push(PyRetrievedSequence::from(retrieved)),
                    Err(e) => eprintln!("{}", e),
                }
            }
            Ok(py_results)
        })
    }

    /// Export sequences as FASTA, to a file or to stdout.
    ///
    /// Choose records with exactly one of `collections`, `seq_digests` or
    /// `all`, and choose how they are labeled with `label`. Exports stream one
    /// sequence at a time (memory stays flat) and leave the store's loaded
    /// state unchanged; a remote store's sequences are not cached to disk.
    ///
    /// Label fields: `{seq}` sequence digest as a refget ID (`SQ.…`, the
    /// default), `{seq:NS}` the sequence's alias in namespace NS, `{col}`
    /// collection digest, `{col:NS}` the collection's alias in namespace NS,
    /// `{name}` the sequence's name in its collection. Literal text is copied
    /// as-is. A missing alias falls back to the digest; records with no
    /// collection get `{seq}`. The same label for the same sequence is written
    /// once; the same label for different sequences is an error, raised before
    /// any output.
    ///
    /// Args:
    ///     output_path: Path to write the FASTA file ('.gz' compresses); "-" writes to stdout.
    ///     collections: Collection digest(s) to export.
    ///     names: Only these sequence names in each selected collection.
    ///     seq_digests: Sequence digests to export (no collection context).
    ///     all: Export every collection plus sequences in no collection.
    ///     label: Label template (default "{seq}").
    ///     molecule: "dna" or "protein" to keep only that molecule type.
    ///     line_width: Bases per line (default 80; 0 = one line per sequence).
    ///
    /// Returns:
    ///     dict: Summary counts (n_records, n_bases, n_fallbacks, n_deduplicated).
    ///
    /// Raises:
    ///     ValueError: Bad selection, label template, namespace, molecule, or a label clash.
    ///     BrokenPipeError: The reader closed stdout (for example `| head`).
    ///     IOError: If the file cannot be written or sequences are not found.
    ///
    /// Example:
    ///     >>> store.export_fasta("hg38.fa", collections=[digest], label="{name}")
    ///     >>> store.export_fasta("-", all=True)  # every sequence once, labeled SQ.…
    ///     >>> store.export_fasta("all.fa", all=True, label="{col:ucsc}/{name}")
    #[pyo3(signature = (output_path, collections=None, names=None, seq_digests=None, all=false, label="{seq}", molecule=None, line_width=80))]
    #[allow(clippy::too_many_arguments)]
    fn export_fasta<'py>(
        &self,
        py: Python<'py>,
        output_path: &Bound<'_, PyAny>,
        collections: Option<&Bound<'_, PyAny>>,
        names: Option<Vec<String>>,
        seq_digests: Option<Vec<String>>,
        all: bool,
        label: &str,
        molecule: Option<&str>,
        line_width: usize,
    ) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
        let output_path = output_path.to_string();
        let collections: Option<Vec<String>> = match collections {
            None => None,
            Some(c) if c.is_instance_of::<PyString>() => Some(vec![c.extract()?]),
            Some(c) => Some(c.extract()?),
        };
        let selection = ExportSelection::from_parts(collections, names, seq_digests, all)
            .map_err(export_err)?;
        let opts = ExportOptions {
            label: LabelTemplate::parse(label).map_err(export_err)?,
            molecule: Molecule::from_opt(molecule).map_err(export_err)?,
            line_width,
        };
        let summary = self
            .with_store(py, |s| s.export_fasta(&selection, &output_path, &opts))
            .map_err(export_err)?;
        summary_dict(py, &summary)
    }

    // =========================================================================
    // Alias API
    // =========================================================================

    // --- Sequence aliases ---

    /// Add a sequence alias: namespace/alias → sequence digest.
    #[pyo3(signature = (namespace, alias, digest))]
    fn add_sequence_alias(
        &self,
        py: Python<'_>,
        namespace: &str,
        alias: &str,
        digest: &str,
    ) -> PyResult<()> {
        self.with_store(py, |s| s.add_sequence_alias(namespace, alias, digest))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    /// Resolve a sequence alias to sequence metadata (no data loading).
    fn get_sequence_metadata_by_alias(
        &self,
        py: Python<'_>,
        namespace: &str,
        alias: &str,
    ) -> Option<PySequenceMetadata> {
        self.lock(py)
            .get_sequence_metadata_by_alias(namespace, alias)
            .map(|m| PySequenceMetadata::from(m.clone()))
    }

    /// Resolve a sequence alias and return the loaded sequence record.
    fn get_sequence_by_alias(
        &self,
        py: Python<'_>,
        namespace: &str,
        alias: &str,
    ) -> PyResult<Option<PySequenceRecord>> {
        self.with_store(py, |s| sequence_by_alias(s, namespace, alias))
    }

    /// Reverse lookup: find all aliases pointing to this sequence digest.
    fn get_aliases_for_sequence(&self, py: Python<'_>, digest: &str) -> Vec<(String, String)> {
        self.lock(py).get_aliases_for_sequence(digest)
    }

    /// List all sequence alias namespaces.
    fn list_sequence_alias_namespaces(&self, py: Python<'_>) -> Vec<String> {
        self.lock(py).list_sequence_alias_namespaces()
    }

    /// List all aliases in a sequence alias namespace.
    fn list_sequence_aliases(&self, py: Python<'_>, namespace: &str) -> Option<Vec<String>> {
        self.lock(py).list_sequence_aliases(namespace)
    }

    /// Remove a single sequence alias. Returns true if it existed.
    fn remove_sequence_alias(&self, py: Python<'_>, namespace: &str, alias: &str) -> PyResult<bool> {
        self.with_store(py, |s| s.remove_sequence_alias(namespace, alias))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    /// Load sequence aliases from a TSV file into a namespace.
    #[pyo3(signature = (namespace, path))]
    fn load_sequence_aliases(&self, py: Python<'_>, namespace: &str, path: &str) -> PyResult<usize> {
        self.with_store(py, |s| s.load_sequence_aliases(namespace, path))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    // --- Collection aliases ---

    /// Add a collection alias: namespace/alias → collection digest.
    #[pyo3(signature = (namespace, alias, digest))]
    fn add_collection_alias(
        &self,
        py: Python<'_>,
        namespace: &str,
        alias: &str,
        digest: &str,
    ) -> PyResult<()> {
        self.with_store(py, |s| s.add_collection_alias(namespace, alias, digest))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    /// Resolve a collection alias to collection metadata (no data loading).
    fn get_collection_metadata_by_alias(
        &self,
        py: Python<'_>,
        namespace: &str,
        alias: &str,
    ) -> Option<PySequenceCollectionMetadata> {
        self.lock(py)
            .get_collection_metadata_by_alias(namespace, alias)
            .map(|m| PySequenceCollectionMetadata::from(m.clone()))
    }

    /// Resolve a collection alias and return the loaded collection.
    fn get_collection_by_alias(
        &self,
        py: Python<'_>,
        namespace: &str,
        alias: &str,
    ) -> Option<PySequenceCollection> {
        self.with_store(py, |s| s.get_collection_by_alias(namespace, alias).ok())
            .map(PySequenceCollection::from)
    }

    /// Reverse lookup: find all aliases pointing to this collection digest.
    fn get_aliases_for_collection(&self, py: Python<'_>, digest: &str) -> Vec<(String, String)> {
        self.lock(py).get_aliases_for_collection(digest)
    }

    /// List all collection alias namespaces.
    fn list_collection_alias_namespaces(&self, py: Python<'_>) -> Vec<String> {
        self.lock(py).list_collection_alias_namespaces()
    }

    /// List all aliases in a collection alias namespace.
    fn list_collection_aliases(&self, py: Python<'_>, namespace: &str) -> Option<Vec<String>> {
        self.lock(py).list_collection_aliases(namespace)
    }

    /// Remove a single collection alias. Returns true if it existed.
    fn remove_collection_alias(&self, py: Python<'_>, namespace: &str, alias: &str) -> PyResult<bool> {
        self.with_store(py, |s| s.remove_collection_alias(namespace, alias))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    /// Load collection aliases from a TSV file into a namespace.
    #[pyo3(signature = (namespace, path))]
    fn load_collection_aliases(&self, py: Python<'_>, namespace: &str, path: &str) -> PyResult<usize> {
        self.with_store(py, |s| s.load_collection_aliases(namespace, path))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    // =========================================================================
    // FHR Metadata API
    // =========================================================================

    /// Set FHR metadata for a collection.
    #[pyo3(signature = (collection_digest, metadata))]
    fn set_fhr_metadata(
        &self,
        py: Python<'_>,
        collection_digest: &str,
        metadata: &PyFhrMetadata,
    ) -> PyResult<()> {
        let metadata = metadata.inner.clone();
        self.with_store(py, |s| s.set_fhr_metadata(collection_digest, metadata))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(e.to_string()))
    }

    /// Get FHR metadata for a collection.
    fn get_fhr_metadata(&self, py: Python<'_>, collection_digest: &str) -> Option<PyFhrMetadata> {
        self.lock(py)
            .get_fhr_metadata(collection_digest)
            .map(|fhr| PyFhrMetadata {
                inner: fhr.clone(),
            })
    }

    /// Remove FHR metadata for a collection.
    fn remove_fhr_metadata(&self, py: Python<'_>, collection_digest: &str) -> bool {
        self.with_store(py, |s| s.remove_fhr_metadata(collection_digest))
    }

    /// List all collection digests that have FHR metadata.
    fn list_fhr_metadata(&self, py: Python<'_>) -> Vec<String> {
        self.lock(py).list_fhr_metadata()
    }

    /// Load FHR metadata from a JSON file and attach it to a collection.
    #[pyo3(signature = (collection_digest, path))]
    fn load_fhr_metadata(&self, py: Python<'_>, collection_digest: &str, path: &str) -> PyResult<()> {
        self.with_store(py, |s| s.load_fhr_metadata(collection_digest, path))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(e.to_string()))
    }

    /// Return available alias namespaces from the store manifest.
    ///
    /// Returns:
    ///     dict: {'sequences': [...], 'collections': [...]}
    fn available_alias_namespaces(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let (seq_list, coll_list) = {
            let store = self.lock(py);
            let aliases = store.available_alias_namespaces();
            (aliases.sequences.to_vec(), aliases.collections.to_vec())
        };
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("sequences", seq_list)?;
        dict.set_item("collections", coll_list)?;
        Ok(dict.into())
    }

    /// Pull alias sidecars from the remote store.
    ///
    /// Args:
    ///     namespace: Optional namespace to pull. If None, pulls all advertised namespaces.
    ///     strategy: 'keep-ours' (default), 'keep-theirs', or 'notify'.
    ///
    /// Returns:
    ///     dict: {pulled, skipped, not_found, conflicts}
    #[pyo3(signature = (namespace=None, strategy="keep-ours"))]
    fn pull_aliases(&self, py: Python<'_>, namespace: Option<&str>, strategy: &str) -> PyResult<Py<PyAny>> {
        let sync_strategy = parse_sync_strategy(strategy)?;
        let result = self
            .with_store(py, |s| s.pull_aliases(namespace, sync_strategy))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(e.to_string()))?;
        pull_result_to_pyobject(result)
    }

    /// Pull FHR metadata sidecars from the remote store.
    ///
    /// Args:
    ///     digest: Optional collection digest. If None, pulls FHR for all known collections.
    ///     strategy: 'keep-ours' (default), 'keep-theirs', or 'notify'.
    ///
    /// Returns:
    ///     dict: {pulled, skipped, not_found, conflicts}
    #[pyo3(signature = (digest=None, strategy="keep-ours"))]
    fn pull_fhr(&self, py: Python<'_>, digest: Option<&str>, strategy: &str) -> PyResult<Py<PyAny>> {
        let sync_strategy = parse_sync_strategy(strategy)?;
        let result = self
            .with_store(py, |s| s.pull_fhr(digest, sync_strategy))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(e.to_string()))?;
        pull_result_to_pyobject(result)
    }

    /// Convert to a ReadonlyRefgetStore for concurrent read access.
    ///
    /// After calling this, the original store is replaced with an empty in-memory
    /// store and should not be used further. The returned ReadonlyRefgetStore
    /// provides all read methods with `&self` (no mutable borrow required).
    ///
    /// Call `load_all_collections()` (and optionally `load_all_sequences()`)
    /// before converting.
    ///
    /// Returns:
    ///     ReadonlyRefgetStore: An immutable store suitable for concurrent access.
    ///
    /// Example:
    ///     >>> store = RefgetStore.open_remote(cache, url)
    ///     >>> store.load_all_collections()
    ///     >>> readonly = store.into_readonly()
    ///     >>> coll = readonly.get_collection("abc123")  # no mutable borrow needed
    fn into_readonly(&self, py: Python<'_>) -> PyResult<PyReadonlyRefgetStore> {
        let store = std::mem::replace(&mut *self.lock(py), RefgetStore::in_memory());
        Ok(PyReadonlyRefgetStore {
            store: store.into_readonly(),
        })
    }

    fn __str__(&self, py: Python<'_>) -> String {
        format!("{}", *self.lock(py))
    }

    fn __repr__(&self, py: Python<'_>) -> String {
        let store = self.lock(py);
        let stats = store.stats();
        let persist_str = if store.is_persisting() {
            "persist=on"
        } else {
            "persist=off"
        };
        let quiet_str = if store.is_quiet() {
            "quiet=on"
        } else {
            "quiet=off"
        };

        let location = if let Some(remote) = store.remote_source() {
            let cache = store
                .local_path()
                .map(|p| p.display().to_string())
                .unwrap_or_else(|| "None".to_string());
            format!("cache='{}', remote='{}'", cache, remote)
        } else if let Some(path) = store.local_path() {
            format!("cache='{}'", path.display())
        } else {
            "memory-only".to_string()
        };

        format!(
            "RefgetStore(n_sequences={}, n_sequences_in_memory={}, n_collections={}, n_collections_in_memory={}, mode={}, {}, {}, {})",
            stats.n_sequences, stats.n_sequences_in_memory, stats.n_collections, stats.n_collections_in_memory, stats.storage_mode, persist_str, quiet_str, location
        )
    }

    /// Return the number of sequences in the store.
    ///
    /// Allows using `len(store)` in Python to get the total number of sequences
    /// across all collections.
    ///
    /// Returns:
    ///     int: Total number of sequences in the store.
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> store.add_sequence_collection_from_fasta("genome.fa")
    ///     >>> print(f"Store contains {len(store)} sequences")
    fn __len__(&self, py: Python<'_>) -> PyResult<usize> {
        Ok(self.list_sequences(py)?.len())
    }

    /// Clear sequence data from the store to free memory.
    ///
    /// Drops all loaded sequence bytes and the decoded cache while preserving
    /// metadata (sequences, collections, name lookups, aliases).
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> store.add_sequence_collection_from_fasta("genome.fa")
    ///     >>> store.clear()  # frees sequence data, keeps metadata
    fn clear(&self, py: Python<'_>) {
        self.lock(py).clear();
    }

    /// Iterate over all sequences in the store.
    ///
    /// Allows using `for sequence in store:` in Python to iterate over all
    /// sequence metadata in the store.
    ///
    /// Yields:
    ///     SequenceMetadata: Metadata for each sequence in the store.
    ///
    /// Example:
    ///     >>> store = RefgetStore.in_memory()
    ///     >>> store.add_sequence_collection_from_fasta("genome.fa")
    ///     >>> for seq_meta in store:
    ///     ...     print(f"{seq_meta.name}: {seq_meta.length} bp")
    fn __iter__(&self, py: Python<'_>) -> PyResult<PyRefgetStoreIterator> {
        let sequences = self.list_sequences(py)?;
        Ok(PyRefgetStoreIterator {
            sequences,
            index: 0,
        })
    }

    /// Compute GA4GH VRS Allele identifiers for variants in a VCF file.
    ///
    /// Reads the VCF, normalizes each variant against the reference sequence
    /// (from this store), and computes VRS digests.
    ///
    /// Args:
    ///     collection_digest (str): Digest of the sequence collection (genome assembly).
    ///     vcf_path (str): Path to a VCF file (plain, gzip, or BGZF).
    ///     vrs_version (str): VRS version the identifiers follow: "1.0" to
    ///         "1.3", "2.0" (default) or "2.1". 1.x identifiers all differ
    ///         from 2.x ones; 2.0 and 2.1 differ only for some insertions into
    ///         repeats.
    ///     skip_bad_lines (bool): What to do with a line gtars cannot use: its
    ///         chromosome is not in the genome, it cannot be parsed, or its REF
    ///         does not match the genome. False (default) raises an error that
    ///         names the line. True leaves such lines out and gives one warning
    ///         with the number skipped for each reason.
    ///
    /// Returns:
    ///     list[dict]: One dict per ALT that is a sequence, with keys chrom, pos,
    ///         ref, alt, vrs_id. ``pos`` is 0-based: the VCF's POS minus 1.
    ///         ``ref`` and ``alt`` are as the VCF wrote them. Other ALTs
    ///         (``<DEL>``, ``*``, ``.``, breakends) have no VRS ID and give no
    ///         dict, whatever ``skip_bad_lines`` is.
    ///
    /// Raises:
    ///     RuntimeError: If a line cannot be used and ``skip_bad_lines`` is False.
    #[pyo3(signature = (collection_digest, vcf_path, vrs_version = "2.0", skip_bad_lines = false))]
    fn compute_vrs_ids<'py>(
        &self,
        py: Python<'py>,
        collection_digest: &str,
        vcf_path: &str,
        vrs_version: &str,
        skip_bad_lines: bool,
    ) -> PyResult<Vec<Bound<'py, pyo3::types::PyDict>>> {
        let version = crate::vrs::parse_vrs_version(vrs_version)?;
        let (results, skipped) = self
            .with_store(py, |s| {
                gtars_vrs::vcf::compute_vrs_ids_from_vcf(
                    s,
                    collection_digest,
                    vcf_path,
                    version,
                    skip_bad_lines,
                )
            })
            .map_err(|e| {
                pyo3::exceptions::PyRuntimeError::new_err(format!("VRS computation failed: {:#}", e))
            })?;
        crate::vrs::warn_skipped(py, &skipped)?;

        let mut py_results = Vec::with_capacity(results.len());
        for r in &results {
            let dict = pyo3::types::PyDict::new(py);
            dict.set_item("chrom", &r.chrom)?;
            dict.set_item("pos", r.pos)?;
            dict.set_item("ref", &r.ref_allele)?;
            dict.set_item("alt", &r.alt_allele)?;
            dict.set_item("vrs_id", &r.vrs_id)?;
            py_results.push(dict);
        }
        Ok(py_results)
    }

    /// Verify sequences against their stored digests.
    ///
    /// Streams each sequence's decoded bytes through the normal decode path
    /// and recomputes its sha512t24u (and md5, when one is stored) to check
    /// that the stored bytes still hash to the digest they are stored under.
    ///
    /// Args:
    ///     digests: Only verify these sequence digests (sha512t24u or md5,
    ///         "SQ." prefix optional). Mutually exclusive with `collection`.
    ///         Default (None) with `collection` also None: verify every
    ///         sequence in the store.
    ///     collection: Only verify the sequences belonging to this
    ///         collection: a digest, or "NAMESPACE:ALIAS". Mutually
    ///         exclusive with `digests`.
    ///     jobs: Worker threads. 0 (default) = auto, 1 = serial.
    ///     check_md5: Also recompute and compare md5 when the store has one
    ///         recorded (default True).
    ///
    /// Returns:
    ///     VerifyReport: Summary counts plus one VerifyFailure per bad sequence.
    ///
    /// Raises:
    ///     ValueError: If both `digests` and `collection` are given.
    ///     KeyError: If a requested digest, alias, or collection is not found.
    ///
    /// Example:
    ///     >>> report = store.verify()
    ///     >>> if not report.ok:
    ///     ...     for f in report.failures:
    ///     ...         print(f.digest, f.kind)
    #[pyo3(signature = (digests=None, collection=None, jobs=0, check_md5=true))]
    fn verify(
        &self,
        py: Python<'_>,
        digests: Option<Vec<String>>,
        collection: Option<&str>,
        jobs: usize,
        check_md5: bool,
    ) -> PyResult<PyVerifyReport> {
        if digests.is_some() && collection.is_some() {
            return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(
                "Pass either 'digests' or 'collection', not both",
            ));
        }
        let opts = VerifyOptions { jobs, check_md5 };

        if let Some(raw) = collection {
            let resolved = match raw.split_once(':') {
                Some((ns, alias)) => self
                    .lock(py)
                    .get_collection_metadata_by_alias(ns, alias)
                    .map(|m| m.digest.clone())
                    .ok_or_else(|| {
                        pyo3::exceptions::PyKeyError::new_err(format!(
                            "Collection alias '{}' not found",
                            raw
                        ))
                    })?,
                None => strip_sq_prefix(raw).to_string(),
            };
            let report = self
                .with_store(py, |s| s.verify_collection(&resolved, &opts))
                .map_err(|e| {
                    pyo3::exceptions::PyKeyError::new_err(format!(
                        "Failed to verify collection {}: {}",
                        resolved, e
                    ))
                })?;
            return Ok(PyVerifyReport::from(report));
        }

        let stripped: Option<Vec<String>> = digests
            .map(|ds| ds.iter().map(|d| strip_sq_prefix(d).to_string()).collect());
        let report = self
            .with_store(py, |s| s.verify_sequences(stripped.as_deref(), &opts))
            .map_err(|e| pyo3::exceptions::PyKeyError::new_err(format!("{}", e)))?;
        Ok(PyVerifyReport::from(report))
    }

    /// Compute GA4GH VRS Allele identifiers in parallel and stream them to a TSV.
    ///
    /// Makes the collection's sequences resident (2-bit encoded, decoded on the
    /// fly), then runs worker threads with the GIL released. BGZF input uses
    /// the block-parallel reader; plain or gzip input uses a single reader.
    /// Rows are written in VCF order, identical to ``compute_vrs_ids``.
    ///
    /// Args:
    ///     collection_digest (str): Digest of the sequence collection (genome assembly).
    ///     vcf_path (str): Path to a VCF file (plain, gzip, or BGZF).
    ///     output_path (str): Destination TSV. A header row
    ///         ``chrom pos ref alt vrs_id`` is written first.
    ///     threads (int, optional): Worker threads. Defaults to available cores.
    ///     vrs_version (str): VRS version the identifiers follow: "1.0" to
    ///         "1.3", "2.0" (default) or "2.1".
    ///     skip_bad_lines (bool): As for ``compute_vrs_ids``. After an error the
    ///         TSV holds the rows of the lines before the bad one.
    ///
    /// Returns:
    ///     int: Number of VRS results written.
    #[pyo3(signature = (collection_digest, vcf_path, output_path, threads = None, vrs_version = "2.0", skip_bad_lines = false))]
    #[allow(clippy::too_many_arguments)]
    fn compute_vrs_ids_parallel(
        &self,
        py: Python<'_>,
        collection_digest: &str,
        vcf_path: &str,
        output_path: &str,
        threads: Option<usize>,
        vrs_version: &str,
        skip_bad_lines: bool,
    ) -> PyResult<usize> {
        let version = crate::vrs::parse_vrs_version(vrs_version)?;
        let threads = threads.unwrap_or_else(|| {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
        });
        let summary = self
            .with_store(py, |store| -> anyhow::Result<_> {
                let file = std::fs::File::create(output_path)?;
                gtars_vrs::vcf::compute_vrs_ids_parallel_to_tsv(
                    store,
                    collection_digest,
                    vcf_path,
                    threads,
                    version,
                    skip_bad_lines,
                    file,
                )
            })
            .map_err(|e| {
                pyo3::exceptions::PyRuntimeError::new_err(format!("VRS computation failed: {:#}", e))
            })?;
        crate::vrs::warn_skipped(py, &summary.skipped)?;
        Ok(summary.results)
    }
}

/// Iterator for RefgetStore that yields SequenceMetadata.
#[pyclass]
pub struct PyRefgetStoreIterator {
    sequences: Vec<PySequenceMetadata>,
    index: usize,
}

#[pymethods]
impl PyRefgetStoreIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(mut slf: PyRefMut<'_, Self>) -> Option<PySequenceMetadata> {
        if slf.index < slf.sequences.len() {
            let item = slf.sequences[slf.index].clone();
            slf.index += 1;
            Some(item)
        } else {
            None
        }
    }
}

// =========================================================================
// PyReadonlyRefgetStore: Immutable store for concurrent reads
// =========================================================================

/// An immutable RefgetStore for concurrent read access.
///
/// All read methods use `&self` (no mutable borrow required), making this
/// suitable for concurrent access patterns. Obtained by calling
/// `RefgetStore.into_readonly()` after preloading.
///
/// This type has NO write methods and NO constructors -- it is only
/// obtainable via `RefgetStore.into_readonly()`.
///
/// Read methods that require preloaded data (e.g., `get_collection()`) will
/// error if the data was not loaded before conversion.
///
/// Example:
///     >>> store = RefgetStore.open_remote(cache, url)
///     >>> store.load_all_collections()
///     >>> readonly = store.into_readonly()
///     >>> coll = readonly.get_collection("abc123")
#[pyclass(name = "ReadonlyRefgetStore", module = "gtars.refget")]
pub struct PyReadonlyRefgetStore {
    pub(crate) store: ReadonlyRefgetStore,
}

#[pymethods]
impl PyReadonlyRefgetStore {
    /// Get a collection with all its sequences loaded.
    fn get_collection(&self, collection_digest: &str) -> PyResult<PySequenceCollection> {
        let collection = self.store.get_collection(collection_digest).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error loading collection: {}", e))
        })?;
        Ok(PySequenceCollection::from(collection))
    }

    /// Get level 1 representation for a collection.
    fn get_collection_level1(&self, py: Python<'_>, digest: &str) -> PyResult<Py<PyAny>> {
        let lvl1 = self.store.get_collection_level1(digest).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e))
        })?;
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("names", &lvl1.names)?;
        dict.set_item("lengths", &lvl1.lengths)?;
        dict.set_item("sequences", &lvl1.sequences)?;
        if let Some(ref v) = lvl1.name_length_pairs {
            dict.set_item("name_length_pairs", v)?;
        }
        if let Some(ref v) = lvl1.sorted_name_length_pairs {
            dict.set_item("sorted_name_length_pairs", v)?;
        }
        if let Some(ref v) = lvl1.sorted_sequences {
            dict.set_item("sorted_sequences", v)?;
        }
        Ok(dict.into())
    }

    /// Get level 2 representation for a collection.
    fn get_collection_level2(&self, py: Python<'_>, digest: &str) -> PyResult<Py<PyAny>> {
        let lvl2 = self.store.get_collection_level2(digest).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e))
        })?;
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("names", &lvl2.names)?;
        dict.set_item("lengths", &lvl2.lengths)?;
        dict.set_item("sequences", &lvl2.sequences)?;
        Ok(dict.into())
    }

    /// Match collection-local sequence names by identical content digest.
    fn match_sequence_names(
        &self,
        py: Python<'_>,
        digest_a: &str,
        digest_b: &str,
    ) -> PyResult<Py<PyAny>> {
        let result = self
            .store
            .match_sequence_names(digest_a, digest_b)
            .map_err(|e| pyo3::exceptions::PyKeyError::new_err(format!("{}", e)))?;
        name_match_to_python(py, &result)
    }

    /// Compare two collections by digest.
    fn compare(&self, py: Python<'_>, digest_a: &str, digest_b: &str) -> PyResult<Py<PyAny>> {
        let comparison = self.store.compare(digest_a, digest_b).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e))
        })?;
        let digests = pyo3::types::PyDict::new(py);
        digests.set_item("a", &comparison.digests.a)?;
        digests.set_item("b", &comparison.digests.b)?;

        let attributes = pyo3::types::PyDict::new(py);
        attributes.set_item("a_only", &comparison.attributes.a_only)?;
        attributes.set_item("b_only", &comparison.attributes.b_only)?;
        attributes.set_item("a_and_b", &comparison.attributes.a_and_b)?;

        let elements = pyo3::types::PyDict::new(py);
        elements.set_item("a_count", comparison.array_elements.a_count.into_py_dict(py)?)?;
        elements.set_item("b_count", comparison.array_elements.b_count.into_py_dict(py)?)?;
        elements.set_item("a_and_b_count", comparison.array_elements.a_and_b_count.into_py_dict(py)?)?;
        elements.set_item("a_and_b_same_order", comparison.array_elements.a_and_b_same_order.into_py_dict(py)?)?;

        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("digests", digests)?;
        dict.set_item("attributes", attributes)?;
        dict.set_item("array_elements", elements)?;
        Ok(dict.into())
    }

    /// Find collections by attribute digest.
    fn find_collections_by_attribute(
        &self,
        attr_name: &str,
        attr_digest: &str,
    ) -> PyResult<Vec<String>> {
        self.store
            .find_collections_by_attribute(attr_name, attr_digest)
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
    }

    /// Get attribute array by digest.
    fn get_attribute(
        &self,
        py: Python<'_>,
        attr_name: &str,
        attr_digest: &str,
    ) -> PyResult<Option<Py<PyAny>>> {
        let result = self
            .store
            .get_attribute(attr_name, attr_digest)
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(format!("{}", e)))?;
        match result {
            None => Ok(None),
            Some(value) => {
                let json_str = serde_json::to_string(&value).map_err(|e| {
                    PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
                        "Failed to serialize: {}",
                        e
                    ))
                })?;
                let py_obj = json_string_to_py(py, &json_str)?;
                Ok(Some(py_obj))
            }
        }
    }

    /// List collections with pagination and optional attribute filtering.
    #[pyo3(signature = (page=0, page_size=100, filters=None))]
    fn list_collections(
        &self,
        page: usize,
        page_size: usize,
        filters: Option<std::collections::HashMap<String, String>>,
    ) -> PyResult<Py<PyAny>> {
        let filter_pairs: Vec<(String, String)> = filters
            .unwrap_or_default()
            .into_iter()
            .collect();
        let filter_refs: Vec<(&str, &str)> = filter_pairs
            .iter()
            .map(|(k, v)| (k.as_str(), v.as_str()))
            .collect();

        let result = self.store
            .list_collections(page, page_size, &filter_refs)
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))?;

        Python::attach(|py| {
            let dict = pyo3::types::PyDict::new(py);
            let results: Vec<PySequenceCollectionMetadata> = result.results
                .into_iter()
                .map(PySequenceCollectionMetadata::from)
                .collect();
            dict.set_item("results", results.into_pyobject(py).map_err(|e| PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!("{}", e)))?)?;
            let pagination = pyo3::types::PyDict::new(py);
            pagination.set_item("page", result.pagination.page)?;
            pagination.set_item("page_size", result.pagination.page_size)?;
            pagination.set_item("total", result.pagination.total)?;
            dict.set_item("pagination", pagination)?;
            Ok(dict.into())
        })
    }

    /// List all sequences (metadata only).
    fn list_sequences(&self) -> Vec<PySequenceMetadata> {
        self.store
            .list_sequences()
            .into_iter()
            .map(PySequenceMetadata::from)
            .collect()
    }

    /// Get metadata for a collection by digest.
    fn get_collection_metadata(
        &self,
        collection_digest: &str,
    ) -> Option<PySequenceCollectionMetadata> {
        self.store
            .get_collection_metadata(collection_digest)
            .map(|meta| PySequenceCollectionMetadata::from(meta.clone()))
    }

    /// Get metadata for a single sequence by digest.
    fn get_sequence_metadata(&self, digest: &str) -> Option<PySequenceMetadata> {
        let digest = strip_sq_prefix(digest);
        self.store
            .get_sequence_metadata(digest.as_bytes())
            .map(|meta| PySequenceMetadata::from(meta.clone()))
    }

    /// Check if a collection is fully loaded.
    fn is_collection_loaded(&self, collection_digest: &str) -> bool {
        self.store.is_collection_loaded(collection_digest)
    }

    /// Returns whether ancillary digests are enabled.
    fn has_ancillary_digests(&self) -> bool {
        self.store.has_ancillary_digests()
    }

    /// Returns whether the attribute index is enabled.
    fn has_attribute_index(&self) -> bool {
        self.store.has_attribute_index()
    }

    /// Returns statistics about the store.
    ///
    /// The `*_in_memory` keys are a RAM-residency snapshot, not per-run ingest
    /// counts; see `RefgetStore.stats`.
    fn stats(&self) -> std::collections::HashMap<String, String> {
        let extended_stats = self.store.stats();
        let mut stats = std::collections::HashMap::new();
        stats.insert("n_sequences".to_string(), extended_stats.n_sequences.to_string());
        stats.insert("n_sequences_in_memory".to_string(), extended_stats.n_sequences_in_memory.to_string());
        stats.insert("n_collections".to_string(), extended_stats.n_collections.to_string());
        stats.insert("n_collections_in_memory".to_string(), extended_stats.n_collections_in_memory.to_string());
        stats.insert("storage_mode".to_string(), extended_stats.storage_mode);
        stats.insert(
            "logical_sequence_bytes".to_string(),
            extended_stats.logical_sequence_bytes.to_string(),
        );
        stats
    }

    /// Get store state metadata (digests and modified timestamp) from rgstore.json.
    fn store_metadata(&self) -> PyResult<std::collections::HashMap<String, String>> {
        self.store.store_metadata().map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e))
        })
    }

    /// Retrieve a sequence record by its digest.
    fn get_sequence(&self, digest: &str) -> PyResult<PySequenceRecord> {
        let digest = strip_sq_prefix(digest);
        self.store
            .get_sequence(digest)
            .map(PySequenceRecord::from)
            .map_err(|e| read_error(self.store.sequence_view(digest).is_some(), digest, e))
    }

    /// Retrieve a sequence by collection digest and name.
    fn get_sequence_by_name(
        &self,
        collection_digest: &str,
        sequence_name: &str,
    ) -> PyResult<PySequenceRecord> {
        let collection_digest = strip_sq_prefix(collection_digest);
        self.store
            .get_sequence_by_name(collection_digest, sequence_name)
            .map(PySequenceRecord::from)
            .map_err(|e| {
                let known = self.store.member_by_name(collection_digest, sequence_name).is_ok();
                read_error(known, &format!("'{sequence_name}' in collection {collection_digest}"), e)
            })
    }

    /// Extract a substring from a sequence.
    fn get_substring(&self, py: Python<'_>, seq_digest: &str, start: usize, end: usize) -> PyResult<String> {
        let seq_digest = strip_sq_prefix(seq_digest);
        py.detach(|| self.store.get_substring(seq_digest, start, end))
            .map_err(|e| {
                pyo3::exceptions::PyKeyError::new_err(format!("Sequence not found: {} ({})", seq_digest, e))
            })
    }

    /// Extract many substrings from ONE sequence in a single call.
    ///
    /// `ranges` is a list of `(start, end)` tuples. Returns the decoded
    /// substrings in the same order. Each range is partial-read (flow 1):
    /// resident -> local `.seq` -> remote HTTP byte-range. Works on remote
    /// stores with no preload; identical output to per-range `get_substring`.
    fn get_substrings(
        &self,
        py: Python<'_>,
        seq_digest: &str,
        ranges: Vec<(usize, usize)>,
    ) -> PyResult<Vec<String>> {
        let seq_digest = strip_sq_prefix(seq_digest);
        py.detach(|| self.store.get_substrings(seq_digest, &ranges))
            .map_err(|e| {
                pyo3::exceptions::PyKeyError::new_err(format!("Sequence not found: {} ({})", seq_digest, e))
            })
    }

    /// Stream a (sub)sequence as decoded bases without loading it into memory (flow 2).
    ///
    /// Returns a `SequenceStream` yielding `str` chunks lazily from resident
    /// bytes, a local `.seq`, or a remote HTTP byte-range. Peak memory is O(1)
    /// in the region length. Omit `start`/`end` to stream the whole sequence.
    #[pyo3(signature = (seq_digest, start=None, end=None, chunk_size=65536))]
    fn stream_sequence(
        &self,
        py: Python<'_>,
        seq_digest: &str,
        start: Option<u64>,
        end: Option<u64>,
        chunk_size: usize,
    ) -> PyResult<PySequenceStream> {
        let seq_digest = strip_sq_prefix(seq_digest);
        let reader = py
            .detach(|| self.store.stream_sequence(seq_digest, start, end))
            .map_err(|e| {
                pyo3::exceptions::PyKeyError::new_err(format!(
                    "Sequence not found: {} ({})",
                    seq_digest, e
                ))
            })?;
        Ok(PySequenceStream {
            reader: Some(reader),
            chunk_size: chunk_size.max(1),
        })
    }

    // --- Alias read methods ---

    /// Resolve a sequence alias to sequence metadata.
    fn get_sequence_metadata_by_alias(&self, namespace: &str, alias: &str) -> Option<PySequenceMetadata> {
        self.store
            .get_sequence_metadata_by_alias(namespace, alias)
            .map(|m| PySequenceMetadata::from(m.clone()))
    }

    /// Resolve a sequence alias and return the loaded sequence record.
    fn get_sequence_by_alias(&self, namespace: &str, alias: &str) -> PyResult<Option<PySequenceRecord>> {
        sequence_by_alias(&self.store, namespace, alias)
    }

    /// Reverse lookup: find all aliases pointing to this sequence digest.
    fn get_aliases_for_sequence(&self, digest: &str) -> Vec<(String, String)> {
        self.store.get_aliases_for_sequence(digest)
    }

    /// List all sequence alias namespaces.
    fn list_sequence_alias_namespaces(&self) -> Vec<String> {
        self.store.list_sequence_alias_namespaces()
    }

    /// List all aliases in a sequence alias namespace.
    fn list_sequence_aliases(&self, namespace: &str) -> Option<Vec<String>> {
        self.store.list_sequence_aliases(namespace)
    }

    /// Resolve a collection alias to collection metadata.
    fn get_collection_metadata_by_alias(&self, namespace: &str, alias: &str) -> Option<PySequenceCollectionMetadata> {
        self.store
            .get_collection_metadata_by_alias(namespace, alias)
            .map(|m| PySequenceCollectionMetadata::from(m.clone()))
    }

    /// Resolve a collection alias and return the loaded collection.
    fn get_collection_by_alias(&self, namespace: &str, alias: &str) -> Option<PySequenceCollection> {
        self.store
            .get_collection_by_alias(namespace, alias)
            .ok()
            .map(PySequenceCollection::from)
    }

    /// Reverse lookup: find all aliases pointing to this collection digest.
    fn get_aliases_for_collection(&self, digest: &str) -> Vec<(String, String)> {
        self.store.get_aliases_for_collection(digest)
    }

    /// List all collection alias namespaces.
    fn list_collection_alias_namespaces(&self) -> Vec<String> {
        self.store.list_collection_alias_namespaces()
    }

    /// List all aliases in a collection alias namespace.
    fn list_collection_aliases(&self, namespace: &str) -> Option<Vec<String>> {
        self.store.list_collection_aliases(namespace)
    }

    // --- FHR metadata read methods ---

    /// Get FHR metadata for a collection.
    fn get_fhr_metadata(&self, collection_digest: &str) -> Option<PyFhrMetadata> {
        self.store
            .get_fhr_metadata(collection_digest)
            .map(|fhr| PyFhrMetadata { inner: fhr.clone() })
    }

    /// List all collection digests that have FHR metadata.
    fn list_fhr_metadata(&self) -> Vec<String> {
        self.store.list_fhr_metadata()
    }

    /// Local directory where the store is located or cached.
    #[getter]
    fn cache_path(&self) -> Option<String> {
        self.store.local_path().map(|p| p.display().to_string())
    }

    /// Remote store URL, or None when the store has no remote source.
    #[getter]
    fn remote_url(&self) -> Option<String> {
        self.store.remote_source().map(|s| s.to_string())
    }

    /// Current storage mode (Raw, Encoded, or Zstd).
    #[getter]
    fn storage_mode(&self) -> PyStorageMode {
        self.store.storage_mode().into()
    }

    fn __str__(&self) -> String {
        format!("{}", self.store)
    }

    fn __repr__(&self) -> String {
        let stats = self.store.stats();
        format!(
            "ReadonlyRefgetStore(n_sequences={}, n_collections={}, n_collections_in_memory={}, mode={})",
            stats.n_sequences, stats.n_collections, stats.n_collections_in_memory, stats.storage_mode
        )
    }

    fn __len__(&self) -> usize {
        self.store.sequence_digests().count()
    }

    /// Download sequences from the remote into the local cache directory, in
    /// parallel, without loading them into memory.
    ///
    /// Run this once before starting workers that read these sequences: after
    /// it returns, their reads make no remote requests. Duplicates are
    /// collapsed, sequences already cached are skipped, and the largest
    /// downloads start first. Works with standalone and packed remotes.
    ///
    /// Unknown digests and failed downloads are listed in the report's
    /// `failed`, not raised. On a store with no remote this does nothing and
    /// counts every known digest as `already_cached`. Byte counts are checked;
    /// digests are not (use `verify()`). Safe to run in several processes on
    /// one cache: files are published by rename, so no reader sees a partial
    /// file.
    ///
    /// Args:
    ///     digests: Sequence digests: SHA-512/24u (with or without "SQ."
    ///         prefix) or MD5.
    ///     jobs: Parallel downloads. 0 (default) = auto (8).
    ///
    /// Returns:
    ///     CacheReport: Counts plus (digest, reason) for each failure.
    ///
    /// Raises:
    ///     IOError: If the sequence index cannot be loaded or a remote store
    ///         has no cache directory.
    #[pyo3(signature = (digests, jobs = 0))]
    fn cache_sequences(
        &self,
        py: Python<'_>,
        digests: Vec<String>,
        jobs: usize,
    ) -> PyResult<PyCacheReport> {
        let report = py
            .detach(|| self.store.cache_sequences(&digests, jobs))
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{e:#}")))?;
        Ok(report.into())
    }

    /// Verify sequences against their stored digests.
    ///
    /// See `RefgetStore.verify()` for what this checks. This requires no
    /// preloading: it works directly off the store's sequence index.
    ///
    /// Args:
    ///     digests: Only verify these sequence digests (sha512t24u or md5,
    ///         "SQ." prefix optional). Default (None): verify every sequence
    ///         in the store.
    ///     jobs: Worker threads. 0 (default) = auto, 1 = serial.
    ///     check_md5: Also recompute and compare md5 when the store has one
    ///         recorded (default True).
    ///
    /// Returns:
    ///     VerifyReport: Summary counts plus one VerifyFailure per bad sequence.
    ///
    /// Raises:
    ///     KeyError: If a requested digest is not found.
    #[pyo3(signature = (digests=None, jobs=0, check_md5=true))]
    fn verify(
        &self,
        py: Python<'_>,
        digests: Option<Vec<String>>,
        jobs: usize,
        check_md5: bool,
    ) -> PyResult<PyVerifyReport> {
        let opts = VerifyOptions { jobs, check_md5 };
        let stripped: Option<Vec<String>> = digests
            .map(|ds| ds.iter().map(|d| strip_sq_prefix(d).to_string()).collect());
        let report = py
            .detach(|| self.store.verify_sequences(stripped.as_deref(), &opts))
            .map_err(|e| pyo3::exceptions::PyKeyError::new_err(format!("{}", e)))?;
        Ok(PyVerifyReport::from(report))
    }
}

/// Parse a strategy string into a SyncStrategy enum.
fn parse_sync_strategy(strategy: &str) -> PyResult<SyncStrategy> {
    match strategy {
        "keep-ours" => Ok(SyncStrategy::KeepOurs),
        "keep-theirs" => Ok(SyncStrategy::KeepTheirs),
        "notify" => Ok(SyncStrategy::Notify),
        other => Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
            "Unknown sync strategy '{}'. Use 'keep-ours', 'keep-theirs', or 'notify'.",
            other
        ))),
    }
}

/// Convert a PullResult into a Python dict.
fn pull_result_to_pyobject(result: gtars_refget::PullResult) -> PyResult<Py<PyAny>> {
    Python::attach(|py| {
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("pulled", result.pulled)?;
        dict.set_item("skipped", result.skipped)?;
        dict.set_item("not_found", result.not_found)?;
        dict.set_item("conflicts", result.conflicts)?;
        Ok(dict.into())
    })
}

/// Report who holds a RefgetStore's exclusive writer lock.
///
/// Args:
///     store_path: Path to the RefgetStore directory.
///
/// Returns:
///     dict | None: None if the lock is free. Otherwise a dict with keys
///     pid, hostname, started_at, heartbeat_at, operation, gtars_version.
///
/// Example:
///     >>> from gtars.refget import store_lock_status
///     >>> info = store_lock_status("/data/stores/demo")
///     >>> if info:
///     ...     print(f"held by pid {info['pid']} on {info['hostname']}")
#[pyfunction]
fn store_lock_status(store_path: &str) -> PyResult<Option<Py<PyAny>>> {
    let info = gtars_refget::store::lock_status(std::path::Path::new(store_path))
        .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))?;
    let Some(info) = info else { return Ok(None) };
    Python::attach(|py| {
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("pid", info.pid)?;
        dict.set_item("hostname", info.hostname)?;
        dict.set_item("started_at", info.started_at)?;
        dict.set_item("heartbeat_at", info.heartbeat_at)?;
        dict.set_item("operation", info.operation)?;
        dict.set_item("gtars_version", info.gtars_version)?;
        Ok(Some(dict.into()))
    })
}

/// Forcibly clear a RefgetStore's exclusive writer lock.
///
/// Operator escape hatch for a lock left behind by a killed job. Check
/// `store_lock_status()` first: clearing a lock a LIVE writer holds lets two
/// processes commit at once, which is the failure this lock exists to prevent.
///
/// Args:
///     store_path: Path to the RefgetStore directory.
///
/// Returns:
///     bool: True if a lock was present and cleared.
#[pyfunction]
fn force_unlock_store(store_path: &str) -> PyResult<bool> {
    gtars_refget::store::force_unlock(std::path::Path::new(store_path))
        .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))
}

/// Tools for computing refget digests and managing reference sequence stores.
#[pymodule]
pub fn refget(_py: Python, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(store_lock_status, m)?)?;
    m.add_function(wrap_pyfunction!(force_unlock_store, m)?)?;
    m.add_function(wrap_pyfunction!(sha512t24u_digest, m)?)?;
    m.add_function(wrap_pyfunction!(md5_digest, m)?)?;
    m.add_function(wrap_pyfunction!(digest_fasta, m)?)?;
    m.add_function(wrap_pyfunction!(compute_fai, m)?)?;
    m.add_function(wrap_pyfunction!(load_fasta, m)?)?;
    m.add_function(wrap_pyfunction!(digest_sequence, m)?)?;
    m.add_function(wrap_pyfunction!(compare_seqcols, m)?)?;
    m.add_class::<PyAlphabetType>()?;
    m.add_class::<PySequenceMetadata>()?;
    m.add_class::<PyFaiMetadata>()?;
    m.add_class::<PyFaiRecord>()?;
    m.add_class::<PySequenceRecord>()?;
    m.add_class::<PySeqColDigestLvl1>()?;
    m.add_class::<PySequenceCollectionMetadata>()?;
    m.add_class::<PyImportReport>()?;
    m.add_class::<PyCacheReport>()?;
    m.add_class::<PyVerifyFailure>()?;
    m.add_class::<PyVerifyReport>()?;
    m.add_class::<PySequenceCollection>()?;
    m.add_class::<PyStorageMode>()?;
    m.add_class::<PyRefgetStore>()?;
    m.add_class::<PyReadonlyRefgetStore>()?;
    m.add_class::<PySequenceStream>()?;
    m.add_class::<PyRetrievedSequence>()?;
    m.add_class::<PyFhrMetadata>()?;
    Ok(())
}

/// Map an export error: label problems -> ValueError, a closed pipe ->
/// BrokenPipeError, anything else -> IOError.
fn export_err(e: anyhow::Error) -> PyErr {
    if e.chain().any(|c| c.downcast_ref::<LabelError>().is_some()) {
        return pyo3::exceptions::PyValueError::new_err(format!("{}", e));
    }
    let broken_pipe = e.chain().any(|c| {
        c.downcast_ref::<std::io::Error>()
            .is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe)
    });
    if broken_pipe {
        return pyo3::exceptions::PyBrokenPipeError::new_err(format!("{}", e));
    }
    PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Error exporting FASTA: {}", e))
}

fn summary_dict<'py>(py: Python<'py>, s: &ExportSummary) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
    let d = pyo3::types::PyDict::new(py);
    d.set_item("n_records", s.n_records)?;
    d.set_item("n_bases", s.n_bases)?;
    d.set_item("n_fallbacks", s.n_fallbacks)?;
    d.set_item("n_deduplicated", s.n_deduplicated)?;
    Ok(d)
}
