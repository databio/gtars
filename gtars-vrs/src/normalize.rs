//! VRS allele normalization.
//!
//! Port of bioutils `normalize()` for fully-justified (EXPAND mode) normalization.
//!
//! The reference sequence is accessed through the [`RefSeq`] trait, which exposes
//! only single-base reads (`base_at`) plus a range copy (`extend_range`). This lets
//! normalization run either over a decoded `&[u8]` (zero-cost) or directly over a
//! 2-bit-encoded buffer that decodes bases on the fly ([`EncodedSeq`]), without the
//! algorithm knowing the difference.

use std::borrow::Cow;
use std::cell::RefCell;

use gtars_refget::digest::alphabet::lookup_alphabet;
use gtars_refget::store::{ReadonlyRefgetStore, StorageMode};

use crate::models::VrsVersion;

/// Random-access, single-base view over a reference sequence.
///
/// Implemented for decoded byte slices (`[u8]`) and for the bit-packed
/// [`EncodedSeq`]. Normalization only ever reads individual bases (during rolling)
/// and copies the small rolled-context ranges, so this minimal surface is enough.
pub trait RefSeq {
    /// Number of bases in the sequence.
    fn len(&self) -> usize;
    /// True if the sequence is empty.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }
    /// Decoded base at position `i` (0-based). Caller guarantees `i < len()`.
    fn base_at(&self, i: usize) -> u8;
    /// Append decoded bases for `start..end` onto `out`.
    fn extend_range(&self, start: usize, end: usize, out: &mut Vec<u8>);
}

impl RefSeq for [u8] {
    #[inline]
    fn len(&self) -> usize {
        <[u8]>::len(self)
    }
    #[inline]
    fn base_at(&self, i: usize) -> u8 {
        self[i]
    }
    #[inline]
    fn extend_range(&self, start: usize, end: usize, out: &mut Vec<u8>) {
        out.extend_from_slice(&self[start..end]);
    }
}

/// A bit-packed (e.g. 2-bit DNA) reference view that decodes single bases on the fly.
///
/// Holds a borrowed slice of the encoded bytes plus just enough of the alphabet
/// (`bits_per_symbol` + `decoding_array`) to decode any base by position. Decoding
/// mirrors `gtars_refget`'s `decode_substring_from_bytes` (MSB-first within each byte).
pub struct EncodedSeq<'a> {
    /// The bit-packed encoded bytes.
    pub bytes: &'a [u8],
    /// Number of symbols (bases) represented.
    pub length: usize,
    /// Bits used per symbol (2 for DNA_2BIT).
    pub bits_per_symbol: usize,
    /// Maps an encoded code back to its original symbol byte.
    pub decoding_array: &'a [u8; 256],
}

impl RefSeq for EncodedSeq<'_> {
    #[inline]
    fn len(&self) -> usize {
        self.length
    }
    #[inline]
    fn base_at(&self, i: usize) -> u8 {
        let bit_offset = i * self.bits_per_symbol;
        let mut code = 0u8;
        for j in 0..self.bits_per_symbol {
            let bit_pos = bit_offset + j;
            let byte_index = bit_pos / 8;
            let bit_in_byte = 7 - (bit_pos % 8); // MSB0, matches encoder
            let bit = if byte_index < self.bytes.len() {
                (self.bytes[byte_index] >> bit_in_byte) & 1
            } else {
                0
            };
            code = (code << 1) | bit;
        }
        self.decoding_array[code as usize]
    }
    #[inline]
    fn extend_range(&self, start: usize, end: usize, out: &mut Vec<u8>) {
        out.reserve(end - start);
        for i in start..end {
            out.push(self.base_at(i));
        }
    }
}

/// A reference view that is either already-decoded bytes (Raw-mode store) or a
/// bit-packed [`EncodedSeq`] (Encoded-mode store). Lets a caller hand `normalize`
/// a `RefSeq` without knowing the store's storage mode.
pub enum RefView<'a> {
    /// Already-decoded raw bytes (e.g. a Raw-mode store, or an mmap'd decoded file).
    Decoded(&'a [u8]),
    /// Bit-packed bytes, decoded per base on the fly.
    Encoded(EncodedSeq<'a>),
}

impl RefSeq for RefView<'_> {
    #[inline]
    fn len(&self) -> usize {
        match self {
            RefView::Decoded(s) => s.len(),
            RefView::Encoded(e) => e.len(),
        }
    }
    #[inline]
    fn base_at(&self, i: usize) -> u8 {
        match self {
            RefView::Decoded(s) => s[i],
            RefView::Encoded(e) => e.base_at(i),
        }
    }
    #[inline]
    fn extend_range(&self, start: usize, end: usize, out: &mut Vec<u8>) {
        match self {
            RefView::Decoded(s) => out.extend_from_slice(&s[start..end]),
            RefView::Encoded(e) => e.extend_range(start, end, out),
        }
    }
}

/// Errors building a [`RefView`] from a refget store.
#[derive(Debug, thiserror::Error)]
pub enum RefViewError {
    /// `get_sequence` failed for the digest (not in the store / lookup error).
    #[error("sequence not found in store")]
    NotFound,
    /// The record exists but its bytes are not resident (not loaded).
    #[error("sequence not resident in store")]
    NotResident,
    /// The store keeps compressed sequences, which cannot be read base by base.
    #[error("VRS IDs need a store in Raw or Encoded mode, and this one is in Zstd mode")]
    UnsupportedMode,
}

/// Build a [`RefView`] over a resident sequence's bytes.
///
/// The store's mode says which form the bytes are in. The sequence must be
/// loaded; load it first for on-disk stores.
pub fn ref_view_for<'a>(
    store: &'a ReadonlyRefgetStore,
    raw_digest: &str,
) -> Result<RefView<'a>, RefViewError> {
    let mode = store.storage_mode();
    if mode == StorageMode::Zstd {
        return Err(RefViewError::UnsupportedMode);
    }
    let view = store
        .sequence_view(raw_digest)
        .ok_or(RefViewError::NotFound)?;
    let bytes = store.loaded_bytes(raw_digest).ok_or(RefViewError::NotResident)?;
    let alphabet = lookup_alphabet(&view.alphabet());
    // The 8-bit alphabet is not packed, so its bytes are letters in either mode.
    Ok(if mode == StorageMode::Raw || alphabet.bits_per_symbol == 8 {
        RefView::Decoded(bytes)
    } else {
        RefView::Encoded(EncodedSeq {
            bytes,
            length: view.length(),
            bits_per_symbol: alphabet.bits_per_symbol,
            decoding_array: alphabet.decoding_array,
        })
    })
}

/// Bases [`StoreRefSeq`] fetches on each side of a base it does not hold.
const STORE_REFSEQ_HALF_WINDOW: usize = 2048;

/// Reference view that fetches decoded bases from the store on demand
/// (local positioned read or remote range request) and keeps one small window.
///
/// Reads go through [`ReadonlyRefgetStore::get_substring_bytes`], so nothing is
/// loaded into the store and nothing stays behind after the view is dropped. If
/// a caller has already loaded the sequence (or made it resident), the store
/// serves the bases from memory instead.
///
/// [`RefSeq`] methods cannot return errors, so a failed fetch is recorded and
/// the missing bases read as `N`. Callers must check [`take_error`](Self::take_error)
/// after using the view and discard the result if it returns an error.
pub struct StoreRefSeq<'a> {
    store: &'a ReadonlyRefgetStore,
    digest: String,
    length: usize,
    /// (start, decoded bases) of the last window fetched by `base_at`.
    window: RefCell<(usize, Vec<u8>)>,
    error: RefCell<Option<anyhow::Error>>,
}

impl<'a> StoreRefSeq<'a> {
    /// Build a view over the sequence `raw_digest`. Reads no bases.
    pub fn new(store: &'a ReadonlyRefgetStore, raw_digest: &str) -> Result<Self, RefViewError> {
        let length = store
            .sequence_view(raw_digest)
            .ok_or(RefViewError::NotFound)?
            .length();
        Ok(Self {
            store,
            digest: raw_digest.to_string(),
            length,
            window: RefCell::new((0, Vec::new())),
            error: RefCell::new(None),
        })
    }

    /// The first fetch error since the last call, if any. When this returns
    /// `Some`, bases read through the view may be wrong (`N`).
    pub fn take_error(&self) -> Option<anyhow::Error> {
        self.error.borrow_mut().take()
    }

    /// Fetch decoded bases `[start, end)`, recording any failure (including a
    /// short read) and returning `None` in that case.
    fn fetch(&self, start: usize, end: usize) -> Option<Vec<u8>> {
        let result = self
            .store
            .get_substring_bytes(&self.digest, start, end)
            .and_then(|bytes| {
                if bytes.len() == end - start {
                    Ok(bytes)
                } else {
                    Err(anyhow::anyhow!(
                        "read {} bases of {} for {}:{}-{}",
                        bytes.len(),
                        end - start,
                        self.digest,
                        start,
                        end
                    ))
                }
            });
        match result {
            Ok(bytes) => Some(bytes),
            Err(e) => {
                let mut slot = self.error.borrow_mut();
                if slot.is_none() {
                    *slot = Some(e);
                }
                None
            }
        }
    }
}

impl RefSeq for StoreRefSeq<'_> {
    #[inline]
    fn len(&self) -> usize {
        self.length
    }

    fn base_at(&self, i: usize) -> u8 {
        {
            let (start, bases) = &*self.window.borrow();
            if i >= *start && i - *start < bases.len() {
                return bases[i - *start];
            }
        }
        // Rolling walks neighboring bases, so fetch a window around `i`.
        let start = i.saturating_sub(STORE_REFSEQ_HALF_WINDOW);
        let end = i.saturating_add(STORE_REFSEQ_HALF_WINDOW).min(self.length);
        match self.fetch(start, end) {
            Some(bases) => {
                let b = bases[i - start];
                *self.window.borrow_mut() = (start, bases);
                b
            }
            None => b'N',
        }
    }

    fn extend_range(&self, start: usize, end: usize, out: &mut Vec<u8>) {
        if start >= end {
            return;
        }
        {
            let (w_start, bases) = &*self.window.borrow();
            if start >= *w_start && end - *w_start <= bases.len() {
                out.extend_from_slice(&bases[start - *w_start..end - *w_start]);
                return;
            }
        }
        match self.fetch(start, end) {
            Some(bases) => out.extend_from_slice(&bases),
            None => out.resize(out.len() + (end - start), b'N'),
        }
    }
}

/// Reads the bases of another view as uppercase, which is how the FASTA import
/// stores them. A caller's own sequence may be soft-masked; uppercasing each base
/// as it is read avoids copying a whole chromosome to change its case.
struct Uppercase<'a, R: ?Sized>(&'a R);

impl<R: RefSeq + ?Sized> RefSeq for Uppercase<'_, R> {
    #[inline]
    fn len(&self) -> usize {
        self.0.len()
    }
    #[inline]
    fn base_at(&self, i: usize) -> u8 {
        self.0.base_at(i).to_ascii_uppercase()
    }
    #[inline]
    fn extend_range(&self, start: usize, end: usize, out: &mut Vec<u8>) {
        let from = out.len();
        self.0.extend_range(start, end, out);
        out[from..].make_ascii_uppercase();
    }
}

/// `bases` in uppercase, copied only if a letter has to change.
fn uppercase(bases: &[u8]) -> Cow<'_, [u8]> {
    if bases.iter().any(u8::is_ascii_lowercase) {
        Cow::Owned(bases.to_ascii_uppercase())
    } else {
        Cow::Borrowed(bases)
    }
}

/// Result of normalizing an allele against a reference sequence.
///
/// To get its VRS ID, use [`DigestWriter::normalized_allele_identifier`], which
/// hashes the state that `repeat_unit` calls for.
///
/// [`DigestWriter::normalized_allele_identifier`]: crate::digest::DigestWriter::normalized_allele_identifier
#[derive(Debug, Clone, PartialEq)]
pub struct NormalizedAllele {
    pub start: u64,
    pub end: u64,
    /// The alternate sequence over `start..end`.
    pub allele: Vec<u8>,
    /// `Some` when the allele can be derived from the reference. Its VRS state
    /// is then a `ReferenceLengthExpression` whose `length` is `allele.len()`.
    /// `None` means the state is a `LiteralSequenceExpression` of `allele`.
    ///
    /// For an insertion this is the shortest repeat unit. VRS versions differ in
    /// the unit they hash: see [`repeat_subunit_length`](Self::repeat_subunit_length).
    pub repeat_unit: Option<u64>,
}

impl NormalizedAllele {
    /// The `repeatSubunitLength` of the allele's `ReferenceLengthExpression` in
    /// the given VRS version, or `None` if its state is a literal sequence, as
    /// it always is in VRS 1.x.
    pub fn repeat_subunit_length(&self, version: VrsVersion) -> Option<u64> {
        if matches!(version, VrsVersion::V1_0 | VrsVersion::V1_3) {
            return None;
        }
        let unit = self.repeat_unit?;
        let region = self.end - self.start;
        let inserted = (self.allele.len() as u64).saturating_sub(region);
        if version == VrsVersion::V2_1 || inserted == 0 {
            return Some(unit);
        }
        // VRS 2.0 takes the longest factor of the inserted length that fits in
        // the region and recreates the allele. Those are the multiples of the
        // shortest one.
        (1..=inserted.min(region) / unit)
            .rev()
            .map(|copies| copies * unit)
            .find(|&length| inserted.is_multiple_of(length))
    }
}

/// The shortest repeat unit of an insertion, or `None` if the inserted bases
/// cannot be derived from the reference.
///
/// `alt` is the fully justified alternate sequence: the reference bases of the
/// region of ambiguity followed by the `inserted` new ones. The unit is a factor
/// of `inserted`, no longer than that region, whose repetition recreates `alt`.
fn insertion_repeat_unit(alt: &[u8], inserted: usize) -> Option<usize> {
    let region = alt.len() - inserted;
    (1..=inserted.min(region)).find(|&unit| {
        inserted.is_multiple_of(unit) && (region..alt.len()).all(|i| alt[i] == alt[i - unit])
    })
}

/// Trim common prefix from a set of alleles (including the reference).
///
/// Returns `(trimmed_count, trimmed_alleles)`.
fn trim_left(alleles: &[&[u8]]) -> (usize, Vec<Vec<u8>>) {
    if alleles.is_empty() {
        return (0, Vec::new());
    }
    let min_len = alleles.iter().map(|a| a.len()).min().unwrap_or(0);
    let mut trimmed = 0;
    while trimmed < min_len {
        let ch = alleles[0][trimmed];
        if alleles.iter().all(|a| a[trimmed] == ch) {
            trimmed += 1;
        } else {
            break;
        }
    }
    let result = alleles.iter().map(|a| a[trimmed..].to_vec()).collect();
    (trimmed, result)
}

/// Trim common suffix from a set of alleles (including the reference).
///
/// Returns `(trimmed_count, trimmed_alleles)`.
fn trim_right(alleles: &[&[u8]]) -> (usize, Vec<Vec<u8>>) {
    if alleles.is_empty() {
        return (0, Vec::new());
    }
    let min_len = alleles.iter().map(|a| a.len()).min().unwrap_or(0);
    let mut trimmed = 0;
    while trimmed < min_len {
        let ch = alleles[0][alleles[0].len() - 1 - trimmed];
        if alleles.iter().all(|a| a[a.len() - 1 - trimmed] == ch) {
            trimmed += 1;
        } else {
            break;
        }
    }
    let result = alleles
        .iter()
        .map(|a| a[..a.len() - trimmed].to_vec())
        .collect();
    (trimmed, result)
}

/// Roll left: find how far alleles can be circularly shifted left in the reference.
///
/// `sequence` is the full reference, `ref_pos` is the current left boundary (0-based),
/// `bound` is the leftmost allowed position.
fn roll_left<R: RefSeq + ?Sized>(sequence: &R, alleles: &[&[u8]], ref_pos: usize, bound: usize) -> usize {
    // Collect non-empty alleles with their index and length
    let mut non_empty: Vec<(usize, usize)> = Vec::new();
    for (i, a) in alleles.iter().enumerate() {
        if !a.is_empty() {
            non_empty.push((i, a.len()));
        }
    }

    if non_empty.is_empty() || ref_pos <= bound {
        return 0;
    }

    let max_d = ref_pos - bound;
    let mut d = 0;
    while d < max_d {
        let seq_pos = ref_pos - 1 - d;
        let base = sequence.base_at(seq_pos);
        let mismatched = non_empty.iter().any(|&(i, len)| {
            let allele = alleles[i];
            // Circular index from the end of the allele
            let idx = if (d + 1) % len == 0 {
                0
            } else {
                len - ((d + 1) % len)
            };
            allele[idx] != base
        });
        if mismatched {
            break;
        }
        d += 1;
    }
    d
}

/// Roll right: find how far alleles can be circularly shifted right in the reference.
///
/// `sequence` is the full reference, `ref_pos` is the current right boundary (0-based),
/// `bound` is the rightmost allowed position.
fn roll_right<R: RefSeq + ?Sized>(sequence: &R, alleles: &[&[u8]], ref_pos: usize, bound: usize) -> usize {
    let mut non_empty: Vec<(usize, usize)> = Vec::new();
    for (i, a) in alleles.iter().enumerate() {
        if !a.is_empty() {
            non_empty.push((i, a.len()));
        }
    }

    if non_empty.is_empty() || ref_pos >= bound {
        return 0;
    }

    let max_d = bound - ref_pos;
    let mut d = 0;
    while d < max_d {
        let seq_pos = ref_pos + d;
        let base = sequence.base_at(seq_pos);
        let mismatched = non_empty.iter().any(|&(i, len)| {
            let allele = alleles[i];
            allele[d % len] != base
        });
        if mismatched {
            break;
        }
        d += 1;
    }
    d
}

/// Errors that can occur during allele normalization.
#[derive(Debug, Clone, PartialEq)]
pub enum NormalizeError {
    /// Start position exceeds sequence length or overflows usize.
    StartOutOfBounds { start: u64, seq_len: usize },
    /// Reference allele extends past the end of the sequence.
    RefAllelePastEnd { start: usize, ref_len: usize, seq_len: usize },
    /// Supplied REF allele disagrees with the actual reference bases at the
    /// variant position (wrong-assembly / liftover / data-entry error).
    RefMismatch { start: usize, supplied_ref: Vec<u8>, actual_ref: Vec<u8> },
}

impl std::fmt::Display for NormalizeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            NormalizeError::StartOutOfBounds { start, seq_len } => {
                write!(f, "start position {} exceeds sequence length {}", start, seq_len)
            }
            NormalizeError::RefAllelePastEnd { start, ref_len, seq_len } => {
                write!(
                    f,
                    "ref allele (start={}, len={}) extends past sequence length {}",
                    start, ref_len, seq_len
                )
            }
            NormalizeError::RefMismatch { start, supplied_ref, actual_ref } => {
                write!(
                    f,
                    "ref allele mismatch at interbase {}: VCF says {}, reference has {}",
                    start,
                    String::from_utf8_lossy(supplied_ref),
                    String::from_utf8_lossy(actual_ref)
                )
            }
        }
    }
}

impl std::error::Error for NormalizeError {}

/// Normalize an allele against a reference sequence using fully-justified (EXPAND) mode.
///
/// This is the VRS normalization algorithm:
/// 1. Trim common prefix/suffix between ref and alt alleles
/// 2. Expand by rolling left and right through repeat regions
/// 3. Decide whether the allele can be derived from the reference, which sets
///    its VRS state (see [`NormalizedAllele::repeat_unit`])
///
/// A reference allele (ref == alt) keeps its input location.
///
/// Letter case carries no meaning: the sequence and both alleles are read as
/// uppercase, and so is the returned allele.
///
/// # Arguments
/// * `sequence` - Full reference chromosome sequence as bytes
/// * `start` - 0-based interbase start position of the variant
/// * `ref_allele` - Reference allele bytes
/// * `alt_allele` - Alternate allele bytes
///
/// # Returns
/// `NormalizedAllele` with adjusted start, end, alternate allele sequence, and
/// repeat unit.
pub fn normalize(
    sequence: &[u8],
    start: u64,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> Result<NormalizedAllele, NormalizeError> {
    normalize_ref(sequence, start, ref_allele, alt_allele)
}

/// Generic over any [`RefSeq`] reference view (decoded `&[u8]` or [`EncodedSeq`]).
///
/// This is the real implementation; [`normalize`] is a `&[u8]` convenience wrapper.
/// Producing byte-identical results for the decoded and encoded views is what lets
/// us keep the reference 2-bit-encoded in memory without changing any VRS digest.
pub fn normalize_ref<R: RefSeq + ?Sized>(
    sequence: &R,
    start: u64,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> Result<NormalizedAllele, NormalizeError> {
    let sequence = &Uppercase(sequence);
    let seq_len = sequence.len();
    let s_usize = usize::try_from(start).map_err(|_| NormalizeError::StartOutOfBounds {
        start,
        seq_len,
    })?;
    let mut s = s_usize;
    let mut e = s.checked_add(ref_allele.len()).ok_or(NormalizeError::StartOutOfBounds {
        start,
        seq_len,
    })?;
    if e > seq_len {
        return Err(NormalizeError::RefAllelePastEnd {
            start: s,
            ref_len: ref_allele.len(),
            seq_len,
        });
    }

    // Validate the supplied REF against the actual reference bases.
    // (s_usize..e is the un-trimmed REF window; bounds already checked above.)
    // A wrong REF is the classic signature of wrong-assembly / liftover /
    // data-entry corruption and must fail loudly. An empty `ref_allele`
    // (insertion) loops zero times and is correctly accepted.
    for (k, &rb) in ref_allele.iter().enumerate() {
        let actual = sequence.base_at(s_usize + k);
        if rb.to_ascii_uppercase() != actual {
            let mut actual_ref = Vec::with_capacity(ref_allele.len());
            sequence.extend_range(s_usize, e, &mut actual_ref);
            return Err(NormalizeError::RefMismatch {
                start: s_usize,
                supplied_ref: ref_allele.to_vec(),
                actual_ref,
            });
        }
    }

    let ref_allele = &*uppercase(ref_allele);
    let alt_allele = &*uppercase(alt_allele);

    // Step 1: Trim common prefix
    let alleles_for_trim: Vec<&[u8]> = vec![ref_allele, alt_allele];
    let (left_trimmed, trimmed_alleles) = trim_left(&alleles_for_trim);
    s += left_trimmed;

    // Step 2: Trim common suffix
    let trimmed_refs: Vec<&[u8]> = trimmed_alleles.iter().map(|a| a.as_slice()).collect();
    let (right_trimmed, trimmed_alleles2) = trim_right(&trimmed_refs);
    e -= right_trimmed;

    let ref_trimmed = &trimmed_alleles2[0];
    let alt_trimmed = &trimmed_alleles2[1];

    if ref_trimmed.is_empty() && alt_trimmed.is_empty() {
        return Ok(NormalizedAllele {
            start,
            end: start + ref_allele.len() as u64,
            allele: ref_allele.to_vec(),
            repeat_unit: Some(ref_allele.len() as u64),
        });
    }

    // Step 3: Expand (fully-justified normalization)
    // Roll left from start, roll right from end
    let bound_left = 0;
    let bound_right = seq_len;

    let alleles_for_roll: Vec<&[u8]> = vec![ref_trimmed.as_slice(), alt_trimmed.as_slice()];
    let left_roll = roll_left(sequence, &alleles_for_roll, s, bound_left);
    let right_roll = roll_right(sequence, &alleles_for_roll, e, bound_right);

    let new_start = s - left_roll;
    let new_end = e + right_roll;

    // Rebuild the alt allele with the expanded context
    // Left context: sequence[new_start..s], then alt_trimmed, then right context: sequence[e..new_end]
    let mut new_alt = Vec::with_capacity((s - new_start) + alt_trimmed.len() + (new_end - e));
    sequence.extend_range(new_start, s, &mut new_alt);
    new_alt.extend_from_slice(alt_trimmed);
    sequence.extend_range(e, new_end, &mut new_alt);

    // Step 4: Is the allele derived from the reference?
    let repeat_unit = if alt_trimmed.is_empty() {
        Some(ref_trimmed.len())
    } else if ref_trimmed.is_empty() {
        insertion_repeat_unit(&new_alt, alt_trimmed.len())
    } else {
        None
    };

    Ok(NormalizedAllele {
        start: new_start as u64,
        end: new_end as u64,
        allele: new_alt,
        repeat_unit: repeat_unit.map(|unit| unit as u64),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_trim_left_basic() {
        let alleles: Vec<&[u8]> = vec![b"ATCG", b"ATGG"];
        let (trimmed, result) = trim_left(&alleles);
        assert_eq!(trimmed, 2);
        assert_eq!(result, vec![b"CG".to_vec(), b"GG".to_vec()]);
    }

    #[test]
    fn test_trim_right_basic() {
        let alleles: Vec<&[u8]> = vec![b"ATCG", b"AGCG"];
        let (trimmed, result) = trim_right(&alleles);
        assert_eq!(trimmed, 2);
        assert_eq!(result, vec![b"AT".to_vec(), b"AG".to_vec()]);
    }

    #[test]
    fn test_trim_empty_allele() {
        // Insertion: ref is empty after trimming
        let alleles: Vec<&[u8]> = vec![b"A", b"AT"];
        let (left, result) = trim_left(&alleles);
        assert_eq!(left, 1);
        assert_eq!(result, vec![b"".to_vec(), b"T".to_vec()]);
    }

    #[test]
    fn test_normalize_snv() {
        // Simple SNV: no trimming or rolling needed
        let seq = b"ACGTACGT";
        let result = normalize(seq, 2, b"G", b"T").unwrap();
        assert_eq!(result.start, 2);
        assert_eq!(result.end, 3);
        assert_eq!(result.allele, b"T");
    }

    #[test]
    fn test_normalize_insertion_in_repeat() {
        // Insert "A" into a run of 4 A's: TAAAAG
        // VCF-style: pos=2 (1-based), ref=A, alt=AA → interbase start=1, ref=A, alt=AA
        let seq = b"TAAAAG";
        //          012345
        let result = normalize(seq, 1, b"A", b"AA").unwrap();
        // After trim: start=2, end=2, ref="", alt="A"
        // Roll left from 2: seq[1]='A' matches → 1 step, seq[0]='T' doesn't → stop
        // left_roll=1, new_start=1
        // Roll right from 2: seq[2]='A', seq[3]='A', seq[4]='A' all match, seq[5]='G' doesn't
        // right_roll=3, new_end=5
        assert_eq!(result.start, 1);
        assert_eq!(result.end, 5);
        // new alt = seq[1..2] + "A" + seq[2..5] = "A" + "A" + "AAA" = "AAAAA"
        assert_eq!(result.allele, b"AAAAA");
    }

    #[test]
    fn test_normalize_deletion() {
        // Delete one A from a run of 4 A's: TAAAAG
        let seq = b"TAAAAG";
        //          012345
        let result = normalize(seq, 1, b"AA", b"A").unwrap();
        // After trim: ref="A", alt="" (one A trimmed from left)
        // start=2, end=3
        // Roll left: seq[1]='A' matches → 1 step, seq[0]='T' doesn't → stop
        // left_roll=1, new_start=1
        // Roll right from 3: seq[3]='A', seq[4]='A' match, seq[5]='G' doesn't
        // right_roll=2, new_end=5
        assert_eq!(result.start, 1);
        assert_eq!(result.end, 5);
        // new alt = seq[1..2] + "" + seq[3..5] = "A" + "AA" = "AAA"
        assert_eq!(result.allele, b"AAA");
    }

    #[test]
    fn test_normalize_identity() {
        // ref == alt: VRS keeps the input location.
        let seq = b"ACGTACGT";
        let result = normalize(seq, 2, b"GT", b"GT").unwrap();
        assert_eq!(result.start, 2);
        assert_eq!(result.end, 4);
        assert_eq!(result.allele, b"GT");
        assert_eq!(result.repeat_subunit_length(VrsVersion::V2_0), Some(2));
        assert_eq!(result.repeat_subunit_length(VrsVersion::V2_1), Some(2));
    }

    #[test]
    fn test_repeat_subunit_length() {
        // (VRS 2.0, VRS 2.1) lengths.
        let units = |seq: &[u8], start, r: &[u8], a: &[u8]| {
            let norm = normalize(seq, start, r, a).unwrap();
            (
                norm.repeat_subunit_length(VrsVersion::V2_0),
                norm.repeat_subunit_length(VrsVersion::V2_1),
            )
        };
        // Substitution, and an insertion that cannot shift: literal.
        assert_eq!(units(b"GTCAG", 2, b"C", b"T"), (None, None));
        assert_eq!(units(b"GTCAG", 2, b"", b"AG"), (None, None));
        // Deletion: the deleted length, whether or not it can shift.
        assert_eq!(units(b"GTCAG", 2, b"CA", b""), (Some(2), Some(2)));
        assert_eq!(units(b"GAAAAG", 1, b"AA", b""), (Some(2), Some(2)));
        // Insertion into a repeat at least as long.
        assert_eq!(units(b"GAAAAG", 1, b"", b"AA"), (Some(2), Some(1)));
        assert_eq!(units(b"GACACG", 1, b"", b"ACAC"), (Some(4), Some(2)));
        // Insertion longer than the repeat: its longest factor that fits.
        assert_eq!(units(b"GAAG", 1, b"", b"AAAA"), (Some(2), Some(1)));
        assert_eq!(units(b"GAAAG", 1, b"", b"AAAA"), (Some(2), Some(1)));
        assert_eq!(units(b"GACG", 1, b"", b"ACACAC"), (Some(2), Some(2)));
        // It shifts by one base, but that base does not recreate it: literal.
        assert_eq!(units(b"GAG", 1, b"", b"AC"), (None, None));
    }

    #[test]
    fn test_normalize_out_of_bounds() {
        let seq = b"ACGT";
        let result = normalize(seq, 10, b"G", b"T");
        assert!(result.is_err());
    }

    #[test]
    fn test_normalize_ref_mismatch_rejected() {
        // Position 2 in "ACGTACGT" is 'G'. Claiming REF='A' must error.
        let seq = b"ACGTACGT";
        let result = normalize(seq, 2, b"A", b"T");
        assert!(
            matches!(result, Err(NormalizeError::RefMismatch { .. })),
            "expected RefMismatch, got {result:?}"
        );
        if let Err(NormalizeError::RefMismatch { start, supplied_ref, actual_ref }) = result {
            assert_eq!(start, 2);
            assert_eq!(supplied_ref, b"A");
            assert_eq!(actual_ref, b"G");
        }
    }

    #[test]
    fn test_normalize_ref_correct_succeeds() {
        // Positive control: the true REF at position 2 is 'G'.
        let seq = b"ACGTACGT";
        let result = normalize(seq, 2, b"G", b"T").unwrap();
        assert_eq!(result.start, 2);
        assert_eq!(result.end, 3);
        assert_eq!(result.allele, b"T");
    }

    #[test]
    fn test_normalize_ref_mismatch_case_insensitive() {
        // Lowercase REF that matches the (uppercase) reference must succeed.
        let seq = b"ACGTACGT";
        let result = normalize(seq, 2, b"g", b"t").unwrap();
        assert_eq!(result.start, 2);
        assert_eq!(result.end, 3);
        assert_eq!(result.allele, b"T");
    }

    #[test]
    fn test_normalize_ref_indel_mismatch_rejected() {
        // Reference at interbase 2..4 is "GT"; claiming REF="GG" is wrong.
        let seq = b"ACGTACGT";
        let result = normalize(seq, 2, b"GG", b"G");
        assert!(
            matches!(result, Err(NormalizeError::RefMismatch { .. })),
            "expected RefMismatch for indel, got {result:?}"
        );
    }

    /// Deletions in homopolymer runs roll across several 4096-base windows to
    /// base 0 and to the last base, and must match normalizing the whole
    /// sequence, on Raw and Encoded on-disk stores that never load it.
    #[cfg(feature = "filesystem")]
    #[test]
    fn store_ref_seq_rolls_to_sequence_ends() {
        use gtars_refget::store::{FastaImportOptions, RefgetStore, StorageMode};

        // A 6 kb A-run, 8 kb of mixed bases (C first, G last), a 6 kb T-run.
        let mid: String = (0..8_000).map(|i| ["C", "GT", "A", "G"][i % 4]).collect();
        let bases = format!("{}C{mid}G{}", "A".repeat(6_000), "T".repeat(6_000));
        for mode in [StorageMode::Raw, StorageMode::Encoded] {
            let dir = tempfile::tempdir().unwrap();
            let fasta = dir.path().join("t.fa");
            std::fs::write(&fasta, format!(">chrL\n{bases}\n")).unwrap();
            let store_dir = dir.path().join("store");
            let mut store = RefgetStore::on_disk(&store_dir).unwrap();
            store.set_encoding_mode(mode).unwrap();
            let (meta, _) = store
                .add_sequence_collection_from_fasta(&fasta, FastaImportOptions::new())
                .unwrap();
            let coll = store.get_collection(&meta.digest).unwrap();
            let digest = coll.sequences[0].metadata().sha512t24u.clone();
            drop(store);

            let on_disk = RefgetStore::open_local(&store_dir).unwrap();
            let seq = StoreRefSeq::new(&on_disk, &digest).unwrap();
            for (start, r) in [(3_000, b"A"), (bases.len() as u64 - 3_000, b"T")] {
                let want = normalize(bases.as_bytes(), start, r, b"").unwrap();
                assert!(want.start == 0 || want.end == bases.len() as u64, "{want:?}");
                assert_eq!(normalize_ref(&seq, start, r, b"").unwrap(), want, "{mode:?}");
            }
            assert!(seq.take_error().is_none());
            assert!(!on_disk.is_sequence_loaded(&digest));
        }
    }

    #[test]
    fn test_normalize_empty_ref_insertion_accepted() {
        // A pure insertion has no REF bases to validate; must be accepted.
        let seq = b"ACGTACGT";
        let result = normalize(seq, 2, b"", b"AA").unwrap();
        // No REF bytes -> no mismatch possible; insertion rolls/normalizes fine.
        assert_eq!(result.start, result.end);
    }
}
