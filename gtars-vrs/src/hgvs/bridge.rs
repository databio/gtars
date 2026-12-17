//! HGVS-to-VRS Allele bridge.
//!
//! Converts a parsed [`HgvsVariant`] into a VRS [`Allele`], resolving
//! transcript coordinates via a [`TranscriptProvider`] and reference
//! sequence via a [`RefgetStore`] / [`ReadonlyRefgetStore`]. The resulting
//! Allele is normalized and digested to the canonical
//! `ga4gh:VA.<digest>` identifier — matching what the equivalent VCF row
//! would produce through `vcf.rs`.
//!
//! # Worked example
//!
//! ```ignore
//! // BRAF V600E -> VRS ID
//! use gtars_vrs::{VrsVersion, hgvs_str_to_vrs_id};
//! let bridged = hgvs_str_to_vrs_id(
//!     "NM_004333.6:c.1799T>A",
//!     &provider,
//!     &mut refget,
//!     "ga4gh:SQ.collection_digest",
//!     VrsVersion::V2_0,
//! )?;
//! assert!(bridged.value.starts_with("ga4gh:VA."));
//! ```
//!
//! # Scope (v1)
//!
//! - **Reference types:** `g.`, `c.`, `n.`
//! - **Edits:** `Sub`, `Del`, `Dup`, `Ins`, `DelIns`, `Identity`
//! - **Rejected:** `m.`/`r.`/`p.` reference types; `Inv` and `Unknown` edits
//!
//! # Note for FFI
//!
//! Python bindings (sibling crate) accept owned `String` and call into the
//! parser's `HgvsVariantOwned` path. This module exposes only borrowed-AST
//! entry points; FFI converts as needed.

use std::collections::HashMap;

use gtars_refget::store::ReadonlyRefgetStore;
// The mutable store is used only by the filesystem-backed bridge entries.
#[cfg(feature = "filesystem")]
use gtars_refget::store::RefgetStore;
use thiserror::Error;

use crate::digest::DigestWriter;
use crate::hgvs::ast::{Datum, Edit, HgvsVariant, LocationRange, Position, ReferenceType};
use crate::hgvs::parser::parse;
use crate::models::{Allele, AlleleState, SequenceLocation, SequenceReference, VrsVersion};
use crate::normalize::{NormalizeError, RefSeq, StoreRefSeq, normalize_ref};
use crate::provider::{ProviderError, TranscriptProvider};

/// Errors raised by the HGVS-to-VRS bridge.
#[derive(Debug, Error)]
pub enum BridgeError {
    #[error("parse error: {0}")]
    Parse(#[from] crate::hgvs::error::HgvsError),
    #[error("provider error: {0}")]
    Provider(#[from] ProviderError),
    #[error("refget error: {0}")]
    Refget(#[source] anyhow::Error),
    #[error("normalize error: {0}")]
    Normalize(#[from] NormalizeError),
    #[error("unsupported reference type: {0:?} (v1 supports g., c., n.)")]
    UnsupportedReferenceType(ReferenceType),
    #[error("unsupported edit: {0}")]
    UnsupportedEdit(&'static str),
    #[error("REF mismatch at {accession}:{pos}: HGVS says {hgvs_ref}, sequence has {actual_ref}")]
    RefMismatch {
        accession: String,
        pos: u64,
        hgvs_ref: String,
        actual_ref: String,
    },
    #[error("chromosome accession {0} not found in collection")]
    UnknownChrom(String),
    #[error("coordinate {pos} out of bounds for {accession} (len={seq_len})")]
    OutOfBounds {
        accession: String,
        pos: u64,
        seq_len: usize,
    },
    #[error("inconsistent edit: {0}")]
    InconsistentEdit(String),
    #[error("position {pos} on {accession} is intronic or outside the mature mRNA (no transcript-mRNA coordinate)")]
    OutsideMatureMrna { accession: String, pos: u64 },
}

/// Non-fatal warning surfaced by the bridge to the caller.
///
/// Library code never writes to stderr; instead warnings are returned inside
/// the [`Bridged`] bundle alongside the computed value, so the caller decides
/// how (or whether) to report them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BridgeWarning {
    /// The HGVS expression was an uncertain/imprecise expression (e.g. an outer
    /// `(...)` wrapper). The resulting VRS digest reflects the central
    /// coordinate only.
    UncertainExpression,
}

impl std::fmt::Display for BridgeWarning {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            BridgeWarning::UncertainExpression => write!(
                f,
                "bridging uncertain HGVS expression — VRS digest reflects central coordinate only"
            ),
        }
    }
}

/// A bridge result paired with any non-fatal warnings accumulated while
/// producing it. Callers that don't care about diagnostics simply use
/// `.value` and ignore `.warnings`.
#[derive(Debug, Clone)]
pub struct Bridged<T> {
    pub value: T,
    pub warnings: Vec<BridgeWarning>,
}

// ── Public API ──────────────────────────────────────────────────────────

/// Build a [`StoreRefSeq`] that reads the sequence's bases from the store on
/// demand (thin wrapper around [`StoreRefSeq::new`] that maps an unknown
/// digest to [`BridgeError::UnknownChrom`] with the chromosome name for
/// context).
fn store_ref_seq<'a>(
    store: &'a ReadonlyRefgetStore,
    raw_digest: &str,
    chrom_name: &str,
) -> Result<StoreRefSeq<'a>, BridgeError> {
    StoreRefSeq::new(store, raw_digest)
        .map_err(|_| BridgeError::UnknownChrom(chrom_name.to_string()))
}

/// Return `result` of a step that read bases through `seq`, unless a fetch
/// failed during it: then the step may have seen `N`s, so return the fetch
/// error as [`BridgeError::Refget`] instead.
fn checked<T>(seq: &StoreRefSeq<'_>, result: Result<T, BridgeError>) -> Result<T, BridgeError> {
    match seq.take_error() {
        Some(e) => Err(BridgeError::Refget(e)),
        None => result,
    }
}

/// Make sure the store can resolve `raw_digest` before bases are read. A
/// remote store defers its sequence index until first use; a local store has
/// it already, so this is a no-op there.
#[cfg(feature = "filesystem")]
fn ensure_sequence_known(refget: &mut RefgetStore, raw_digest: &str) -> Result<(), BridgeError> {
    if refget.sequence_view(raw_digest).is_none() {
        refget.load_sequence_index().map_err(BridgeError::Refget)?;
    }
    Ok(())
}

/// Convert a parsed HGVS variant into a (non-normalized) VRS [`Allele`].
///
/// Resolves transcript coordinates via `provider` and reads only the reference
/// bases it needs from the store (a positioned read of the local `.seq`, or a
/// range request for a remote store). The chromosome is never loaded. The
/// returned Allele is in genomic orientation, suitable for normalization and
/// digesting.
#[cfg(feature = "filesystem")]
pub fn hgvs_to_allele(
    variant: &HgvsVariant<'_>,
    provider: &dyn TranscriptProvider,
    refget: &mut RefgetStore,
    collection_digest: &str,
) -> Result<Bridged<Allele>, BridgeError> {
    let name_to_digest =
        crate::vcf::build_name_to_digest(refget, collection_digest).map_err(BridgeError::Refget)?;
    let chrom_name = resolve_chrom_for_variant(variant, provider, &name_to_digest)?;
    let raw_digest = name_to_digest
        .get(&chrom_name)
        .ok_or_else(|| BridgeError::UnknownChrom(chrom_name.clone()))?
        .clone();
    ensure_sequence_known(refget, &raw_digest)?;
    let seq = store_ref_seq(refget, &raw_digest, &chrom_name)?;
    let mut warnings = Vec::new();
    let parts = checked(&seq, build_allele_parts(variant, provider, &chrom_name, &raw_digest, &seq, &mut warnings))?;
    Ok(Bridged { value: parts.allele, warnings })
}

/// Parse + bridge + normalize + digest in one call.
///
/// Returns the canonical `ga4gh:VA.<digest>` identifier matching what the
/// equivalent VCF row would produce through `vcf.rs`. Reads only the
/// reference bases it needs; the chromosome is never loaded.
#[cfg(feature = "filesystem")]
pub fn hgvs_str_to_vrs_id(
    s: &str,
    provider: &dyn TranscriptProvider,
    refget: &mut RefgetStore,
    collection_digest: &str,
    version: VrsVersion,
) -> Result<Bridged<String>, BridgeError> {
    let variant = parse(s)?;
    let name_to_digest =
        crate::vcf::build_name_to_digest(refget, collection_digest).map_err(BridgeError::Refget)?;
    let chrom_name = resolve_chrom_for_variant(&variant, provider, &name_to_digest)?;
    let raw_digest = name_to_digest
        .get(&chrom_name)
        .ok_or_else(|| BridgeError::UnknownChrom(chrom_name.clone()))?
        .clone();
    ensure_sequence_known(refget, &raw_digest)?;
    let seq = store_ref_seq(refget, &raw_digest, &chrom_name)?;
    let mut warnings = Vec::new();
    let parts = checked(&seq, build_allele_parts(&variant, provider, &chrom_name, &raw_digest, &seq, &mut warnings))?;
    let value = checked(&seq, finalize_vrs_id(&parts, &seq, version))?;
    Ok(Bridged { value, warnings })
}

/// Read-only store variant of [`hgvs_to_allele`]. Reference bases are read
/// from the store on demand; nothing needs to be loaded first.
pub fn hgvs_to_allele_readonly(
    variant: &HgvsVariant<'_>,
    provider: &dyn TranscriptProvider,
    refget: &ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
) -> Result<Bridged<Allele>, BridgeError> {
    let chrom_name = resolve_chrom_for_variant(variant, provider, name_to_digest)?;
    let raw_digest = name_to_digest
        .get(&chrom_name)
        .ok_or_else(|| BridgeError::UnknownChrom(chrom_name.clone()))?;
    let seq = store_ref_seq(refget, raw_digest, &chrom_name)?;
    let mut warnings = Vec::new();
    let parts = checked(&seq, build_allele_parts(variant, provider, &chrom_name, raw_digest, &seq, &mut warnings))?;
    Ok(Bridged { value: parts.allele, warnings })
}

/// Read-only store variant of [`hgvs_str_to_vrs_id`]. Reference bases are
/// read from the store on demand; nothing needs to be loaded first.
pub fn hgvs_str_to_vrs_id_readonly(
    s: &str,
    provider: &dyn TranscriptProvider,
    refget: &ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
    version: VrsVersion,
) -> Result<Bridged<String>, BridgeError> {
    let variant = parse(s)?;
    let chrom_name = resolve_chrom_for_variant(&variant, provider, name_to_digest)?;
    let raw_digest = name_to_digest
        .get(&chrom_name)
        .ok_or_else(|| BridgeError::UnknownChrom(chrom_name.clone()))?;
    let seq = store_ref_seq(refget, raw_digest, &chrom_name)?;
    let mut warnings = Vec::new();
    let parts = checked(&seq, build_allele_parts(&variant, provider, &chrom_name, raw_digest, &seq, &mut warnings))?;
    let value = checked(&seq, finalize_vrs_id(&parts, &seq, version))?;
    Ok(Bridged { value, warnings })
}

// ── Transcript-anchored bridge (derive-not-store) ─────────────────────────
//
// A second bridge path that anchors the VRS Allele on the transcript's OWN
// refget digest (the digest of the *derived* mature mRNA) rather than on the
// genome contig. The mRNA is never stored: it is composed on the fly from the
// genome `ReadonlyRefgetStore` + the transcript's exon structure
// (`mature_mrna`). Coordinates are obtained by reusing the genome path's
// forward c./n. -> genomic projection, then back-projecting the genomic
// interbase onto the mature-mRNA offset via
// `CoordinateMapper::g_to_transcript_offset`. Intronic / out-of-exon positions
// have no mature-mRNA coordinate and are rejected.

#[cfg(feature = "transcripts")]
use gtars_refget::digest::sha512t24u;
#[cfg(feature = "transcripts")]
use gtars_refget::mature_mrna;
#[cfg(feature = "transcripts")]
use gtars_refget::transcripts::{CoordinateMapper, ReadonlyTxStore};

/// Convert a parsed `c.`/`n.` HGVS variant into a (non-normalized) VRS
/// [`Allele`] anchored on the transcript's derived mature mRNA.
///
/// `genome` must hold the chromosome the transcript lives on (the mRNA is
/// derived from it); `tx_store` provides the transcript record and the
/// coordinate maps. The resulting Allele's
/// `SequenceLocation.sequenceReference.refgetAccession` is
/// `SQ.<digest-of-the-derived-mRNA>`.
///
/// Rejects `g.`/`m.`/`r.`/`p.` reference types (no transcript anchor), and any
/// position that is intronic or otherwise outside the mature mRNA
/// ([`BridgeError::OutsideMatureMrna`]).
#[cfg(feature = "transcripts")]
pub fn hgvs_to_transcript_allele_readonly(
    variant: &HgvsVariant<'_>,
    genome: &ReadonlyRefgetStore,
    tx_store: &ReadonlyTxStore,
) -> Result<Bridged<Allele>, BridgeError> {
    let mut warnings = Vec::new();
    let parts = build_transcript_allele_parts(variant, genome, tx_store, &mut warnings)?;
    Ok(Bridged { value: parts.allele, warnings })
}

/// Parse + bridge + normalize + digest in one call, anchored on the
/// transcript's derived mature mRNA.
///
/// Returns the canonical `ga4gh:VA.<digest>` identifier whose underlying
/// `SequenceLocation` references `SQ.<digest-of-the-derived-mRNA>`.
#[cfg(feature = "transcripts")]
pub fn hgvs_str_to_transcript_vrs_id_readonly(
    s: &str,
    genome: &ReadonlyRefgetStore,
    tx_store: &ReadonlyTxStore,
    version: VrsVersion,
) -> Result<Bridged<String>, BridgeError> {
    let variant = parse(s)?;
    let mut warnings = Vec::new();
    let parts = build_transcript_allele_parts(&variant, genome, tx_store, &mut warnings)?;
    let value = finalize_transcript_vrs_id(&parts, version)?;
    Ok(Bridged { value, warnings })
}

/// Output of [`build_transcript_allele_parts`]: the (non-normalized) Allele
/// plus the owned ref/alt bytes and the derived mRNA needed for downstream
/// normalization. All coordinates are 0-based interbase offsets ON THE MATURE
/// mRNA, and all bytes are in transcript orientation (no genomic revcomp).
#[cfg(feature = "transcripts")]
struct TranscriptAlleleParts {
    allele: Allele,
    /// 0-based interbase start on the mature mRNA (the normalize input).
    tx_start_ib: u64,
    tx_ref_bytes: Vec<u8>,
    tx_alt_bytes: Vec<u8>,
    /// `SQ.<digest>` of the derived mature mRNA.
    refget_accession: String,
    /// The derived mature mRNA (transcript orientation), used as the
    /// normalization reference.
    mrna: String,
}

/// Build the transcript-anchored Allele + normalize-input parts.
#[cfg(feature = "transcripts")]
fn build_transcript_allele_parts(
    variant: &HgvsVariant<'_>,
    genome: &ReadonlyRefgetStore,
    tx_store: &ReadonlyTxStore,
    warnings: &mut impl Extend<BridgeWarning>,
) -> Result<TranscriptAlleleParts, BridgeError> {
    // Reject non-transcript reference types up front.
    match variant.reference_type {
        ReferenceType::C | ReferenceType::N => {}
        rt => return Err(BridgeError::UnsupportedReferenceType(rt)),
    }

    if variant.posedit.uncertain {
        warnings.extend(std::iter::once(BridgeWarning::UncertainExpression));
    }

    // Resolve gene-symbol accessions to a MANE transcript, exactly as the
    // genome path does.
    let accession = if looks_like_gene_symbol(variant.accession) {
        tx_store
            .gene_to_mane_accession(variant.accession)
            .ok_or_else(|| ProviderError::NoManeTranscript(variant.accession.to_string()))?
    } else {
        variant.accession.to_string()
    };

    let mapper = CoordinateMapper::new(tx_store);

    // Back-project genomic interbase -> mature-mRNA interbase span.
    let (tx_start_ib, tx_end_ib) = transcript_interbase_span(
        &variant.posedit.pos,
        &variant.posedit.edit,
        &accession,
        variant.reference_type,
        tx_store,
        &mapper,
    )?;

    if tx_start_ib > tx_end_ib {
        return Err(BridgeError::InconsistentEdit(format!(
            "tx_start_ib {} > tx_end_ib {}",
            tx_start_ib, tx_end_ib
        )));
    }

    // Derive the mature mRNA (transcript orientation; strand already applied).
    let mrna = mature_mrna(genome, tx_store, &accession).map_err(BridgeError::Refget)?;

    if tx_end_ib as usize > mrna.len() {
        return Err(BridgeError::OutOfBounds {
            accession: accession.clone(),
            pos: tx_end_ib,
            seq_len: mrna.len(),
        });
    }

    // Reference bytes come from the DERIVED mRNA, in transcript orientation.
    let actual_ref = mrna.as_bytes()[tx_start_ib as usize..tx_end_ib as usize].to_vec();

    // Alt bytes are taken verbatim (transcript orientation — NO revcomp).
    let tx_alt_bytes = compute_alt_transcript(&variant.posedit.edit, &actual_ref)?;

    // REF cross-check against the derived mRNA, transcript-oriented (NO revcomp).
    if let Some(parsed_ref) = edit_reference(&variant.posedit.edit)
        && parsed_ref.as_bytes() != actual_ref.as_slice()
    {
        return Err(BridgeError::RefMismatch {
            accession: accession.clone(),
            pos: tx_start_ib,
            hgvs_ref: parsed_ref.to_string(),
            actual_ref: String::from_utf8_lossy(&actual_ref).to_string(),
        });
    }

    let refget_accession = format!("SQ.{}", sha512t24u(mrna.as_bytes()));
    let alt_str = std::str::from_utf8(&tx_alt_bytes)
        .map_err(|_| BridgeError::InconsistentEdit("non-UTF8 alt bytes".to_string()))?
        .to_string();
    let allele = Allele {
        location: SequenceLocation {
            sequence_reference: SequenceReference {
                refget_accession: refget_accession.clone(),
            },
            start: tx_start_ib,
            end: tx_end_ib,
        },
        state: AlleleState::LiteralSequenceExpression { sequence: alt_str },
    };

    Ok(TranscriptAlleleParts {
        allele,
        tx_start_ib,
        tx_ref_bytes: actual_ref,
        tx_alt_bytes,
        refget_accession,
        mrna,
    })
}

/// Reuse the genome path's `(LocationRange, Edit)` -> genomic interbase span,
/// then back-project each genomic endpoint onto the mature mRNA. Returns a
/// 0-based interbase span `[tx_start_ib, tx_end_ib)` on the mature mRNA.
///
/// Strand handling: on the reverse strand the transcript offset DECREASES as
/// the genomic coordinate increases, so the two back-projected offsets come
/// back in reversed order; we take `min`/`max`.
#[cfg(feature = "transcripts")]
fn transcript_interbase_span(
    pos: &LocationRange,
    edit: &Edit<'_>,
    accession: &str,
    reference_type: ReferenceType,
    provider: &dyn TranscriptProvider,
    mapper: &CoordinateMapper<'_>,
) -> Result<(u64, u64), BridgeError> {
    // Insertions are a 0-bp genomic span; the transcript insertion point is
    // computed from the anchor base(s) so it stays strand-correct.
    if let Edit::Ins { .. } = edit {
        match pos {
            LocationRange::Single(p) => {
                let (ib, _strand) =
                    position_to_genomic_interbase(p, accession, reference_type, provider)?;
                let anchor_off = map_g_to_tx(mapper, accession, ib)?;
                // Insertion sits BETWEEN transcript bases `anchor_off` and
                // `anchor_off + 1`, regardless of strand.
                let q = anchor_off + 1;
                return Ok((q, q));
            }
            LocationRange::Range { start, end } => {
                // The two flanking positions MUST be adjacent on the mature
                // mRNA. Validate in TRANSCRIPT space, not genomic: a valid
                // insertion at an exon junction (e.g. c.40_41ins) has adjacent
                // transcript offsets but far-apart genomic coordinates, so the
                // genome path's genomic adjacency check would wrongly reject
                // it. (The genome path never sees exon junctions.)
                let (ib_start, _) =
                    position_to_genomic_interbase(start, accession, reference_type, provider)?;
                let (ib_end, _) =
                    position_to_genomic_interbase(end, accession, reference_type, provider)?;
                let off_start = map_g_to_tx(mapper, accession, ib_start)?;
                let off_end = map_g_to_tx(mapper, accession, ib_end)?;
                let lo = off_start.min(off_end);
                let hi = off_start.max(off_end);
                if hi - lo != 1 {
                    return Err(BridgeError::InconsistentEdit(format!(
                        "ins range positions are not adjacent on the transcript: \
                         offsets {} and {}",
                        off_start, off_end
                    )));
                }
                // Insertion sits between transcript bases `lo` and `hi` (= lo+1).
                return Ok((hi, hi));
            }
            _ => return Err(BridgeError::UnsupportedEdit("ins position range")),
        }
    }

    let (start_ib_g, end_ib_g, _strand) =
        range_and_edit_to_genomic(pos, edit, accession, reference_type, provider)?;

    // Genomic interbase [start_ib_g, end_ib_g) covers bases
    // start_ib_g ..= end_ib_g - 1. Back-project the first and last included
    // base, then take min/max for strand-agnostic ordering.
    let off_start = map_g_to_tx(mapper, accession, start_ib_g)?;
    let off_endincl = map_g_to_tx(mapper, accession, end_ib_g - 1)?;
    let tx_lo = off_start.min(off_endincl);
    let tx_hi = off_start.max(off_endincl);
    Ok((tx_lo, tx_hi + 1))
}

/// Back-project a single genomic interbase position onto the mature mRNA,
/// turning the intronic/out-of-exon `None` into a clear rejection error.
#[cfg(feature = "transcripts")]
fn map_g_to_tx(
    mapper: &CoordinateMapper<'_>,
    accession: &str,
    g_pos: u64,
) -> Result<u64, BridgeError> {
    mapper
        .g_to_transcript_offset(accession, g_pos)
        .map_err(|e| ProviderError::MappingError(e.to_string()))?
        .ok_or_else(|| BridgeError::OutsideMatureMrna {
            accession: accession.to_string(),
            pos: g_pos,
        })
}

/// Compute the transcript-orientation alt bytes for an edit, given the
/// transcript-orientation actual REF bytes from the derived mRNA. Unlike the
/// genome path's `compute_alt`, this applies NO reverse-complement: the HGVS
/// alleles and the derived mRNA are both already in transcript orientation.
#[cfg(feature = "transcripts")]
fn compute_alt_transcript(edit: &Edit<'_>, actual_ref: &[u8]) -> Result<Vec<u8>, BridgeError> {
    match edit {
        Edit::Sub { alternate, .. } => Ok(alternate.as_bytes().to_vec()),
        Edit::Del { .. } => Ok(Vec::new()),
        Edit::Ins { alternate } => Ok(alternate.as_bytes().to_vec()),
        Edit::Dup { .. } => {
            let mut v = Vec::with_capacity(actual_ref.len() * 2);
            v.extend_from_slice(actual_ref);
            v.extend_from_slice(actual_ref);
            Ok(v)
        }
        Edit::DelIns { alternate, .. } => Ok(alternate.as_bytes().to_vec()),
        Edit::Identity => Ok(actual_ref.to_vec()),
        Edit::Inv { .. } => Err(BridgeError::UnsupportedEdit("inv")),
        Edit::Unknown => Err(BridgeError::UnsupportedEdit("unknown")),
        Edit::Copy { .. } => Err(BridgeError::UnsupportedEdit("copy")),
        Edit::Repeat { .. } => Err(BridgeError::UnsupportedEdit("repeat")),
    }
}

/// Normalize the transcript parts against the derived mRNA and digest into the
/// final `ga4gh:VA.<digest>` ID. Uses the SAME normalization the genome path
/// uses, so the two paths are consistent up to the anchor.
#[cfg(feature = "transcripts")]
fn finalize_transcript_vrs_id(
    parts: &TranscriptAlleleParts,
    version: VrsVersion,
) -> Result<String, BridgeError> {
    let norm = normalize_ref(
        parts.mrna.as_bytes(),
        parts.tx_start_ib,
        &parts.tx_ref_bytes,
        &parts.tx_alt_bytes,
    )?;
    DigestWriter::new(version)
        .normalized_allele_identifier(&parts.refget_accession, &norm)
        .map_err(|_| {
            BridgeError::InconsistentEdit("normalized allele is not valid UTF-8".to_string())
        })
}

// ── Internals ───────────────────────────────────────────────────────────

/// Output of [`build_allele_parts`]: the (non-normalized) Allele plus the
/// owned ref/alt bytes needed for downstream normalization.
struct AlleleParts {
    allele: Allele,
    /// 0-based interbase start used as the normalize input.
    start_ib: u64,
    ref_bytes: Vec<u8>,
    alt_bytes: Vec<u8>,
    /// `SQ.<digest>` for the chromosome.
    refget_accession: String,
}

/// True if the accession looks like a bare gene symbol (not an NCBI / chrom
/// accession), for the gene-symbol → MANE resolution path.
pub(crate) fn looks_like_gene_symbol(accession: &str) -> bool {
    // Versioned accessions (NCBI/Ensembl/scaffold) always carry a version dot;
    // none of those are gene symbols.
    if accession.contains('.') {
        return false;
    }

    // Exact mitochondrial chromosome name. (chrM / chrMT are covered by the
    // "chr" prefix below; bare "MT" is the only mito alias the prefix misses.)
    if accession == "MT" {
        return false;
    }

    // Unambiguous accession prefixes: an underscore- or multi-letter-anchored
    // namespace can never collide with an HGNC symbol.
    const ACCESSION_PREFIXES: [&str; 11] = [
        "NC_", "NM_", "NR_", "NG_", "NW_", "NT_", "XM_", "XR_", "ENST", "ENSG", "chr",
    ];
    if ACCESSION_PREFIXES
        .iter()
        .any(|p| accession.starts_with(p))
    {
        return false;
    }

    // Unplaced-scaffold accessions GL000220 / KI270728 are "GL"/"KI" followed by
    // a digit. Real gene symbols (GLI1, KIT, KIF5B) put a LETTER after GL/KI, so
    // only block the digit-after-prefix scaffold shape.
    for scaffold_prefix in ["GL", "KI"] {
        if let Some(rest) = accession.strip_prefix(scaffold_prefix) {
            if rest.as_bytes().first().is_some_and(u8::is_ascii_digit) {
                return false;
            }
        }
    }

    true
}

/// Standard A/T/C/G/N reverse complement. Errors on any other byte.
fn revcomp(bytes: &[u8]) -> Result<Vec<u8>, BridgeError> {
    let mut out = Vec::with_capacity(bytes.len());
    for &b in bytes.iter().rev() {
        let c = match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'N' => b'N',
            _ => {
                return Err(BridgeError::InconsistentEdit(format!(
                    "non-ACGTN base {:?} in HGVS allele",
                    b as char
                )));
            }
        };
        out.push(c);
    }
    Ok(out)
}

fn revcomp_if_neg(bytes: &[u8], strand: i8) -> Result<Vec<u8>, BridgeError> {
    if strand < 0 { revcomp(bytes) } else { Ok(bytes.to_vec()) }
}

/// Resolve the chrom-side refget-name (key into `name_to_digest`) for a
/// variant.
///
/// For `g.` variants whose accession is itself a chromosome accession,
/// the accession is returned unchanged (after MANE fallback for gene
/// symbols). For `c.`/`n.` variants, asks the provider for the
/// chromosome's refget accession (`SQ.<digest>`) and matches it back to
/// a name in `name_to_digest`.
fn resolve_chrom_for_variant(
    variant: &HgvsVariant<'_>,
    provider: &dyn TranscriptProvider,
    name_to_digest: &HashMap<String, String>,
) -> Result<String, BridgeError> {
    let accession = if looks_like_gene_symbol(variant.accession) {
        provider
            .gene_to_mane_accession(variant.accession)
            .ok_or_else(|| ProviderError::NoManeTranscript(variant.accession.to_string()))?
    } else {
        variant.accession.to_string()
    };

    match variant.reference_type {
        ReferenceType::G => {
            if name_to_digest.contains_key(&accession) {
                Ok(accession)
            } else {
                Err(BridgeError::UnknownChrom(accession))
            }
        }
        ReferenceType::C | ReferenceType::N => {
            let sq = provider.get_chrom_accession(&accession)?;
            let raw = sq.strip_prefix("SQ.").unwrap_or(&sq);
            // Find the collection name whose digest matches.
            for (name, digest) in name_to_digest.iter() {
                if digest == raw {
                    return Ok(name.clone());
                }
            }
            // Fall back to direct key lookups (in case caller registered
            // collection by SQ.* form).
            if name_to_digest.contains_key(&sq) {
                Ok(sq)
            } else if name_to_digest.contains_key(raw) {
                Ok(raw.to_string())
            } else {
                Err(BridgeError::UnknownChrom(sq))
            }
        }
        rt => Err(BridgeError::UnsupportedReferenceType(rt)),
    }
}

/// Map a single transcript-relative or genomic [`Position`] to a 0-based
/// interbase coordinate on the chromosome via the provider. Returns
/// `(interbase_position, strand)`.
fn position_to_genomic_interbase(
    pos: &Position,
    accession: &str,
    reference_type: ReferenceType,
    provider: &dyn TranscriptProvider,
) -> Result<(u64, i8), BridgeError> {
    match reference_type {
        ReferenceType::G => {
            if pos.base < 1 {
                return Err(BridgeError::InconsistentEdit(format!(
                    "g. position must be >= 1, got {}",
                    pos.base
                )));
            }
            Ok(((pos.base - 1) as u64, 1))
        }
        ReferenceType::C => {
            let is_cds_end = matches!(pos.datum, Datum::CdsEnd);
            let loc = provider.c_to_genomic_full(accession, pos.base, pos.offset, is_cds_end)?;
            let strand = provider.get_strand(accession)?;
            Ok((loc.start, strand))
        }
        ReferenceType::N => {
            let loc = provider.n_to_genomic_full(accession, pos.base, pos.offset)?;
            let strand = provider.get_strand(accession)?;
            Ok((loc.start, strand))
        }
        rt => Err(BridgeError::UnsupportedReferenceType(rt)),
    }
}

/// Build the (Allele, normalize-input) parts for an HGVS variant. The
/// returned `start_ib`, `ref_bytes`, and `alt_bytes` are all in genomic
/// orientation and ready to feed `normalize()`.
fn build_allele_parts<R: RefSeq + ?Sized>(
    variant: &HgvsVariant<'_>,
    provider: &dyn TranscriptProvider,
    chrom_name: &str,
    raw_digest: &str,
    seq: &R,
    warnings: &mut impl Extend<BridgeWarning>,
) -> Result<AlleleParts, BridgeError> {
    if variant.posedit.uncertain {
        // Surface to the caller rather than writing to stderr from library code.
        warnings.extend(std::iter::once(BridgeWarning::UncertainExpression));
    }

    let accession = if looks_like_gene_symbol(variant.accession) {
        provider
            .gene_to_mane_accession(variant.accession)
            .ok_or_else(|| ProviderError::NoManeTranscript(variant.accession.to_string()))?
    } else {
        variant.accession.to_string()
    };

    let (start_ib, end_ib, strand) = range_and_edit_to_genomic(
        &variant.posedit.pos,
        &variant.posedit.edit,
        &accession,
        variant.reference_type,
        provider,
    )?;

    if end_ib as usize > seq.len() {
        return Err(BridgeError::OutOfBounds {
            accession: chrom_name.to_string(),
            pos: end_ib,
            seq_len: seq.len(),
        });
    }
    if start_ib > end_ib {
        return Err(BridgeError::InconsistentEdit(format!(
            "start_ib {} > end_ib {}",
            start_ib, end_ib
        )));
    }

    let mut actual_ref = Vec::with_capacity((end_ib - start_ib) as usize);
    seq.extend_range(start_ib as usize, end_ib as usize, &mut actual_ref);

    let alt_bytes = compute_alt(&variant.posedit.edit, &actual_ref, strand)?;

    // REF cross-check if the parser supplied a reference.
    if let Some(parsed_ref) = edit_reference(&variant.posedit.edit) {
        let expected = revcomp_if_neg(parsed_ref.as_bytes(), strand)?;
        if expected != actual_ref {
            return Err(BridgeError::RefMismatch {
                accession: chrom_name.to_string(),
                pos: start_ib,
                hgvs_ref: parsed_ref.to_string(),
                actual_ref: String::from_utf8_lossy(&actual_ref).to_string(),
            });
        }
    }

    let refget_accession = format!("SQ.{}", raw_digest);
    let alt_str = std::str::from_utf8(&alt_bytes)
        .map_err(|_| BridgeError::InconsistentEdit("non-UTF8 alt bytes".to_string()))?
        .to_string();
    let allele = Allele {
        location: SequenceLocation {
            sequence_reference: SequenceReference {
                refget_accession: refget_accession.clone(),
            },
            start: start_ib,
            end: end_ib,
        },
        state: AlleleState::LiteralSequenceExpression { sequence: alt_str },
    };

    Ok(AlleleParts {
        allele,
        start_ib,
        ref_bytes: actual_ref,
        alt_bytes,
        refget_accession,
    })
}

/// Translate (LocationRange, Edit) into genomic-orientation
/// `(start_ib, end_ib, strand)`. Handles single-position edits whose
/// interbase span depends on the edit type (e.g. `Sub` is 1bp, `Ins` is
/// 0bp between two positions, `Del` is the parsed range).
fn range_and_edit_to_genomic(
    pos: &LocationRange,
    edit: &Edit<'_>,
    accession: &str,
    reference_type: ReferenceType,
    provider: &dyn TranscriptProvider,
) -> Result<(u64, u64, i8), BridgeError> {
    match (pos, edit) {
        // Single-position substitution / identity / 1bp del/dup/delins:
        // 1bp interbase span at p.
        (
            LocationRange::Single(p),
            Edit::Sub { .. }
            | Edit::Identity
            | Edit::Del { .. }
            | Edit::Dup { .. }
            | Edit::DelIns { .. },
        ) => {
            let (ib, strand) =
                position_to_genomic_interbase(p, accession, reference_type, provider)?;
            Ok((ib, ib + 1, strand))
        }
        // HGVS `c.123insAT` means insert after position 123, before 124.
        (LocationRange::Single(p), Edit::Ins { .. }) => {
            let (ib, strand) =
                position_to_genomic_interbase(p, accession, reference_type, provider)?;
            // +strand: insertion site is between ib and ib+1 → [ib+1, ib+1).
            // -strand: the genomic insertion site is between ib-1 and ib → [ib, ib).
            if strand >= 0 {
                Ok((ib + 1, ib + 1, strand))
            } else {
                Ok((ib, ib, strand))
            }
        }
        (LocationRange::Range { start, end }, Edit::Ins { .. }) => {
            let (a, strand) =
                position_to_genomic_interbase(start, accession, reference_type, provider)?;
            let (b, _) = position_to_genomic_interbase(end, accession, reference_type, provider)?;
            let lo = a.min(b);
            let hi = a.max(b);
            // Insertion between two positions: HGVS pair must be adjacent.
            if hi - lo != 1 {
                return Err(BridgeError::InconsistentEdit(format!(
                    "ins range positions are not adjacent: {} and {}",
                    a, b
                )));
            }
            Ok((hi, hi, strand))
        }
        // Range over Del/Dup/DelIns/Identity/Sub: span is [min, max+1).
        (
            LocationRange::Range { start, end },
            Edit::Del { .. }
            | Edit::Dup { .. }
            | Edit::DelIns { .. }
            | Edit::Identity
            | Edit::Sub { .. },
        ) => {
            let (a, strand) =
                position_to_genomic_interbase(start, accession, reference_type, provider)?;
            let (b, _) = position_to_genomic_interbase(end, accession, reference_type, provider)?;
            let lo = a.min(b);
            let hi = a.max(b);
            Ok((lo, hi + 1, strand))
        }
        (_, Edit::Inv { .. }) => Err(BridgeError::UnsupportedEdit("inv")),
        (_, Edit::Unknown) => Err(BridgeError::UnsupportedEdit("unknown")),
        (_, Edit::Copy { .. }) => Err(BridgeError::UnsupportedEdit("copy")),
        (_, Edit::Repeat { .. }) => Err(BridgeError::UnsupportedEdit("repeat")),
        (LocationRange::WholeSequence, _) => {
            Err(BridgeError::UnsupportedEdit("whole-sequence edit"))
        }
        (LocationRange::UncertainStart { .. }, _)
        | (LocationRange::UncertainEnd { .. }, _)
        | (LocationRange::UncertainBoth { .. }, _) => {
            Err(BridgeError::UnsupportedEdit("uncertain position range"))
        }
    }
}

/// Compute the genomic-orientation alt bytes for an edit, given the
/// genomic-orientation actual REF bytes already fetched from the store.
fn compute_alt(edit: &Edit<'_>, actual_ref: &[u8], strand: i8) -> Result<Vec<u8>, BridgeError> {
    match edit {
        Edit::Sub { alternate, .. } => revcomp_if_neg(alternate.as_bytes(), strand),
        Edit::Del { .. } => Ok(Vec::new()),
        Edit::Ins { alternate } => revcomp_if_neg(alternate.as_bytes(), strand),
        Edit::Dup { .. } => {
            // Genomic ALT = actual_ref repeated twice.
            let mut v = Vec::with_capacity(actual_ref.len() * 2);
            v.extend_from_slice(actual_ref);
            v.extend_from_slice(actual_ref);
            Ok(v)
        }
        Edit::DelIns { alternate, .. } => revcomp_if_neg(alternate.as_bytes(), strand),
        Edit::Identity => Ok(actual_ref.to_vec()),
        Edit::Inv { .. } => Err(BridgeError::UnsupportedEdit("inv")),
        Edit::Unknown => Err(BridgeError::UnsupportedEdit("unknown")),
        Edit::Copy { .. } => Err(BridgeError::UnsupportedEdit("copy")),
        Edit::Repeat { .. } => Err(BridgeError::UnsupportedEdit("repeat")),
    }
}

/// Extract the parser-supplied reference allele (transcript orientation)
/// for cross-check, if present.
fn edit_reference<'a>(edit: &'a Edit<'_>) -> Option<&'a str> {
    match edit {
        Edit::Sub { reference, .. } => Some(*reference),
        Edit::Del { reference } => *reference,
        Edit::Dup { reference } => *reference,
        Edit::DelIns { reference, .. } => *reference,
        Edit::Identity
        | Edit::Ins { .. }
        | Edit::Inv { .. }
        | Edit::Unknown
        | Edit::Copy { .. }
        | Edit::Repeat { .. } => None,
    }
}

/// Normalize the parts and digest into the final `ga4gh:VA.<digest>` ID,
/// reusing the already-fetched chromosome `seq` slice.
fn finalize_vrs_id<R: RefSeq + ?Sized>(
    parts: &AlleleParts,
    seq: &R,
    version: VrsVersion,
) -> Result<String, BridgeError> {
    let norm = normalize_ref(seq, parts.start_ib, &parts.ref_bytes, &parts.alt_bytes)?;
    DigestWriter::new(version)
        .normalized_allele_identifier(&parts.refget_accession, &norm)
        .map_err(|_| {
            BridgeError::InconsistentEdit("normalized allele is not valid UTF-8".to_string())
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_looks_like_gene_symbol() {
        // Real HGNC gene symbols — must be treated as gene symbols.
        assert!(looks_like_gene_symbol("BRAF"));
        assert!(looks_like_gene_symbol("TP53"));
        assert!(looks_like_gene_symbol("KIT")); // was blocked by "KI"
        assert!(looks_like_gene_symbol("MTOR")); // was blocked by "MT"
        assert!(looks_like_gene_symbol("MTHFR")); // was blocked by "MT"
        assert!(looks_like_gene_symbol("GLI1")); // was blocked by "GL"
        assert!(looks_like_gene_symbol("KIF5B")); // letter after "KI"
        assert!(looks_like_gene_symbol("MT-CO1")); // mito gene symbol, not the chrom
        assert!(looks_like_gene_symbol("MT-ND1"));

        // NCBI / Ensembl / chrom accessions — not gene symbols.
        assert!(!looks_like_gene_symbol("NM_004333.6"));
        assert!(!looks_like_gene_symbol("NC_000007.14"));
        assert!(!looks_like_gene_symbol("ENST00000288602"));
        assert!(!looks_like_gene_symbol("ENSG00000157764"));
        assert!(!looks_like_gene_symbol("chr7"));
        assert!(!looks_like_gene_symbol("chrM"));
        assert!(!looks_like_gene_symbol("chrMT"));

        // Mitochondrial chromosome name and unplaced-scaffold accessions.
        assert!(!looks_like_gene_symbol("MT")); // exact chrom name
        assert!(!looks_like_gene_symbol("GL000220.1")); // versioned scaffold
        assert!(!looks_like_gene_symbol("KI270728.1")); // versioned scaffold
        assert!(!looks_like_gene_symbol("GL000220")); // unversioned scaffold
        assert!(!looks_like_gene_symbol("KI270728")); // unversioned scaffold
    }

    /// Golden VRS id for `chrF:g.6C>T` over the synthetic `chrF` contig. This is
    /// the cross-surface parity anchor: the wasm `hgvs_to_vrs_id` binding
    /// (`gtars-wasm/src/hgvs.rs`) pins the SAME constant, so a divergence between
    /// the native and wasm code paths fails one side or the other.
    pub(crate) const GOLDEN_CHRF_G6CT_VRS_ID: &str = "ga4gh:VA._q-idtHGQxQ4XiEPJ1ExYl_htUeNEkir";

    #[test]
    fn readonly_bridge_matches_golden_vrs_id() {
        use crate::provider::NoTranscriptProvider;
        use gtars_refget::digest::digest_sequence;
        use gtars_refget::store::RefgetStore;
        use std::collections::HashMap;

        // Replicate exactly what the wasm `hgvs_to_vrs_id` wrapper does, so this
        // native result is the reference the wasm binding is asserted against.
        let name = "chrF";
        let bases = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let record = digest_sequence(name, bases.as_bytes());
        let raw_digest = record.metadata().sha512t24u.clone();
        let mut store = RefgetStore::in_memory();
        store.add_sequence_record(record, true).unwrap();
        let mut name_to_digest = HashMap::new();
        name_to_digest.insert(name.to_string(), raw_digest);
        let id = hgvs_str_to_vrs_id_readonly(
            "chrF:g.6C>T",
            &NoTranscriptProvider,
            &store,
            &name_to_digest,
            VrsVersion::V2_0,
        )
        .unwrap()
        .value;
        assert_eq!(id, GOLDEN_CHRF_G6CT_VRS_ID);
    }

    #[test]
    fn test_revcomp() {
        assert_eq!(revcomp(b"A").unwrap(), b"T");
        assert_eq!(revcomp(b"ACGT").unwrap(), b"ACGT");
        assert_eq!(revcomp(b"GCG").unwrap(), b"CGC");
        assert_eq!(revcomp(b"N").unwrap(), b"N");
        assert!(revcomp(b"X").is_err());
    }

    #[test]
    fn test_revcomp_if_neg() {
        assert_eq!(revcomp_if_neg(b"AT", 1).unwrap(), b"AT");
        assert_eq!(revcomp_if_neg(b"AT", -1).unwrap(), b"AT");
        assert_eq!(revcomp_if_neg(b"AC", -1).unwrap(), b"GT");
    }
}

#[cfg(all(test, feature = "transcripts"))]
mod transcript_tests {
    use super::*;
    use crate::hgvs::parser::parse;
    use crate::models::AlleleState;
    use gtars_refget::digest::{digest_sequence, sha512t24u};
    use gtars_refget::store::{ReadonlyRefgetStore, RefgetStore};
    use gtars_refget::transcripts::{
        build_reftx_bytes_in_memory, Exon, ManeStatus, ReadonlyTxStore, Strand, Transcript,
    };
    use std::collections::HashMap;

    /// Build a Raw-mode (un-encoded) readonly genome store holding one
    /// chromosome, returning the store and the base64url store key.
    fn genome_store(name: &str, bases: &str) -> (ReadonlyRefgetStore, String) {
        let record = digest_sequence(name, bases.as_bytes());
        let key = record.metadata().sha512t24u.clone();
        let mut store = RefgetStore::in_memory();
        store.disable_encoding().unwrap();
        store.add_sequence_record(record, true).unwrap();
        (store.into_readonly(), key)
    }

    fn chrom_digest_from_key(key: &str) -> [u8; 24] {
        let bytes = base64_url::decode(key).expect("valid base64url");
        let mut out = [0u8; 24];
        out.copy_from_slice(&bytes);
        out
    }

    fn tx_store_for(tx: Transcript) -> ReadonlyTxStore {
        let bytes = build_reftx_bytes_in_memory(&[tx]).unwrap();
        ReadonlyTxStore::from_bytes(bytes).unwrap()
    }

    /// Forward fixture: chrom `TTTTACGTACGTGGGGGGGGTTAACCGGAAAA`,
    /// exon1 [4,12), exon2 [20,28). Derived mRNA = "ACGTACGTTTAACCGG" (16 bp).
    fn forward_fixture(coding: bool) -> (ReadonlyRefgetStore, ReadonlyTxStore, String) {
        let chrom = "TTTTACGTACGTGGGGGGGGTTAACCGGAAAA";
        let (store, key) = genome_store("chr_fwd", chrom);
        let cd = chrom_digest_from_key(&key);
        let (cds_start, cds_end) = if coding {
            (Some(4u32), Some(28u32))
        } else {
            (None, None)
        };
        let tx = Transcript {
            accession: "NM_FWD.1".to_string(),
            gene: "FWD".to_string(),
            chrom_digest: cd,
            strand: Strand::Forward,
            cds_start,
            cds_end,
            exons: vec![Exon { start: 4, end: 12 }, Exon { start: 20, end: 28 }],
            mane: ManeStatus::default(),
        };
        (store, tx_store_for(tx), key)
    }

    /// Reverse coding fixture: chrom `ACGTTTAAGGCCAACCGGTT`, exons [0,4) and
    /// [4,8), reverse strand. Derived mRNA = revcomp("ACGTTTAA") = "TTAAACGT".
    fn reverse_fixture() -> (ReadonlyRefgetStore, ReadonlyTxStore, String) {
        let chrom = "ACGTTTAAGGCCAACCGGTT";
        let (store, key) = genome_store("chr_rev", chrom);
        let cd = chrom_digest_from_key(&key);
        let tx = Transcript {
            accession: "NM_REV.1".to_string(),
            gene: "REV".to_string(),
            chrom_digest: cd,
            strand: Strand::Reverse,
            cds_start: Some(0),
            cds_end: Some(8),
            exons: vec![Exon { start: 0, end: 4 }, Exon { start: 4, end: 8 }],
            mane: ManeStatus::default(),
        };
        (store, tx_store_for(tx), key)
    }

    fn derived_mrna_digest(genome: &ReadonlyRefgetStore, tx_store: &ReadonlyTxStore, acc: &str) -> String {
        let mrna = gtars_refget::mature_mrna(genome, tx_store, acc).unwrap();
        format!("SQ.{}", sha512t24u(mrna.as_bytes()))
    }

    fn allele_span(allele: &Allele) -> (u64, u64) {
        (allele.location.start, allele.location.end)
    }

    fn allele_alt(allele: &Allele) -> String {
        match &allele.state {
            AlleleState::LiteralSequenceExpression { sequence } => sequence.clone(),
            _ => panic!("expected literal sequence expression"),
        }
    }

    // 1. Forward-strand c. SNV.
    #[test]
    fn forward_c_snv() {
        let (genome, tx_store, _) = forward_fixture(true);
        // mRNA = "ACGTACGTTTAACCGG"; c.6 -> mRNA offset 5 = 'C'.
        let v = parse("NM_FWD.1:c.6C>A").unwrap();
        let allele = hgvs_to_transcript_allele_readonly(&v, &genome, &tx_store)
            .unwrap()
            .value;
        assert_eq!(allele_span(&allele), (5, 6));
        assert_eq!(allele_alt(&allele), "A");
        let expected_acc = derived_mrna_digest(&genome, &tx_store, "NM_FWD.1");
        assert_eq!(allele.location.sequence_reference.refget_accession, expected_acc);

        let id = hgvs_str_to_transcript_vrs_id_readonly("NM_FWD.1:c.6C>A", &genome, &tx_store, VrsVersion::V2_0)
            .unwrap()
            .value;
        assert!(id.starts_with("ga4gh:VA."));
        assert_eq!(id.len(), 9 + 32);
    }

    // 2. Reverse-strand c. SNV — key strand-orientation test (no double revcomp).
    #[test]
    fn reverse_c_snv() {
        let (genome, tx_store, _) = reverse_fixture();
        // mRNA = "TTAAACGT"; c.3 -> mRNA offset 2 = 'A'.
        let v = parse("NM_REV.1:c.3A>G").unwrap();
        let allele = hgvs_to_transcript_allele_readonly(&v, &genome, &tx_store)
            .unwrap()
            .value;
        assert_eq!(allele_span(&allele), (2, 3));
        assert_eq!(allele_alt(&allele), "G");
        let id = hgvs_str_to_transcript_vrs_id_readonly("NM_REV.1:c.3A>G", &genome, &tx_store, VrsVersion::V2_0)
            .unwrap()
            .value;
        assert!(id.starts_with("ga4gh:VA."));
    }

    // 3. n. SNV (non-coding transcript).
    #[test]
    fn noncoding_n_snv() {
        let (genome, tx_store, _) = forward_fixture(false);
        // mRNA = "ACGTACGTTTAACCGG"; n.6 -> offset 5 = 'C'.
        let v = parse("NM_FWD.1:n.6C>A").unwrap();
        let allele = hgvs_to_transcript_allele_readonly(&v, &genome, &tx_store)
            .unwrap()
            .value;
        assert_eq!(allele_span(&allele), (5, 6));
        assert_eq!(allele_alt(&allele), "A");
    }

    // 4. Indels: a del and an ins.
    #[test]
    fn indel_del_and_ins() {
        let (genome, tx_store, _) = forward_fixture(true);
        // mRNA = "ACGTACGTTTAACCGG"; c.5_6 -> offsets [4,6) = "AC".
        let v = parse("NM_FWD.1:c.5_6del").unwrap();
        let allele = hgvs_to_transcript_allele_readonly(&v, &genome, &tx_store)
            .unwrap()
            .value;
        assert_eq!(allele_span(&allele), (4, 6));
        assert_eq!(allele_alt(&allele), "");
        let del_id = hgvs_str_to_transcript_vrs_id_readonly("NM_FWD.1:c.5_6del", &genome, &tx_store, VrsVersion::V2_0)
            .unwrap()
            .value;
        assert!(del_id.starts_with("ga4gh:VA."));

        // Insertion between transcript bases 5 and 6 (0-based interbase 5).
        let vi = parse("NM_FWD.1:c.5_6insTT").unwrap();
        let allele_i = hgvs_to_transcript_allele_readonly(&vi, &genome, &tx_store)
            .unwrap()
            .value;
        assert_eq!(allele_span(&allele_i), (5, 5));
        assert_eq!(allele_alt(&allele_i), "TT");
        let ins_id =
            hgvs_str_to_transcript_vrs_id_readonly("NM_FWD.1:c.5_6insTT", &genome, &tx_store, VrsVersion::V2_0)
                .unwrap()
                .value;
        assert!(ins_id.starts_with("ga4gh:VA."));
    }

    // 4b. Insertion-range adjacency is enforced on the transcript path.
    #[test]
    fn ins_range_adjacency_transcript() {
        let (genome, tx_store, _) = forward_fixture(true);

        // Malformed: c.1_5ins — flanks are 4 bases apart on the mRNA, not
        // adjacent. The genome path rejects this; the transcript path must too.
        let bad = parse("NM_FWD.1:c.1_5insAT").unwrap();
        let err = hgvs_to_transcript_allele_readonly(&bad, &genome, &tx_store).unwrap_err();
        assert!(
            matches!(err, BridgeError::InconsistentEdit(_)),
            "expected InconsistentEdit for non-adjacent ins range, got {err:?}"
        );

        // Valid exon-junction insertion: c.8 is the last base of exon 1
        // (genomic 11), c.9 the first of exon 2 (genomic 20). They are adjacent
        // on the mRNA (offsets 7 and 8) but 8 bp apart genomically, so a
        // genomic adjacency check would WRONGLY reject this. The transcript
        // path must accept it; insertion sits at interbase 8.
        let junc = parse("NM_FWD.1:c.8_9insGG").unwrap();
        let allele = hgvs_to_transcript_allele_readonly(&junc, &genome, &tx_store)
            .unwrap()
            .value;
        assert_eq!(allele_span(&allele), (8, 8));
        assert_eq!(allele_alt(&allele), "GG");
    }

    // 5. Intronic-position rejection.
    #[test]
    fn intronic_rejection() {
        let (genome, tx_store, _) = forward_fixture(true);
        // c.8 is the last base of exon 1 (genomic 11). c.8+1 is an intronic
        // genomic position (12) that back-projects to no mature-mRNA offset.
        let v = parse("NM_FWD.1:c.8+1A>G").unwrap();
        let err = hgvs_to_transcript_allele_readonly(&v, &genome, &tx_store).unwrap_err();
        assert!(
            matches!(err, BridgeError::OutsideMatureMrna { .. }),
            "expected OutsideMatureMrna, got {err:?}"
        );

        // c.5+1 is not at an exon boundary -> rejected at the provider layer.
        let v2 = parse("NM_FWD.1:c.5+1A>G").unwrap();
        let err2 = hgvs_to_transcript_allele_readonly(&v2, &genome, &tx_store).unwrap_err();
        assert!(
            matches!(err2, BridgeError::Provider(_) | BridgeError::OutsideMatureMrna { .. }),
            "expected Provider or OutsideMatureMrna, got {err2:?}"
        );
    }

    // 6. Ref mismatch.
    #[test]
    fn ref_mismatch() {
        let (genome, tx_store, _) = forward_fixture(true);
        // mRNA offset 5 is 'C', but HGVS claims 'T'.
        let v = parse("NM_FWD.1:c.6T>A").unwrap();
        let err = hgvs_to_transcript_allele_readonly(&v, &genome, &tx_store).unwrap_err();
        assert!(
            matches!(err, BridgeError::RefMismatch { .. }),
            "expected RefMismatch, got {err:?}"
        );
    }

    // 7. Transcript-vs-genome consistency: one stored chromosome yields BOTH a
    //    genome-anchored and a transcript-anchored id for the same c. SNV. The
    //    anchors (refget_accession) differ, but the ref base agrees.
    #[test]
    fn transcript_vs_genome_consistency() {
        let (genome, tx_store, chrom_key) = forward_fixture(true);

        // Genome-anchored id, via the existing genome path. The provider is the
        // tx_store itself; name_to_digest maps the chromosome name->digest.
        let mut name_to_digest = HashMap::new();
        name_to_digest.insert("chr_fwd".to_string(), chrom_key.clone());

        let genome_allele = hgvs_to_allele_readonly(
            &parse("NM_FWD.1:c.6C>A").unwrap(),
            &tx_store,
            &genome,
            &name_to_digest,
        )
        .unwrap()
        .value;
        let genome_id =
            hgvs_str_to_vrs_id_readonly("NM_FWD.1:c.6C>A", &tx_store, &genome, &name_to_digest, VrsVersion::V2_0)
                .unwrap()
                .value;

        let tx_allele = hgvs_to_transcript_allele_readonly(
            &parse("NM_FWD.1:c.6C>A").unwrap(),
            &genome,
            &tx_store,
        )
        .unwrap()
        .value;
        let tx_id = hgvs_str_to_transcript_vrs_id_readonly("NM_FWD.1:c.6C>A", &genome, &tx_store, VrsVersion::V2_0)
            .unwrap()
            .value;

        // Different anchors.
        let genome_acc = genome_allele.location.sequence_reference.refget_accession.clone();
        let tx_acc = tx_allele.location.sequence_reference.refget_accession.clone();
        assert_eq!(genome_acc, format!("SQ.{}", chrom_key));
        assert_eq!(tx_acc, derived_mrna_digest(&genome, &tx_store, "NM_FWD.1"));
        assert_ne!(genome_acc, tx_acc, "anchors must differ");
        assert_ne!(genome_id, tx_id, "ids must differ (different anchor)");

        // Ref-base agreement: genome ref at genomic 9 == transcript ref at
        // mRNA offset 5, both 'C' (mirrors the PoC's assert_eq!).
        let mrna = gtars_refget::mature_mrna(&genome, &tx_store, "NM_FWD.1").unwrap();
        assert_eq!(&mrna[5..6], "C");

        // Both ids are well-formed.
        assert!(genome_id.starts_with("ga4gh:VA."));
        assert!(tx_id.starts_with("ga4gh:VA."));

        // Print the actual ids for the report.
        println!("genome-anchored:     {genome_id}");
        println!("transcript-anchored: {tx_id}");
    }
}
