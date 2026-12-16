//! VRS data models for digest computation.
//!
//! Minimal structs representing GA4GH VRS objects — just enough
//! for canonical JSON serialization and digest computation.

/// The VRS version whose rules a computed identifier follows.
///
/// Every major version, and VRS 1.2, changed the hashed text, so identifiers
/// differ between them for every allele. VRS 2.0 and 2.1 differ only for some
/// insertions into repeats, whose `repeatSubunitLength` is the longest repeat
/// unit that fits in VRS 2.0 and the shortest in VRS 2.1. Inserting `AA` into a
/// run of `A`s has unit 2 in VRS 2.0 and unit 1 in VRS 2.1.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum VrsVersion {
    /// VRS 1.0 and 1.1, which give the same identifiers.
    V1_0,
    /// VRS 1.2 and 1.3, which give the same identifiers. Used by gnomAD v4.1.
    V1_3,
    /// Used by gnomAD v4.1.1 and by vrs-python 2.0 to 2.3.
    #[default]
    V2_0,
    V2_1,
}

impl std::str::FromStr for VrsVersion {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "1.0" | "1.1" => Ok(Self::V1_0),
            "1.2" | "1.3" => Ok(Self::V1_3),
            "2.0" => Ok(Self::V2_0),
            "2.1" => Ok(Self::V2_1),
            _ => Err(format!(
                "unsupported VRS version {s:?}: use \"1.0\", \"1.1\", \"1.2\", \"1.3\", \"2.0\" or \"2.1\""
            )),
        }
    }
}

/// A reference to a specific sequence identified by its refget accession.
#[derive(Debug, Clone)]
pub struct SequenceReference {
    /// GA4GH refget accession, e.g. "SQ.F-LrL..."
    pub refget_accession: String,
}

/// A location on a sequence defined by start/end coordinates (interbase, 0-based).
#[derive(Debug, Clone)]
pub struct SequenceLocation {
    pub sequence_reference: SequenceReference,
    pub start: u64,
    pub end: u64,
}

/// The state (alternate allele) of a VRS Allele.
#[derive(Debug, Clone)]
pub enum AlleleState {
    /// A literal sequence expression (SNV, indel, MNV).
    LiteralSequenceExpression { sequence: String },
    /// A reference-length expression: a sequence that can be derived from the
    /// reference (deletions, repeat insertions, reference alleles).
    ReferenceLengthExpression {
        length: u64,
        repeat_subunit_length: u64,
        sequence: Option<String>,
    },
}

/// A VRS Allele: a specific sequence state at a specific genomic location.
#[derive(Debug, Clone)]
pub struct Allele {
    pub location: SequenceLocation,
    pub state: AlleleState,
}
