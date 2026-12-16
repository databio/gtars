//! VRS digest computation.
//!
//! Computes GA4GH VRS digests by canonical JSON serialization + SHA-512/24u.
//!
//! The "fast" path (`DigestWriter`) writes canonical JSON directly into a
//! reusable buffer without serde_json::Value allocation, and uses a
//! stack-allocated SHA-512 hasher. For the VRS VCF hot loop.
//!
//! The generic path (`allele_identifier`) uses serde_json for correctness
//! reference and tests.

use std::io::Write;

use sha2::{Digest, Sha512};

use crate::models::{Allele, AlleleState, SequenceLocation, VrsVersion};
use crate::normalize::NormalizedAllele;

/// Reusable digest writer that avoids per-call allocations.
///
/// Holds a scratch buffer for canonical JSON bytes and computes SHA-512/24u
/// digests without heap allocation (hasher is stack-allocated, buffer is reused).
///
/// Identifiers of normalized alleles follow the [`VrsVersion`] the writer was
/// made with; the default is VRS 2.0.
pub struct DigestWriter {
    buf: Vec<u8>,
    version: VrsVersion,
}

impl Default for DigestWriter {
    fn default() -> Self {
        Self::new(VrsVersion::default())
    }
}

impl DigestWriter {
    pub fn new(version: VrsVersion) -> Self {
        Self {
            buf: Vec::with_capacity(512),
            version,
        }
    }

    /// Compute `ga4gh:VA.<digest>` for a normalized allele.
    ///
    /// In VRS 2.x, hashes a `ReferenceLengthExpression` if the allele is derived
    /// from the reference and a `LiteralSequenceExpression` otherwise. VRS 1.x
    /// always hashes the literal sequence. Fails only if a literal allele is not
    /// valid UTF-8.
    pub fn normalized_allele_identifier(
        &mut self,
        refget_accession: &str,
        norm: &NormalizedAllele,
    ) -> Result<String, std::str::Utf8Error> {
        let Some(unit) = norm.repeat_subunit_length(self.version) else {
            let sequence = std::str::from_utf8(&norm.allele)?;
            return Ok(self.allele_identifier_literal(
                refget_accession,
                norm.start,
                norm.end,
                sequence,
            ));
        };
        // Canonical JSON: {"location":"<sl_digest>","state":{"length":N,"repeatSubunitLength":N,"type":"ReferenceLengthExpression"},"type":"Allele"}
        self.begin_allele(refget_accession, norm.start, norm.end);
        self.buf.extend_from_slice(b"\"length\":");
        self.buf
            .extend_from_slice(itoa::Buffer::new().format(norm.allele.len()).as_bytes());
        self.buf.extend_from_slice(b",\"repeatSubunitLength\":");
        self.buf
            .extend_from_slice(itoa::Buffer::new().format(unit).as_bytes());
        self.buf
            .extend_from_slice(b",\"type\":\"ReferenceLengthExpression\"},\"type\":\"Allele\"}");
        Ok(self.finish_allele())
    }

    /// Compute `ga4gh:VA.<digest>` for a VRS Allele with a LiteralSequenceExpression state
    /// (named `SequenceState` in VRS 1.0).
    ///
    /// In VRS 2.x, normalized deletions, repeat insertions, and reference alleles
    /// do not have this state: use [`normalized_allele_identifier`](Self::normalized_allele_identifier)
    /// for the output of `normalize`.
    ///
    /// This is the hot-path version that writes canonical JSON directly into a
    /// reusable buffer.
    ///
    /// # JSON escaping
    ///
    /// This method writes `refget_accession` and `sequence` as raw bytes without
    /// JSON escaping. This is safe by construction: `refget_accession` is always
    /// a GA4GH refget digest (`SQ.` + base64url characters `[A-Za-z0-9_-]`), and
    /// `sequence` is always uppercase nucleotide characters (`[ACGTN]`). Neither
    /// alphabet contains JSON-special characters (`"`, `\`, control chars).
    /// The `test_fast_path_matches_generic` test verifies equivalence with the
    /// serde_json path.
    pub fn allele_identifier_literal(
        &mut self,
        refget_accession: &str,
        start: u64,
        end: u64,
        sequence: &str,
    ) -> String {
        // Canonical JSON: {"location":"<sl_digest>","state":{"sequence":"...","type":"LiteralSequenceExpression"},"type":"Allele"}
        self.begin_allele(refget_accession, start, end);
        self.buf.extend_from_slice(b"\"sequence\":\"");
        self.buf.extend_from_slice(sequence.as_bytes());
        self.buf.extend_from_slice(match self.version {
            VrsVersion::V1_0 => b"\",\"type\":\"SequenceState\"},\"type\":\"Allele\"}",
            _ => b"\",\"type\":\"LiteralSequenceExpression\"},\"type\":\"Allele\"}".as_slice(),
        });
        self.finish_allele()
    }

    /// Hash the location, then start the Allele JSON in the buffer up to and
    /// including the `{` that opens its state.
    fn begin_allele(&mut self, refget_accession: &str, start: u64, end: u64) {
        self.write_location(refget_accession, start, end);
        let sl_digest = sha512t24u_inline(&self.buf);

        self.buf.clear();
        self.buf.extend_from_slice(b"{\"location\":\"");
        self.buf.extend_from_slice(sl_digest.as_bytes());
        self.buf.extend_from_slice(b"\",\"state\":{");
    }

    /// Fill the buffer with the canonical JSON of a SequenceLocation. VRS 1.x
    /// names the sequence by its digest alone, without the `SQ.` prefix.
    fn write_location(&mut self, refget_accession: &str, start: u64, end: u64) {
        let digest = refget_accession.strip_prefix("SQ.").unwrap_or(refget_accession);
        self.buf.clear();
        match self.version {
            VrsVersion::V1_0 => write!(
                self.buf,
                r#"{{"interval":{{"end":{end},"start":{start},"type":"SimpleInterval"}},"sequence_id":"{digest}","type":"SequenceLocation"}}"#
            )
            .expect("writing to a Vec cannot fail"),
            VrsVersion::V1_3 => write!(
                self.buf,
                r#"{{"interval":{{"end":{{"type":"Number","value":{end}}},"start":{{"type":"Number","value":{start}}},"type":"SequenceInterval"}},"sequence_id":"{digest}","type":"SequenceLocation"}}"#
            )
            .expect("writing to a Vec cannot fail"),
            VrsVersion::V2_0 | VrsVersion::V2_1 => {
                self.write_location_v2(refget_accession, start, end)
            }
        }
    }

    fn write_location_v2(&mut self, refget_accession: &str, start: u64, end: u64) {
        // Canonical JSON (keys sorted): {"end":N,"sequenceReference":{"refgetAccession":"...","type":"SequenceReference"},"start":N,"type":"SequenceLocation"}
        self.buf.extend_from_slice(b"{\"end\":");
        self.buf
            .extend_from_slice(itoa::Buffer::new().format(end).as_bytes());
        self.buf.extend_from_slice(b",\"sequenceReference\":{\"refgetAccession\":\"");
        self.buf.extend_from_slice(refget_accession.as_bytes());
        self.buf.extend_from_slice(b"\",\"type\":\"SequenceReference\"},\"start\":");
        self.buf
            .extend_from_slice(itoa::Buffer::new().format(start).as_bytes());
        self.buf.extend_from_slice(b",\"type\":\"SequenceLocation\"}");
    }

    /// Hash the finished Allele JSON in the buffer into its identifier.
    fn finish_allele(&self) -> String {
        format!("ga4gh:VA.{}", sha512t24u_inline(&self.buf))
    }
}

/// SHA-512 truncated to 24 bytes, base64url-encoded. Stack-allocated hasher.
#[inline]
fn sha512t24u_inline(data: &[u8]) -> String {
    let mut hasher = Sha512::new();
    hasher.update(data);
    let hash = hasher.finalize();
    base64_url::encode(&hash[..24])
}

// === Generic path (used by tests and non-hot-path callers) ===

use gtars_refget::digest::algorithms::{canonicalize_json, sha512t24u};
use serde_json::json;

/// Compute the GA4GH digest for a SequenceLocation.
pub fn sequence_location_digest(loc: &SequenceLocation) -> String {
    let json_val = json!({
        "end": loc.end,
        "sequenceReference": {
            "refgetAccession": loc.sequence_reference.refget_accession,
            "type": "SequenceReference"
        },
        "start": loc.start,
        "type": "SequenceLocation"
    });
    sha512t24u(canonicalize_json(&json_val).as_bytes())
}

/// Compute the GA4GH digest for an Allele.
pub fn allele_digest(allele: &Allele) -> String {
    let sl_digest = sequence_location_digest(&allele.location);
    let state_json = match &allele.state {
        AlleleState::LiteralSequenceExpression { sequence } => json!({
            "sequence": sequence,
            "type": "LiteralSequenceExpression"
        }),
        AlleleState::ReferenceLengthExpression {
            length,
            repeat_subunit_length,
            ..
        } => {
            // ga4gh.inherent for RLE is ["length", "repeatSubunitLength", "type"]
            // sequence is NOT an inherent property and must be excluded from digest
            json!({
                "length": length,
                "repeatSubunitLength": repeat_subunit_length,
                "type": "ReferenceLengthExpression"
            })
        }
    };
    let json_val = json!({
        "location": sl_digest,
        "state": state_json,
        "type": "Allele"
    });
    sha512t24u(canonicalize_json(&json_val).as_bytes())
}

/// Compute the full GA4GH VRS 2.x identifier for an Allele.
pub fn allele_identifier(allele: &Allele) -> String {
    format!("ga4gh:VA.{}", allele_digest(allele))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::{SequenceLocation, SequenceReference};

    #[test]
    fn test_sequence_location_digest_deterministic() {
        let loc = SequenceLocation {
            sequence_reference: SequenceReference {
                refget_accession: "SQ.F-LrLnMKIjgbR1HECnsl_VGjXfs3QHDE".to_string(),
            },
            start: 55181319,
            end: 55181320,
        };
        let d1 = sequence_location_digest(&loc);
        let d2 = sequence_location_digest(&loc);
        assert_eq!(d1, d2);
        assert_eq!(d1.len(), 32);
    }

    #[test]
    fn test_allele_identifier_format() {
        let allele = Allele {
            location: SequenceLocation {
                sequence_reference: SequenceReference {
                    refget_accession: "SQ.F-LrLnMKIjgbR1HECnsl_VGjXfs3QHDE".to_string(),
                },
                start: 55181319,
                end: 55181320,
            },
            state: AlleleState::LiteralSequenceExpression {
                sequence: "T".to_string(),
            },
        };
        let id = allele_identifier(&allele);
        assert!(id.starts_with("ga4gh:VA."));
        assert_eq!(id.len(), 9 + 32);
    }

    /// Verify the fast path produces identical results to the generic path.
    #[test]
    fn test_fast_path_matches_generic() {
        let allele = Allele {
            location: SequenceLocation {
                sequence_reference: SequenceReference {
                    refget_accession: "SQ.F-LrLnMKIjgbR1HECnsl_VGjXfs3QHDE".to_string(),
                },
                start: 55181319,
                end: 55181320,
            },
            state: AlleleState::LiteralSequenceExpression {
                sequence: "T".to_string(),
            },
        };

        let generic = allele_identifier(&allele);

        let mut writer = DigestWriter::default();
        let fast = writer.allele_identifier_literal(
            "SQ.F-LrLnMKIjgbR1HECnsl_VGjXfs3QHDE",
            55181319,
            55181320,
            "T",
        );

        assert_eq!(generic, fast);
    }
}
