//! Reader and encoder for the rgvcf binary variant format (refget-anchored,
//! sites-only).
//!
//! See `rgvcf/SPEC.md` for the on-disk format. This crate exposes a
//! read-only mmap-based parser with per-chromosome iteration and
//! sidecar lookup for non-SNV / multi-allelic sites, and a streaming
//! encoder from a position-sorted VCF ([`encode_vcf`]).
//!
//! Sidecar entry layout (SPEC section 8.2), all integers little-endian:
//! `chrom_index: u16`, `pos: u64`, `ref_len: u16`, REF bytes,
//! `num_alts: u16`, then per ALT `alt_len: u16` and the ALT bytes.
//! `num_alts` was one byte in files written before December 2026; those
//! files are not readable and must be re-encoded.
//!
//! Typical use:
//! ```no_run
//! use gtars_rgvcf::{RgvcfReader, Record};
//! let reader = RgvcfReader::open("foo.rgvcf").unwrap();
//! assert_eq!(reader.collection_digest().len(), 32);
//! for chrom in reader.chromosomes() {
//!     for rec in reader.iter_chrom(&chrom.name).unwrap() {
//!         let rec = rec.unwrap();
//!         match rec {
//!             Record::Snv { pos, alt, .. } => { let _ = (pos, alt); }
//!             Record::Complex { pos, ref_, alts, .. } => {
//!                 let _ = (pos, ref_, alts);
//!             }
//!         }
//!     }
//! }
//! ```

mod reader;
mod writer;

pub use reader::{ChromEntry, Record, RgvcfReader, RgvcfRecordIter};
pub use writer::{EncodeStats, encode_vcf, encode_vcf_from_reader};

pub const MAGIC_HEADER: &[u8; 4] = b"RGVC";
pub const MAGIC_FOOTER: &[u8; 4] = b"CFGR";
pub const VERSION: u8 = 1;
pub const DIGEST_LEN: usize = 32;
