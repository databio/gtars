//! Reader and encoder for the rgvcf binary variant format (refget-anchored,
//! sites-only).
//!
//! The format is in [`SPEC.md`] next to this crate's `Cargo.toml`. A file
//! holds the positions and alleles of a VCF on the sequences of one refget
//! collection, in compressed pages of 1,024 records. The reader works on any
//! [`ByteSource`], so a file can be read over a network without downloading
//! it: opening reads the end of the file, and a window reads that
//! chromosome's page index once and then only the pages it needs. The encoder
//! (`encode_vcf`) takes a position-sorted VCF.
//!
//! Only format version 2 is read. Version 1 files must be encoded again from
//! their VCF.
//!
//! [`SPEC.md`]: https://github.com/databio/gtars/blob/master/gtars-rgvcf/SPEC.md
//!
//! ```no_run
//! # fn main() -> anyhow::Result<()> {
//! # #[cfg(feature = "mmap")] {
//! use gtars_rgvcf::{Record, RgvcfReader};
//!
//! let reader = RgvcfReader::open("foo.rgvcf")?;
//! let chr1 = reader.chrom_index("chr1").expect("chr1 is in the file");
//! // Positions are 1-based; the end is not included.
//! let window = reader.read_window(chr1, 1_000_000, 1_010_000)?;
//! for site in window.sites() {
//!     for record in site.records {
//!         match record {
//!             Record::Snv { pos, alt } => { let _ = (pos, alt); }
//!             Record::Complex { pos, ref_, alt } => { let _ = (pos, ref_, alt); }
//!         }
//!     }
//! }
//! # }
//! # Ok(())
//! # }
//! ```
//!
//! # Features
//!
//! - `mmap` (default): `RgvcfReader::open(path)` on a memory map.
//! - `encode` (default): the VCF encoder.

mod bytes;
mod frame;
mod reader;
mod record;
mod source;
#[cfg(feature = "encode")]
mod writer;

pub use reader::{ChromEntry, ChromIndex, Page, RgvcfReader};
pub use record::{Record, Records, Site, Sites, Window};
pub use source::ByteSource;
#[cfg(feature = "encode")]
pub use writer::{
    EncodeOptions, EncodeStats, contig_length, encode_vcf, encode_vcf_from_reader, resolve_chrom,
};

pub const MAGIC_HEADER: &[u8; 4] = b"RGVC";
pub const MAGIC_FOOTER: &[u8; 4] = b"CFGR";
pub const VERSION: u8 = 2;
pub const DIGEST_LEN: usize = 32;
/// Records in every page but a chromosome's last, which may have fewer.
pub const PAGE_RECORDS: usize = 1024;

/// Magic and version.
const HEADER: [u8; 5] = [b'R', b'G', b'V', b'C', VERSION];
/// Directory offset and length, version, magic.
const FOOTER_LEN: u64 = 8 + 4 + 1 + 4;
/// Allele code of a record whose REF and ALT are in the text column. The
/// smaller codes are SNVs.
const TEXT: u8 = 4;
