//! The reader. The file layout is in SPEC.md.

use std::ops::Range;
use std::sync::OnceLock;

use anyhow::{Context, Result, ensure};
use zstd::zstd_safe::DCtx;

use crate::bytes::Cursor;
use crate::frame::unframe;
use crate::record::{PageDecoder, Record, Records, Window};
use crate::source::{ByteSource, Tailed};
use crate::{DIGEST_LEN, FOOTER_LEN, HEADER, MAGIC_FOOTER, MAGIC_HEADER, PAGE_RECORDS, VERSION};

/// One chromosome of the file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ChromEntry {
    pub name: String,
    /// The sequence's sha512t24u digest (32 characters, no `SQ.` prefix), or
    /// 32 zero bytes when the encoder could not find the chromosome in the
    /// collection: see [`is_resolved`](Self::is_resolved).
    pub seq_digest: String,
    /// Number of records.
    pub variant_count: u64,
    /// Where the pages are in the file.
    pub byte_offset: u64,
    pub byte_len: u64,
}

impl ChromEntry {
    /// Whether `seq_digest` names a sequence of the collection.
    pub fn is_resolved(&self) -> bool {
        self.seq_digest.bytes().any(|b| b != 0)
    }
}

/// A run of consecutive records that is read as a whole.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Page {
    /// Position of the first record. No record of an earlier page is after it.
    pub first_pos: u64,
    pub n_records: u32,
    /// Where the page is in the file.
    pub byte_offset: u64,
    pub byte_len: u64,
}

/// The pages of one chromosome. Enough for a density plot of a wide view: the
/// records of a page lie between its `first_pos` and the next page's.
#[derive(Debug, Clone)]
pub struct ChromIndex {
    pages: Vec<Page>,
    last_pos: u64,
}

impl ChromIndex {
    pub fn pages(&self) -> &[Page] {
        &self.pages
    }

    /// Position of the last record, 0 when there is none.
    pub fn last_pos(&self) -> u64 {
        self.last_pos
    }

    /// The pages that can hold a record with `start <= pos < end`.
    pub fn pages_in(&self, start: u64, end: u64) -> Range<usize> {
        if start >= end || start > self.last_pos {
            return 0..0;
        }
        // The page before the first one that starts at or after `start`:
        // records at one position may be on both sides of a page edge.
        let lo = self.pages.partition_point(|p| p.first_pos < start);
        let hi = self.pages.partition_point(|p| p.first_pos < end);
        lo.saturating_sub(1).min(hi)..hi
    }

    fn parse(payload: &[u8], chrom: &ChromEntry) -> Result<Self> {
        let mut c = Cursor(payload);
        let mut pages = Vec::new();
        let mut pos = 0u64;
        let mut next_pos = |c: &mut Cursor<'_>| {
            pos = pos.checked_add(c.varint()?).context("position overflow")?;
            anyhow::Ok(pos)
        };
        let mut left = chrom.variant_count;
        while left > 0 {
            let n = left.min(PAGE_RECORDS as u64);
            left -= n;
            pages.push(Page {
                first_pos: next_pos(&mut c)?,
                n_records: n as u32,
                byte_offset: 0,
                byte_len: 0,
            });
        }
        let last_pos = next_pos(&mut c)?;
        let mut left = chrom.byte_len;
        for page in &mut pages {
            page.byte_offset = chrom.byte_offset + (chrom.byte_len - left);
            page.byte_len = c.varint()?;
            left = left
                .checked_sub(page.byte_len)
                .context("the pages are longer than the chromosome")?;
        }
        ensure!(left == 0, "the pages are shorter than the chromosome");
        ensure!(
            pages.first().is_none_or(|p| p.first_pos > 0),
            "position 0 is not on the sequence"
        );
        c.done("the page index")?;
        Ok(Self { pages, last_pos })
    }
}

/// Reader of one rgvcf file. Threads can share it by reference.
///
/// Positions are 1-based and ranges leave out their end. Pages, indexes and
/// the chromosome table carry checksums, and every length and offset is
/// checked before it is used: a truncated or damaged file gives an error, not
/// a wrong record.
pub struct RgvcfReader<
    #[cfg(feature = "mmap")] S: ByteSource = memmap2::Mmap,
    #[cfg(not(feature = "mmap"))] S: ByteSource,
> {
    src: Tailed<S>,
    directory: Directory,
    indexes: Vec<OnceLock<ChromIndex>>,
}

#[cfg(feature = "mmap")]
impl RgvcfReader<memmap2::Mmap> {
    /// Memory-map a local file.
    pub fn open<P: AsRef<std::path::Path>>(path: P) -> Result<Self> {
        let path = path.as_ref();
        let file = std::fs::File::open(path).with_context(|| format!("open {path:?}"))?;
        // Safety: as with any memory map, the file must not be changed while
        // it is open.
        let mmap = unsafe { memmap2::Mmap::map(&file) }.with_context(|| format!("map {path:?}"))?;
        Self::from_source(mmap).with_context(|| format!("{path:?}"))
    }
}

impl<S: ByteSource> RgvcfReader<S> {
    /// Read the chromosome table: one read of the end of the file, which
    /// often holds the page indexes too.
    pub fn from_source(src: S) -> Result<Self> {
        let src = Tailed::open(src).context("read the end of the file")?;
        check_format(&src)?;
        let directory = Directory::read(&src).context("damaged rgvcf file")?;
        Ok(Self {
            indexes: directory.chroms.iter().map(|_| OnceLock::new()).collect(),
            src,
            directory,
        })
    }

    /// Digest of the sequence collection the file belongs to.
    pub fn collection_digest(&self) -> &str {
        &self.directory.collection_digest
    }

    /// Digest of the set of sites, the same for the same sites in any file
    /// (see SPEC.md). `None` when the file has none: a chromosome is not in
    /// the collection, or two chromosomes name the same sequence.
    pub fn identity_digest(&self) -> Option<&str> {
        self.directory.identity_digest.as_deref()
    }

    /// Length of the file in bytes.
    pub fn byte_len(&self) -> u64 {
        self.src.len()
    }

    /// The chromosomes, in file order. Every `chrom_idx` is an index into
    /// this list.
    pub fn chromosomes(&self) -> &[ChromEntry] {
        &self.directory.chroms
    }

    /// Index of the chromosome with this name in the file.
    pub fn chrom_index(&self, name: &str) -> Option<usize> {
        self.chromosomes().iter().position(|c| c.name == name)
    }

    /// The chromosome's page index. Read on first use, then kept.
    pub fn index(&self, chrom_idx: usize) -> Result<&ChromIndex> {
        let slot = self
            .indexes
            .get(chrom_idx)
            .with_context(|| format!("no chromosome {chrom_idx}"))?;
        if let Some(index) = slot.get() {
            return Ok(index);
        }
        let chrom = &self.directory.chroms[chrom_idx];
        let index = read_frame(&self.src, &self.directory.indexes[chrom_idx])
            .and_then(|payload| ChromIndex::parse(&payload, chrom))
            .with_context(|| format!("page index of {}", chrom.name))?;
        Ok(slot.get_or_init(|| index))
    }

    /// The records with `start <= pos < end`. Reads only the pages that reach
    /// into the range, in one read.
    pub fn read_window(&self, chrom_idx: usize, start: u64, end: u64) -> Result<Window> {
        let pages = self.index(chrom_idx)?.pages_in(start, end);
        let mut window = Window::default();
        self.decode(chrom_idx, pages, |records| {
            window.extend(records.cut(&(start..end)));
        })?;
        Ok(window)
    }

    /// The records of whole pages, numbered as in [`index`](Self::index). For
    /// a scan that is split between threads or shows its progress.
    pub fn read_pages(&self, chrom_idx: usize, pages: Range<usize>) -> Result<Window> {
        let mut window = Window::default();
        self.decode(chrom_idx, pages, |records| window.extend(records))?;
        Ok(window)
    }

    /// Call `f` with each record with `start <= pos < end`, in order. Reads
    /// and decodes a part at a time, so it suits a whole chromosome. On an
    /// error, `f` may have been called for the records of earlier pages.
    pub fn for_each_record(
        &self,
        chrom_idx: usize,
        start: u64,
        end: u64,
        mut f: impl FnMut(Record<'_>),
    ) -> Result<()> {
        self.scan(chrom_idx, start..end, |records| records.for_each(&mut f))
    }

    /// Call `f` once with each position in `start..end` that has a record, in
    /// order. For a density plot. On an error, `f` may have been called for
    /// the positions of earlier pages.
    pub fn for_each_pos(
        &self,
        chrom_idx: usize,
        start: u64,
        end: u64,
        mut f: impl FnMut(u64),
    ) -> Result<()> {
        // Positions start at 1, so 0 is never the one before.
        let mut prev = 0;
        self.scan(chrom_idx, start..end, |records| {
            for &pos in records.pos {
                if pos != prev {
                    f(pos);
                    prev = pos;
                }
            }
        })
    }

    /// Call `f` with the records of each page in a position range. One read
    /// for every `PART` pages.
    fn scan(
        &self,
        chrom_idx: usize,
        range: Range<u64>,
        mut f: impl FnMut(Records<'_>),
    ) -> Result<()> {
        const PART: usize = 1024;
        let pages = self.index(chrom_idx)?.pages_in(range.start, range.end);
        for start in pages.clone().step_by(PART) {
            let part = start..pages.end.min(start + PART);
            self.decode(chrom_idx, part, |records| f(records.cut(&range)))?;
        }
        Ok(())
    }

    /// Read `pages`, which are next to each other in the file, in one read,
    /// and call `f` with the records of each.
    fn decode(
        &self,
        chrom_idx: usize,
        pages: Range<usize>,
        mut f: impl FnMut(Records<'_>),
    ) -> Result<()> {
        let index = self.index(chrom_idx)?;
        let name = &self.directory.chroms[chrom_idx].name;
        let wanted = index.pages.get(pages.clone()).with_context(|| {
            let n = index.pages.len();
            format!("pages {pages:?} are outside the {n} pages of {name}")
        })?;
        let (Some(first), Some(last)) = (wanted.first(), wanted.last()) else {
            return Ok(());
        };
        let len = last.byte_offset + last.byte_len - first.byte_offset;
        let bytes = self
            .src
            .read(first.byte_offset, len)
            .with_context(|| format!("read pages {pages:?} of {name}"))?;

        let mut rest = &bytes[..];
        let mut decoder = PageDecoder::default();
        for i in pages {
            let page = &index.pages[i];
            let (frame, after) = rest.split_at(page.byte_len as usize);
            rest = after;
            let records = decoder
                .decode(frame, page.n_records as usize)
                .with_context(|| format!("page {i} of {name}"))?;
            // The page must be the one the index describes.
            let last = records.pos[records.pos.len() - 1];
            let next = index.pages.get(i + 1);
            ensure!(
                records.pos[0] == page.first_pos
                    && next.map_or(last == index.last_pos, |next| last <= next.first_pos),
                "page {i} of {name} does not match the page index"
            );
            f(records);
        }
        Ok(())
    }
}

/// Tell apart what the end of the file can look like. The header is read only
/// when the footer is not this version's, to say what the file is.
fn check_format<S: ByteSource>(src: &Tailed<S>) -> Result<()> {
    let min = HEADER.len() as u64 + FOOTER_LEN;
    ensure!(src.len() >= min, "not an rgvcf file: it is too short");
    let footer = src.read(src.len() - FOOTER_LEN, FOOTER_LEN)?;
    let mut ours = [VERSION; 5];
    ours[1..].copy_from_slice(MAGIC_FOOTER);
    if footer.ends_with(&ours) {
        // Costs no read when the file is small enough to be in memory.
        ensure!(
            !src.in_tail(0) || *src.read(0, HEADER.len() as u64)? == HEADER,
            "damaged rgvcf file: the header and the footer disagree"
        );
        return Ok(());
    }
    let head = src.read(0, HEADER.len() as u64)?;
    ensure!(head.starts_with(MAGIC_HEADER), "not an rgvcf file");
    ensure!(
        head[4] != 1,
        "this is an rgvcf version 1 file, which this version of gtars cannot read; encode the \
         VCF again to make a version {VERSION} file"
    );
    ensure!(
        head[4] == VERSION,
        "rgvcf version {} is not supported (this reader reads version {VERSION})",
        head[4]
    );
    anyhow::bail!("the rgvcf file is cut short: it has no footer")
}

/// The digests and the chromosome table.
struct Directory {
    collection_digest: String,
    identity_digest: Option<String>,
    chroms: Vec<ChromEntry>,
    /// Where each chromosome's page index is in the file.
    indexes: Vec<Range<u64>>,
}

impl Directory {
    fn read<S: ByteSource>(src: &Tailed<S>) -> Result<Self> {
        let end = src.len() - FOOTER_LEN;
        let footer = src.read(end, FOOTER_LEN)?;
        let mut f = Cursor(&footer);
        let start = f.u64()?;
        let len = f.u32()? as u64;
        ensure!(
            start.checked_add(len) == Some(end),
            "the directory does not end at the footer"
        );
        let payload = read_frame(src, &(start..end))?;
        let mut c = Cursor(&payload);
        let collection_digest = c.string(DIGEST_LEN)?;
        let identity_digest = c.string(DIGEST_LEN)?;
        let has_identity = identity_digest.bytes().any(|b| b != 0);

        // Pages, then indexes, fill the file from the header to the directory
        // in table order, so their lengths give every offset.
        let mut at = HEADER.len() as u64;
        let mut after = |len: u64| {
            let start = at;
            at = at.checked_add(len).context("lengths overflow")?;
            anyhow::Ok(start..at)
        };
        let mut chroms = Vec::new();
        let mut index_lens = Vec::new();
        for _ in 0..c.u32()? {
            let name_len = c.u8()? as usize;
            let name = c.string(name_len)?;
            let seq_digest = c.string(DIGEST_LEN)?;
            let variant_count = c.u64()?;
            let byte_len = c.u64()?;
            index_lens.push(c.u64()?);
            chroms.push(ChromEntry {
                name,
                seq_digest,
                variant_count,
                byte_offset: after(byte_len)?.start,
                byte_len,
            });
        }
        c.done("the chromosome table")?;
        let indexes = index_lens.into_iter().map(after).collect::<Result<_>>()?;
        ensure!(
            at == start,
            "the chromosome table does not add up to the file"
        );
        Ok(Self {
            collection_digest,
            identity_digest: has_identity.then_some(identity_digest),
            chroms,
            indexes,
        })
    }
}

fn read_frame<S: ByteSource>(src: &Tailed<S>, range: &Range<u64>) -> Result<Vec<u8>> {
    let mut payload = Vec::new();
    let frame = src.read(range.start, range.end - range.start)?;
    unframe(&mut DCtx::create(), &frame, &mut payload)?;
    Ok(payload)
}
