//! What the reader gives back, and how a page is decoded into it.

use std::ops::Range;

use anyhow::{Context, Result, bail, ensure};
use smallvec::SmallVec;
use zstd::zstd_safe::DCtx;

use crate::TEXT;
use crate::bytes::Cursor;
use crate::frame::unframe;

/// One allele pair at one position (1-based).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Record<'a> {
    /// A substitution of one base. The file does not store REF: it is the
    /// genome's base at `pos` (in the sequence `ChromEntry::seq_digest`).
    Snv { pos: u64, alt: u8 },
    /// Anything else, with both alleles as the VCF wrote them.
    Complex {
        pos: u64,
        ref_: &'a [u8],
        alt: &'a [u8],
    },
}

impl Record<'_> {
    #[inline]
    pub fn pos(&self) -> u64 {
        match self {
            Record::Snv { pos, .. } | Record::Complex { pos, .. } => *pos,
        }
    }
}

/// All the records at one position.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site<'a> {
    pub pos: u64,
    pub records: SmallVec<[Record<'a>; 2]>,
}

/// The records of one position range, read and checked.
#[derive(Debug, Clone, Default)]
pub struct Window {
    pos: Vec<u64>,
    codes: Vec<u8>,
    lens: Vec<(u32, u32)>,
    text: Vec<u8>,
}

impl Window {
    /// The records by position, then REF, then ALT.
    pub fn records(&self) -> Records<'_> {
        Records {
            pos: &self.pos,
            codes: &self.codes,
            lens: &self.lens,
            text: &self.text,
        }
    }

    /// The same records, one item per position.
    pub fn sites(&self) -> Sites<'_> {
        Sites(self.records())
    }

    pub(crate) fn extend(&mut self, records: Records<'_>) {
        self.pos.extend_from_slice(records.pos);
        self.codes.extend_from_slice(records.codes);
        self.lens.extend_from_slice(records.lens);
        self.text.extend_from_slice(records.text);
    }
}

/// Iterator over the records of a [`Window`].
#[derive(Debug, Clone, Copy)]
pub struct Records<'a> {
    pub(crate) pos: &'a [u64],
    codes: &'a [u8],
    /// For each record with code [`TEXT`], the lengths of REF and ALT, and
    /// its `REF\tALT\n` line.
    lens: &'a [(u32, u32)],
    text: &'a [u8],
}

impl<'a> Iterator for Records<'a> {
    type Item = Record<'a>;

    #[inline]
    fn next(&mut self) -> Option<Record<'a>> {
        let (&pos, rest) = self.pos.split_first()?;
        self.pos = rest;
        let (&code, rest) = self.codes.split_first()?;
        self.codes = rest;
        if let Some(&alt) = b"ACGT".get(code as usize) {
            return Some(Record::Snv { pos, alt });
        }
        let (&lens, rest) = self.lens.split_first()?;
        self.lens = rest;
        let (line, rest) = self.text.split_at(line_len(lens));
        self.text = rest;
        let (ref_, alt) = line[..line.len() - 1].split_at(lens.0 as usize);
        let alt = &alt[1..];
        Some(Record::Complex { pos, ref_, alt })
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.pos.len(), Some(self.pos.len()))
    }
}

impl ExactSizeIterator for Records<'_> {}

impl Records<'_> {
    /// Only the records with a position in `range`.
    pub(crate) fn cut(mut self, range: &Range<u64>) -> Self {
        let a = self.pos.partition_point(|&p| p < range.start);
        let b = self.pos.partition_point(|&p| p < range.end).max(a);
        let lines = |codes: &[u8]| codes.iter().filter(|&&c| c == TEXT).count();
        let skip = lines(&self.codes[..a]);
        let keep = lines(&self.codes[a..b]);
        let bytes = |lens: &[(u32, u32)]| lens.iter().map(|&l| line_len(l)).sum::<usize>();
        self.text = &self.text[bytes(&self.lens[..skip])..];
        self.lens = &self.lens[skip..skip + keep];
        self.text = &self.text[..bytes(self.lens)];
        self.pos = &self.pos[a..b];
        self.codes = &self.codes[a..b];
        self
    }
}

/// `REF\tALT\n`
fn line_len((ref_len, alt_len): (u32, u32)) -> usize {
    ref_len as usize + alt_len as usize + 2
}

/// Iterator over the positions of a [`Window`].
#[derive(Debug, Clone, Copy)]
pub struct Sites<'a>(Records<'a>);

impl<'a> Iterator for Sites<'a> {
    type Item = Site<'a>;
    fn next(&mut self) -> Option<Site<'a>> {
        let &pos = self.0.pos.first()?;
        let mut records = SmallVec::new();
        while self.0.pos.first() == Some(&pos) {
            records.extend(self.0.next());
        }
        Some(Site { pos, records })
    }
}

/// Decodes one page at a time into buffers it keeps.
#[derive(Default)]
pub(crate) struct PageDecoder {
    dctx: DCtx<'static>,
    payload: Vec<u8>,
    pos: Vec<u64>,
    lens: Vec<(u32, u32)>,
}

impl PageDecoder {
    /// The `n` records of a page. Checks all of it, so that the records can
    /// be read without errors.
    pub(crate) fn decode(&mut self, frame: &[u8], n: usize) -> Result<Records<'_>> {
        unframe(&mut self.dctx, frame, &mut self.payload)?;
        let mut c = Cursor(&self.payload);
        self.pos.clear();
        let mut pos = 0u64;
        for _ in 0..n {
            pos = pos.checked_add(c.varint()?).context("position overflow")?;
            self.pos.push(pos);
        }
        let codes = c.take(n)?;
        let text = c.0;
        self.lens.clear();
        for &code in codes {
            if code < TEXT {
                continue;
            }
            ensure!(code == TEXT, "unknown allele code {code}");
            self.lens
                .push((field(&mut c, b'\t')?, field(&mut c, b'\n')?));
        }
        c.done("the last record")?;
        Ok(Records {
            pos: &self.pos,
            codes,
            lens: &self.lens,
            text,
        })
    }
}

/// Length of the allele that ends with `end`, which the cursor moves over.
fn field(c: &mut Cursor<'_>, end: u8) -> Result<u32> {
    let len = c.0.iter().position(|&b| b == b'\t' || b == b'\n');
    match len {
        Some(len) if len > 0 && c.0[len] == end => {
            c.take(len + 1)?;
            Ok(u32::try_from(len)?)
        }
        _ => bail!("a text record is not REF, tab, ALT, newline"),
    }
}
