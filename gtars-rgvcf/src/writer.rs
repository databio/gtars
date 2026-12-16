//! The encoder: reads a position-sorted VCF once, and only CHROM, POS, REF and
//! ALT of each line.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::Path;

use anyhow::{Context, Result, anyhow, bail, ensure};
use flate2::read::MultiGzDecoder;
use sha2::{Digest, Sha512};
use smallvec::SmallVec;

use crate::bytes::put_varint;
use crate::frame::Compressor;
use crate::record::{PageDecoder, Record};
use crate::{DIGEST_LEN, HEADER, MAGIC_FOOTER, PAGE_RECORDS, TEXT, VERSION};

/// Stands in for the digest of a chromosome that is not in the collection.
const UNRESOLVED: [u8; DIGEST_LEN] = [0; DIGEST_LEN];

/// How hard the encoder works. Neither option changes the records, and the
/// number of threads does not change the file at all.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EncodeOptions {
    /// zstd level, 1 to 22. A lower one is faster and makes a larger file.
    pub level: i32,
    /// Threads that compress pages. Reading the VCF takes one thread.
    pub threads: usize,
}

impl Default for EncodeOptions {
    /// Level 19, on every CPU.
    fn default() -> Self {
        Self {
            level: 19,
            threads: std::thread::available_parallelism().map_or(1, |n| n.get()),
        }
    }
}

/// What the encoder read and wrote.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct EncodeStats {
    /// VCF data lines, and the allele pairs on them.
    pub n_records_in: u64,
    pub n_alleles_in: u64,
    /// Records written as one code, and records with their alleles as text.
    pub n_snv: u64,
    pub n_complex: u64,
    /// Allele pairs left out because the same pair was already at that
    /// position.
    pub n_duplicates: u64,
    /// VCF lines on the chromosomes in `unresolved`.
    pub n_chrom_unresolved: u64,
    pub n_chroms: usize,
    pub bytes_positions: u64,
    pub bytes_alleles: u64,
    pub bytes_complex: u64,
    /// Page indexes, chromosome table, header and footer.
    pub bytes_index: u64,
    pub bytes_total: u64,
    /// The VCF's chromosomes that are not in the collection. They are in the
    /// file, with REF stored for every record, but without a sequence digest.
    pub unresolved: Vec<String>,
    /// See [`RgvcfReader::identity_digest`](crate::RgvcfReader::identity_digest).
    pub identity_digest: Option<String>,
}

impl EncodeStats {
    /// Every counter as a `(name, value)` pair, in declaration order.
    pub fn fields(&self) -> [(&'static str, u64); 12] {
        [
            ("n_records_in", self.n_records_in),
            ("n_alleles_in", self.n_alleles_in),
            ("n_snv", self.n_snv),
            ("n_complex", self.n_complex),
            ("n_duplicates", self.n_duplicates),
            ("n_chrom_unresolved", self.n_chrom_unresolved),
            ("n_chroms", self.n_chroms as u64),
            ("bytes_positions", self.bytes_positions),
            ("bytes_alleles", self.bytes_alleles),
            ("bytes_complex", self.bytes_complex),
            ("bytes_index", self.bytes_index),
            ("bytes_total", self.bytes_total),
        ]
    }
}

/// Encode a position-sorted VCF (plain, gzip or BGZF) to rgvcf.
///
/// `name_to_digest` maps the genome's chromosome names to 32-character
/// sha512t24u digests (an `SQ.` prefix is allowed); [`resolve_chrom`] finds a
/// VCF's chromosomes in it. Each chromosome must be contiguous in the VCF. An
/// allele pair that the VCF repeats at one position is written once and
/// counted in [`EncodeStats::n_duplicates`].
///
/// SNVs are stored without REF, and the encoder does not see the genome: it
/// trusts that the VCF's REF is what the named sequence reads.
pub fn encode_vcf(
    vcf_path: &Path,
    collection_digest: &str,
    name_to_digest: &HashMap<String, String>,
    out_path: &Path,
    options: &EncodeOptions,
) -> Result<EncodeStats> {
    let reader = open_vcf(vcf_path)?;
    let out = File::create(out_path).with_context(|| format!("create {out_path:?}"))?;
    let out = BufWriter::with_capacity(1 << 20, out);
    encode_vcf_from_reader(reader, collection_digest, name_to_digest, out, options)
        .with_context(|| format!("encode {vcf_path:?}"))
}

/// Same as [`encode_vcf`], from any reader.
pub fn encode_vcf_from_reader<R: BufRead>(
    mut reader: R,
    collection_digest: &str,
    name_to_digest: &HashMap<String, String>,
    mut out: impl Write,
    options: &EncodeOptions,
) -> Result<EncodeStats> {
    ensure!(
        collection_digest.len() == DIGEST_LEN && collection_digest.is_ascii(),
        "collection digest must be {DIGEST_LEN} ASCII bytes"
    );
    let mut writer = Writer::new(options)?;
    let mut n_records_in = 0;
    let mut n_alleles_in = 0;
    let mut n_chrom_unresolved = 0;

    let mut rows = SiteRows::default();
    let mut seen: HashSet<String> = HashSet::new();
    let mut lengths: HashMap<String, u64> = HashMap::new();
    let mut cur_chrom: Vec<u8> = Vec::new();
    let mut cur_pos = 0;
    let mut resolved = false;
    let mut line: Vec<u8> = Vec::with_capacity(1 << 16);
    let mut line_no = 0u64;

    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        line_no += 1;
        if line[0] == b'#' {
            if let Some((name, n)) = std::str::from_utf8(&line).ok().and_then(contig_length) {
                lengths.insert(name.to_owned(), n);
            }
            continue;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        let [chrom, pos, ref_, alts] = first_fields(&line)
            .with_context(|| format!("VCF line {line_no}: fewer than 5 tab-separated fields"))?;
        let pos = parse_pos(pos).with_context(|| format!("VCF line {line_no}: bad POS"))?;
        ensure!(pos > 0, "VCF line {line_no}: POS 0 is not on the sequence");
        ensure!(is_allele(ref_), "VCF line {line_no}: bad REF");
        n_records_in += 1;
        for alt in alts.split(|&b| b == b',') {
            ensure!(is_allele(alt), "VCF line {line_no}: bad ALT");
            n_alleles_in += 1;
        }

        if seen.is_empty() || chrom != cur_chrom {
            writer.site(cur_pos, &mut rows)?;
            let name = std::str::from_utf8(chrom)
                .with_context(|| format!("VCF line {line_no}: CHROM is not UTF-8"))?;
            if !seen.insert(name.to_owned()) {
                bail!("chromosome {name:?} is not contiguous in the VCF");
            }
            if name.len() > 255 {
                bail!("chromosome name {name:?} is longer than 255 bytes");
            }
            let digest = match resolve_chrom(name, lengths.get(name).copied(), name_to_digest) {
                Some((_, digest)) => digest_bytes(digest)
                    .with_context(|| format!("bad sequence digest for {name:?}"))?,
                None => UNRESOLVED,
            };
            resolved = digest != UNRESOLVED;
            writer.start_chrom(name, digest)?;
            cur_chrom.clear();
            cur_chrom.extend_from_slice(chrom);
        } else if pos != cur_pos {
            if pos < cur_pos {
                let name = String::from_utf8_lossy(chrom);
                bail!("VCF not sorted at {name}:{pos}");
            }
            writer.site(cur_pos, &mut rows)?;
        }
        cur_pos = pos;
        n_chrom_unresolved += !resolved as u64;
        rows.push(ref_, alts);
    }
    writer.site(cur_pos, &mut rows)?;

    let stats = writer.finish(collection_digest, &mut out)?;
    Ok(EncodeStats {
        n_records_in,
        n_alleles_in,
        n_chrom_unresolved,
        ..stats
    })
}

/// The human mitochondrion that GRCh37 calls `MT` and GRCh38 calls `chrM`
/// (NC_012920.1): its digest and length.
const RCRS: (&str, u64) = ("k3grVkjY-hoWcCUojHw6VU6GE3MZ8Sct", 16_569);
/// The older one that UCSC's hg19 calls `chrM` (NC_001807.4).
const HG19_CHRM: (&str, u64) = ("0OuoW5TtYDY1wRpMuLRWJbm53fqreyy5", 16_571);

/// Find a VCF's chromosome among the genome's names: the same name, or the name
/// with `chr` added or removed. Returns the genome's name and its digest.
/// `length` is what the VCF's header gives for it (see [`contig_length`]).
///
/// `MT` and `chrM` are also matched, but only when both sides are known to be
/// the same sequence, because `chrM` names another one in UCSC's hg19 and an
/// SNV's REF is not stored: a wrong match would give wrong bases without a
/// word. So the genome's must be NC_012920.1 by digest, and a VCF that says
/// `chrM` must give its length. A length that contradicts the genome's
/// mitochondrion is never matched, whatever the names.
pub fn resolve_chrom<'a>(
    chrom: &str,
    length: Option<u64>,
    name_to_digest: &'a HashMap<String, String>,
) -> Option<(&'a str, &'a str)> {
    let (bare, other) = match chrom.strip_prefix("chr") {
        Some(bare) => (bare, bare.to_owned()),
        None => (chrom, format!("chr{chrom}")),
    };
    let find = |names: &[&str]| {
        names
            .iter()
            .find_map(|&name| name_to_digest.get_key_value(name))
            .map(|(name, digest)| (name.as_str(), digest.as_str()))
    };
    let raw = |digest: &'a str| digest.strip_prefix("SQ.").unwrap_or(digest);

    let found = find(&[chrom, &other]).or_else(|| {
        let names = match bare {
            "MT" if length.is_none_or(|n| n == RCRS.1) => ["chrM", "M"],
            "M" if length == Some(RCRS.1) => ["MT", "chrMT"],
            _ => return None,
        };
        find(&names).filter(|(_, digest)| raw(digest) == RCRS.0)
    })?;
    let contradicts = |(digest, n)| raw(found.1) == digest && length.is_some_and(|l| l != n);
    (!contradicts(RCRS) && !contradicts(HG19_CHRM)).then_some(found)
}

/// Name and length from a `##contig=<ID=...,length=...>` header line.
pub fn contig_length(line: &str) -> Option<(&str, u64)> {
    let fields = line
        .trim_end()
        .strip_prefix("##contig=<")?
        .strip_suffix('>')?;
    let get = |key: &str| fields.split(',').find_map(|f| f.trim().strip_prefix(key));
    Some((get("ID=")?, get("length=")?.parse().ok()?))
}

fn digest_bytes(digest: &str) -> Result<[u8; DIGEST_LEN]> {
    let digest = digest.strip_prefix("SQ.").unwrap_or(digest);
    digest
        .as_bytes()
        .try_into()
        .map_err(|_| anyhow!("{digest:?} is not {DIGEST_LEN} bytes"))
}

/// Open a VCF, unpacking it if it is gzip or BGZF.
fn open_vcf(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut file = File::open(path).with_context(|| format!("open {path:?}"))?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    file.seek(SeekFrom::Start(0))?;
    let capacity = 1 << 20;
    Ok(if n == 2 && magic == [0x1f, 0x8b] {
        let gz = GzipUntilJunk(MultiGzDecoder::new(file));
        Box::new(BufReader::with_capacity(capacity, gz))
    } else {
        Box::new(BufReader::with_capacity(capacity, file))
    })
}

/// Gzip reader that ends cleanly at the first bytes that are not a gzip
/// member. gnomAD's BGZF files carry such bytes after their last block;
/// `gzip` and `pigz` ignore them, and so does gtars-vrs's VCF reader.
struct GzipUntilJunk<R: Read>(MultiGzDecoder<R>);

impl<R: Read> Read for GzipUntilJunk<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        match self.0.read(buf) {
            Err(e) if e.kind() == std::io::ErrorKind::InvalidInput => Ok(0),
            other => other,
        }
    }
}

/// Split CHROM, POS, REF, ALT off the front of a VCF line without touching
/// the rest of it.
fn first_fields(line: &[u8]) -> Option<[&[u8]; 4]> {
    let mut it = line.splitn(6, |&b| b == b'\t');
    let chrom = it.next()?;
    let pos = it.next()?;
    let _id = it.next()?;
    let ref_ = it.next()?;
    let alt = it.next()?;
    Some([chrom, pos, ref_, alt])
}

fn parse_pos(bytes: &[u8]) -> Option<u64> {
    if bytes.is_empty() || !bytes.iter().all(u8::is_ascii_digit) {
        return None;
    }
    std::str::from_utf8(bytes).ok()?.parse().ok()
}

/// Whether an allele is not empty and all printable ASCII.
fn is_allele(allele: &[u8]) -> bool {
    !allele.is_empty() && allele.iter().all(u8::is_ascii_graphic)
}

/// VCF bases may be in either case. A symbolic or breakend ALT is not only
/// letters, and the names in it are case-sensitive.
fn uppercase_bases(allele: &mut [u8]) {
    if allele.iter().all(u8::is_ascii_alphabetic) {
        allele.make_ascii_uppercase();
    }
}

/// Code of a one-base allele.
fn base_code(allele: &[u8]) -> Option<u8> {
    match allele {
        b"A" => Some(0),
        b"C" => Some(1),
        b"G" => Some(2),
        b"T" => Some(3),
        _ => None,
    }
}

/// The VCF rows at one position. Their bytes live in one arena, so a new row
/// costs no allocation.
#[derive(Default)]
struct SiteRows {
    arena: Vec<u8>,
    /// (REF range, ALT list range) per row, into `arena`.
    rows: SmallVec<[(Range<usize>, Range<usize>); 4]>,
}

impl SiteRows {
    fn push(&mut self, ref_: &[u8], alts: &[u8]) {
        let mut add = |bytes: &[u8]| {
            let start = self.arena.len();
            self.arena.extend_from_slice(bytes);
            start..self.arena.len()
        };
        let (ref_, alts) = (add(ref_), add(alts));
        uppercase_bases(&mut self.arena[ref_.clone()]);
        for alt in self.arena[alts.clone()].split_mut(|&b| b == b',') {
            uppercase_bases(alt);
        }
        self.rows.push((ref_, alts));
    }

    fn clear(&mut self) {
        self.arena.clear();
        self.rows.clear();
    }

    /// Every (REF, ALT) pair, in VCF order.
    fn pairs(&self) -> SmallVec<[(&[u8], &[u8]); 4]> {
        let mut pairs = SmallVec::new();
        for (ref_, alts) in &self.rows {
            let ref_ = &self.arena[ref_.clone()];
            for alt in self.arena[alts.clone()].split(|&b| b == b',') {
                pairs.push((ref_, alt));
            }
        }
        pairs
    }
}

/// The columns of one page before compression.
#[derive(Default)]
struct RawPage {
    positions: Vec<u8>,
    codes: Vec<u8>,
    text: Vec<u8>,
    first_pos: u64,
    last_pos: u64,
}

/// Compressed pages, back to back.
#[derive(Default)]
struct Frames {
    bytes: Vec<u8>,
    /// Bytes of each column of each page.
    sizes: Vec<[u64; 3]>,
}

struct Chrom {
    name: String,
    digest: [u8; DIGEST_LEN],
    n_records: u64,
    first_pos: Vec<u64>,
    last_pos: u64,
    page_lens: Vec<u64>,
    /// The compressed pages. Kept until the end, because the site-set digest
    /// reads them again in another chromosome order.
    pages: Vec<u8>,
    /// REF of each SNV, two bits each. Only for the site-set digest.
    snv_refs: Vec<u8>,
    n_snv: u64,
}

pub(crate) struct Writer {
    /// One for each thread.
    compressors: Vec<Compressor>,
    chroms: Vec<Chrom>,
    /// Pages of the last chromosome that are not compressed yet. The last of
    /// them may still be filling up.
    queue: Vec<RawPage>,
    stats: EncodeStats,
}

impl Writer {
    /// How many pages make it worth to use one more thread.
    const PAGES_PER_THREAD: usize = 32;

    pub(crate) fn new(options: &EncodeOptions) -> Result<Self> {
        ensure!(
            (1..=22).contains(&options.level),
            "zstd level {} is not between 1 and 22",
            options.level
        );
        Ok(Self {
            compressors: (0..options.threads.max(1))
                .map(|_| Compressor::new(options.level))
                .collect::<Result<_>>()?,
            chroms: Vec::new(),
            queue: Vec::new(),
            stats: EncodeStats::default(),
        })
    }

    pub(crate) fn start_chrom(&mut self, name: &str, digest: [u8; DIGEST_LEN]) -> Result<()> {
        self.compress_queue()?;
        self.chroms.push(Chrom {
            name: name.to_owned(),
            digest,
            n_records: 0,
            first_pos: Vec::new(),
            last_pos: 0,
            page_lens: Vec::new(),
            pages: Vec::new(),
            snv_refs: Vec::new(),
            n_snv: 0,
        });
        Ok(())
    }

    /// Write the rows collected at `pos`, if any, and clear them: one record
    /// per distinct allele pair, in (REF, ALT) order.
    fn site(&mut self, pos: u64, rows: &mut SiteRows) -> Result<()> {
        let mut pairs = rows.pairs();
        if pairs.len() > 1 {
            let n = pairs.len();
            pairs.sort_unstable();
            pairs.dedup();
            self.stats.n_duplicates += (n - pairs.len()) as u64;
        }
        for (ref_, alt) in pairs {
            self.record(pos, ref_, alt)?;
        }
        rows.clear();
        Ok(())
    }

    fn record(&mut self, pos: u64, ref_: &[u8], alt: &[u8]) -> Result<()> {
        let full = |page: &RawPage| page.codes.len() == PAGE_RECORDS;
        if self.queue.last().is_none_or(full) {
            if self.queue.len() == self.compressors.len() * Self::PAGES_PER_THREAD {
                self.compress_queue()?;
            }
            self.queue.push(RawPage {
                first_pos: pos,
                ..RawPage::default()
            });
        }
        let page = self.queue.last_mut().expect("pushed");
        let chrom = self.chroms.last_mut().expect("start_chrom came first");
        put_varint(&mut page.positions, pos - page.last_pos);
        page.last_pos = pos;
        chrom.n_records += 1;
        match (base_code(ref_), base_code(alt)) {
            (Some(r), Some(a)) if chrom.digest != UNRESOLVED => {
                page.codes.push(a);
                let shift = 2 * (chrom.n_snv % 4);
                if shift == 0 {
                    chrom.snv_refs.push(0);
                }
                *chrom.snv_refs.last_mut().expect("pushed") |= r << shift;
                chrom.n_snv += 1;
                self.stats.n_snv += 1;
            }
            _ => {
                page.codes.push(TEXT);
                page.text.extend_from_slice(ref_);
                page.text.push(b'\t');
                page.text.extend_from_slice(alt);
                page.text.push(b'\n');
                self.stats.n_complex += 1;
            }
        }
        Ok(())
    }

    /// Compress the queued pages, an equal share on each thread.
    fn compress_queue(&mut self) -> Result<()> {
        let Some(chrom) = self.chroms.last_mut() else {
            return Ok(());
        };
        let share = self.queue.len().div_ceil(self.compressors.len());
        let mut jobs = self
            .queue
            .chunks(share.max(Self::PAGES_PER_THREAD))
            .zip(&mut self.compressors);
        let here = jobs.next();
        let parts: Vec<Result<Frames>> = std::thread::scope(|scope| {
            let spawned: Vec<_> = jobs
                .map(|(pages, compressor)| scope.spawn(|| compress(pages, compressor)))
                .collect();
            let here = here.map(|(pages, compressor)| compress(pages, compressor));
            let spawned = spawned
                .into_iter()
                .map(|job| job.join().expect("a compressing thread panicked"));
            here.into_iter().chain(spawned).collect()
        });
        for part in parts {
            let part = part?;
            chrom.pages.extend_from_slice(&part.bytes);
            for [positions, alleles, complex] in part.sizes {
                chrom.page_lens.push(positions + alleles + complex);
                self.stats.bytes_positions += positions;
                self.stats.bytes_alleles += alleles;
                self.stats.bytes_complex += complex;
            }
        }
        for page in self.queue.drain(..) {
            chrom.first_pos.push(page.first_pos);
            chrom.last_pos = page.last_pos;
        }
        Ok(())
    }

    pub(crate) fn finish(
        mut self,
        collection_digest: &str,
        out: &mut impl Write,
    ) -> Result<EncodeStats> {
        self.compress_queue()?;
        let identity = self.identity()?;
        let mut dir = Vec::new();
        dir.extend_from_slice(collection_digest.as_bytes());
        match &identity {
            Some(digest) => dir.extend_from_slice(digest.as_bytes()),
            None => dir.extend_from_slice(&[0; DIGEST_LEN]),
        }
        dir.extend_from_slice(&u32::try_from(self.chroms.len())?.to_le_bytes());

        out.write_all(&HEADER)?;
        let compressor = &mut self.compressors[0];
        let mut indexes = Vec::new();
        for c in &self.chroms {
            out.write_all(&c.pages)?;
            let (mut positions, mut lens) = (Vec::new(), Vec::new());
            let mut prev = 0;
            for &pos in c.first_pos.iter().chain([&c.last_pos]) {
                put_varint(&mut positions, pos - prev);
                prev = pos;
            }
            for &len in &c.page_lens {
                put_varint(&mut lens, len);
            }
            let before = indexes.len();
            compressor.frame([&positions, &lens], &mut indexes)?;

            dir.push(c.name.len() as u8);
            dir.extend_from_slice(c.name.as_bytes());
            dir.extend_from_slice(&c.digest);
            dir.extend_from_slice(&c.n_records.to_le_bytes());
            dir.extend_from_slice(&(c.pages.len() as u64).to_le_bytes());
            dir.extend_from_slice(&((indexes.len() - before) as u64).to_le_bytes());
        }
        out.write_all(&indexes)?;
        let mut directory = Vec::new();
        compressor.frame([&dir], &mut directory)?;
        out.write_all(&directory)?;

        let pages: u64 = self.chroms.iter().map(|c| c.pages.len() as u64).sum();
        let offset = HEADER.len() as u64 + pages + indexes.len() as u64;
        let mut footer = Vec::new();
        footer.extend_from_slice(&offset.to_le_bytes());
        footer.extend_from_slice(&u32::try_from(directory.len())?.to_le_bytes());
        footer.push(VERSION);
        footer.extend_from_slice(MAGIC_FOOTER);
        out.write_all(&footer)?;
        out.flush()?;

        let bytes_total = offset + (directory.len() + footer.len()) as u64;
        let unresolved = self.chroms.iter().filter(|c| c.digest == UNRESOLVED);
        Ok(EncodeStats {
            n_chroms: self.chroms.len(),
            bytes_index: bytes_total - pages,
            bytes_total,
            unresolved: unresolved.map(|c| c.name.clone()).collect(),
            identity_digest: identity,
            ..self.stats
        })
    }

    /// The site-set digest (SPEC.md). `None` when the rule does not define
    /// one: a chromosome has no sequence digest, or two have the same one.
    fn identity(&self) -> Result<Option<String>> {
        let mut order: Vec<&Chrom> = self.chroms.iter().collect();
        order.sort_by_key(|c| c.digest);
        if order.iter().any(|c| c.digest == UNRESOLVED)
            || order.windows(2).any(|w| w[0].digest == w[1].digest)
        {
            return Ok(None);
        }
        let mut hasher = Sha512::new();
        let mut decoder = PageDecoder::default();
        let mut lines = Vec::new();
        for c in order {
            let mut pages = &c.pages[..];
            let mut left = c.n_records;
            let mut refs = (0..c.n_snv).map(|i| {
                let four = c.snv_refs[(i / 4) as usize];
                b"ACGT"[((four >> (2 * (i % 4))) & 3) as usize]
            });
            for &len in &c.page_lens {
                let n = left.min(PAGE_RECORDS as u64);
                left -= n;
                let (frame, rest) = pages.split_at(len as usize);
                pages = rest;
                lines.clear();
                for rec in decoder.decode(frame, n as usize)? {
                    match rec {
                        Record::Snv { pos, alt } => {
                            let ref_ = refs.next().context("SNV count")?;
                            identity_line(&mut lines, &c.digest, pos, &[ref_], &[alt]);
                        }
                        Record::Complex { pos, ref_, alt } => {
                            identity_line(&mut lines, &c.digest, pos, ref_, alt);
                        }
                    }
                }
                hasher.update(&lines);
            }
        }
        Ok(Some(base64_url::encode(&hasher.finalize()[..24])))
    }
}

fn compress(pages: &[RawPage], compressor: &mut Compressor) -> Result<Frames> {
    let mut frames = Frames::default();
    for p in pages {
        let columns = [&p.positions[..], &p.codes, &p.text];
        let sizes = compressor.frame(columns, &mut frames.bytes)?;
        frames.sizes.push(sizes);
    }
    Ok(frames)
}

/// `<seq_digest>\t<pos>\t<ref>\t<alt>\n`
fn identity_line(out: &mut Vec<u8>, digest: &[u8], pos: u64, ref_: &[u8], alt: &[u8]) {
    let mut digits = [0u8; 20];
    let mut at = digits.len();
    let mut n = pos;
    loop {
        at -= 1;
        digits[at] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    out.extend_from_slice(digest);
    for field in [&digits[at..], ref_, alt] {
        out.push(b'\t');
        out.extend_from_slice(field);
    }
    out.push(b'\n');
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::RgvcfReader;

    /// The encoder only makes a chromosome when it sees a row of it, but the
    /// format allows one with no records.
    #[test]
    fn a_chromosome_without_records() {
        let mut writer = Writer::new(&EncodeOptions::default()).unwrap();
        writer.start_chrom("a", [b'x'; DIGEST_LEN]).unwrap();
        writer.start_chrom("b", [b'y'; DIGEST_LEN]).unwrap();
        let mut bytes = Vec::new();
        writer.finish(&"A".repeat(32), &mut bytes).unwrap();
        let reader = RgvcfReader::from_source(bytes).unwrap();
        assert_eq!(reader.chromosomes().len(), 2);
        for i in 0..2 {
            assert!(reader.index(i).unwrap().pages().is_empty());
            assert_eq!(reader.index(i).unwrap().last_pos(), 0);
            let window = reader.read_window(i, 0, u64::MAX).unwrap();
            assert_eq!(window.records().count(), 0);
            assert_eq!(reader.read_pages(i, 0..0).unwrap().sites().count(), 0);
            reader
                .for_each_pos(i, 0, u64::MAX, |_| panic!("a position"))
                .unwrap();
        }
    }
}
