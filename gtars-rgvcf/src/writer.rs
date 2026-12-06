//! rgvcf SPEC-v1 encoder: one streaming pass over a position-sorted VCF.
//!
//! Port of `rgvcf_poc/fast_encode.py`; the two write byte-identical files.
//! Only CHROM, POS, REF and ALT are read from each line. Records sharing a
//! position are folded into one sidecar entry (SPEC section 8.2): REF is the
//! longest REF, and each ALT from a record with a shorter REF is padded with
//! the rest of the merged REF.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};
use flate2::read::MultiGzDecoder;
use smallvec::SmallVec;

use crate::{DIGEST_LEN, MAGIC_FOOTER, MAGIC_HEADER, VERSION};

const FLAGS: u8 = 0x01;
const ESCAPE: u8 = 4;
/// Largest ALT count a sidecar entry can hold (`num_alts` is a u16).
const MAX_ALTS: usize = u16::MAX as usize;

/// Counts reported by the encoder.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct EncodeStats {
    pub n_records_in: u64,
    pub n_alleles_in: u64,
    pub n_snv_inline: u64,
    pub n_sidecar_sites: u64,
    pub n_merged_sites: u64,
    pub n_chrom_unresolved: u64,
    pub bytes_header: u64,
    pub bytes_main: u64,
    pub bytes_sidecar: u64,
    pub bytes_total: u64,
    pub n_chroms: usize,
}

impl EncodeStats {
    /// Every counter as a `(name, value)` pair, in declaration order.
    pub fn fields(&self) -> [(&'static str, u64); 11] {
        [
            ("n_records_in", self.n_records_in),
            ("n_alleles_in", self.n_alleles_in),
            ("n_snv_inline", self.n_snv_inline),
            ("n_sidecar_sites", self.n_sidecar_sites),
            ("n_merged_sites", self.n_merged_sites),
            ("n_chrom_unresolved", self.n_chrom_unresolved),
            ("bytes_header", self.bytes_header),
            ("bytes_main", self.bytes_main),
            ("bytes_sidecar", self.bytes_sidecar),
            ("bytes_total", self.bytes_total),
            ("n_chroms", self.n_chroms as u64),
        ]
    }
}

/// Encode a position-sorted VCF (plain, gzip or BGZF) to rgvcf.
///
/// `name_to_digest` maps chromosome name -> 32-char sha512t24u digest (no
/// `SQ.` prefix). Each chromosome must be contiguous in the VCF.
pub fn encode_vcf(
    vcf_path: &Path,
    collection_digest: &str,
    name_to_digest: &HashMap<String, String>,
    out_path: &Path,
) -> Result<EncodeStats> {
    let mut file = File::open(vcf_path).with_context(|| format!("open {:?}", vcf_path))?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    file.seek(SeekFrom::Start(0))?;
    let capacity = 1 << 20;
    let reader: Box<dyn BufRead> = if n == 2 && magic == [0x1f, 0x8b] {
        let gz = GzipUntilJunk(MultiGzDecoder::new(file));
        Box::new(BufReader::with_capacity(capacity, gz))
    } else {
        Box::new(BufReader::with_capacity(capacity, file))
    };
    let out = File::create(out_path).with_context(|| format!("create {:?}", out_path))?;
    let mut out = BufWriter::with_capacity(capacity, out);
    let stats = encode_vcf_from_reader(reader, collection_digest, name_to_digest, &mut out)
        .with_context(|| format!("encode {:?}", vcf_path))?;
    out.flush()?;
    Ok(stats)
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

struct Chrom {
    name: String,
    digest: [u8; DIGEST_LEN],
    n_records: u64,
    stream: Vec<u8>,
}

/// Records sharing the current (chrom, pos). REF and ALT bytes live in one
/// arena so a new record costs no allocation.
#[derive(Default)]
struct Group {
    arena: Vec<u8>,
    /// (REF range, ALT range) per record, into `arena`.
    recs: SmallVec<[(Range<usize>, Range<usize>); 4]>,
}

impl Group {
    fn push(&mut self, ref_: &[u8], alt: &[u8]) {
        let r0 = self.arena.len();
        self.arena.extend_from_slice(ref_);
        let a0 = self.arena.len();
        self.arena.extend_from_slice(alt);
        let a1 = self.arena.len();
        self.arena[r0..a1].make_ascii_uppercase();
        self.recs.push((r0..a0, a0..a1));
    }
    fn clear(&mut self) {
        self.arena.clear();
        self.recs.clear();
    }
}

#[derive(Default)]
struct Encoder {
    chroms: Vec<Chrom>,
    /// All sidecar entries back to back, in stream order.
    sidecar: Vec<u8>,
    sidecar_lens: Vec<u32>,
    stats: EncodeStats,
    group: Group,
    ci: usize,
    resolved: bool,
    cur_pos: u64,
    prev_pos: u64,
    /// Scratch list of ALT byte strings for the entry being built.
    alts: Vec<u8>,
    alt_lens: Vec<usize>,
}

fn snv_code(b: u8) -> Option<u8> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn write_leb128(out: &mut Vec<u8>, mut n: u64) {
    loop {
        let b = (n & 0x7f) as u8;
        n >>= 7;
        if n != 0 {
            out.push(b | 0x80);
        } else {
            out.push(b);
            return;
        }
    }
}

/// Try the name, then the name with `chr` added or removed. Unresolved
/// chromosomes get the all-zero sentinel.
fn resolve(chrom: &str, name_to_digest: &HashMap<String, String>) -> Result<[u8; DIGEST_LEN]> {
    let other = match chrom.strip_prefix("chr") {
        Some(rest) => rest.to_owned(),
        None => format!("chr{chrom}"),
    };
    for name in [chrom, other.as_str()] {
        if let Some(digest) = name_to_digest.get(name) {
            let digest = digest.strip_prefix("SQ.").unwrap_or(digest);
            return digest
                .as_bytes()
                .try_into()
                .map_err(|_| anyhow!("seq digest for {chrom:?} is not {DIGEST_LEN} bytes"));
        }
    }
    Ok([0u8; DIGEST_LEN])
}

impl Encoder {
    /// Write the pending group as one stream record.
    fn flush(&mut self) -> Result<()> {
        if self.group.recs.is_empty() {
            return Ok(());
        }
        let chrom = &mut self.chroms[self.ci];
        write_leb128(&mut chrom.stream, self.cur_pos - self.prev_pos);
        self.prev_pos = self.cur_pos;
        chrom.n_records += 1;

        let arena = &self.group.arena;
        self.alts.clear();
        self.alt_lens.clear();
        let merged_ref: &[u8];
        if self.group.recs.len() == 1 {
            let (r, a) = &self.group.recs[0];
            let (ref_, alt) = (&arena[r.clone()], &arena[a.clone()]);
            if self.resolved && ref_.len() == 1 && alt.len() == 1 {
                if let (Some(_), Some(code)) = (snv_code(ref_[0]), snv_code(alt[0])) {
                    chrom.stream.push(code);
                    self.stats.n_snv_inline += 1;
                    return Ok(());
                }
            }
            merged_ref = ref_;
            for a in alt.split(|&b| b == b',') {
                self.alts.extend_from_slice(a);
                self.alt_lens.push(a.len());
            }
        } else {
            self.stats.n_merged_sites += 1;
            // Longest REF; the first one wins a tie.
            let mut longest = &self.group.recs[0].0;
            for (r, _) in &self.group.recs[1..] {
                if r.len() > longest.len() {
                    longest = r;
                }
            }
            merged_ref = &arena[longest.clone()];
            for (r, a) in &self.group.recs {
                let tail = &merged_ref[r.len()..];
                for a in arena[a.clone()].split(|&b| b == b',') {
                    self.alts.extend_from_slice(a);
                    // Only real sequence alleles can be padded; '*' and
                    // symbolic alleles are stored as written.
                    if !tail.is_empty() && a.iter().all(|b| b"ACGTN".contains(b)) {
                        self.alts.extend_from_slice(tail);
                        self.alt_lens.push(a.len() + tail.len());
                    } else {
                        self.alt_lens.push(a.len());
                    }
                }
            }
        }

        let n_alts = self.alt_lens.len();
        if n_alts > MAX_ALTS {
            bail!(
                "{}:{} has {} ALTs; rgvcf holds at most {} per site",
                chrom.name, self.cur_pos, n_alts, MAX_ALTS
            );
        }
        let index = u32::try_from(self.sidecar_lens.len())
            .map_err(|_| anyhow!("more than u32::MAX sidecar entries"))?;
        chrom.stream.push(ESCAPE);
        chrom.stream.extend_from_slice(&index.to_le_bytes());

        let start = self.sidecar.len();
        let sc = &mut self.sidecar;
        sc.extend_from_slice(&(self.ci as u16).to_le_bytes());
        sc.extend_from_slice(&self.cur_pos.to_le_bytes());
        sc.extend_from_slice(&len_u16(merged_ref.len(), "REF", &chrom.name, self.cur_pos)?.to_le_bytes());
        sc.extend_from_slice(merged_ref);
        sc.extend_from_slice(&(n_alts as u16).to_le_bytes());
        let mut off = 0usize;
        for &len in &self.alt_lens {
            sc.extend_from_slice(&len_u16(len, "ALT", &chrom.name, self.cur_pos)?.to_le_bytes());
            sc.extend_from_slice(&self.alts[off..off + len]);
            off += len;
        }
        self.sidecar_lens.push((sc.len() - start) as u32);
        self.stats.n_sidecar_sites += 1;
        Ok(())
    }
}

fn len_u16(len: usize, what: &str, chrom: &str, pos: u64) -> Result<u16> {
    u16::try_from(len).map_err(|_| anyhow!("{what} at {chrom}:{pos} is {len} bytes (max 65535)"))
}

/// Split CHROM, POS, REF, ALT off the front of a VCF line without touching
/// the rest of it.
fn first_fields(line: &[u8]) -> Option<(&[u8], &[u8], &[u8], &[u8])> {
    let mut it = line.splitn(6, |&b| b == b'\t');
    let chrom = it.next()?;
    let pos = it.next()?;
    let _id = it.next()?;
    let ref_ = it.next()?;
    let alt = it.next()?;
    Some((chrom, pos, ref_, alt))
}

fn parse_pos(bytes: &[u8]) -> Option<u64> {
    if bytes.is_empty() {
        return None;
    }
    let mut n: u64 = 0;
    for &b in bytes {
        if !b.is_ascii_digit() {
            return None;
        }
        n = n.checked_mul(10)?.checked_add((b - b'0') as u64)?;
    }
    Some(n)
}

/// Same as [`encode_vcf`], from any reader (lets tests and wasm feed bytes).
pub fn encode_vcf_from_reader<R: BufRead>(
    mut reader: R,
    collection_digest: &str,
    name_to_digest: &HashMap<String, String>,
    mut out: impl Write + Seek,
) -> Result<EncodeStats> {
    if collection_digest.len() != DIGEST_LEN {
        bail!("collection digest must be {DIGEST_LEN} ASCII bytes");
    }

    let mut enc = Encoder::default();
    let mut seen: HashMap<String, usize> = HashMap::new();
    let mut cur_chrom: Vec<u8> = Vec::new();
    let mut started = false;
    let mut line: Vec<u8> = Vec::with_capacity(1 << 16);
    let mut line_no = 0u64;

    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        line_no += 1;
        if line[0] == b'#' {
            continue;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        let (chrom, pos_b, ref_, alt) = first_fields(&line)
            .ok_or_else(|| anyhow!("VCF line {line_no}: fewer than 5 tab-separated fields"))?;
        let pos = parse_pos(pos_b).ok_or_else(|| anyhow!("VCF line {line_no}: bad POS"))?;
        enc.stats.n_records_in += 1;
        enc.stats.n_alleles_in += alt.iter().filter(|&&b| b == b',').count() as u64 + 1;

        if !started || chrom != cur_chrom.as_slice() {
            enc.flush()?;
            enc.group.clear();
            let name = std::str::from_utf8(chrom)
                .map_err(|_| anyhow!("VCF line {line_no}: CHROM is not UTF-8"))?;
            if seen.contains_key(name) {
                bail!("chromosome {name:?} is not contiguous in the VCF");
            }
            if name.len() > 255 {
                bail!("chromosome name {name:?} is longer than 255 bytes");
            }
            if enc.chroms.len() >= u16::MAX as usize {
                bail!("more than 65535 chromosomes");
            }
            let digest = resolve(name, name_to_digest)?;
            seen.insert(name.to_owned(), enc.chroms.len());
            enc.ci = enc.chroms.len();
            enc.resolved = digest != [0u8; DIGEST_LEN];
            enc.prev_pos = 0;
            enc.cur_pos = pos;
            enc.chroms.push(Chrom {
                name: name.to_owned(),
                digest,
                n_records: 0,
                stream: Vec::new(),
            });
            cur_chrom.clear();
            cur_chrom.extend_from_slice(chrom);
            started = true;
        } else if pos != enc.cur_pos {
            if pos < enc.cur_pos {
                bail!(
                    "VCF not sorted at {}:{}",
                    String::from_utf8_lossy(chrom),
                    pos
                );
            }
            enc.flush()?;
            enc.group.clear();
            enc.cur_pos = pos;
        }
        if !enc.resolved {
            enc.stats.n_chrom_unresolved += 1;
        }
        enc.group.push(ref_, alt);
    }
    enc.flush()?;

    // Layout: header (8) + anchor (33) + chrom table + streams + sidecar + footer.
    let Encoder { chroms, sidecar, sidecar_lens, mut stats, .. } = enc;
    let header_size: u64 = 41
        + 2
        + chroms
            .iter()
            .map(|c| (1 + c.name.len() + DIGEST_LEN + 4 + 8 + 8) as u64)
            .sum::<u64>();
    let main_size: u64 = chroms.iter().map(|c| c.stream.len() as u64).sum();
    let sidecar_offset = header_size + main_size;
    let sidecar_size = 4 + 8 * sidecar_lens.len() as u64 + sidecar.len() as u64;

    out.write_all(MAGIC_HEADER)?;
    out.write_all(&[VERSION, FLAGS, 0, 0])?;
    out.write_all(&[DIGEST_LEN as u8])?;
    out.write_all(collection_digest.as_bytes())?;
    out.write_all(&(chroms.len() as u16).to_le_bytes())?;
    let mut cursor = header_size;
    for c in &chroms {
        let n_records = u32::try_from(c.n_records)
            .map_err(|_| anyhow!("chromosome {:?} has more than u32::MAX records", c.name))?;
        out.write_all(&[c.name.len() as u8])?;
        out.write_all(c.name.as_bytes())?;
        out.write_all(&c.digest)?;
        out.write_all(&n_records.to_le_bytes())?;
        out.write_all(&cursor.to_le_bytes())?;
        out.write_all(&(c.stream.len() as u64).to_le_bytes())?;
        cursor += c.stream.len() as u64;
    }
    for c in &chroms {
        out.write_all(&c.stream)?;
    }
    out.write_all(&(sidecar_lens.len() as u32).to_le_bytes())?;
    let mut entry_cursor = sidecar_offset + 4 + 8 * sidecar_lens.len() as u64;
    for &len in &sidecar_lens {
        out.write_all(&entry_cursor.to_le_bytes())?;
        entry_cursor += len as u64;
    }
    out.write_all(&sidecar)?;
    out.write_all(&sidecar_offset.to_le_bytes())?;
    out.write_all(MAGIC_FOOTER)?;
    out.flush()?;

    stats.bytes_header = header_size;
    stats.bytes_main = main_size;
    stats.bytes_sidecar = sidecar_size;
    stats.bytes_total = sidecar_offset + sidecar_size + 12;
    stats.n_chroms = chroms.len();
    Ok(stats)
}
