//! WASM-safe VCF→VRS primitives.
//!
//! This module holds the parts of the VCF pipeline that have **no** filesystem,
//! threading, or BGZF dependencies, so they compile for both the native
//! (`filesystem`) build and the `wasm` build. The heavy machinery — file
//! opening, BGZF detection, and the thread/`crossbeam` parallel pipeline —
//! lives in [`crate::vcf`] behind `#[cfg(feature = "filesystem")]`.
//!
//! The key entry point is [`compute_vrs_ids_streaming_readonly_from_reader`]:
//! the per-record streaming loop over a [`ReadonlyRefgetStore`], generic over
//! any [`std::io::BufRead`] source. Native code feeds it `open_vcf(path)?`;
//! wasm feeds it a `std::io::Cursor` over the dropped VCF bytes.

use std::borrow::Borrow;
use std::collections::HashMap;
use std::io::BufRead;

use anyhow::{Context, Result};
use gtars_refget::store::ReadonlyRefgetStore;

use crate::digest::DigestWriter;
use crate::models::VrsVersion;
use crate::normalize::{RefView, normalize_ref, ref_view_for as ref_view_for_inner};

/// Build a [`RefView`] over a resident sequence's bytes (thin `anyhow` wrapper
/// around [`crate::normalize::ref_view_for`]).
pub(crate) fn ref_view_for<'a>(
    store: &'a ReadonlyRefgetStore,
    raw_digest: &str,
) -> Result<RefView<'a>> {
    ref_view_for_inner(store, raw_digest).map_err(|e| anyhow::anyhow!(e))
}

/// True for an ALT that is a sequence, so one that has a VRS ID: every letter is
/// an IUPAC DNA code, in either case. Symbolic alleles (`<DEL>`), breakends
/// (`T]chr2:5]`), and the `*` and `.` markers are not.
pub fn is_real_alt(alt: &str) -> bool {
    !alt.is_empty()
        && alt.bytes().all(|b| {
            matches!(
                b.to_ascii_uppercase(),
                b'A' | b'C' | b'G' | b'T' | b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D'
                    | b'H' | b'V' | b'N'
            )
        })
}

/// Why a VCF line cannot be used.
pub(crate) enum BadLine {
    /// The genome has no sequence of this name.
    UnknownChromosome(String),
    /// Not a VCF record, for the reason given.
    Unparseable(String),
    /// REF is not what the genome has at that position, as described.
    RefMismatch(String),
}

/// VCF lines left out because gtars cannot use them, by reason. They are left out
/// only if the caller sets `skip_bad_lines`; otherwise the first one is an error
/// that names the line, after every result from the lines before it.
///
/// A line is checked only if one of its ALTs is a sequence (see [`is_real_alt`]).
/// The others have no ID to compute, so leaving them out loses nothing.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SkippedLines {
    /// The genome has no sequence of that name.
    pub unknown_chromosome: usize,
    /// Not a VCF record: a column is missing or empty, or POS is not a whole
    /// number of 1 or more.
    pub unparseable: usize,
    /// REF is not what the genome has there, or it runs past the sequence end.
    pub ref_mismatch: usize,
}

impl SkippedLines {
    pub fn total(&self) -> usize {
        self.unknown_chromosome + self.unparseable + self.ref_mismatch
    }

    /// Check what came of a line: `bad` says why it cannot be used, if it cannot.
    /// Such a line is counted if `skip_bad_lines`, and is an error if not.
    pub(crate) fn check(&mut self, bad: Option<BadLine>, skip_bad_lines: bool) -> Result<()> {
        let (count, reason) = match bad {
            None => return Ok(()),
            Some(BadLine::UnknownChromosome(chrom)) => (
                &mut self.unknown_chromosome,
                format!("chromosome {chrom:?} is not in this genome"),
            ),
            Some(BadLine::Unparseable(reason)) => (&mut self.unparseable, reason),
            Some(BadLine::RefMismatch(reason)) => (&mut self.ref_mismatch, reason),
        };
        if !skip_bad_lines {
            return Err(anyhow::anyhow!(reason));
        }
        *count += 1;
        Ok(())
    }
}

impl std::ops::AddAssign for SkippedLines {
    fn add_assign(&mut self, other: Self) {
        self.unknown_chromosome += other.unknown_chromosome;
        self.unparseable += other.unparseable;
        self.ref_mismatch += other.ref_mismatch;
    }
}

/// One line to show a user: how many lines were skipped, and why.
impl std::fmt::Display for SkippedLines {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let reasons: Vec<String> = [
            (self.unknown_chromosome, "on a chromosome the genome does not have"),
            (self.unparseable, "that could not be parsed"),
            (self.ref_mismatch, "whose REF does not match the genome"),
        ]
        .iter()
        .filter(|(count, _)| *count > 0)
        .map(|(count, reason)| format!("{count} {reason}"))
        .collect();
        let lines = if self.total() == 1 { "line" } else { "lines" };
        write!(f, "skipped {} VCF {lines}", self.total())?;
        if !reasons.is_empty() {
            write!(f, ": {}", reasons.join(", "))?;
        }
        Ok(())
    }
}

/// What came of running a VCF.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct VcfSummary {
    /// Number of results, one per sequence ALT.
    pub results: usize,
    /// Lines left out. Always zero unless `skip_bad_lines` is set.
    pub skipped: SkippedLines,
}

/// `error` with the number of the line it came from (the first line is 1), in one
/// message, so that no way of printing it loses the reason.
pub(crate) fn at_line(line_number: usize, error: anyhow::Error) -> anyhow::Error {
    anyhow::anyhow!("VCF line {line_number}: {error:#}")
}

/// One parsed VCF data record. Borrows slices out of the caller's line buffer.
/// `pos` is already 0-based interbase (1-based POS minus one).
/// `alts` is the raw ALT field; callers split it on `,` and filter with
/// [`is_real_alt`] (or use [`ParsedRecord::real_alts`]).
pub struct ParsedRecord<'a> {
    pub chrom: &'a str,
    pub pos: u64,
    pub ref_allele: &'a str,
    pub alts: &'a str,
}

impl<'a> ParsedRecord<'a> {
    /// Iterator over the ALT alleles that are sequences.
    pub fn real_alts(&self) -> impl Iterator<Item = &'a str> {
        self.alts.split(',').filter(|a| is_real_alt(a))
    }
}

/// Parse one VCF line into CHROM/POS/REF/ALT. POS is converted to 0-based
/// interbase. Borrows from `line`.
///
/// `Ok(None)` is a line with nothing to compute: a header, a blank line, or a
/// record with no sequence ALT. An error says why the line is not a record: it
/// has fewer than 5 columns, an empty REF or ALT, or a POS that is not a whole
/// number of 1 or more. (A telomere has POS 0, but its ALT is no sequence.)
pub fn parse_vcf_record<'a>(
    line: &'a (impl AsRef<[u8]> + ?Sized),
) -> std::result::Result<Option<ParsedRecord<'a>>, String> {
    let mut line = line.as_ref();
    while let [rest @ .., b'\n' | b'\r'] = line {
        line = rest;
    }
    if line.is_empty() || line[0] == b'#' {
        return Ok(None);
    }
    parse_record_columns(line).map_err(|reason| {
        let text = String::from_utf8_lossy(&line[..line.len().min(240)]);
        let start: String = text.chars().take(60).collect();
        format!("cannot be parsed: {reason}, in {start:?}")
    })
}

fn parse_record_columns(line: &[u8]) -> std::result::Result<Option<ParsedRecord<'_>>, String> {
    let mut columns = line.splitn(6, |&b| b == b'\t');
    let mut found = 0;
    let mut column = || {
        let text = columns.next().ok_or_else(|| {
            format!("it has {found} tab-separated columns, not the 5 or more of a record")
        })?;
        found += 1;
        std::str::from_utf8(text).map_err(|_| format!("column {found} is not UTF-8 text"))
    };
    let (chrom, pos, _id, ref_allele, alts) = (column()?, column()?, column()?, column()?, column()?);

    let mut has_sequence = false;
    for alt in alts.split(',') {
        if alt.is_empty() {
            return Err("it has an empty ALT".to_string());
        }
        has_sequence |= is_real_alt(alt);
    }
    if !has_sequence {
        return Ok(None);
    }
    if ref_allele.is_empty() {
        return Err("REF is empty".to_string());
    }
    match pos.parse::<u64>() {
        Ok(pos_1based) if pos_1based >= 1 => Ok(Some(ParsedRecord {
            chrom,
            pos: pos_1based - 1,
            ref_allele,
            alts,
        })),
        _ => Err(format!("POS {pos:?} is not a whole number of 1 or more")),
    }
}

/// Result of computing a VRS identifier for a single VCF variant.
#[derive(Debug, Clone)]
pub struct VrsResult {
    pub chrom: String,
    pub pos: u64,
    pub ref_allele: String,
    pub alt_allele: String,
    pub vrs_id: String,
}

/// Read the next line from a VCF reader. Returns false at EOF.
pub(crate) fn read_vcf_line(reader: &mut dyn BufRead, buf: &mut Vec<u8>) -> Result<bool> {
    buf.clear();
    match reader.read_until(b'\n', buf) {
        Ok(0) => Ok(false),
        Ok(_) => Ok(true),
        Err(e) => {
            // BGZF files end with an empty gzip block that MultiGzDecoder
            // may interpret as an invalid header. Treat as EOF.
            if e.kind() == std::io::ErrorKind::InvalidInput {
                Ok(false)
            } else {
                Err(e.into())
            }
        }
    }
}

/// Compute the ID of every sequence ALT of one record.
///
/// Returns why the line cannot be used, if it cannot: REF does not match the
/// genome. That does not depend on the ALT, so no result was handed on then.
pub(crate) fn process_vcf_record(
    rec: &ParsedRecord<'_>,
    accession: &str,
    view: &RefView<'_>,
    digest_writer: &mut DigestWriter,
    on_result: &mut impl FnMut(VrsResult),
) -> Result<Option<BadLine>> {
    let (chrom, pos) = (rec.chrom, rec.pos);
    for alt in rec.real_alts() {
        let norm = match normalize_ref(view, pos, rec.ref_allele.as_bytes(), alt.as_bytes()) {
            Ok(norm) => norm,
            Err(e) => {
                let reason = format!("{chrom}:{}: {e}", pos + 1);
                return Ok(Some(BadLine::RefMismatch(reason)));
            }
        };
        let vrs_id = digest_writer
            .normalized_allele_identifier(accession, &norm)
            .with_context(|| {
                format!("Normalized allele is not valid UTF-8 at {chrom}:{}", pos + 1)
            })?;
        on_result(VrsResult {
            chrom: chrom.to_string(),
            pos,
            ref_allele: rec.ref_allele.to_string(),
            alt_allele: alt.to_string(),
            vrs_id,
        });
    }
    Ok(None)
}

/// Compute the ID of every sequence ALT on one VCF line. `find_sequence` gives the
/// accession and bases of a chromosome, or `None` if the genome does not have it.
///
/// Returns why the line cannot be used, if it cannot.
pub(crate) fn process_vcf_line<'s, V: Borrow<RefView<'s>>>(
    line: &[u8],
    find_sequence: impl FnOnce(&str) -> Result<Option<(&'s str, V)>>,
    digest_writer: &mut DigestWriter,
    on_result: &mut impl FnMut(VrsResult),
) -> Result<Option<BadLine>> {
    let rec = match parse_vcf_record(line) {
        Ok(Some(rec)) => rec,
        Ok(None) => return Ok(None),
        Err(reason) => return Ok(Some(BadLine::Unparseable(reason))),
    };
    match find_sequence(rec.chrom)? {
        Some((accession, view)) => {
            process_vcf_record(&rec, accession, view.borrow(), digest_writer, on_result)
        }
        None => Ok(Some(BadLine::UnknownChromosome(rec.chrom.to_string()))),
    }
}

/// Hand each line of a VCF to `process`. A line it cannot use is an error, or is
/// skipped if `skip_bad_lines`. Returns the lines skipped.
pub(crate) fn for_each_vcf_line(
    mut reader: impl BufRead,
    skip_bad_lines: bool,
    mut process: impl FnMut(&[u8]) -> Result<Option<BadLine>>,
) -> Result<SkippedLines> {
    let mut skipped = SkippedLines::default();
    let mut line = Vec::new();
    for line_number in 1.. {
        let more = read_vcf_line(&mut reader, &mut line).map_err(|e| at_line(line_number, e))?;
        if !more {
            break;
        }
        process(&line)
            .and_then(|bad| skipped.check(bad, skip_bad_lines))
            .map_err(|e| at_line(line_number, e))?;
    }
    Ok(skipped)
}

/// Stream VRS results via callback from any line source, using a pre-loaded
/// read-only store. All referenced sequences must already be decodable from the
/// store (resident or on-the-fly encoded). A line that cannot be used is an error,
/// or is skipped if `skip_bad_lines` (see [`SkippedLines`]).
///
/// This is the reader-generic core of the readonly VCF→VRS path: it carries no
/// filesystem dependency, so the native path-based wrapper
/// (`compute_vrs_ids_streaming_readonly` in [`crate::vcf`]) feeds it
/// `open_vcf(path)?`, and the wasm path feeds it a `std::io::Cursor` over the
/// dropped VCF bytes.
pub fn compute_vrs_ids_streaming_readonly_from_reader<R: BufRead>(
    store: &ReadonlyRefgetStore,
    name_to_digest: &HashMap<String, String>,
    reader: R,
    version: VrsVersion,
    skip_bad_lines: bool,
    mut on_result: impl FnMut(VrsResult),
) -> Result<VcfSummary> {
    let chrom_accessions: HashMap<String, String> = name_to_digest
        .iter()
        .map(|(name, digest)| (name.clone(), format!("SQ.{}", digest)))
        .collect();

    let mut digest_writer = DigestWriter::new(version);
    let mut results = 0;
    let skipped = for_each_vcf_line(reader, skip_bad_lines, |line| {
        process_vcf_line(
            line,
            |chrom| {
                let Some(accession) = chrom_accessions.get(chrom) else {
                    return Ok(None);
                };
                let view = ref_view_for(store, &name_to_digest[chrom])
                    .context(format!("Chromosome {} not available in store", chrom))?;
                Ok(Some((accession.as_str(), view)))
            },
            &mut digest_writer,
            &mut |r| {
                on_result(r);
                results += 1;
            },
        )
    })?;
    Ok(VcfSummary { results, skipped })
}
