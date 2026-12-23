use noodles::bam;
use noodles::sam::alignment::Record as _;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Copies -> how many different reads (single-end) or fragments (paired-end)
/// were seen that many times.
pub type DuplicateCounts = BTreeMap<u64, u64>;

/// True if the read has a present MAPQ below `min_mapq`. A missing MAPQ (the
/// 255 sentinel, which noodles surfaces as `None`) is treated as passing, as
/// it is by `samtools view -q`. With `min_mapq == 0` no read is dropped.
fn is_below_min_mapq(record: &bam::Record, min_mapq: u8) -> bool {
    matches!(record.mapping_quality(), Some(mapq) if mapq.get() < min_mapq)
}

#[derive(Debug, Clone, Default)]
pub struct BamQcResult {
    pub total_reads: u64,
    pub distinct: u64,
    pub m1: u64,
    pub m2: u64,
    pub dups: u64,
    pub mito_reads: u64,
    pub nrf: f64,
    pub pbc1: f64,
    pub pbc2: f64,
    /// How often reads or fragments were seen once, twice and so on, over all
    /// primary mapped reads. Two single-end reads are copies when they start at
    /// the same position, as `preseq lc_extrap -B` counts them. Two read pairs
    /// are copies only when both ends match, as `preseq lc_extrap -B -P` counts
    /// them. Not filtered by MAPQ.
    pub duplicate_counts: DuplicateCounts,
}

impl BamQcResult {
    pub fn mito_rate(&self) -> f64 {
        if self.total_reads == 0 {
            0.0
        } else {
            self.mito_reads as f64 / self.total_reads as f64
        }
    }

    pub fn dup_rate(&self) -> f64 {
        if self.total_reads == 0 {
            0.0
        } else {
            self.dups as f64 / self.total_reads as f64
        }
    }
}

#[derive(Debug, Clone, Default)]
struct ChromResult {
    chrom: String,
    position_counts: HashMap<(i64, i64, i64, i64), u64>,
    total_reads: u64,
    num_pairs: u64,
    dup_count: u64,
    mito_reads: u64,
    is_paired: bool,
    duplicate_counts: DuplicateCounts,
}

/// Counts copies over a coordinate-sorted chromosome, one start at a time.
#[derive(Default)]
struct CopyCounter {
    start: i64,
    /// Copies at `start`, by the end of the fragment; `None` for single-end
    /// reads, which are compared by their start alone.
    ends: HashMap<Option<i64>, u64>,
    counts: DuplicateCounts,
}

impl CopyCounter {
    fn add(&mut self, record: &bam::Record) {
        let f = record.flags();
        if f.is_unmapped() || f.is_secondary() {
            return;
        }
        let Some(Ok(p)) = record.alignment_start() else { return };
        let start = p.get() as i64;
        let end = if !f.is_segmented() {
            None
        } else if f.is_properly_segmented() {
            // The leftmost mate has the positive template length and speaks
            // for the pair.
            let tlen = record.template_length() as i64;
            if tlen <= 0 {
                return;
            }
            Some(start + tlen)
        } else {
            // A mate outside a proper pair stands alone.
            match record.alignment_end() {
                Some(Ok(e)) => Some(e.get() as i64 + 1),
                _ => return,
            }
        };
        if start != self.start {
            self.close();
            self.start = start;
        }
        *self.ends.entry(end).or_insert(0) += 1;
    }

    fn close(&mut self) {
        for (_, copies) in self.ends.drain() {
            *self.counts.entry(copies).or_insert(0) += 1;
        }
    }

    fn finish(mut self) -> DuplicateCounts {
        self.close();
        self.counts
    }
}

fn merge(into: &mut DuplicateCounts, from: &DuplicateCounts) {
    for (&j, &c) in from {
        *into.entry(j).or_insert(0) += c;
    }
}

fn is_mitochondrial(chrom: &str) -> bool {
    let lower = chrom.to_lowercase();
    lower == "chrm" || lower == "mt" || lower == "chrmt" || lower.contains("rcrsd")
}

fn process_chromosome(
    bam_path: &Path,
    chrom: &str,
    min_mapq: u8,
) -> Result<ChromResult, Box<dyn Error + Send + Sync>> {
    let mut reader = bam::io::indexed_reader::Builder::default()
        .build_from_path(bam_path)?;
    let header = reader.read_header()?;

    let region = chrom.parse()?;
    let records = reader.query(&header, &region)?;

    let mut result = ChromResult::default();
    result.chrom = chrom.to_string();
    let mut copies = CopyCounter::default();

    if is_mitochondrial(chrom) {
        for record_result in records {
            let record = record_result?;
            copies.add(&record);
            if is_below_min_mapq(&record, min_mapq) {
                continue;
            }
            if !record.flags().is_unmapped() {
                result.total_reads += 1;
                result.mito_reads += 1;
                if record.flags().is_duplicate() {
                    result.dup_count += 1;
                }
            }
        }
        result.duplicate_counts = copies.finish();
        return Ok(result);
    }

    let mut read1_data: HashMap<Vec<u8>, (i64, i64)> = HashMap::new();
    let mut read2_data: HashMap<Vec<u8>, (i64, i64)> = HashMap::new();

    for record_result in records {
        let record = record_result?;
        copies.add(&record);

        if is_below_min_mapq(&record, min_mapq) {
            continue;
        }

        if record.flags().is_unmapped() {
            continue;
        }

        result.total_reads += 1;

        if record.flags().is_duplicate() {
            result.dup_count += 1;
        }

        let pos = match record.alignment_start() {
            Some(p) => match p {
                Ok(position) => position.get() as i64,
                Err(_) => continue,
            },
            None => continue,
        };

        if record.flags().is_segmented() {
            result.is_paired = true;

            let qname = match record.name() {
                Some(name) => name.to_vec(),
                None => continue,
            };
            let tlen = record.template_length() as i64;

            if record.flags().is_first_segment() {
                read1_data.insert(qname, (pos, tlen));
            } else if record.flags().is_last_segment() {
                read2_data.insert(qname, (pos, tlen));
            }
        } else {
            let qlen = record.sequence().len() as i64;
            *result.position_counts.entry((pos, qlen, 0, 0)).or_insert(0) += 1;
        }
    }

    if result.is_paired {
        // The NRF denominator must count the SAME population as the numerator:
        // within-chromosome read1/read2 joins. Count one joined pair per
        // successful `read2_data` lookup (not per distinct position), so
        // duplicate fragment copies remain counted (ENCODE NRF < 1 relies on
        // duplicate copies staying in the denominator). Orphan reads whose mate
        // is on another chromosome (or unmapped) never join, so they no longer
        // inflate the denominator.
        let mut joined_pairs: u64 = 0;
        for (qname, (pos1, tlen1)) in &read1_data {
            if let Some(&(pos2, tlen2)) = read2_data.get(qname) {
                *result.position_counts.entry((*pos1, *tlen1, pos2, tlen2)).or_insert(0) += 1;
                joined_pairs += 1;
            }
        }
        result.num_pairs = joined_pairs;
    }
    result.duplicate_counts = copies.finish();

    Ok(result)
}

/// Like [`compute_bam_qc`], but processes chromosomes on `num_threads` threads.
///
/// Reads with a present MAPQ below `min_mapq` are left out of every count.
/// Pass 0 to count every read, as PEPATAC's `bamQC.py` does; pass 30 for the
/// ENCODE "uniquely mapping" prefilter (`samtools view -q 30`). Reads with
/// MAPQ 255 ("not available") always pass.
pub fn compute_bam_qc_parallel(
    bam_path: &Path,
    num_threads: usize,
    min_mapq: u8,
) -> Result<BamQcResult, Box<dyn Error>> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(num_threads)
        .build()?;

    let mut reader = bam::io::indexed_reader::Builder::default()
        .build_from_path(bam_path)?;
    let header = reader.read_header()?;

    let chromosomes: Vec<String> = header
        .reference_sequences()
        .iter()
        .map(|(name, _)| String::from_utf8_lossy(name.as_ref()).to_string())
        .collect();

    let results: Vec<ChromResult> = pool.install(|| {
        chromosomes
            .par_iter()
            // One chromosome per task: neighbours chr1, chr2... would share a thread.
            .with_max_len(1)
            .filter_map(|chrom| {
                match process_chromosome(bam_path, chrom, min_mapq) {
                    Ok(result) => Some(result),
                    Err(_) => None,
                }
            })
            .collect()
    });

    let mut total_reads: u64 = 0;
    let mut total_pairs: u64 = 0;
    let mut dup_count: u64 = 0;
    let mut mito_count: u64 = 0;
    let mut is_paired_data = false;
    let mut m_distinct: u64 = 0;
    let mut m1: u64 = 0;
    let mut m2: u64 = 0;
    let mut duplicate_counts = DuplicateCounts::new();

    for chrom_result in results {
        merge(&mut duplicate_counts, &chrom_result.duplicate_counts);
        total_reads += chrom_result.total_reads;
        total_pairs += chrom_result.num_pairs;
        dup_count += chrom_result.dup_count;
        mito_count += chrom_result.mito_reads;
        if chrom_result.is_paired {
            is_paired_data = true;
        }
        // Count M1/M2/M_DISTINCT per chromosome - no need to store globally
        m_distinct += chrom_result.position_counts.len() as u64;
        for &count in chrom_result.position_counts.values() {
            if count == 1 {
                m1 += 1;
            } else if count == 2 {
                m2 += 1;
            }
        }
    }

    let effective_total = if is_paired_data {
        total_pairs
    } else {
        total_reads - mito_count
    };

    let total_f = effective_total.max(1) as f64;
    let m_distinct_f = m_distinct.max(1) as f64;
    let m2_f = m2.max(1) as f64;

    let nrf = m1 as f64 / total_f;
    let pbc1 = m1 as f64 / m_distinct_f;
    let pbc2 = m1 as f64 / m2_f;

    Ok(BamQcResult {
        total_reads: effective_total,
        distinct: m_distinct,
        m1,
        m2,
        dups: dup_count,
        mito_reads: mito_count,
        nrf,
        pbc1,
        pbc2,
        duplicate_counts,
    })
}

/// Computes library complexity metrics (NRF, PBC1, PBC2) for an indexed BAM.
///
/// Reads with a present MAPQ below `min_mapq` are left out of every count.
/// Pass 0 to count every read, as PEPATAC's `bamQC.py` does; pass 30 for the
/// ENCODE "uniquely mapping" prefilter (`samtools view -q 30`). Reads with
/// MAPQ 255 ("not available") always pass.
pub fn compute_bam_qc(bam_path: &Path, min_mapq: u8) -> Result<BamQcResult, Box<dyn Error>> {
    // Process chromosome-by-chromosome to reduce memory usage.
    // Compute M1/M2/M_DISTINCT per chromosome and sum them.
    // Position keys don't span chromosomes, so this is correct.
    let mut reader = bam::io::indexed_reader::Builder::default()
        .build_from_path(bam_path)?;
    let header = reader.read_header()?;

    let chromosomes: Vec<String> = header
        .reference_sequences()
        .iter()
        .map(|(name, _)| String::from_utf8_lossy(name.as_ref()).to_string())
        .collect();

    let mut total_reads: u64 = 0;
    let mut total_pairs: u64 = 0;
    let mut dup_count: u64 = 0;
    let mut mito_count: u64 = 0;
    let mut is_paired_data = false;
    let mut m_distinct: u64 = 0;
    let mut m1: u64 = 0;
    let mut m2: u64 = 0;
    let mut duplicate_counts = DuplicateCounts::new();

    for chrom in &chromosomes {
        match process_chromosome(bam_path, chrom, min_mapq) {
            Ok(chrom_result) => {
                merge(&mut duplicate_counts, &chrom_result.duplicate_counts);
                total_reads += chrom_result.total_reads;
                total_pairs += chrom_result.num_pairs;
                dup_count += chrom_result.dup_count;
                mito_count += chrom_result.mito_reads;
                if chrom_result.is_paired {
                    is_paired_data = true;
                }
                // Count M1/M2/M_DISTINCT for this chromosome and discard position_counts
                m_distinct += chrom_result.position_counts.len() as u64;
                for &count in chrom_result.position_counts.values() {
                    if count == 1 {
                        m1 += 1;
                    } else if count == 2 {
                        m2 += 1;
                    }
                }
            }
            Err(_) => continue,
        }
    }

    let effective_total = if is_paired_data {
        total_pairs
    } else {
        total_reads - mito_count
    };

    let total_f = effective_total.max(1) as f64;
    let m_distinct_f = m_distinct.max(1) as f64;
    let m2_f = m2.max(1) as f64;

    let nrf = m1 as f64 / total_f;
    let pbc1 = m1 as f64 / m_distinct_f;
    let pbc2 = m1 as f64 / m2_f;

    Ok(BamQcResult {
        total_reads: effective_total,
        distinct: m_distinct,
        m1,
        m2,
        dups: dup_count,
        mito_reads: mito_count,
        nrf,
        pbc1,
        pbc2,
        duplicate_counts,
    })
}

pub fn write_bam_qc_tsv<W: Write>(result: &BamQcResult, writer: &mut W) -> Result<(), Box<dyn Error>> {
    writeln!(
        writer,
        "Total_read_pairs\tDistinct_read_pairs\tOne_read_pair\tTwo_read_pairs\tDuplicate_rate\tMitochondria_reads\tMitochondria_rate\tNRF\tPBC1\tPBC2"
    )?;
    writeln!(
        writer,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        result.total_reads,
        result.distinct,
        result.m1,
        result.m2,
        result.dup_rate(),
        result.mito_reads,
        result.mito_rate(),
        result.nrf,
        result.pbc1,
        result.pbc2
    )?;
    Ok(())
}

/// Two columns, `copies<TAB>reads or fragments`: the input of `preseq lc_extrap -H`.
pub fn write_duplicate_counts<W: Write>(counts: &DuplicateCounts, w: &mut W) -> std::io::Result<()> {
    counts.iter().try_for_each(|(copies, n)| writeln!(w, "{copies}\t{n}"))
}

pub fn run_bam_qc(
    bam_path: &Path,
    output_path: &Path,
    min_mapq: u8,
) -> Result<BamQcResult, Box<dyn Error>> {
    let result = compute_bam_qc(bam_path, min_mapq)?;
    let file = File::create(output_path)?;
    let mut writer = BufWriter::new(file);
    write_bam_qc_tsv(&result, &mut writer)?;
    Ok(result)
}

pub fn run_bam_qc_parallel(
    bam_path: &Path,
    output_path: &Path,
    num_threads: usize,
    min_mapq: u8,
) -> Result<BamQcResult, Box<dyn Error>> {
    let result = compute_bam_qc_parallel(bam_path, num_threads, min_mapq)?;
    let file = File::create(output_path)?;
    let mut writer = BufWriter::new(file);
    write_bam_qc_tsv(&result, &mut writer)?;
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn test_data_path() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .join("tests/data")
    }

    #[test]
    fn test_is_mitochondrial() {
        assert!(is_mitochondrial("chrM"));
        assert!(is_mitochondrial("chrm"));
        assert!(is_mitochondrial("MT"));
        assert!(is_mitochondrial("chrMT"));
        assert!(is_mitochondrial("rCRSd"));
        assert!(!is_mitochondrial("chr1"));
        assert!(!is_mitochondrial("chr22"));
    }

    #[test]
    fn test_compute_bam_qc_small() {
        let bam_path = test_data_path().join("test_chr22_small.bam");
        if !bam_path.exists() {
            eprintln!("Test BAM file not found, skipping: {:?}", bam_path);
            return;
        }
        let result = compute_bam_qc(&bam_path, 0).expect("Failed to compute BAM QC");
        assert!(result.total_reads > 0, "Expected some reads");
        assert!(result.nrf >= 0.0 && result.nrf <= 1.0, "NRF should be between 0 and 1");
        assert!(result.pbc1 >= 0.0 && result.pbc1 <= 1.0, "PBC1 should be between 0 and 1");
    }

    #[test]
    fn test_compute_bam_qc_dummy() {
        let bam_path = test_data_path().join("dummy.bam");
        if !bam_path.exists() {
            eprintln!("Test BAM file not found, skipping: {:?}", bam_path);
            return;
        }
        let result = compute_bam_qc(&bam_path, 0).expect("Failed to compute BAM QC");
        println!("Dummy BAM results: {:?}", result);
    }
}
