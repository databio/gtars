use noodles::bam::io::reader::Query;

use noodles::sam::alignment::Record;
use os_pipe::PipeWriter;

use std::fs::{OpenOptions, create_dir_all};
use std::io;
use std::io::{BufWriter, Write};

use noodles::sam::alignment::record::Flags;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};
use std::sync::{Arc, Mutex};

#[derive(Debug)]
pub enum BAMRecordError {
    IoError(std::io::Error),
    NoFirstRecord,
    IncorrectSel,
}

impl From<std::io::Error> for BAMRecordError {
    fn from(err: std::io::Error) -> Self {
        BAMRecordError::IoError(err)
    }
}

/// Turns the positions of coordinate-sorted reads into ascending positions.
///
/// Reads arrive sorted by alignment start, but the position that is counted (a
/// shifted cut, or an alignment end) is not in that order: a reverse read is cut
/// near its end, so its cut can lie a whole read length (more for a spliced read)
/// past the cut of the next forward read. The counting loops only move forward, so
/// they need the positions in order.
///
/// `reads` yields `(floor, position)`, where `floor` is the lowest position that
/// this read or any later read can have. A position is held back until the floor
/// reaches it, so memory grows with the reads that overlap one place, not with the
/// chromosome, and the order is right for any read length or shift.
struct Ascending<I> {
    reads: I,
    held: BinaryHeap<Reverse<i32>>,
    floor: i32,
    finished: bool,
}

impl<I: Iterator<Item = (i32, i32)>> Ascending<I> {
    fn new(reads: I) -> Self {
        Ascending {
            reads,
            held: BinaryHeap::new(),
            floor: i32::MIN,
            finished: false,
        }
    }
}

impl<I: Iterator<Item = (i32, i32)>> Iterator for Ascending<I> {
    type Item = i32;

    fn next(&mut self) -> Option<i32> {
        loop {
            match self.held.peek() {
                Some(&Reverse(position)) if self.finished || position <= self.floor => {
                    self.held.pop();
                    return Some(position);
                }
                None if self.finished => return None,
                _ => {}
            }
            match self.reads.next() {
                Some((floor, position)) => {
                    assert!(
                        floor >= self.floor,
                        "the BAM file is not sorted by coordinate"
                    );
                    self.floor = floor;
                    self.held.push(Reverse(position));
                }
                None => self.finished = true,
            }
        }
    }
}

/// This function is a more direct port of smoothFixedStartEndBW from uniwig written in CPP.
/// It allows the user to accumulate reads of either starts or ends.
/// Counts occur between a start coordinate (cutSite) and an end site (endSite) where the endsite is determined based on
/// the level of smoothing.
/// counts are reported over a stepsize (with a default of stepsize = 1).
/// Unlike the original function, it does not write to disk in chunks. it simply returns a vector of accumulated reads.
pub fn start_end_counts(
    starts_vector: &[(i32, i32)],
    chrom_size: i32,
    smoothsize: i32,
    stepsize: i32,
) -> (Vec<u32>, Vec<i32>) {
    let mut v_coordinate_positions: Vec<i32> = Vec::new(); // these are the final coordinates after any adjustments
    let mut v_coord_counts: Vec<u32> = Vec::new(); // u8 stores 0:255 This may be insufficient. u16 max is 65535

    let mut coordinate_position = 1;

    let mut count: i32 = 0;

    let mut coordinate_value: (i32, i32);
    let mut prev_coordinate_value = 0;

    let mut adjusted_start_site: (i32, i32);
    let mut current_end_site: (i32, i32);

    let mut collected_end_sites: Vec<(i32, i32)> = Vec::new();
    let mut collected_counts: Vec<i32> = Vec::new();
    adjusted_start_site = starts_vector[0]; // get first coordinate position
    let original_position = adjusted_start_site.0; // Store original cut position before adjustment

    adjusted_start_site.0 = (original_position - smoothsize).max(1);

    //Initial count for inital adjusted site
    let current_score = adjusted_start_site.1;
    collected_counts.insert(0, current_score);
    count += current_score;

    current_end_site = adjusted_start_site;
    // End site is based on original position, not clamped start
    // If end site exceeds chrom_size, it will never be reached during iteration,
    // so the count contribution remains until the chromosome ends
    current_end_site.0 = original_position + smoothsize + 1;

    while coordinate_position < adjusted_start_site.0 {
        // Just skip until we reach the initial adjusted start position
        // Note that this function will not return 0s at locations before the initial start site
        coordinate_position += stepsize;
    }

    for coord in starts_vector.iter().skip(1) {
        // Skip the first item because we are already accounting for it above.
        coordinate_value = *coord;
        let original_position = coordinate_value.0; // Store original cut position
        adjusted_start_site = coordinate_value;
        adjusted_start_site.0 = (original_position - smoothsize).max(1);

        let mut new_end_site = adjusted_start_site;
        // End site is based on original position, not clamped start
        new_end_site.0 = original_position + smoothsize + 1;
        collected_end_sites.push(new_end_site);

        if adjusted_start_site.0 == prev_coordinate_value {
            let current_score = adjusted_start_site.1;
            collected_counts.insert(0, current_score); // needed to later decrement in the correct order
            count += current_score;
            continue;
        }

        while coordinate_position < adjusted_start_site.0 {
            while current_end_site.0 == coordinate_position {
                let most_recent_score = collected_counts.remove(0);
                count -= most_recent_score; // need to decrement the most recent additon, else we will have some remainder trailing until the next endsite.
                if count < 0 {
                    count = 0;
                }

                if collected_end_sites.last().is_none() {
                    current_end_site.0 = 0;
                } else {
                    current_end_site = collected_end_sites.remove(0)
                }
            }

            if coordinate_position % stepsize == 0 {
                // Step size defaults to 1, so report every value
                v_coord_counts.push(count as u32);
                v_coordinate_positions.push(coordinate_position);
            }

            coordinate_position += 1;
        }

        let current_score = adjusted_start_site.1;
        collected_counts.insert(0, current_score); // needed to later decrement in the correct order
        count += current_score;
        prev_coordinate_value = adjusted_start_site.0;
    }

    if coordinate_position > chrom_size {
        eprintln!(
            "Chromosome extends beyond defined chromosome in chrom.sizes file {} vs {}",
            coordinate_position, chrom_size
        );
    }

    while coordinate_position <= chrom_size {
        // Apply a bound to push the final coordinates otherwise it will become truncated.

        while current_end_site.0 == coordinate_position {
            let most_recent_score = collected_counts.remove(0);
            count -= most_recent_score; // need to decrement the most recent addition, else we will have some remainder trailing until the next endsite.
            if count < 0 {
                count = 0;
            }

            if collected_end_sites.last().is_none() {
                current_end_site.0 = 0;
            } else {
                current_end_site = collected_end_sites.remove(0)
            }
        }

        if coordinate_position % stepsize == 0 {
            // Step size defaults to 1, so report every value
            v_coord_counts.push(count as u32);
            v_coordinate_positions.push(coordinate_position);
        }

        coordinate_position += 1;
    }

    (v_coord_counts, v_coordinate_positions)
}

/// This function is a more direct port of fixedCoreBW from uniwig written in CPP
/// It allows the user to accumulate reads across paired starts and ends.
/// Counts occur between a start coordinate (cutSite) and an end site (endSite) where the endsite is determined based on
/// the paired ends.
/// Counts are reported over a stepsize (with a default of stepsize = 1)
/// Unlike the original function, it does not write to disk in chunks. it simply returns a vector of accumulated reads.
#[allow(unused_variables)]
pub fn core_counts(
    starts_vector: &[(i32, i32)],
    ends_vector: &[(i32, i32)],
    chrom_size: i32,
    stepsize: i32,
) -> (Vec<u32>, Vec<i32>) {
    let mut v_coordinate_positions: Vec<i32> = Vec::new(); // these are the final coordinates after any adjustments
    let mut v_coord_counts: Vec<u32> = Vec::new(); // u8 stores 0:255 This may be insufficient. u16 max is 65535

    let mut coordinate_position = 1;

    let mut count = 0;

    let mut coordinate_value: (i32, i32);
    let mut prev_coordinate_value = 0;

    let mut current_start_site: (i32, i32);
    let mut current_end_site: (i32, i32);

    let mut collected_end_sites: Vec<(i32, i32)> = Vec::new();
    let mut collected_counts: Vec<i32> = Vec::new();

    current_start_site = starts_vector[0]; // get first coordinate position
    // An end `e` is the last covered 1-based position (BED end, kept as is by
    // the reader), so the count drops at `e + 1`. Every end site is stored
    // that way, here and when collected below.
    current_end_site = ends_vector[0];
    current_end_site.0 += 1;

    if current_start_site.0 < 1 {
        current_start_site.0 = 1;
    }

    //Initial count for initial adjusted site
    let current_score = current_start_site.1;
    collected_counts.insert(0, current_score);
    count += current_score;

    while coordinate_position < current_start_site.0 {
        // Just skip until we reach the initial adjusted start position
        // Note that this function will not return 0s at locations before the initial start site
        coordinate_position += stepsize;
    }

    for (index, coord) in starts_vector.iter().enumerate() {
        if index == 0 {
            continue; // allows us to skip the first start and end (since they are already accounted for, don't use skip(1) above without fixing index )
        }
        coordinate_value = *coord;
        current_start_site = coordinate_value;

        if current_start_site.0 < 1 {
            current_start_site.0 = 1;
        }

        let current_index = index;

        let (end, end_score) = ends_vector[current_index];
        collected_end_sites.push((end + 1, end_score));

        if current_start_site.0 == prev_coordinate_value {
            let current_score = current_start_site.1;
            collected_counts.insert(0, current_score); // needed to later decrement in the correct order
            count += current_score;
            continue;
        }

        while coordinate_position < current_start_site.0 {
            while current_end_site.0 == coordinate_position {
                let most_recent_score = collected_counts.remove(0);
                count -= most_recent_score; // need to decrement the most recent addition, else we will have some remainder trailing until the next endsite.
                if count < 0 {
                    count = 0;
                }
                if collected_end_sites.last().is_none() {
                    current_end_site.0 = 0;
                } else {
                    current_end_site = collected_end_sites.remove(0)
                }
            }

            if coordinate_position % stepsize == 0 {
                // Step size defaults to 1, so report every value
                v_coord_counts.push(count as u32);
                v_coordinate_positions.push(coordinate_position);
            }

            coordinate_position += 1;
        }

        let current_score = current_start_site.1;
        count += current_score;
        collected_counts.insert(0, current_score); // needed to later decrement in the correct order

        prev_coordinate_value = current_start_site.0;
    }

    if coordinate_position > chrom_size {
        eprintln!(
            "Chromosome extends beyond defined chromosome in chrom.sizes file {} vs {}",
            coordinate_position, chrom_size
        );
    }

    while coordinate_position <= chrom_size {
        while current_end_site.0 == coordinate_position {
            let most_recent_score = collected_counts.remove(0);
            count -= most_recent_score;
            if count < 0 {
                count = 0;
            }
            if collected_end_sites.last().is_none() {
                current_end_site.0 = 0;
            } else {
                current_end_site = collected_end_sites.remove(0)
            }
        }

        if coordinate_position % stepsize == 0 {
            // Step size defaults to 1, so report every value
            v_coord_counts.push(count as u32);
            v_coordinate_positions.push(coordinate_position);
        }

        coordinate_position += 1;
    }

    (v_coord_counts, v_coordinate_positions)
}

/// Instead of counting based on in-memory chromosomes, this method takes a buffered reader and iterates
/// Primarily for use to count sequence reads in bam files.
/// This sends directly to a file without using a producer/consumer workflow
/// FIXED STEP
#[allow(clippy::too_many_arguments)]
pub fn fixed_start_end_counts_bam(
    records: &mut Box<Query<noodles::bgzf::reader::Reader<std::fs::File>>>,
    chrom_size: i32,
    smoothsize: i32,
    stepsize: i32,
    output_type: &str,
    chromosome_name: &String,
    bwfileheader: &str,
    out_sel: &str,
    std_out_sel: bool,
) -> (Vec<u32>, Vec<i32>) {
    //let vin_iter = starts_vector.iter();

    let mut v_coordinate_positions: Vec<i32> = Vec::new(); // these are the final coordinates after any adjustments
    let v_coord_counts: Vec<u32> = Vec::new(); // u8 stores 0:255 This may be insufficient. u16 max is 65535

    let mut coordinate_position = 1;

    let mut count: i32 = 0;

    let mut prev_coordinate_value = 0;

    let mut current_end_site: i32;

    let mut collected_end_sites: Vec<i32> = Vec::new();

    let first_record = records.next().unwrap().unwrap();

    let mut adjusted_start_site: i32 = match out_sel {
        "start" => first_record.alignment_start().unwrap().unwrap().get() as i32,
        "end" => first_record.alignment_end().unwrap().unwrap().get() as i32,
        _ => {
            panic!("unknown output selection must be either 'start', 'end', 'core'")
        }
    };

    //adjusted_start_site = first_record.alignment_start().unwrap().unwrap().get() as i32; // get first coordinate position

    // Store original position before adjusting
    let original_position = adjusted_start_site;
    adjusted_start_site = (original_position - smoothsize).max(1);

    //SETUP OUTPUT FILE HERE BECAUSE WE NEED TO KNOW INITIAL VALUES
    let file = set_up_file_output(
        output_type,
        adjusted_start_site,
        chromosome_name,
        bwfileheader,
        stepsize,
        out_sel,
        std_out_sel,
    );
    let file = file.unwrap();
    let mut buf = BufWriter::new(file);

    // End site is based on original position, not clamped start
    current_end_site = original_position + smoothsize + 1;

    while coordinate_position < adjusted_start_site {
        // Just skip until we reach the initial adjusted start position
        // Note that this function will not return 0s at locations before the initial start site
        coordinate_position += stepsize;
    }

    for coord in records {
        let coordinate_value: i32 = match out_sel {
            "start" => coord.unwrap().alignment_start().unwrap().unwrap().get() as i32,
            "end" => coord.unwrap().alignment_end().unwrap().unwrap().get() as i32,
            _ => {
                panic!("unknown output selection must be either 'start', 'end', 'core'")
            }
        };

        // coordinate_value = coord.unwrap().alignment_start().unwrap().unwrap().get() as i32;

        // Store original position before adjusting
        let original_position = coordinate_value;
        adjusted_start_site = (original_position - smoothsize).max(1);

        let current_score = adjusted_start_site;

        count += current_score;

        // End site is based on original position, not clamped start
        let new_end_site = original_position + smoothsize + 1;
        collected_end_sites.push(new_end_site);

        if adjusted_start_site == prev_coordinate_value {
            continue;
        }

        while coordinate_position < adjusted_start_site {
            while current_end_site == coordinate_position {
                count -= current_score;

                if count < 0 {
                    count = 0;
                }

                if collected_end_sites.last().is_none() {
                    current_end_site = 0;
                } else {
                    current_end_site = collected_end_sites.remove(0)
                }
            }

            if coordinate_position % stepsize == 0 {
                // Step size defaults to 1, so report every value
                //v_coord_counts.push(count as u32);

                match output_type {
                    "wig" => {
                        writeln!(&mut buf, "{}", count).unwrap();
                    }
                    "bedgraph" => {
                        writeln!(
                            &mut buf,
                            "{}\t{}\t{}\t{}",
                            chromosome_name, adjusted_start_site, current_end_site, count
                        )
                        .unwrap();
                    }
                    _ => {}
                }

                v_coordinate_positions.push(coordinate_position);
            }

            coordinate_position += 1;
        }

        prev_coordinate_value = adjusted_start_site;
    }

    count += 1; // We must add 1 extra value here so that our calculation during the tail as we close out the end sites does not go negative.
    // this is because the code above subtracts twice during the INITIAL end site closure. So we are missing one count and need to make it up else we go negative.

    if coordinate_position > chrom_size {
        eprintln!(
            "Chromosome extends beyond defined chromosome in chrom.sizes file {} vs {}",
            coordinate_position, chrom_size
        );
    }

    while coordinate_position <= chrom_size {
        // Apply a bound to push the final coordinates otherwise it will become truncated.

        while current_end_site == coordinate_position {
            let current_score = adjusted_start_site;
            count -= current_score;
            if count < 0 {
                count = 0;
            }

            if collected_end_sites.last().is_none() {
                current_end_site = 0;
            } else {
                current_end_site = collected_end_sites.remove(0)
            }
        }

        if coordinate_position % stepsize == 0 {
            // Step size defaults to 1, so report every value
            //v_coord_counts.push(count as u32);
            match output_type {
                "wig" => {
                    writeln!(&mut buf, "{}", count).unwrap();
                }

                "bedgraph" => {
                    writeln!(
                        &mut buf,
                        "{}\t{}\t{}\t{}",
                        chromosome_name, adjusted_start_site, current_end_site, count
                    )
                    .unwrap();
                }

                _ => {}
            }
            v_coordinate_positions.push(coordinate_position);
        }

        coordinate_position += 1;
    }

    buf.flush().unwrap();
    //println!("FInished with fixed_start_end_counts_bam");
    (v_coord_counts, v_coordinate_positions)
}

/// Instead of counting based on in-memory chromosomes, this method takes a buffered reader and iterates
/// Primarily for use to count sequence reads in bam files.
/// FIXED STEP
pub fn fixed_core_counts_bam_to_bw(
    records: &mut Box<Query<noodles::bgzf::reader::Reader<std::fs::File>>>,
    chrom_size: i32,
    stepsize: i32,
    chromosome_name: &String,
    write_fd: Arc<Mutex<PipeWriter>>,
) -> Result<(), BAMRecordError> {
    let mut write_lock = write_fd.lock().unwrap(); // Acquire lock for writing
    let mut writer = BufWriter::new(&mut *write_lock);

    let mut coordinate_position = 1;
    let mut count: i32 = 0;
    let mut prev_coordinate_value = 0;

    let mut collected_end_sites: Vec<i32> = Vec::new();

    let first_record_option = records.next();

    let first_record = match first_record_option {
        Some(Ok(record)) => record, // Extract the record
        Some(Err(err)) => {
            // Handle the error
            eprintln!(
                "Error reading the first record for chrom: {} {:?} Skipping...",
                chromosome_name, err
            );
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord); // Example error handling
        }
        None => {
            // Handle no records
            eprintln!(
                "Error reading the first record for chrom: {} Skipping...",
                chromosome_name
            );
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord);
        }
    };

    let mut current_start_site = first_record.alignment_start().unwrap().unwrap().get() as i32;
    // alignment_end is the last covered 1-based position, so the count drops
    // at alignment_end + 1. Every end site is stored that way.
    let mut current_end_site = first_record.alignment_end().unwrap().unwrap().get() as i32 + 1;

    if current_start_site < 1 {
        current_start_site = 1;
    }

    while coordinate_position < current_start_site {
        // Just skip until we reach the initial adjusted start position
        // Note that this function will not return 0s at locations before the initial start site
        coordinate_position += stepsize;
    }

    for coord in records {
        let unwrapped_coord = coord.unwrap().clone();
        let mut current_start_site =
            unwrapped_coord.alignment_start().unwrap().unwrap().get() as i32;
        let new_end_site = unwrapped_coord.alignment_end().unwrap().unwrap().get() as i32 + 1;

        count += 1;

        if current_start_site < 1 {
            current_start_site = 1;
        }

        collected_end_sites.push(new_end_site);

        if current_start_site == prev_coordinate_value {
            continue;
        }

        while coordinate_position < current_start_site {
            while current_end_site == coordinate_position {
                count -= 1;
                if count < 0 {
                    count = 0;
                }

                if collected_end_sites.last().is_none() {
                    current_end_site = 0;
                } else {
                    current_end_site = collected_end_sites.remove(0)
                }
            }

            if coordinate_position % stepsize == 0 {
                let single_line = format!(
                    "{}\t{}\t{}\t{}\n",
                    chromosome_name,
                    coordinate_position,
                    coordinate_position + 1,
                    count
                );
                writer.write_all(single_line.as_bytes())?;
                writer.flush()?;
            }

            coordinate_position += 1;
        }

        prev_coordinate_value = current_start_site;
    }
    count += 1; // We must add 1 extra value here so that our calculation during the tail as we close out the end sites does not go negative.
    // this is because the code above subtracts twice during the INITIAL end site closure. So we are missing one count and need to make it up else we go negative.

    if coordinate_position > chrom_size {
        eprintln!(
            "Chromosome extends beyond defined chromosome in chrom.sizes file {} vs {}",
            coordinate_position, chrom_size
        );
    }

    while coordinate_position <= chrom_size {
        // Apply a bound to push the final coordinates otherwise it will become truncated.

        while current_end_site == coordinate_position {
            count -= 1;
            if count < 0 {
                count = 0;
            }

            if collected_end_sites.last().is_none() {
                current_end_site = 0;
            } else {
                current_end_site = collected_end_sites.remove(0)
            }
        }

        if coordinate_position % stepsize == 0 {
            // Step size defaults to 1, so report every value
            let single_line = format!(
                "{}\t{}\t{}\t{}\n",
                chromosome_name,
                coordinate_position,
                coordinate_position + 1,
                count
            );
            writer.write_all(single_line.as_bytes())?;
            writer.flush()?;
        }

        coordinate_position += 1;
    }
    Ok(())
}

///Instead of counting based on in-memory chromosomes, this method takes a buffered reader and iterates
/// Primarily for use to count sequence reads in bam files.
/// FIXED STEP
pub fn fixed_start_end_counts_bam_to_bw(
    records: &mut Box<Query<noodles::bgzf::reader::Reader<std::fs::File>>>,
    chrom_size: i32,
    smoothsize: i32,
    stepsize: i32,
    chromosome_name: &String,
    out_sel: &str,
    write_fd: Arc<Mutex<PipeWriter>>,
) -> Result<(), BAMRecordError> {
    //eprintln!("BEGIN FIXEDSTART COUNTS");
    let mut write_lock = write_fd.lock().unwrap(); // Acquire lock for writing
    let mut writer = BufWriter::new(&mut *write_lock);
    //let mut writer = std::io::BufWriter::new(unsafe { std::fs::File::from_raw_fd(write_fd.as_raw_fd()) });
    //let vin_iter = starts_vector.iter();

    //let mut vec_lines: Vec<String> = Vec::new();
    //let mut bedgraphlines = String::new();

    let mut coordinate_position = 1;

    let mut count: i32 = 0;

    let mut prev_coordinate_value = 0;

    let mut current_end_site: i32;

    let mut collected_end_sites: Vec<i32> = Vec::new();

    let first_record_option = records.next();

    let first_record = match first_record_option {
        Some(Ok(record)) => record, // Extract the record
        Some(Err(err)) => {
            // Handle the error
            eprintln!(
                "Error reading the first record for chrom: {} {:?} Skipping...",
                chromosome_name, err
            );
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord); // Example error handling
        }
        None => {
            // Handle no records
            eprintln!(
                "Error reading the first record for chrom: {} Skipping...",
                chromosome_name
            );
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord);
        }
    };

    let mut adjusted_start_site: i32 = match out_sel {
        "start" => first_record.alignment_start().unwrap().unwrap().get() as i32,
        "end" => first_record.alignment_end().unwrap().unwrap().get() as i32,
        _ => {
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::IncorrectSel); // Example error handling
            //panic!("unknown output selection must be either 'start', 'end', 'core'")
        }
    };

    // Store original position before adjusting
    let original_position = adjusted_start_site;
    adjusted_start_site = (original_position - smoothsize).max(1);

    // End site is based on original position, not clamped start
    current_end_site = (original_position + smoothsize + 1).min(chrom_size);

    while coordinate_position < adjusted_start_site {
        // Just skip until we reach the initial adjusted start position
        // Note that this function will not return 0s at locations before the initial start site
        coordinate_position += stepsize;
    }

    for coord in records {
        let coordinate_value: i32 = match out_sel {
            "start" => coord.unwrap().alignment_start().unwrap().unwrap().get() as i32,
            "end" => coord.unwrap().alignment_end().unwrap().unwrap().get() as i32,
            _ => {
                writer.write_all(b"\n").unwrap();
                writer.flush().unwrap();
                return Err(BAMRecordError::IncorrectSel);
                //panic!("unknown output selection must be either 'start', 'end', 'core'")
            }
        };

        // coordinate_value = coord.unwrap().alignment_start().unwrap().unwrap().get() as i32;

        // Store original position before adjusting
        let original_position = coordinate_value;
        adjusted_start_site = (original_position - smoothsize).max(1);

        count += 1;

        // End site is based on original position, not clamped start
        let new_end_site = (original_position + smoothsize + 1).min(chrom_size);
        collected_end_sites.push(new_end_site);

        if adjusted_start_site == prev_coordinate_value {
            continue;
        }

        while coordinate_position < adjusted_start_site {
            while current_end_site == coordinate_position {
                count -= 1;

                if count < 0 {
                    count = 0;
                }

                if collected_end_sites.last().is_none() {
                    current_end_site = 0;
                } else {
                    current_end_site = collected_end_sites.remove(0)
                }
            }

            if coordinate_position % stepsize == 0 {
                let single_line = format!(
                    "{}\t{}\t{}\t{}\n",
                    chromosome_name,
                    coordinate_position,
                    coordinate_position + 1,
                    count
                );
                writer.write_all(single_line.as_bytes())?;
                writer.flush()?;
                //eprintln!("{}",single_line);
            }

            coordinate_position += 1;
        }

        prev_coordinate_value = adjusted_start_site;
    }

    count += 1; // We must add 1 extra value here so that our calculation during the tail as we close out the end sites does not go negative.
    // this is because the code above subtracts twice during the INITIAL end site closure. So we are missing one count and need to make it up else we go negative.

    if coordinate_position > chrom_size {
        eprintln!(
            "Chromosome extends beyond defined chromosome in chrom.sizes file {} vs {}",
            coordinate_position, chrom_size
        );
    }

    while coordinate_position <= chrom_size {
        // Apply a bound to push the final coordinates otherwise it will become truncated.

        while current_end_site == coordinate_position {
            count -= 1;
            if count < 0 {
                count = 0;
            }

            if collected_end_sites.last().is_none() {
                current_end_site = 0;
            } else {
                current_end_site = collected_end_sites.remove(0)
            }
        }

        if coordinate_position % stepsize == 0 {
            // Step size defaults to 1, so report every value
            let single_line = format!(
                "{}\t{}\t{}\t{}\n",
                chromosome_name,
                coordinate_position,
                coordinate_position + 1,
                count
            );
            writer.write_all(single_line.as_bytes())?;
            writer.flush()?;
            //eprintln!("{}",single_line);
        }

        coordinate_position += 1;
    }

    drop(writer);

    Ok(())
}

/// Variable counting function, used specifically for bam input to bw output
/// Writes a variable step bedgraph line by line
/// Used in producer/consumer workflow
pub fn variable_start_end_counts_bam_to_bw(
    records: &mut Box<Query<noodles::bgzf::reader::Reader<std::fs::File>>>,
    chrom_size: i32,
    smoothsize: i32,
    stepsize: i32,
    chromosome_name: &String,
    out_sel: &str,
    write_fd: Arc<Mutex<PipeWriter>>,
) -> Result<(), BAMRecordError> {
    let mut write_lock = write_fd.lock().unwrap(); // Acquire lock for writing
    let mut writer = BufWriter::new(&mut *write_lock);

    let mut coordinate_position = 1;

    let mut prev_count: i32 = 0;
    let mut count: i32 = 0;

    let mut prev_coordinate_value = 0;

    let mut current_end_site: i32;
    let mut bg_prev_coord: i32 = 0; // keep track of which coordinate had a switch in count.

    let mut collected_end_sites: Vec<i32> = Vec::new();

    let first_record_option = records.next();

    let first_record = match first_record_option {
        Some(Ok(record)) => record, // Extract the record
        Some(Err(err)) => {
            // Handle the error
            eprintln!(
                "Error reading the first record for {} chrom: {} {:?} Skipping...",
                out_sel, chromosome_name, err
            );
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord); // Example error handling
        }
        None => {
            // Handle no records
            eprintln!(
                "No records for {} chrom: {} Skipping...",
                out_sel, chromosome_name
            );
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord);
        }
    };

    if !matches!(out_sel, "start" | "end") {
        writer.write_all(b"\n").unwrap();
        writer.flush().unwrap();
        drop(writer);
        return Err(BAMRecordError::IncorrectSel);
    }

    // Alignment ends are not in read order when read lengths differ
    let mut positions = Ascending::new(
        std::iter::once(Ok(first_record))
            .chain(records.by_ref())
            .map(|record| {
                let record = record.unwrap();
                let start = record.alignment_start().unwrap().unwrap().get() as i32;
                match out_sel {
                    "start" => (start, start),
                    // a read without aligned bases ends one base before its start
                    _ => {
                        let end = record.alignment_end().unwrap().unwrap().get() as i32;
                        (start - 1, end)
                    }
                }
            }),
    );

    let mut adjusted_start_site: i32 = match positions.next() {
        Some(position) => position,
        None => return Ok(()),
    };

    // Store original position before adjusting
    let original_position = adjusted_start_site;
    adjusted_start_site = (original_position - smoothsize).max(1);

    // End site is based on original position, not clamped start
    current_end_site = (original_position + smoothsize + 1).min(chrom_size);

    while coordinate_position < adjusted_start_site {
        // Just skip until we reach the initial adjusted start position
        // Note that this function will not return 0s at locations before the initial start site
        coordinate_position += stepsize;
    }

    for original_position in positions {
        adjusted_start_site = (original_position - smoothsize).max(1);

        //eprintln!("coordinate_value {} adjusted start {}", coordinate_value, adjusted_start_site);

        count += 1;

        // End site is based on original position, not clamped start
        let new_end_site = (original_position + smoothsize + 1).min(chrom_size);
        collected_end_sites.push(new_end_site);

        if adjusted_start_site == prev_coordinate_value {
            continue;
        }

        while coordinate_position < adjusted_start_site {
            while current_end_site == coordinate_position {
                count -= 1;

                //prev_end_site = current_end_site;

                if count < 0 {
                    count = 0;
                }

                if collected_end_sites.last().is_none() {
                    current_end_site = 0;
                } else {
                    current_end_site = collected_end_sites.remove(0)
                }
            }

            if count != prev_count {
                let single_line = format!(
                    "{}\t{}\t{}\t{}\n",
                    chromosome_name, bg_prev_coord, coordinate_position, prev_count
                );
                writer.write_all(single_line.as_bytes())?;
                writer.flush()?;
                //eprintln!("{}\n",single_line);
                //eprintln!("count {} Current Endsite {} adjusted Start {} Coordnate pos {} prev end site {}, bg_prev_coord {}\n", count,current_end_site,adjusted_start_site,coordinate_position, prev_end_site, bg_prev_coord);

                prev_count = count;
                bg_prev_coord = coordinate_position;
            }

            coordinate_position += 1;
        }

        prev_coordinate_value = adjusted_start_site;
    }

    count += 1; // We must add 1 extra value here so that our calculation during the tail as we close out the end sites does not go negative.
    // this is because the code above subtracts twice during the INITIAL end site closure. So we are missing one count and need to make it up else we go negative.

    if coordinate_position > chrom_size {
        eprintln!(
            "Chromosome extends beyond defined chromosome in chrom.sizes file {} vs {}",
            coordinate_position, chrom_size
        );
    }

    while coordinate_position <= chrom_size {
        // Apply a bound to push the final coordinates otherwise it will become truncated.

        while current_end_site == coordinate_position {
            count -= 1;
            //prev_end_site = current_end_site;
            if count < 0 {
                count = 0;
            }

            if collected_end_sites.last().is_none() {
                current_end_site = 0;
            } else {
                current_end_site = collected_end_sites.remove(0)
            }
        }

        if count != prev_count {
            let single_line = format!(
                "{}\t{}\t{}\t{}\n",
                chromosome_name, bg_prev_coord, coordinate_position, prev_count
            );
            writer.write_all(single_line.as_bytes())?;
            writer.flush()?;
            //eprintln!("{}",single_line);
            //eprintln!("count {} Current Endsite {} adjusted Start {} Coordnate pos {} prev end site {}, bg_prev_coord {}\n", count,current_end_site,adjusted_start_site,coordinate_position, prev_end_site, bg_prev_coord);

            prev_count = count;
            bg_prev_coord = coordinate_position;
        }

        coordinate_position += 1;
    }

    drop(writer);

    Ok(())
}

/// Variable counting for CORE, writes line by line in bedgraph format
/// Used in producer/consumer workflow
pub fn variable_core_counts_bam_to_bw(
    records: &mut Box<Query<noodles::bgzf::reader::Reader<std::fs::File>>>,
    chrom_size: i32,
    stepsize: i32,
    chromosome_name: &String,
    write_fd: Arc<Mutex<PipeWriter>>,
) -> Result<(), BAMRecordError> {
    let mut write_lock = write_fd.lock().unwrap(); // Acquire lock for writing
    let mut writer = BufWriter::new(&mut *write_lock);

    let mut coordinate_position = 1;
    let mut prev_count: i32 = 0;
    let mut count: i32 = 0;
    let mut prev_coordinate_value = 0;
    let mut bg_prev_coord: i32 = 0;
    // Ends are not in read order when read lengths differ, so take the nearest first
    let mut collected_end_sites: BinaryHeap<Reverse<i32>> = BinaryHeap::new();

    let first_record_option = records.next();

    let first_record = match first_record_option {
        Some(Ok(record)) => record, // Extract the record
        Some(Err(err)) => {
            // Handle the error
            eprintln!(
                "Error reading the first record for core chrom: {} {:?} Skipping...",
                chromosome_name, err
            );
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord); // Example error handling
        }
        None => {
            // Handle no records
            eprintln!("No records for core chrom: {} Skipping...", chromosome_name);
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord);
        }
    };

    let mut current_start_site = first_record.alignment_start().unwrap().unwrap().get() as i32;
    // alignment_end is the last covered 1-based position, so the count drops
    // at alignment_end + 1. Every end site is stored that way.
    let mut current_end_site = first_record.alignment_end().unwrap().unwrap().get() as i32 + 1;

    if current_start_site < 1 {
        current_start_site = 1;
    }

    while coordinate_position < current_start_site {
        // Just skip until we reach the initial adjusted start position
        // Note that this function will not return 0s at locations before the initial start site
        coordinate_position += stepsize;
    }

    for coord in records {
        let unwrapped_coord = coord.unwrap().clone();
        let mut current_start_site =
            unwrapped_coord.alignment_start().unwrap().unwrap().get() as i32;
        let new_end_site = unwrapped_coord.alignment_end().unwrap().unwrap().get() as i32 + 1;

        count += 1;

        if current_start_site < 1 {
            current_start_site = 1;
        }

        if new_end_site < current_end_site {
            collected_end_sites.push(Reverse(current_end_site));
            current_end_site = new_end_site;
        } else {
            collected_end_sites.push(Reverse(new_end_site));
        }

        if current_start_site == prev_coordinate_value {
            continue;
        }

        while coordinate_position < current_start_site {
            while current_end_site == coordinate_position {
                count -= 1;
                if count < 0 {
                    count = 0;
                }

                current_end_site = collected_end_sites.pop().map_or(0, |Reverse(end)| end);
            }

            if count != prev_count {
                let single_line = format!(
                    "{}\t{}\t{}\t{}\n",
                    chromosome_name, bg_prev_coord, coordinate_position, count
                );
                writer.write_all(single_line.as_bytes())?;
                writer.flush()?;
                //eprintln!("{}\n",single_line);
                //eprintln!("count {} Current Endsite {} adjusted Start {} Coordnate pos {} prev end site {}, bg_prev_coord {}\n", count,current_end_site,adjusted_start_site,coordinate_position, prev_end_site, bg_prev_coord);

                prev_count = count;
                bg_prev_coord = coordinate_position;
            }

            coordinate_position += 1;
        }

        prev_coordinate_value = current_start_site;
    }
    count += 1; // We must add 1 extra value here so that our calculation during the tail as we close out the end sites does not go negative.
    // this is because the code above subtracts twice during the INITIAL end site closure. So we are missing one count and need to make it up else we go negative.

    if coordinate_position > chrom_size {
        eprintln!(
            "Chromosome extends beyond defined chromosome in chrom.sizes file {} vs {}",
            coordinate_position, chrom_size
        );
    }

    while coordinate_position <= chrom_size {
        // Apply a bound to push the final coordinates otherwise it will become truncated.

        while current_end_site == coordinate_position {
            count -= 1;
            if count < 0 {
                count = 0;
            }

            current_end_site = collected_end_sites.pop().map_or(0, |Reverse(end)| end);
        }

        if count != prev_count {
            let single_line = format!(
                "{}\t{}\t{}\t{}\n",
                chromosome_name, bg_prev_coord, coordinate_position, count
            );
            writer.write_all(single_line.as_bytes())?;
            writer.flush()?;
            //eprintln!("{}",single_line);
            //eprintln!("count {} Current Endsite {} adjusted Start {} Coordnate pos {} prev end site {}, bg_prev_coord {}\n", count,current_end_site,adjusted_start_site,coordinate_position, prev_end_site, bg_prev_coord);

            prev_count = count;
            bg_prev_coord = coordinate_position;
        }

        coordinate_position += 1;
    }

    drop(writer);

    Ok(())
}

/// Whether a shifted cut sits on a real base of a chromosome of this length.
///
/// A chromosome holds positions `0 .. chrom_size - 1`. The Tn5 shift in [`get_shifted_pos`] knows
/// nothing of the chromosome, so a forward read in the last bases of a contig gives a cut at or past
/// its length, and a reverse read ending in its first bases gives a negative one.
pub fn cut_is_placeable(shifted_pos: i32, chrom_size: i32) -> bool {
    shifted_pos >= 0 && shifted_pos < chrom_size
}

/// Though this is in the counting.rs file because it shares code with other counting functions, this simply reports the
/// shifted sequence reads to a bed file.
/// Ported from bamSitesToWig.py found in PEPATAC
///
/// A cut the shift puts off the chromosome (see [`cut_is_placeable`]) sits on no real base: no
/// bigWig can hold it, and its row would leave the chromosome. It is skipped, counted and reported,
/// and the count is returned. The window of every other cut is written whole, even where it runs
/// past an end, because readers take the cut back out of the row as `end - smoothsize`.
pub fn bam_to_bed_no_counts(
    records: &mut Box<Query<noodles::bgzf::reader::Reader<std::fs::File>>>,
    smoothsize: i32,
    chromosome_name: &String,
    chrom_size: i32,
    write_fd: Arc<Mutex<PipeWriter>>,
) -> Result<u64, BAMRecordError> {
    let mut unplaceable: u64 = 0;
    let mut write_lock = write_fd.lock().unwrap(); // Acquire lock for writing
    let mut writer = BufWriter::new(&mut *write_lock);

    // TODO Use PEEK INSTEAD
    // let first_record_option = records.next();

    // let _first_record = match first_record_option {
    //     Some(Ok(record)) => record, // Extract the record
    //     Some(Err(err)) => {
    //         // Handle the error
    //         eprintln!(
    //             "Error reading the first record for core chrom: {} {:?} Skipping...",
    //             chromosome_name, err
    //         );
    //         writer.write_all(b"\n").unwrap();
    //         writer.flush().unwrap();
    //         drop(writer);
    //         return Err(BAMRecordError::NoFirstRecord); // Example error handling
    //     }
    //     None => {
    //         // Handle no records
    //         eprintln!("No records for core chrom: {} Skipping...", chromosome_name);
    //         writer.write_all(b"\n").unwrap();
    //         writer.flush().unwrap();
    //         drop(writer);
    //         return Err(BAMRecordError::NoFirstRecord);
    //     }
    // };

    // let mut current_start_site = first_record.alignment_start().unwrap().unwrap().get() as i32;
    // let mut current_end_site = first_record.alignment_end().unwrap().unwrap().get() as i32;

    for coord in records {
        let unwrapped_coord = coord.unwrap().clone();

        let strand = match unwrapped_coord.flags().is_reverse_complemented() {
            true => "-",
            false => "+",
        };

        //println!("processing records bam to bed");

        let flags = unwrapped_coord.flags();

        //let shifted_pos: i32;

        let start_site = unwrapped_coord.alignment_start().unwrap().unwrap().get() as i32;

        let end_site = unwrapped_coord.alignment_end().unwrap().unwrap().get() as i32;

        // we must shift the start position by -1 to convert bam/sam 1 based position to bed 0 based pos
        let shifted_pos = get_shifted_pos(&flags, start_site - 1, end_site);

        if !cut_is_placeable(shifted_pos, chrom_size) {
            unplaceable += 1;
            continue;
        }

        // Relevant comment from original bamSitesToWig.py:
        // The bed file needs 6 columns (even though some are dummy)
        // because MACS says so.
        let single_line = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\n",
            chromosome_name,
            shifted_pos - smoothsize,
            shifted_pos + smoothsize,
            "N",
            "0",
            strand,
        );

        //eprintln!("here is shifted with smoothing: {}  {}", shifted_pos - smoothsize, shifted_pos + smoothsize);

        writer.write_all(single_line.as_bytes())?;
        writer.flush()?;
    }

    drop(writer);

    if unplaceable > 0 {
        eprintln!(
            "{}: {} cut(s) fell outside the chromosome (length {}) after the shift and were not written",
            chromosome_name, unplaceable, chrom_size
        );
    }

    Ok(unplaceable)
}

#[allow(clippy::too_many_arguments)]
pub fn variable_shifted_bam_to_bw(
    records: &mut Box<Query<noodles::bgzf::reader::Reader<std::fs::File>>>,
    chrom_size: i32,
    smoothsize: i32,
    stepsize: i32,
    chromosome_name: &String,
    out_sel: &str,
    write_fd: Arc<Mutex<PipeWriter>>,
    bam_scale: f32,
) -> Result<(), BAMRecordError> {
    let mut write_lock = write_fd.lock().unwrap(); // Acquire lock for writing
    let mut writer = BufWriter::new(&mut *write_lock);

    let mut coordinate_position = 0;

    let mut prev_count: f32 = 0.0;
    let mut count: f32 = 0.0;

    let mut prev_coordinate_value = 0;

    let mut current_end_site: i32;
    let mut bg_prev_coord: i32 = 0; // keep track of which coordinate had a switch in count.

    let mut collected_end_sites: VecDeque<i32> = VecDeque::new();

    let first_record_option = records.next();

    let first_record = match first_record_option {
        Some(Ok(record)) => record, // Extract the record
        Some(Err(err)) => {
            // Handle the error
            eprintln!(
                "Error reading the first record for {} chrom: {} {:?} Skipping...",
                out_sel, chromosome_name, err
            );
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord); // Example error handling
        }
        None => {
            // Handle no records
            eprintln!(
                "No records for {} chrom: {} Skipping...",
                out_sel, chromosome_name
            );
            writer.write_all(b"\n").unwrap();
            writer.flush().unwrap();
            drop(writer);
            return Err(BAMRecordError::NoFirstRecord);
        }
    };

    // Shifting by strand takes the cuts out of read order: put them back in order
    let mut cuts = Ascending::new(
        std::iter::once(Ok(first_record))
            .chain(records.by_ref())
            .filter_map(|record| {
                let record = record.unwrap();
                // -1 converts the bam/sam 1 based start to the bedgraph 0 based start
                let start_site = record.alignment_start().unwrap().unwrap().get() as i32 - 1;
                let end_site = record.alignment_end().unwrap().unwrap().get() as i32;
                let cut = get_shifted_pos(&record.flags(), start_site, end_site);
                // The shifts are +4 and -5, so no later cut lies before start_site - 5.
                // A window that ends before the chromosome starts covers no base
                (cut + smoothsize >= 0).then_some((start_site - 5, cut))
            }),
    );

    // The actual cut position, before smoothing and clamping
    let original_position = match cuts.next() {
        Some(cut) => cut,
        None => return Ok(()),
    };
    let mut adjusted_start_site = (original_position - smoothsize).max(0); // 0-based for bedGraph

    // End site is based on original position, not clamped start
    current_end_site = (original_position + smoothsize + 1).min(chrom_size);

    while coordinate_position < adjusted_start_site {
        // Just skip until we reach the initial adjusted start position
        // Note that this function will not return 0s at locations before the initial start site
        coordinate_position += stepsize;
    }

    for original_position in cuts {
        adjusted_start_site = (original_position - smoothsize).max(0); // 0-based for bedGraph

        // End site is based on original position, not clamped start
        let new_end_site = (original_position + smoothsize + 1).min(chrom_size);

        // Cuts are ascending, so this only skips a cut that lies below the first position
        // reported when stepsize > 1.
        if new_end_site < current_end_site || coordinate_position > adjusted_start_site {
            continue;
        } else {
            collected_end_sites.push_back(new_end_site);
        }

        count += 1.0;
        //println!("here is all endsites: {:?}", collected_end_sites);

        if adjusted_start_site == prev_coordinate_value {
            continue;
        }

        while coordinate_position < adjusted_start_site {
            //println!("coordinate_position< adjusted_start_site: {} < {} . here is current endsite: {} ", coordinate_position, adjusted_start_site, current_end_site);
            while current_end_site == coordinate_position {
                //println!("current_end_site == coordinate_position {} = {} adjusted start site: {}", current_end_site, coordinate_position, adjusted_start_site);
                count -= 1.0;

                //prev_end_site = current_end_site;

                if count < 0.0 {
                    count = 0.0;
                }

                current_end_site = collected_end_sites.pop_front().unwrap_or(0);
            }

            if count != prev_count {
                let single_line = format!(
                    "{}\t{}\t{}\t{}\n",
                    chromosome_name,
                    bg_prev_coord,
                    coordinate_position,
                    prev_count / bam_scale
                );
                writer.write_all(single_line.as_bytes())?;
                writer.flush()?;
                //eprintln!("{}\n",single_line);
                //eprintln!("count {} Current Endsite {} adjusted Start {} Coordnate pos {} prev end site {}, bg_prev_coord {}\n", count,current_end_site,adjusted_start_site,coordinate_position, prev_end_site, bg_prev_coord);

                prev_count = count;
                bg_prev_coord = coordinate_position;
            }

            coordinate_position += 1;
        }

        prev_coordinate_value = adjusted_start_site;
    }

    count += 1.0; // We must add 1 extra value here so that our calculation during the tail as we close out the end sites does not go negative.
    // this is because the code above subtracts twice during the INITIAL end site closure. So we are missing one count and need to make it up else we go negative.

    if coordinate_position > chrom_size {
        eprintln!(
            "Chromosome extends beyond defined chromosome in chrom.sizes file {} vs {}",
            coordinate_position, chrom_size
        );
    }

    while coordinate_position <= chrom_size {
        // Apply a bound to push the final coordinates otherwise it will become truncated.

        while current_end_site == coordinate_position {
            count -= 1.0;
            //prev_end_site = current_end_site;
            if count < 0.0 {
                count = 0.0;
            }

            current_end_site = collected_end_sites.pop_front().unwrap_or(0);
        }

        if count != prev_count {
            let single_line = format!(
                "{}\t{}\t{}\t{}\n",
                chromosome_name,
                bg_prev_coord,
                coordinate_position,
                prev_count / bam_scale
            );
            writer.write_all(single_line.as_bytes())?;
            writer.flush()?;
            //eprintln!("{}",single_line);
            //eprintln!("count {} Current Endsite {} adjusted Start {} Coordnate pos {} prev end site {}, bg_prev_coord {}\n", count,current_end_site,adjusted_start_site,coordinate_position, prev_end_site, bg_prev_coord);

            prev_count = count;
            bg_prev_coord = coordinate_position;
        }

        coordinate_position += 1;
    }

    drop(writer);

    Ok(())
}

/// Set up header for wiggle or no header if bedGraph
/// This is for bed/narrowPeak to wiggle/bedGraph workflows.
fn set_up_file_output(
    output_type: &str,
    adjusted_start_site: i32,
    chromosome_name: &String,
    bwfileheader: &str,
    stepsize: i32,
    out_sel: &str,
    std_out_sel: bool,
) -> Result<Box<dyn Write>, io::Error> {
    if !std_out_sel {
        // SET UP FILE BASED ON NAME
        let filename = format!(
            "{}{}_{}.{}",
            bwfileheader, chromosome_name, out_sel, output_type
        );
        let path = std::path::Path::new(&filename).parent().unwrap();
        let _ = create_dir_all(path);
        //
        let mut file = OpenOptions::new()
            .create(true) // Create the file if it doesn't exist
            .append(true) // Append data to the existing file if it does exist
            .open(filename)
            .unwrap();

        match output_type {
            "wig" => {
                let wig_header = "fixedStep chrom=".to_string()
                    + chromosome_name.as_str()
                    + " "
                    + out_sel
                    + "="
                    + adjusted_start_site.to_string().as_str()
                    + " step="
                    + stepsize.to_string().as_str();
                file.write_all(wig_header.as_ref()).unwrap();
                file.write_all(b"\n").unwrap();
            }
            "bedgraph" => { // do nothing, no header needed
            }
            _ => {
                panic!("output type not recognized during file set up for writing!")
            }
        }

        Ok(Box::new(file))
    } else {
        Ok(Box::new(io::stdout()))
        // write to std_out, this will be useful for sending input to bigtools to create bw files
    }
}

pub fn get_shifted_pos(flags: &Flags, start_site: i32, end_site: i32) -> i32 {
    let shifted_pos: i32;
    // GET shifted pos and Strand
    // TODO ONLY ATAC SHIFTING IS SUPPORTED
    //shift_factor = {"+":4, "-":-5}  # ATAC
    // TODO this assumes tail_edge is false, which is default on PEPATAC pipeline, should add tail_edge=true workflow
    if flags.bits() & 1 != 0 {
        // Paired-end read
        //println!("found, flag bits {} and flagbits &64 {}", flag.bits(), flag.bits() & 64);
        if flags.bits() & 64 != 0 {
            // First in pair
            if flags.bits() & 16 != 0 {
                // Reverse complement
                //println!("found, flag bits {} and flagbits &16 {}", flag.bits(), flag.bits() & 16);
                shifted_pos = end_site + -5;
            } else {
                //println!("found, flag bits {} and flagbits &16 {}", flag.bits(), flag.bits() & 16);
                shifted_pos = start_site + 4;
            }
        } else {
            // Second in pair
            if flags.bits() & 16 != 0 {
                // Reverse complement
                //println!("found, flag bits {} and flagbits &16 {}", flag.bits(), flag.bits() & 16);
                shifted_pos = end_site + -5;
            } else {
                //println!("found, flag bits {} and flagbits &16 {}", flag.bits(), flag.bits() & 16);
                shifted_pos = start_site + 4;
            }
        }
    } else {
        // Single-end read
        //println!("Single end read {}" flag.bits());
        if flags.bits() & 16 != 0 {
            // Reverse complement
            shifted_pos = end_site + -5;
        } else {
            shifted_pos = start_site + 4;
        }
    }

    //println!("Here is read.reference_start {} and read.reference_end {}", start_site, end_site);
    //println!("here is shifted_pos -> {shifted_pos}");

    shifted_pos
}
