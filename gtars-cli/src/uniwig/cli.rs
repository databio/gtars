use clap::{Arg, ArgAction, Command};

pub const UNIWIG_CMD: &str = "uniwig";
pub const BAMQC_SUBCMD: &str = "bamqc";

/// Creates the bamqc subcommand
fn create_bamqc_subcommand() -> Command {
    Command::new(BAMQC_SUBCMD)
        .about("Compute library complexity metrics (NRF, PBC1, PBC2) from a BAM file")
        .arg(
            Arg::new("input")
                .long("input")
                .short('i')
                .help("Path to input BAM file (must have .bai index for parallel mode)")
                .required(true),
        )
        .arg(
            Arg::new("output")
                .long("output")
                .short('o')
                .help("Path to output TSV file")
                .required(true),
        )
        .arg(
            Arg::new("threads")
                .long("threads")
                .short('t')
                .help("Number of threads for parallel processing (requires BAM index)")
                .value_parser(clap::value_parser!(usize))
                .default_value("1"),
        )
        .arg(
            Arg::new("min-mapq")
                .long("min-mapq")
                .help(
                    "Skip reads with MAPQ below this value. The default, 0, counts every read, \
                     as PEPATAC's bamQC.py does. Use --min-mapq 30 for the ENCODE \
                     \"uniquely mapping\" prefilter (samtools view -q 30). Reads with \
                     MAPQ 255 (not available) always pass.",
                )
                .value_parser(clap::value_parser!(u8))
                .default_value("0"),
        )
        .arg(
            Arg::new("duplicate-counts")
                .long("duplicate-counts")
                .value_name("FILE")
                .help(
                    "Also write how many reads were seen once, twice and so on, the input of \
                     `preseq lc_extrap -H`. Paired-end data is counted by whole fragments",
                ),
        )
}

/// Creates the uniwig CLI Command object
///
/// Example to run uiwig
/// `cargo run uniwig -f /sourcefiles/test.bed -t "bed" -c /sourcefiles/hg38.chrom.sizes -m 5 -t 1 -l /numpy_arrays_created_with_rust/ -y npy`
pub fn create_uniwig_cli() -> Command {
    Command::new(UNIWIG_CMD)
        .subcommand(create_bamqc_subcommand())
        .author("DRC")
        .about("Create accumulation files from a BED or BAM file")
        .arg(
            Arg::new("file")
                .long("file")
                .short('f')
                .help("Path to the combined bed file we want to transform or a sorted bam file")
                .required(false),
        )
        .arg(
            Arg::new("filetype")
                .long("filetype")
                .short('t')
                .help("Input file type, 'bed' 'bam' or 'narrowpeak'")
                .default_value("bed"),
        )
        .arg(
            Arg::new("chromref")
                .long("chromref")
                .short('c')
                .help("Path to chromreference")
                .required(false),
        )
        .arg(
            Arg::new("smoothsize")
                .long("smoothsize")
                .short('m')
                .value_parser(clap::value_parser!(i32))
                .help("Integer value for smoothing (required except for subcommands)")
                .required(false),
        )
        .arg(
            Arg::new("stepsize")
                .long("stepsize")
                .short('s')
                .value_parser(clap::value_parser!(i32))
                .help("Integer value for stepsize (required except for subcommands)")
                .required(false),
        )
        .arg(
            Arg::new("bamscale")
                .long("bamscale")
                .short('e')
                .default_value("1.0")
                .value_parser(clap::value_parser!(f32))
                .help("Integer for scaling bam read values, default is 1")
                .required(false),
        )
        .arg(
            Arg::new("fileheader")
                .long("fileheader")
                .short('l')
                .help("Name of the file (required for batch mode)")
                .required(false),
        )
        .arg(
            Arg::new("outputtype")
                .long("outputtype")
                .short('y')
                .help("Output as wiggle or npy")
                .default_value("wig"),
        )
        .arg(
            Arg::new("counttype")
                .long("counttype")
                .short('u')
                .default_value("all")
                .help("Select to only output start, end, or core. Select `shift` for bam workflows. Defaults to all.")
                .required(false),
        )
        .arg(
            Arg::new("threads")
                .long("threads")
                .short('p')
                .default_value("6")
                .value_parser(clap::value_parser!(i32))
                .help("Number of rayon threads to use for parallel processing")
                .required(false),
        )
        .arg(
            Arg::new("score")
                .long("score")
                .short('o')
                .help("Count via score (narrowPeak only!)")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("no-bamshift")
                .long("no-bamshift")
                .short('a')
                .help("Set bam shift to False, i.e. uniwig will count raw reads without considering read direction.")
                .action(ArgAction::SetFalse),
        )
        .arg(
            Arg::new("zoom")
                .long("zoom")
                .short('z')
                .default_value("1")
                .value_parser(clap::value_parser!(i32))
                .help("Number of zoom levels (for bw file output only")
                .required(false),
        )
        .arg(
            Arg::new("debug")
                .long("debug")
                .short('d')
                .help("Print more verbose debug messages?")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("wigstep")
                .long("wigstep")
                .short('w')
                .default_value("fixed")
                .help("Wig output step type: 'fixed' (every position) or 'variable' (non-zero only)")
                .required(false),
        )
        .arg(
            Arg::new("streaming")
                .long("streaming")
                .help("Use the streaming processor (O(smooth_size) memory, BED only)")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("dense")
                .long("dense")
                .help("Streaming: max gap width to fill with zeros. 0=sparse, -1=fully dense, N=fill gaps<=N (default 100)")
                .value_parser(clap::value_parser!(i64))
                .default_value("100")
                .required(false),
        )
        .arg(
            Arg::new("stdout")
                .long("stdout")
                .help("Write output to stdout instead of files")
                .action(ArgAction::SetTrue),
        )
}
