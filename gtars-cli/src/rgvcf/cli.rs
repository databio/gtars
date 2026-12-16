use clap::{Arg, Command};

pub const RGVCF_CMD: &str = "rgvcf";
pub const RGVCF_ENCODE: &str = "encode";
pub const RGVCF_INFO: &str = "info";

pub fn create_rgvcf_cli() -> Command {
    Command::new(RGVCF_CMD)
        .about("Write and inspect rgvcf files (refget-anchored, sites-only binary variants).")
        .subcommand_required(true)
        .subcommand(
            Command::new(RGVCF_ENCODE)
                .about("Encode a position-sorted VCF (plain, gzip or BGZF) to rgvcf. Prints the encoder's counts and the digest of the site set as JSON.")
                .arg(Arg::new("vcf").required(true).help("Path to the input VCF"))
                .arg(
                    Arg::new("store")
                        .long("store")
                        .required(true)
                        .help("Path to the RefgetStore directory holding the reference"),
                )
                .arg(
                    Arg::new("collection")
                        .long("collection")
                        .help("Digest of the sequence collection to anchor to (default: the store's first collection)"),
                )
                .arg(
                    Arg::new("output")
                        .long("output")
                        .short('o')
                        .required(true)
                        .help("Path of the rgvcf file to write"),
                ),
        )
        .subcommand(
            Command::new(RGVCF_INFO)
                .about("Print an rgvcf file's digests, chromosome table and record counts as JSON.")
                .arg(Arg::new("file").required(true).help("Path to the rgvcf file")),
        )
}
