use clap::{Arg, ArgAction, ArgGroup, Command};

pub const REFGET_CMD: &str = "refget";
pub const REFGET_BUILD: &str = "build";
pub const REFGET_EXPORT: &str = "export";
pub const REFGET_LOCK_STATUS: &str = "lock-status";
pub const REFGET_VERIFY: &str = "verify";
pub const REFGET_COMPACT: &str = "compact";
pub const REFGET_CACHE: &str = "cache";

pub fn create_refget_cli() -> Command {
    Command::new(REFGET_CMD)
        .about("Build and manage GA4GH refget sequence stores.")
        .subcommand_required(true)
        .subcommand(
            Command::new(REFGET_LOCK_STATUS)
                .about("Show (or clear) the exclusive writer lock on a RefgetStore.")
                .arg(
                    Arg::new("store")
                        .required(true)
                        .help("Path to the RefgetStore directory"),
                )
                .arg(
                    Arg::new("force_unlock")
                        .long("force-unlock")
                        .action(ArgAction::SetTrue)
                        .help("Forcibly clear the lock. Operator escape hatch: only use this when the holder is known to be gone (check the reported host and pid first). Clearing a lock a live writer holds lets two writers commit at once."),
                ),
        )
        .subcommand(
            Command::new(REFGET_BUILD)
                .about("Build a RefgetStore on disk from one or more FASTA files.")
                .arg(
                    Arg::new("fasta")
                        .required(false)
                        .num_args(1..)
                        .help("Path(s), glob pattern(s) (e.g. 'fasta/*.fa.gz'), or directory of FASTA files to import"),
                )
                .arg(
                    Arg::new("file_list")
                        .long("file-list")
                        .short('f')
                        .help("Path to a file listing FASTA paths, one per line (blank lines and #-comments ignored). May contain globs/directories."),
                )
                .arg(
                    Arg::new("output")
                        .long("output")
                        .short('o')
                        .required(true)
                        .help("Output directory for the RefgetStore"),
                )
                .arg(
                    Arg::new("jobs")
                        .long("jobs")
                        .short('j')
                        .value_parser(clap::value_parser!(usize))
                        .default_value("0")
                        .help("Number of FASTA files imported concurrently (0 = auto, 1 = serial). Does not affect input ordering or store output."),
                )
                .arg(
                    Arg::new("raw")
                        .long("raw")
                        .action(ArgAction::SetTrue)
                        .help("Use Raw storage mode instead of the default Encoded (2-bit) mode"),
                )
                .arg(
                    Arg::new("force")
                        .long("force")
                        .action(ArgAction::SetTrue)
                        .help("Import collections again even if the store already has them. Does not rewrite sequences it already holds. Does not lift --standalone-file-limit."),
                )
                .arg(
                    Arg::new("standalone_file_limit")
                        .long("standalone-file-limit")
                        .value_name("N")
                        .value_parser(clap::value_parser!(usize))
                        .help("Most .seq files a standalone store may hold after the import (default 500000). The import stops before writing anything if it would go over. 0 is not special; pass a large number to lift the limit. Packed stores ignore it."),
                )
                .arg(
                    Arg::new("collection_alias")
                        .long("collection-alias")
                        .value_name("NAMESPACE:ALIAS")
                        .help("Register the imported collection under this collection alias, e.g. 'ucsc:hg38'. This names the collection as a whole and is distinct from per-sequence aliases parsed from FASTA headers. Only valid with a single input FASTA."),
                )
                .arg(
                    Arg::new("lock_timeout")
                        .long("lock-timeout")
                        .value_name("SECONDS")
                        .value_parser(clap::value_parser!(u64))
                        .help("How long to wait for another process's write lock on the output store before giving up (0 = wait forever). Default 1800. Also settable via GTARS_STORE_LOCK_TIMEOUT."),
                )
                .arg(
                    Arg::new("force_unlock")
                        .long("force-unlock")
                        .action(ArgAction::SetTrue)
                        .help("Break any existing write lock on the output store before starting. Only use this when the previous writer is known to be gone; see 'gtars refget lock-status'."),
                )
                .arg(
                    Arg::new("force_alias")
                        .long("force-alias")
                        .action(ArgAction::SetTrue)
                        .help("On commit, overwrite an alias another writer already published under a different collection digest. Without this, such a conflict is an error -- silently picking a winner is how aliases stop resolving."),
                )
                .arg(
                    Arg::new("packed")
                        .long("packed")
                        .action(ArgAction::SetTrue)
                        .help("Use the PACKED sequence layout: sequences are concatenated into sealed, size-capped pack files under packs/ plus a sequences.pack.idx sidecar, instead of one .seq file per digest. Best for genome-scale stores on network filesystems. Only applies when creating a new store."),
                )
                .arg(
                    Arg::new("pack_cap")
                        .long("pack-cap")
                        .value_name("BYTES")
                        .value_parser(clap::value_parser!(u64))
                        .help("Per-pack size cap in bytes for the packed layout (default 256 MiB). A sequence larger than the cap gets its own pack."),
                ),
        )
        .subcommand(
            Command::new(REFGET_COMPACT)
                .about("Reclaim dead bytes in a PACKED RefgetStore by rewriting live spans into fresh sealed packs.")
                .arg(
                    Arg::new("store")
                        .required(true)
                        .help("Path to an existing packed RefgetStore directory"),
                )
                .arg(
                    Arg::new("prune_unreferenced")
                        .long("prune-unreferenced")
                        .action(ArgAction::SetTrue)
                        .help("Also delete pack files no index entry points to. Only use when no other process is writing to the store."),
                ),
        )
        .subcommand(
            Command::new(REFGET_EXPORT)
                .about("Export sequences from a RefgetStore as FASTA, to a file or to stdout.")
                .after_help(
                    "Label fields: {seq} sequence digest (SQ.…), {seq:NS} sequence alias in namespace NS, \
                     {col} collection digest, {col:NS} collection alias in namespace NS, {name} sequence name.\n\n\
                     Examples:\n  \
                     gtars refget export -s store -c ucsc:hg38 -l '{name}' > hg38.fa\n  \
                     gtars refget export -s store --all | makeblastdb -in - -dbtype nucl -out store\n  \
                     gtars refget export -s store --all -l '{col:ucsc}/{name}'",
                )
                .arg(
                    Arg::new("store")
                        .long("store")
                        .short('s')
                        .required(true)
                        .help("Path to an existing RefgetStore directory"),
                )
                .arg(
                    Arg::new("output")
                        .long("output")
                        .short('o')
                        .help("Output FASTA path ('.gz' extension triggers gzip compression). Default: stdout"),
                )
                .arg(
                    Arg::new("collection")
                        .long("collection")
                        .short('c')
                        .action(ArgAction::Append)
                        .help("Collection to export: a digest, or NAMESPACE:ALIAS as given to `build --collection-alias`. Repeatable. If omitted (and no --all) and the store holds exactly one collection, that one is used."),
                )
                .arg(
                    Arg::new("all")
                        .long("all")
                        .action(ArgAction::SetTrue)
                        .conflicts_with_all(["collection", "names"])
                        .help("Export every sequence in the store: all collections, plus sequences in no collection"),
                )
                .arg(
                    Arg::new("names")
                        .long("names")
                        .num_args(1..)
                        .help("Restrict export to these sequence names in each collection (default: all sequences)"),
                )
                .arg(
                    Arg::new("label")
                        .long("label")
                        .short('l')
                        .default_value("{seq}")
                        .help("FASTA label template; see the fields below. Default {seq} labels each record by its digest"),
                )
                .arg(
                    Arg::new("molecule")
                        .long("molecule")
                        .value_parser(["dna", "protein"])
                        .help("Export only sequences of this molecule type"),
                )
                .arg(
                    Arg::new("line_width")
                        .long("line-width")
                        .short('w')
                        .value_parser(clap::value_parser!(usize))
                        .default_value("80")
                        .help("Sequence line width. 0 = unwrapped, one sequence per line (what GGCAT/SSHash expect)"),
                )
                .arg(
                    Arg::new("pack_cache_mb")
                        .long("pack-cache-mb")
                        .value_name("N")
                        .value_parser(clap::value_parser!(usize))
                        .default_value("0")
                        .help("Read a PACKED store through a block cache of N megabytes (alpha; 0 = off, the default). Helps clustered reads on a cold network file system; hurts scattered reads on stores larger than the cache."),
                ),
        )
        .subcommand(
            Command::new(REFGET_VERIFY)
                .about("Verify that stored sequences still hash to the digests they are stored under.")
                .arg(
                    Arg::new("store")
                        .required(true)
                        .help("Path to the RefgetStore directory"),
                )
                .arg(
                    Arg::new("collection")
                        .long("collection")
                        .short('c')
                        .conflicts_with("digest")
                        .help("Verify only this collection: a digest, or NAMESPACE:ALIAS as given to `build --collection-alias`."),
                )
                .arg(
                    Arg::new("digest")
                        .long("digest")
                        .short('d')
                        .num_args(1..)
                        .conflicts_with("collection")
                        .help("Verify only these sequence digest(s) (sha512t24u or md5, 'SQ.' prefix optional)"),
                )
                .arg(
                    Arg::new("jobs")
                        .long("jobs")
                        .short('j')
                        .value_parser(clap::value_parser!(usize))
                        .default_value("0")
                        .help("Worker threads (0 = auto, 1 = serial)"),
                )
                .arg(
                    Arg::new("no_md5")
                        .long("no-md5")
                        .action(ArgAction::SetTrue)
                        .help("Skip recomputing and comparing md5 (sha512t24u is always checked)"),
                )
                .arg(
                    Arg::new("json")
                        .long("json")
                        .action(ArgAction::SetTrue)
                        .help("Write the full verification report as JSON instead of a TSV failure listing"),
                )
                .arg(
                    Arg::new("output")
                        .long("output")
                        .short('o')
                        .help("Write the report to this file instead of stdout"),
                ),
        )
        .subcommand(
            Command::new(REFGET_CACHE)
                .about("Download sequences from a remote RefgetStore into a local cache directory, in parallel. Run once before starting workers that read them.")
                .arg(
                    Arg::new("store")
                        .required(true)
                        .help("Local cache directory for the remote store"),
                )
                .arg(
                    Arg::new("remote")
                        .long("remote")
                        .required(true)
                        .value_name("URL")
                        .help("Base URL of the remote RefgetStore"),
                )
                .arg(
                    Arg::new("digest")
                        .long("digest")
                        .short('d')
                        .num_args(1..)
                        .help("Cache these sequence digest(s) (sha512t24u or md5, 'SQ.' prefix optional)"),
                )
                .arg(
                    Arg::new("digest_file")
                        .long("digest-file")
                        .value_name("FILE")
                        .help("Cache the sequence digests listed in FILE, one per line (blank lines skipped)"),
                )
                .arg(
                    Arg::new("collection")
                        .long("collection")
                        .short('c')
                        .help("Cache every sequence of this collection: a digest, or NAMESPACE:ALIAS"),
                )
                .arg(
                    Arg::new("all")
                        .long("all")
                        .action(ArgAction::SetTrue)
                        .help("Cache every sequence in the store"),
                )
                .group(
                    ArgGroup::new("selection")
                        .args(["digest", "digest_file", "collection", "all"])
                        .required(true)
                        .multiple(false),
                )
                .arg(
                    Arg::new("jobs")
                        .long("jobs")
                        .short('j')
                        .value_parser(clap::value_parser!(usize))
                        .default_value("0")
                        .help("Parallel downloads (0 = auto, 8)"),
                )
                .arg(
                    Arg::new("json")
                        .long("json")
                        .action(ArgAction::SetTrue)
                        .help("Print the report as JSON to stdout"),
                ),
        )
}
