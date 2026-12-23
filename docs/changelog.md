# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### rgvcf (`gtars-rgvcf`, new)
- Add a reader and a VCF encoder for rgvcf, a compact binary format for the positions and alleles of a VCF, tied to a refget sequence collection. `gtars-rgvcf/SPEC.md` describes format version 2.
- Format version 2 (breaking): records are in compressed pages with an index, so a region can be read without reading its whole chromosome, and damage is an error. Every allele pair is kept as the VCF wrote it, and a digest names the set of sites. Version 1 files are refused; encode their VCF again.
- `RgvcfReader` reads from any `ByteSource`, such as a remote file, and not only from a memory map. Use `read_window`, `read_pages`, `for_each_record`, `for_each_pos` and `index` in place of `iter_chrom`, `iter_chrom_slice`, `scan_breakpoints`, `mmap_slice` and `sidecar_entry_offsets`.
- `encode_vcf` takes `EncodeOptions` with the zstd level and the number of threads, and `EncodeStats` names the chromosomes that are not in the collection. A VCF's chromosome is found in the collection by its exact name only: no `chr` is added or removed, and `MT` is not `chrM`. A mitochondrion whose `##contig` length is not the collection's is not matched, because UCSC's hg19 `chrM` is another sequence than GRCh38's.
- Add the features `mmap` and `encode`, both on by default

### Coverage tracks (`gtars-uniwig`)
- `gtars uniwig` now counts every read when the counted positions are not in read order. Before, it skipped any position lower than an earlier one, so BAM `shift` bigWigs were too low (5-23% of cuts were missing in the real samples checked). BAM `end` and `core` tracks, and `--streaming` with `-u end`, were wrong when read or region lengths differ. Recompute those tracks. Cut sites written as BED, `start` counts and other BED input were not affected. A BAM file that is not sorted by coordinate is now an error for these counts

### Library complexity (`gtars-uniwig`)
- `gtars uniwig bamqc --duplicate-counts <file>` also writes how many reads were seen once, twice and so on. `preseq lc_extrap -H` can start from that file instead of reading the BAM again. Single-end reads are copies when they share a start, as with `preseq lc_extrap -B`. Paired-end data is counted by whole fragments, as with `preseq lc_extrap -B -P`

### RefgetStore (`gtars-refget`)
- Fix sequences of one or two letters that read back wrong (#285). gtars used to work out from the number of bytes whether a sequence was packed, which fails when the packed form is as long as the letters: one-letter DNA and one- or two-letter protein. No published store is known to hold wrong bytes, because the FASTA import never guessed
- Breaking: a `SequenceRecord` always holds the plain letters of its sequence, whatever the mode of the store it came from. `get_sequence`, `get_sequence_by_name`, `get_collection`, `iter_sequences` and `iter_collections` unpack loaded sequences, so use `sequence_view`, `member_by_name`, `collection_members` or `is_sequence_loaded` when you need only metadata. `loaded_bytes` still returns the stored form
- Breaking: `add_sequence_record` takes plain letters only, and refuses a record whose data is not one byte per letter. Use the new `add_encoded_sequence` to add bytes that are already packed
- Copying records between stores of different modes now works. Adding a record from an Encoded or Zstd store to another store used to save packed or compressed bytes as letters
- Breaking: `iter_sequences` and `iter_collections` yield a `Result`. Stored bytes that cannot be unpacked are now an error, not wrong letters or a missing sequence
- Breaking: `set_encoding_mode`, `enable_encoding` and `disable_encoding` refuse to change the mode of any store on disk that holds sequences, and `disable_encoding` returns a `Result`. The switch used to leave the files in the old mode, so every sequence read back wrong. Choose the mode when you create the store

### VRS (`gtars-vrs`)
- Computing VRS IDs from a Zstd store is now an error that names the cause; it used to read the compressed bytes as bases. A one-base sequence in a Raw store now gives the right ID

### CLI (`gtars-cli`)
- `gtars refget build` on an existing store stops with an error if `--raw` does not match the store's mode. It used to damage a standalone store
- `gtars refget verify` no longer says to repair a damaged store with `gtars refget build --force`, which never rewrote damaged sequences. It says to build a new store
- Add `gtars rgvcf encode` and `gtars rgvcf info`

### Python bindings (`gtars` PyPI package)
- `set_encoding_mode`, `enable_encoding` and `disable_encoding` raise `ValueError` for a store on disk that holds sequences
- `SequenceRecord.sequence` is now always the letters of the sequence, never packed bytes
- Breaking: `get_sequence` and `get_sequence_by_name` raise `OSError`, not `KeyError`, when the store has the sequence but cannot read its bytes, and `get_sequence_by_alias` raises it instead of returning `None`
- Add `gtars.rgvcf.encode_vcf`

### R bindings (R `gtars`)
- `enable_encoding` and `disable_encoding` raise an error for a store on disk that holds sequences
- `get_sequence` and `get_sequence_by_name` raise an error, instead of returning `NULL`, when the store has the sequence but cannot read its bytes

### Compressed input
- `gtars uniwig --streaming` and the WASM streaming BED parser now read all of a bgzip file. Before, they stopped after the first block (about 65 kB of text) and still reported success, so recompute any track made from a bgzip file with `--streaming`. `load_mane_summary` had the same fault and missed MANE flags. Plain text and ordinary gzip files were not affected
- `AutoDecompressWriter` and `ingest_cdot` (`gtars-refget`) now read bgzip files, which they used to refuse with an error

### BED files (`gtars-core`)
- A mistake in the first line of a BED file, such as `chr1 1O0 200`, is now an error, as it is on any other line. Before, the line was taken for a column header and the region was dropped. A first line without `#` counts as a header only if neither its start nor its end column is a number

### IGD (`gtars-igd`)
- Building an IGD now stops with an error that names the file if a BED file or file list cannot be opened or read to the end, such as a gzip file that was cut short. Before, a file that could not be opened was left out silently, and a read error made `gtars igd create` run forever

### Transcripts (`gtars-refget`)
- A gene symbol now resolves to the exact MANE Select transcript. Before, every version of a transcript counted as MANE Select, and so did MANE Plus Clinical transcripts, so a name such as `KRAS:c.35G>A` could use another transcript and give a wrong position or VRS ID. Rebuild `.reftx` files made with `load_mane_summary`. HGVS names that give a transcript accession were not affected
- A gene whose exact MANE Select version is not in the transcript file is now reported as having no MANE Select transcript, instead of using another version

### VRS input checks (`gtars-vrs`, `gtars` PyPI package, `gtars-wasm`)
Wrong input now raises an error, where it used to give a wrong VRS ID or drop a variant without a word.
- Breaking: `vrs_id`, `vrs_digest` and `location_digest` raise `ValueError` unless `seq_digest` is `SQ.` followed by 32 base64url characters. Before, a digest without `SQ.` gave a wrong ID
- Letter case no longer changes an ID. A lowercase REF or ALT, or a soft-masked sequence passed to `normalize_allele`, used to give a wrong ID for most variants. The rows of a VCF keep the case of the file. HGVS names with lowercase bases now work too
- A VCF breakend such as `T]chr2:5]`, or any other ALT with a character that is not an IUPAC DNA letter, gets no ID, as `<DEL>` already got none
- Breaking: `normalize_allele`, `vrs_id` and `vrs_digest` raise `ValueError` for an allele that is not a sequence, such as `<DEL>`, `.` or a breakend. `vrs_id`, `vrs_digest` and `location_digest` also raise it when `start` is after `end`
- Breaking: a VCF line gtars cannot use now stops `compute_vrs_ids`, `compute_vrs_ids_parallel` and (WASM) `vcf_to_vrs_ids` with an error that names the line and the reason. Before, a chromosome name the genome does not have (`1` against `chr1`) and a line that could not be parsed were dropped without a word. Only a REF that does not match the genome was an error, and `compute_vrs_ids` left out the reason
- Add `skip_bad_lines` (default false) to those three functions. It leaves such lines out and gives one warning with the number skipped for each reason
- Breaking (Rust): the functions that read a VCF take a `skip_bad_lines` flag and return a `VcfSummary`, or the collected rows with a `SkippedLines`. `parse_vcf_record` returns an error for a line that is not a record
- The name in an HGVS variant is now looked up: for `g.`, as a chromosome of the genome; for `c.` and `n.`, as a transcript and then as a gene symbol. Before, gtars guessed the kind of name from its spelling, so a chromosome called `1`, a transcript such as `LRG_199t1`, or a gene such as zebrafish `chrna1` could not be used. A name that is neither a transcript nor a gene now gives an error that says so
- Breaking (Rust): that error is the new `BridgeError::UnknownTranscript`, in place of `ProviderError::NoManeTranscript`. A `TranscriptProvider` must return `TranscriptNotFound` from `get_chrom_accession` for a name it does not know
- `compute_vrs_ids_parallel` now reports a bgzip VCF that is cut off in the first 18 bytes of a block. Before, it took the cut for the end of the file and lost the variants after it without a word
- Say in the `compute_vrs_ids` docs that `pos` is 0-based: the VCF's POS minus 1

### Totals of bases (`gtars-core`, `gtars-overlaprs`, `gtars-genomicdist`, `gtars-igd`, and the Python, WASM and R packages)
gtars added up bases in 32 bits, so a total above 4.29 billion bases was wrong, without an error. Regions can overlap, so even a human BED file can go over that. Totals are now 64-bit. Recompute any stored mean width, nucleotide count or bases per partition from such a file.
- `gtars-core`: fix `RegionSet::mean_region_width`, which came out too low, and `nucleotides_length`. Breaking (Rust): `nucleotides_length` returns `u64`, not `u32`
- `gtars-core` and `gtars-overlaprs`: fix `jaccard`, `coverage` and `overlap_coefficient` for sets that cover more than 4.29 billion bases, which only a genome larger than human can reach
- `gtars-genomicdist`: fix `calc_partitions` and `calc_expected_partitions` when they count bases. Counts of regions were right. Breaking (Rust): `PartitionResult` holds its `counts` and `total` as `u64`, not `u32`
- `gtars-igd`: fix the average region size from `create_igd_f`, which was wrong for a BED file with more than 2.15 billion bases
- Python: fix `RegionSet.mean_region_width`, `RegionSet.get_nucleotide_length`, and `calc_partitions` and `calc_expected_partitions` with `bp_proportion=True`. The type stub now says that `mean_region_width` returns a `float`
- WASM: fix `nucleotidesLength`, which was negative above 2.15 billion bases, `meanRegionWidth`, `union_nucleotides` from `bulkUnionExcept`, and `calcPartitions` and `calcExpectedPartitions` when they count bases. All of them are still plain numbers
- R: fix `calcPartitions` and `calcExpectedPartitions` with `bpProportion = TRUE`. `calcPartitions` was already wrong above 2.15 billion bases. Its `Freq` column and `total` attribute are now doubles, not integers

## [0.12.1] -- 2026-12-16

Component versions: `gtars-refget` 0.12.1, `gtars` Python package 0.12.1, `gtars-wasm` 0.10.1, `gtars-cli` 0.11.1, `gtars-uniwig` 0.10.1, `gtars-vrs` 0.7.4.

This release fixes wrong VRS IDs and wrong uniwig coordinates. Fixing the IDs changed some `gtars-vrs` and Python function signatures, marked "Breaking" below.

### RefgetStore (`gtars-refget`)
- Add `cache_sequences(digests, jobs)` to download sequences from a remote store into the local cache in parallel without loading them into memory; works with standalone and packed remotes
- Publish cached files fetched from a remote by rename, so another process never reads a partial file
- HGVS lookups and `.reftx` reads fetch only the bases and record they need, not the whole chromosome or file
- Remote reads reuse one HTTP connection pool instead of opening a new connection per request
- Read FHR 2.0 metadata, whose `schemaVersion` is a string, and keep nested FHR fields gtars does not know (#275)
- Comparing two collections now reports `same_order` as undefined when an element is repeated a different number of times in each, even if the lengths are equal

### VRS (`gtars-vrs`)
- Breaking: fix the VRS IDs of deletions, repeat insertions, and reference alleles, which did not match vrs-python or gnomAD. Their state is now a `ReferenceLengthExpression`, as VRS 2.x requires (#282). Recompute any stored IDs for these alleles; IDs of substitutions and other insertions are unchanged.
- Breaking: support VRS 1.0 to 1.3 and 2.1 as well as 2.0, which stays the default. Every function that computes IDs takes a `VrsVersion`, and so does `DigestWriter::new`. VRS 1.0 and 1.1 give the same IDs, as do 1.2 and 1.3; 2.0 and 2.1 differ only for some insertions into repeats.
- Breaking: `NormalizedAllele` has a new `repeat_unit` field, and normalizing a reference allele keeps its input location. Use the new `DigestWriter::normalized_allele_identifier` to get the ID of a normalized allele.

### Python bindings (`gtars` PyPI package)
- Add `RefgetStore.cache_sequences` and `ReadonlyRefgetStore.cache_sequences`, returning a `CacheReport`
- Include the LICENSE file and BSD-2-Clause license metadata in the sdist and wheels
- Breaking: `vrs_id` and `vrs_digest` require a `repeat_subunit_length` argument; pass the value `normalize_allele` now returns
- Add `vrs_version` (`"1.0"` to `"1.3"`, `"2.0"`, the default, or `"2.1"`) to `compute_vrs_ids`, `compute_vrs_ids_parallel`, and `hgvs_to_vrs_id`. `normalize_allele` takes it too, for 2.x only

### WASM (`gtars-wasm`)
- Add an optional last argument, `vrs_version`, to the functions that compute VRS IDs

### CLI (`gtars-cli`)
- Add `gtars refget cache` to prefetch a remote store's sequences into a local cache directory

### Uniwig (`gtars-uniwig`)
- bedGraph and bigWig output is now in correct 0-based half-open coordinates; earlier builds wrote every row shifted two bases to the left and could run the last row past the chromosome end
- A failed bigWig conversion now returns an error and removes the partial file, where it used to print a message and exit 0
- Core tracks from BED and narrowPeak input now include the last base of each interval (`chr1 10 15` covers bases 10 to 14, not 10 to 13), in both the batch and streaming paths; every core track made by an earlier build is one base short per interval

## [0.12.0] -- 2026-11-20

Component versions: `gtars-refget` 0.12.0, `gtars` Python package 0.12.0, `gtars-wasm` 0.10.0, `gtars-cli` 0.11.0, `gtars` crate 0.11.0, `gtars-uniwig` 0.10.0, `gtars-vrs` 0.7.3, `gtars-core` 0.5.8, R `gtars` 0.11.0.

### RefgetStore (`gtars-refget`)
- Store sequence and collection metadata in a compact columnar catalog; an open store uses about 6x less memory, and existing stores open without a rebuild
- Add a packed on-disk layout (alpha: the format may change) that writes sequences into size-capped pack files (`RefgetStore::on_disk_packed`), and `compact()` to reclaim space after removals; `compact_with(CompactOptions { prune_unreferenced: true })` also deletes pack files no index lists, such as those a crashed writer left
- Add an opt-in block cache for packed-store reads (`set_pack_cache_mb`, off by default); it helps clustered reads on a cold network file system
- Stop `remove_collection` from deleting orphan sequences that another loaded collection still uses
- Stream FASTA export one sequence at a time; exporting all of remote hg38 peaks at about 188 MB and no longer copies sequences into the local cache
- Add label templates for export headers (`{seq}`, `{seq:NS}`, `{col}`, `{col:NS}`, `{name}`), whole-store export, output to stdout, and a molecule filter
- Refuse imports that would put more than 500,000 `.seq` files in a standalone store (use the packed layout, or raise `standalone_file_limit`; `force` does not skip it); sequences already in the store don't count
- Add `compare_level2_json` to compare two level-2 collections without a store
- Read multi-member gzip (bgzip, concatenated `.gz`) in the streaming FASTA hasher
- Refuse alias loads that map one alias to two digests; re-pointing an alias needs `force`
- Include the 0.11.2 encoding fixes in the crate for the first time
- Breaking: `export_fasta(selection, output, opts)` replaces `export_fasta` and `export_fasta_by_digests`. The default header is now the digest (`SQ.…`), so pass `{name}` for chromosome names. Descriptions are no longer written.
- Breaking: remove `SequenceCollectionRecord` (use `sequence_view`, `collection_members` and `member_by_name`); `get_sequence` and related getters return owned values; alias `add_*` and `load_*_tsv` take `force`; `ComparisonDigests.a` is `Option<String>`

### Python bindings (`gtars` PyPI package)
- Use the compact catalog, so open stores use much less memory
- Release the GIL during slow calls (FASTA digesting, store import and export, remote loading, extraction, verify, VRS), so other Python threads keep running; threads that share one `RefgetStore` take turns instead of raising "Already borrowed"
- Replace `export_fasta` and `export_fasta_by_digests` with one streaming `export_fasta(output_path, collections=..., seq_digests=..., all=..., label=..., molecule=...)` (breaking; the default label is the digest, so pass `label="{name}"` for chromosome names)
- Add `label` to `export_fasta_from_regions`; headers keep sequence names (`>chr1:0-10`) by default
- Add `RefgetStore.on_disk(path, packed=True)` for the packed layout (alpha), `compact(prune_unreferenced=...)`, `set_pack_cache()`, and the `layout` property
- Add `standalone_file_limit` to `add_sequence_collection_from_fasta` and `add_sequence_collections_from_fastas`; `force` does not skip the limit
- Add `gtars.refget.compare_seqcols`
- Accept a dict or path-like object for `RegionSet.to_bigbed` chromosome sizes; raise `ValueError` on an unreadable file
- Raise an error on alias clashes

### WASM (`@databio/gtars` npm package)
- Add `compareSeqcols`
- Read bgzip and other multi-member gzip files when digesting FASTA
- Include every `gtars-refget` fix since 0.9.2

### CLI (`gtars-cli`)
- Add `gtars refget build --packed [--pack-cap BYTES]` (alpha), `gtars refget compact [--prune-unreferenced]`, and `--pack-cache-mb` on `gtars refget export`
- Add `--standalone-file-limit N` to `gtars refget build`; `--force` does not skip the limit
- Add `gtars refget verify` to check stored sequences against their digests
- Stream `gtars refget export` to stdout by default; add `--all`, repeatable `--collection`, `-l/--label` and `--molecule` (for example, `gtars refget export -s store --all | makeblastdb -in - -dbtype nucl`)
- Keep low-MAPQ reads in `gtars uniwig bamqc` by default; add `--min-mapq` (default 0, matching PEPATAC's `bamQC.py`; use 30 for the old behavior)

### Other components
- `gtars-uniwig` 0.10.0: bamqc functions take a `min_mapq` argument
- `gtars-core` 0.5.8: add `try_get_chrom_sizes`, which returns an error instead of panicking
- `gtars` crate 0.11.0 and `gtars-vrs` 0.7.3: depend on `gtars-refget` 0.12
- R `gtars` 0.11.0: add `verify_store()`, `refget_store_on_disk(path, packed = TRUE)` (alpha), `compact(store, prune_unreferenced = FALSE)`, `set_pack_cache()`, and `standalone_file_limit` on `add_fasta()`; replace `export_fasta_by_digests_store` with `export_fasta(label = ...)`; `get_seqs_bed_file` takes `label` and keeps name headers by default

## [0.11.2] -- 2026-11-03

This release is the `gtars` Python package only. The `gtars-refget` crate changes below change its Rust API, so the crate ships separately as 0.12.0.

### RefgetStore (`gtars-refget`)
- Fix residues that did not round-trip through `StorageMode::Encoded`:
  - `D` and `H` in the IUPAC alphabet decoded as `H` and `V`. Fixed in the decoder, so existing stores read correctly without re-importing.
  - `U` in the IUPAC alphabet was stored as `T`. `U` now has its own code.
  - `U` (selenocysteine) and `B` in proteins were stored as `A`. The protein alphabet now holds `U`, `B`, `Z`, `O` and `J`.
- Choose the smallest alphabet that holds every character in a sequence, instead of assuming each alphabet contains the one before it
- Encoding a character that the chosen alphabet cannot hold is now an error instead of silently storing it as another residue (`encode_sequence`, `SequenceEncoder::finalize` and `set_encoding_mode` now return `Result`)
- The 3-bit alphabet stores `U` in place of `X`, so RNA fits in 3 bits. Sequences with `X` now use the protein alphabet.
- Add `verify` to check that every stored sequence still hashes to its digest (Rust, CLI `gtars refget verify`, Python `store.verify()`, R `verify_store()`)
- Faster alphabet detection and encoding

### Python bindings (`gtars` PyPI package)
- Built on the fixes above, so FASTA exported from a store keeps `D`, `H` and `V`
- Add `RefgetStore.verify()`; `set_encoding_mode` raises `ValueError` when a sequence cannot be encoded

Stores built with 0.11.1 or earlier that contain `U` or `B` in proteins, or `U` in nucleotide sequences, must be re-imported. Run `store.verify()` to list affected sequences.

## [0.11.1] -- 2026-10-29

### RefgetStore (`gtars-refget`)
- Fix `get_sequence_by_name` scanning every record of a collection on each call, which made BED extraction quadratic on large collections (regression in 0.10.0)
- `load_sequence` accepts `SQ.`-prefixed and MD5 digests
- `ingest_cdot` reads the real cdot JSON layout and takes a genome build argument (signature change)
- Correct the `open_remote` and `open_local` docs about which files they read

### Python bindings (`gtars` PyPI package)
- Fix the build: handle `StorageMode::Zstd` (0.11.0 did not compile). Zstd stores can be read; `set_encoding_mode` rejects Zstd.
- Add `compute_vrs_ids_parallel` for multi-threaded VRS ID output
- `load_cdot` and `load_cdot_gz` take an optional `genome_build`

### Other components
- `gtars-core` 0.5.7: detect gzip input by magic bytes instead of file extension
- `gtars-vrs` 0.7.2: parallel VRS-to-TSV output with per-worker formatting
- `gtars` 0.10.1 and `gtars-cli` 0.10.1: depend on `gtars-refget` 0.11; refget commands use the lazy-loading store reads
- R `gtars` 0.10.1: report `StorageMode::Zstd`; `get_sequence_metadata` loads the deferred sequence index
- `gtars-node` 0.8.1: `list_sequences` and `get_sequence_metadata` load the deferred sequence index

## [0.11.0] -- 2026-09-22

### RefgetStore (`gtars-refget`)
- Add `StorageMode::Zstd` for compressed novel/unplaced sequence storage
- Lazy-load sequence index on first read (`list_sequences()` now returns `Result`)
- Add content-based sequence name matching
- Add resident overlay for RAM-cached sequence reads
- Detect gzip by magic bytes instead of file extension
- Fix remote listing, export, and WASM build
- Fix encoded sequence ingestion

### Python bindings (`gtars` PyPI package)
- Add RefgetStore docstrings visible in Python (fixes #272)
- Polish refget Python docstrings

## [0.10.0] -- 2026-09-05
- refget: writers now take an exclusive store lock and commit only their own changes; concurrent imports no longer lose collections, and a stale handle no longer resurrects removed rows
- refget: all index, manifest, alias, and sequence files are written atomically (write-temp then rename)
- refget: fix cleanup after a failed import deleting pre-existing sequences on a reopened store
- refget: orphan-sequence GC is linear instead of quadratic; large removals finish in seconds instead of hours
- refget: `export_fasta` and `get_sequence_by_name` use the collection's own names and descriptions [#270](https://github.com/databio/gtars/issues/270)
- refget: add `ImportReport` with per-run counters (`n_sequences_written`, `n_sequences_deduped`, `n_collections_new`); `add_sequence_collections_from_fastas` now returns it
- refget: add import-time collection aliases (`--collection-alias ns:alias`, `FastaImportOptions::collection_alias`, Python `collection_alias=`)
- refget: add `logical_sequence_bytes` to the store manifest; rename `total_disk_size()` to `logical_sequence_bytes()`
- refget: rename `StoreStats` fields `n_sequences_loaded`/`n_collections_loaded` to `n_sequences_in_memory`/`n_collections_in_memory` across Rust, Python, R, and Node
- refget: encoded stores accept pre-packed sequences at insert time
- cli: add `gtars refget export` (`-c <digest|ns:alias>`, `-w 0` for unwrapped FASTA, `.gz` output)
- overlaprs: remove unused `MultiChromOverlapperError`
- wasm: fix `encodedByteRange` return type in typings

## [0.9.1] -- 2026-06-17
Point release of refget 0.9.1, python 0.9.2, R 0.9.2, node 0.7.1, wasm 0.9.1 [#268](https://github.com/databio/gtars/pull/268).
- refget: unify remote on-demand sequence retrieval into three flows: `get_substring` (byte-range read), `stream_sequence` (streaming reader), `load_sequence` (download and cache)
- refget: bulk substring reads on a remote-only sequence download and cache the `.seq` once instead of one request per range
- python, R, node: expose `stream_sequence`, `load_sequence`, and `load_all_sequences`; node no longer auto-downloads whole chromosomes
- wasm: add `RemoteRefgetStore` JS layer (HTTP byte-range + OPFS caching) via `@databio/gtars/remote`

## [0.9.0] -- 2026-06-15
- add `gtars-vrs` crate: GA4GH VRS allele identifiers from VCF/HGVS, with an HGVS parser, allele normalization, and transcript-anchored mapping
- add Node.js bindings (`gtars-node`)
- refget: on-disk sequence store overhaul; add binary transcript store and coordinate mapper
- genomicdist: add binary FASTA (`.fab`) format with zero-copy mmap access; add stranded region-set operations
- uniwig: add BAM QC tooling
- overlaprs: overlap-engine rewrite
- expanded WASM and Python bindings
- correctness fixes across vrs, refget, bamqc, and the Python HGVS AST

## [0.8.0] -- 2026-03-19
- genomicdist: port of genomic distributions [#231](https://github.com/databio/gtars/pull/231), bug fixes [#244](https://github.com/databio/gtars/pull/244)
- uniwig: add streaming implementation alongside the batch parallel one [#236](https://github.com/databio/gtars/pull/236)
- refget: RefgetStore updates [#237](https://github.com/databio/gtars/pull/237)
- add `gtars-lola` crate; IGD supports an in-memory database [#242](https://github.com/databio/gtars/pull/242)
- expose more functionality via Python [#241](https://github.com/databio/gtars/pull/241)

## [0.7.0] -- 2026-02-24
- update all crates to Rust edition 2024
- refget: add sequence and collection aliases, ancillary digests, seqcol comparison, and FHR metadata; sequences can exist independently of a collection
- refget: add streaming FASTA digest computation in WASM
- uniwig: fix off-by-one errors; add variable-step format
- refactor R bindings; RefgetStore uses `ExternalPtr` so R garbage collection works
- `RegionSet` returns an error instead of panicking on bad input

## [0.6.0] -- 2026-01-26
- refget: add FAI (FASTA index) computation and metadata storage
- refget: add remote-access RefgetStore with lazy loading and caching; `SequenceRecord` is now an enum (Stub vs Full)
- refget: add `on_disk()`, `in_memory()`, `load_remote()` constructors and export methods

## [0.5.3] -- 2026-01-21
- remove reqwest dependency from gtars-core
- merge the gdrs package into gtars
- genomicdist: add bed classifier

## [0.5.2] -- 2025-11-04
- switch overlap operations to `MultiChromOverlapper`
- genomicdist: more tests, fix region distribution plot, fix function naming in wasm bindings
- load/write functions accept `AsRef<Path>`

## [0.5.1] -- 2025-10-08
- introduce web assembly bindings
- introduce R bindings

## [0.5.0] -- 2025-09-25
- converted the codebase into a workspace with multiple crates

## [0.4.0] -- 2025-09-10
- added `get_max_end_per_chr` and `nucleotides_length` methods to `RegionSet`

## [0.3.0] -- 2025-07-30
- move digests functionality to refget
- add RefgetStore to refget and its associated python bindings
- integrate support for `bits` + backend types for tokenizers (AIList or BITS)
- reworked the tokenization CLI to support the new `bits` and `backend` options

## [0.2.5] -- 2025-04-06
- Rework tokenizer API to be more consistent with the HuggingFace tokenizers API.
- Updates to `RegionSet` to improve performance and usability.
- Added file_digest function to RegionSet struct
- Fixed reqwest error in R bindings
- Fixed [#107](https://github.com/databio/gtars/issues/107)

## [0.2.4] -- 2025-03-05
- Attempt to fix failing python bindings in CI linux [#104](https://github.com/databio/gtars/issues/104)

## [0.2.3] -- 2025-03-05
- Improved RegionSet, by adding a multiple new methods: `to_bed`, `to_bed_gz`, `to_bigbed`, `identifier()`, and others.
- Fixed allowed `fasta_digest` to accept `Path` or `bytes` [#93](https://github.com/databio/gtars/issues/93)

## [0.2.2] -- 2025-02-18
- fix [#90](https://github.com/databio/gtars/issues/90)
- fix [#89](https://github.com/databio/gtars/issues/89)


## [0.2.1] -- 2025-02-11 
- allow comments at the beginning of fragment files
- bump bigtools to 0.5.5, fixing [#74](https://github.com/databio/gtars/issues/74) and [#77](https://github.com/databio/gtars/issues/77)

## [0.2.0] -- 2025-01-13 
- add position shift workflow for bam to bw (was previously added for bam to bed)
- add scaling argument for bam to bw workflow [#53](https://github.com/databio/gtars/issues/53)
- fix accumulation issue for bam workflow [#56](https://github.com/databio/gtars/issues/56)
- fix wiggle file (core) beginning at 0 [#43](https://github.com/databio/gtars/issues/43)
- fix npy file (end) using start instead of end [#61](https://github.com/databio/gtars/issues/61)
- force zoom to 1 for bed/narrowPeak to bw [#34](https://github.com/databio/gtars/issues/34)
- fix IGD overlap issue [#45](https://github.com/databio/gtars/issues/45)
- add ga4gh refget digest functionality [#58](https://github.com/databio/gtars/issues/58)
- fix wig and npy inconsistency [#64](https://github.com/databio/gtars/issues/64)
- fix narrowPeak to bw zoom  [#34](https://github.com/databio/gtars/issues/34)
- fix bed to bw fileheader consistency issue  [#52](https://github.com/databio/gtars/issues/52)
- change npy metadata file structure [#65](https://github.com/databio/gtars/issues/65)

## [0.1.2]
- add position shift workflow for `bam` to `bw` (was previously added for `bam` to `bed`)
- add scaling argument for `bam` to `bw` workflow [#53](https://github.com/databio/gtars/issues/53)
- fix accumulation issue for `bam` workflow [#56](https://github.com/databio/gtars/issues/56)
- fix wiggle file (core) beginning at 0 [#43](https://github.com/databio/gtars/issues/43)
- fix npy file (end) using start instead of end [#61](https://github.com/databio/gtars/issues/61)
- force zoom to 1 for bed/narrowPeak to bw [#34](https://github.com/databio/gtars/issues/34)
- fix IGD overlap issue [#45](https://github.com/databio/gtars/issues/45)
- add ga4gh refget digest functionality [#58](https://github.com/databio/gtars/pull/58)

## [0.1.1] -- 2024-12-03
- hot fix for broken python bindings; remove IGD from the python bindings for now

## [0.1.0] -- 2024-12-03
- Rust implementation of `uniwig` that expands on the C++ version
  - Uniwig now accepts a single sorted  `.bed` file, `.narrowPeak` file, or `.bam` file.
  - Outputs now include  `.wig`, `.npy`, `.bedGraph`, and `.bw`
  - Accumulations can now be counted via `.narrowPeak` scoring
- Rust implementation of `igd` ported from the C version (experimental).
- Region scoring matrix calculation for region clustering
- Fragment file splitter for pseudobulking

## [0.0.15] -- 2024-07-29
-  added meta tokenization tools and a new `MetaTokenizer` struct that can be used to tokenize regions using the meta-token strategy.
-  added some annotations to the `pyo3` `#[pyclass]` and `#[pymethods]` attributes to make the python bindings more readable.

## [0.0.14] -- 2024-06-11
- renamed repository to `gtars` to better reflect the project's goals.

## [0.0.13] -- 2024-06-03
- implemented a fragment file tokenizer that will generate `.gtok` files directly from `fragments.tsv.gz` files.
- fix an off-by-one error in the `region-to-id` maps in the `Universe` structs. This was leading to critical bugs in our models.

## [0.0.12] -- 2024-05-28
- optimize creation of `PyRegionSet` to reduce expensive cloning of `Universe` structs.

## [0.0.11] -- 2024-05-22
- redesigned API for the tokenizers to better emulate the huggingface tokenizers API.
- implemented new traits for tokenizers to allow for more flexibility when creating new tokenizers.
- bumped the version `pyo3` to `0.21.0`
- added `rust-numpy` dependency to the python bindings for exporting tokenized regions as numpy arrays.
- overall stability improvements to the tokenizers and the python bindings.

## [0.0.10] -- 2024-01-24
- update file format specifications

## [0.0.9] -- 2024-01-22
- start working on the concept of a `.gtok` file-format to store tokenized regions
- added basic readers and writers for this format

## [0.0.8] -- 2024-01-17
- add a new `ids_as_strs` getter to the `TokenizedRegionSet` struct so that we can get the ids as strings quickly, this is meant mostly for interface with geniml.

## [0.0.7] -- 2023-11-30
- move things around based on rust club feedback

## [0.0.6] -- 2024-02-20
- update python bindings to support the module/submodule structure (https://github.com/PyO3/pyo3/issues/759#issuecomment-1828431711)
- change name of some submodules
- remove `consts` submodule, just add to base
- expose a `__version__` attribute in the python bindings

## [0.0.5] -- 2024-02-19
- add many "core utils"
- move `gtokenizers` into this package inside `gtars::tokenizers`
- create `tokenize` cli
- add tests for core utils and tokenizers
- RegionSet is now backed by a polars DataFrame
- new python bindings for core utils and tokenizers

## [0.0.4] -- 2023-11-06
- add type annotations to the python bindings

## [0.0.3] -- 2023-11-06
- work on python bindings initialization

## [0.0.2] -- 2023-09-20
- prepare for first release

## [0.0.1] -- 2023-08-15
- initial setup of repository
- two main wrappers: 1) wrapper binary crate, and 2) wrapper library crate
- `gtars` can be used as a library crate. or as a command line tool