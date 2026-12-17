"""Type stubs and documentation for the gtars.refget module.

This file serves two purposes:

1. **Type Hints**: Provides type annotations for IDE autocomplete and static
   type checking tools like mypy.

2. **Documentation**: Contains Google-style docstrings that mkdocstrings uses
   to generate the API reference documentation website.

Note: The actual implementation is in Rust (gtars-python/src/refget/mod.rs)
and compiled via PyO3. This stub file provides the Python interface definition
and structured documentation that tools can parse properly.
"""

from typing import Any, Dict, Literal, Union, Optional, List, Iterator
from enum import Enum
from os import PathLike

class AlphabetType(Enum):
    """
    Represents the type of alphabet for a sequence.
    """

    Dna2bit: int
    Dna3bit: int
    DnaIupac: int
    Protein: int
    Ascii: int
    Unknown: int

    def __str__(self) -> str: ...

class FaiMetadata:
    """FASTA index (FAI) metadata for a sequence.

    Contains the information needed to quickly seek to a sequence
    in a FASTA file, compatible with samtools faidx format.

    Attributes:
        offset: Byte offset of the first base in the FASTA file.
        line_bases: Number of bases per line.
        line_bytes: Number of bytes per line (including newline).
    """

    offset: int
    line_bases: int
    line_bytes: int

    def __repr__(self) -> str: ...
    def __str__(self) -> str: ...

class FaiRecord:
    """A FASTA index record for a single sequence.

    Represents one line of a .fai index file with sequence name,
    length, and FAI metadata for random access.

    Attributes:
        name: Sequence name.
        length: Sequence length in bases.
        fai: FAI metadata (None for gzipped files).
    """

    name: str
    length: int
    fai: Optional[FaiMetadata]

    def __repr__(self) -> str: ...
    def __str__(self) -> str: ...

class SequenceMetadata:
    """Metadata for a biological sequence.

    Contains identifying information and computed digests for a sequence,
    without the actual sequence data.

    Attributes:
        name: Sequence name (first word of FASTA header).
        description: Description from FASTA header (text after first whitespace).
        length: Length of the sequence in bases.
        sha512t24u: GA4GH SHA-512/24u digest (32-char base64url).
        md5: MD5 digest (32-char hex string).
        alphabet: Detected alphabet type (DNA, protein, etc.).
        fai: FASTA index metadata if available.
    """

    name: str
    description: Optional[str]
    length: int
    sha512t24u: str
    md5: str
    alphabet: AlphabetType
    fai: Optional[FaiMetadata]

    def __repr__(self) -> str: ...
    def __str__(self) -> str: ...

class SequenceRecord:
    """A record representing a biological sequence, including its metadata and optional data.

    SequenceRecord can be either a "stub" (metadata only) or "full" (metadata + data).
    Stubs are used for lazy-loading where sequence data is fetched on demand.

    Attributes:
        metadata: Sequence metadata (name, length, digests).
        sequence: The letters of the sequence, one byte each, if loaded. None
            for stubs. Never packed bytes, whatever the storage mode of the
            store the record came from.
        is_loaded: Whether sequence data is loaded (True) or just metadata (False).
    """

    metadata: SequenceMetadata
    sequence: Optional[bytes]

    @property
    def is_loaded(self) -> bool:
        """Whether sequence data is loaded (true) or just metadata (false)."""
        ...

    def decode(self) -> Optional[str]:
        """The letters of the sequence as a string.

        Returns:
            The sequence if its data is loaded, None for stubs.
        """
        ...

    def __repr__(self) -> str: ...
    def __str__(self) -> str: ...

class SeqColDigestLvl1:
    """
    Level 1 digests for a sequence collection.
    """

    sequences_digest: str
    names_digest: str
    lengths_digest: str

    def __repr__(self) -> str: ...
    def __str__(self) -> str: ...

class SequenceCollectionMetadata:
    """Metadata for a sequence collection.

    Contains the collection digest and level 1 digests for names, sequences, and lengths.
    This is a lightweight representation of a collection without the actual sequence list.

    Attributes:
        digest: The collection's SHA-512/24u digest.
        n_sequences: Number of sequences in the collection.
        names_digest: Level 1 digest of the names array.
        sequences_digest: Level 1 digest of the sequences array.
        lengths_digest: Level 1 digest of the lengths array.
        name_length_pairs_digest: Ancillary digest (if computed).
        sorted_name_length_pairs_digest: Ancillary digest (if computed).
        sorted_sequences_digest: Ancillary digest (if computed).
    """

    digest: str
    n_sequences: int
    names_digest: str
    sequences_digest: str
    lengths_digest: str
    name_length_pairs_digest: Optional[str]
    sorted_name_length_pairs_digest: Optional[str]
    sorted_sequences_digest: Optional[str]

    def __repr__(self) -> str: ...
    def __str__(self) -> str: ...

class ImportReport:
    """Result of importing one or more FASTA files.

    These are genuine per-run counters describing what the import actually did,
    unlike :meth:`RefgetStore.stats`, which is a snapshot of current RAM
    residency.

    ``n_sequences_written + n_sequences_deduped`` equals the total number of
    sequence records seen across all *processed* files. Files short-circuited as
    already-present collections (before their FASTA is ever opened) contribute
    nothing to either counter.

    Attributes:
        collections: Per-file ``(SequenceCollectionMetadata, was_new)`` results
            in expanded-input order.
        n_sequences_written: Sequences whose bytes were written this run
            (genuinely new content).
        n_sequences_deduped: Sequences already present by content digest, so no
            bytes were written.
        n_collections_new: Number of collections newly added this run.
    """

    collections: List[tuple[SequenceCollectionMetadata, bool]]
    n_sequences_written: int
    n_sequences_deduped: int
    n_collections_new: int

    def __repr__(self) -> str: ...
    def __len__(self) -> int: ...


class CacheReport:
    """Result of :meth:`RefgetStore.cache_sequences`.

    Attributes:
        requested: Digests asked for, duplicates and unknown ones included.
        distinct: Distinct sequences they resolved to.
        already_cached: Of those, already on local disk before the call.
        cached: Of those, downloaded by this call.
        cached_bytes: Bytes written by this call.
        failed: ``(digest, reason)`` for each digest that was not found or not
            downloaded, sorted by digest.
    """

    requested: int
    distinct: int
    already_cached: int
    cached: int
    cached_bytes: int
    failed: List[tuple[str, str]]

    def is_ok(self) -> bool:
        """True when every requested digest is now on local disk."""
        ...
    def __repr__(self) -> str: ...

class VerifyFailure:
    """One sequence that failed :meth:`RefgetStore.verify` /
    :meth:`ReadonlyRefgetStore.verify`.

    Attributes:
        digest: Stored sha512t24u digest of the sequence.
        name: Sequence name.
        alphabet: Detected alphabet.
        length: Stored sequence length in bases.
        kind: One of ``"digest_mismatch"``, ``"md5_mismatch"``,
            ``"length_mismatch"``, ``"read_error"``. Precedence when a
            sequence has multiple problems: read_error > length_mismatch >
            digest_mismatch > md5_mismatch (only one failure is ever
            reported per sequence).
        bases_read: Number of bytes actually streamed/hashed before the
            check stopped.
        computed_sha512t24u: Recomputed digest. ``None`` only for a
            ``"read_error"`` where zero bytes were read.
        stored_md5: The md5 recorded in the store (may be empty).
        computed_md5: Recomputed md5. ``None`` when md5 was not checked, or
            for a ``"read_error"``.
        error: The underlying I/O error, set for ``"read_error"``.
    """

    digest: str
    name: str
    alphabet: AlphabetType
    length: int
    kind: str
    bases_read: int
    computed_sha512t24u: Optional[str]
    stored_md5: str
    computed_md5: Optional[str]
    error: Optional[str]

    def __repr__(self) -> str: ...

class VerifyReport:
    """Result of :meth:`RefgetStore.verify` / :meth:`ReadonlyRefgetStore.verify`.

    Attributes:
        n_checked: Number of sequences verified.
        n_ok: Number that verified clean.
        n_failed: Number that failed (equal to ``len(failures)``).
        by_alphabet: Per-alphabet ``(checked, failed)`` counts, keyed by the
            alphabet's string form (e.g. ``"dna2bit"``, ``"dnaio"``,
            ``"protein"``, ``"ASCII"``).
        failures: One entry per failing sequence, sorted by digest.
    """

    n_checked: int
    n_ok: int
    n_failed: int
    by_alphabet: Dict[str, tuple[int, int]]
    failures: List[VerifyFailure]

    @property
    def ok(self) -> bool:
        """True when no sequence failed verification."""
        ...
    def to_dict(self) -> dict[str, Any]:
        """Convert to a plain (JSON-serializable) dict."""
        ...
    def __repr__(self) -> str: ...
    def __len__(self) -> int:
        """Number of failing sequences."""
        ...
    def __bool__(self) -> bool:
        """True when no sequence failed verification (same as ``.ok``)."""
        ...

class SequenceCollection:
    """A collection of biological sequences (e.g., a genome assembly).

    SequenceCollection represents a set of sequences with collection-level
    digests following the GA4GH seqcol specification. Supports iteration,
    indexing, and len().

    Attributes:
        sequences: List of sequence records.
        digest: Collection-level SHA-512/24u digest (Level 2).
        lvl1: Level 1 digests for names, lengths, sequences.
        file_path: Source file path if loaded from FASTA.

    Examples:
        Iterate over sequences::

            for seq in collection:
                print(f"{seq.metadata.name}: {seq.metadata.length} bp")

        Access by index::

            first_seq = collection[0]
            last_seq = collection[-1]

        Get length::

            n = len(collection)
    """

    sequences: List[SequenceRecord]
    digest: str
    lvl1: SeqColDigestLvl1
    file_path: Optional[str]

    def write_fasta(self, file_path: str, line_width: Optional[int] = None) -> None:
        """Write the collection to a FASTA file.

        Args:
            file_path: Path to the output FASTA file.
            line_width: Number of bases per line (default: 70).

        Raises:
            IOError: If any sequence doesn't have data loaded.

        Example::

            collection = load_fasta("genome.fa")
            collection.write_fasta("output.fa")
            collection.write_fasta("output.fa", line_width=60)
        """
        ...

    def __len__(self) -> int: ...
    def __getitem__(self, idx: int) -> SequenceRecord: ...
    def __iter__(self) -> Iterator[SequenceRecord]: ...
    def __repr__(self) -> str: ...
    def __str__(self) -> str: ...

class RetrievedSequence:
    """Represents a retrieved sequence segment with its metadata.

    Returned by methods that extract subsequences from specific regions,
    such as substrings_from_regions().

    Attributes:
        sequence: The extracted sequence string.
        chrom_name: Chromosome/sequence name (e.g., "chr1").
        start: Start position (0-based, inclusive).
        end: End position (0-based, exclusive).
    """

    sequence: str
    chrom_name: str
    start: int
    end: int

    def __init__(
        self, sequence: str, chrom_name: str, start: int, end: int
    ) -> None: ...
    def __repr__(self) -> str: ...
    def __str__(self) -> str: ...

class SequenceStream:
    """Lazy, O(1)-memory stream over a (sub)sequence's decoded ASCII bases.

    Produced by ``RefgetStore.stream_sequence()`` /
    ``ReadonlyRefgetStore.stream_sequence()`` (flow 2). Iterating yields ``str``
    chunks of decoded bases as they are read from the backing source (resident
    bytes, a local ``.seq``, or a remote HTTP byte-range), so peak memory stays
    bounded regardless of region length.

    Example::

        stream = store.stream_sequence("chr1_digest", 0, 1_000_000)
        total = 0
        for chunk in stream:
            total += len(chunk)
    """

    def __iter__(self) -> "SequenceStream": ...
    def __next__(self) -> str: ...
    def read_all(self) -> str:
        """Read and return all remaining bases as a single string.

        Exhausts the stream; defeats the O(1)-memory guarantee for the size of
        the result.
        """
        ...

class StorageMode(Enum):
    """Defines how sequence data is stored in the Refget store.

    Variants:
        Raw: Store sequences as raw bytes (1 byte per base).
        Encoded: Store sequences with 2-bit encoding (4 bases per byte).
        Zstd: Each record compressed whole with zstd. Reported for stores
            built by other tools; cannot be set from Python.
    """

    Raw: int
    Encoded: int
    Zstd: int

class FhrMetadata:
    """FAIR Headers Reference genome metadata for a sequence collection.

    Fields follow the FHR specification. All fields are optional, and
    unknown keys (top-level or nested) are kept as-is.
    Note: ``schemaVersion`` may be a number (FHR 1, e.g. ``1`` or ``1.0``)
    or a string (FHR 2.x, e.g. ``"2.0"``); it is written back in the same
    form it was given.
    """

    genome: Optional[str]
    version: Optional[str]
    masking: Optional[str]
    genome_synonym: Optional[list[str]]
    voucher_specimen: Optional[str]
    documentation: Optional[str]
    identifier: Optional[list[str]]
    scholarly_article: Optional[str]
    funding: Optional[str]

    def __init__(self, **kwargs: Any) -> None: ...
    @staticmethod
    def from_json(path: str) -> "FhrMetadata": ...
    def to_dict(self) -> dict[str, Any]: ...
    def to_json(self, path: str) -> None: ...
    def __repr__(self) -> str: ...

class RefgetStore:
    """A global store for GA4GH refget sequences with lazy-loading support.

    RefgetStore provides content-addressable storage for reference genome
    sequences following the GA4GH refget specification. Supports both local and
    remote stores with on-demand sequence loading.

    Attributes:
        cache_path: Local directory path where the store is located or cached.
            None for in-memory stores.
        remote_url: Remote URL of the store if loaded remotely, None otherwise.
        quiet: Whether the store suppresses progress output.
        storage_mode: Current storage mode (Raw, Encoded, or Zstd).

    Note:
        **Boolean evaluation**: RefgetStore follows Python container semantics,
        meaning ``bool(store)`` is ``False`` for empty stores (like ``list``,
        ``dict``, etc.). To check if a store variable is initialized (not None),
        use ``if store is not None:`` rather than ``if store:``.

        Example::

            store = RefgetStore.in_memory()  # Empty store
            bool(store)  # False (empty container)
            len(store)   # 0

            # Wrong: checks emptiness, not initialization
            if store:
                process(store)

            # Right: checks if variable is set
            if store is not None:
                process(store)

        **Threads**: slow calls (disk, network, FASTA import, export) release
        the GIL, so other Python threads keep running. Threads may share one
        store; their calls on it run one at a time.

    Examples:
        Create a new store and import sequences::

            from gtars.refget import RefgetStore
            store = RefgetStore.in_memory()
            store.add_sequence_collection_from_fasta("genome.fa")

        Open an existing local store::

            store = RefgetStore.open_local("/data/hg38")
            seq = store.get_substring("chr1_digest", 0, 1000)

        Open a remote store with caching::

            store = RefgetStore.open_remote(
                "/local/cache",
                "https://example.com/hg38"
            )
    """

    cache_path: Optional[str]
    remote_url: Optional[str]

    @property
    def quiet(self) -> bool:
        """Whether the store is in quiet mode."""
        ...

    @property
    def storage_mode(self) -> StorageMode:
        """Current storage mode (Raw, Encoded, or Zstd)."""
        ...

    @property
    def layout(self) -> Literal["packed", "standalone"]:
        """On-disk layout of sequence bytes: "packed" or "standalone"."""
        ...

    @property
    def is_persisting(self) -> bool:
        """Whether the store is currently persisting to disk.

        Example::

            store = RefgetStore.in_memory()
            print(store.is_persisting)  # False
            store.enable_persistence("/data/store")
            print(store.is_persisting)  # True
        """
        ...

    @classmethod
    def in_memory(cls) -> "RefgetStore":
        """Create a new in-memory RefgetStore.

        Creates a store that keeps all sequences in memory. Use this for
        temporary processing or when you don't need disk persistence.

        Returns:
            New empty RefgetStore with Encoded storage mode.

        Example::

            store = RefgetStore.in_memory()
            store.add_sequence_collection_from_fasta("genome.fa")
        """
        ...

    @classmethod
    def store_exists(cls, path: Union[str, PathLike]) -> bool:
        """Check whether a valid RefgetStore exists at the given path.

        Returns True if the path contains a store manifest file,
        indicating the store has been initialized. Returns False if the
        path does not exist or does not contain a store.

        This avoids hardcoding knowledge of the store's internal file
        format in calling code.

        Args:
            path: Path to the store directory.

        Returns:
            True if a store exists at the path, False otherwise.

        Example::

            from gtars.refget import RefgetStore
            RefgetStore.store_exists("/data/hg38_store")  # True
            RefgetStore.store_exists("/tmp/empty")  # False
        """
        ...

    @classmethod
    def on_disk(
        cls, cache_path: Union[str, PathLike], packed: bool = False
    ) -> "RefgetStore":
        """Create or load a disk-backed RefgetStore.

        If the directory contains an existing store (rgstore.json),
        loads it. Otherwise creates a new store with Encoded mode.

        Args:
            cache_path: Directory path for the store. Created if it doesn't exist.
            packed: Create the store with the packed layout (alpha): sequences
                are written into a few large pack files under ``packs/``
                instead of one ``.seq`` file each. A store's layout is fixed
                when it is created; opening an existing standalone store with
                ``packed=True`` raises an error. The packed format may change
                before it is declared stable.

        Returns:
            RefgetStore (new or loaded from disk).

        Example::

            store = RefgetStore.on_disk("/data/my_store")
            store.add_sequence_collection_from_fasta("genome.fa")
            # Store is automatically persisted to disk
            packed = RefgetStore.on_disk("/data/packed_store", packed=True)
        """
        ...

    def compact(self, prune_unreferenced: bool = False) -> Dict[str, int]:
        """Reclaim dead bytes in a packed store (alpha).

        Removing collections leaves their bytes inside pack files. This
        rewrites the live sequences into fresh packs and deletes the old ones.
        Reads return the same bases before and after.

        Args:
            prune_unreferenced: Also delete pack files that no index entry
                points to, such as packs left by a crashed writer. Only use
                this when no other process is writing to the store: a pack
                another writer has sealed but not committed yet is deleted too.

        Returns:
            Dict with ``packs_before``, ``packs_after``, ``bytes_reclaimed``
            and ``packs_pruned`` (pack files deleted by ``prune_unreferenced``).

        Raises:
            IOError: If the store is not a packed disk-backed store, or the
                rewrite fails.
        """
        ...

    def set_pack_cache(self, megabytes: int) -> None:
        """Turn the pack block cache on or off (alpha).

        Off by default. When on, reads from a packed store's local pack files
        go through a cache of 1 MiB blocks. It helps clustered reads (for
        example a sorted BED) on a cold network file system, and hurts
        scattered reads on stores larger than the cache.

        Args:
            megabytes: Cache size in megabytes; 0 turns the cache off.

        Example::

            store = RefgetStore.open_local("/scratch/packed_store")
            store.set_pack_cache(128)
        """
        ...

    @classmethod
    def open_local(cls, path: Union[str, PathLike]) -> "RefgetStore":
        """Open a local RefgetStore from a directory.

        Loads only lightweight metadata and stubs. Collections and sequences
        remain as stubs until explicitly accessed with get_collection()/get_sequence().

        Requires rgstore.json. Reads sequences.rgsi and collections.rgci (or
        collections/*.rgsi) if present.

        Args:
            path: Local directory containing the refget store.

        Returns:
            RefgetStore with metadata loaded, sequences lazy-loaded.

        Raises:
            IOError: If the store directory or index files cannot be read.

        Example::

            store = RefgetStore.open_local("/data/hg38_store")
            seq = store.get_substring("chr1_digest", 0, 1000)
        """
        ...

    @classmethod
    def open_remote(
        cls, cache_path: Union[str, PathLike], remote_url: str
    ) -> "RefgetStore":
        """Open a remote RefgetStore with local caching.

        Loads only lightweight metadata and stubs from the remote URL: the store
        manifest (rgstore.json) and collection index (collections.rgci). The
        sequence index (sequences.rgsi) is fetched on first sequence access, and
        sequence data (.seq files) on demand, cached locally.

        By default, persistence is enabled (sequences are cached to disk).
        Call `disable_persistence()` after loading to keep only in memory.

        Args:
            cache_path: Local directory to cache downloaded metadata and sequences.
                Created if it doesn't exist.
            remote_url: Base URL of the remote refget store (e.g.,
                "https://example.com/hg38" or "s3://bucket/hg38").

        Returns:
            RefgetStore with metadata loaded, sequences fetched on-demand.

        Raises:
            IOError: If remote metadata cannot be fetched or cache cannot be written.

        Example::

            store = RefgetStore.open_remote(
                "/data/cache/hg38",
                "https://refget-server.com/hg38"
            )
            # First access fetches from remote and caches
            seq = store.get_substring("chr1_digest", 0, 1000)
            # Second access uses cache
            seq2 = store.get_substring("chr1_digest", 1000, 2000)
        """
        ...

    def set_encoding_mode(self, mode: StorageMode) -> None:
        """Change the storage mode, re-encoding/decoding existing sequences as needed.

        When switching from Raw to Encoded, all Full sequences in memory are
        encoded (2-bit packed). When switching from Encoded to Raw, all Full
        sequences in memory are decoded back to raw bytes.

        Args:
            mode: The storage mode to switch to (StorageMode.Raw or StorageMode.Encoded).

        Raises:
            ValueError: If the store is on disk and holds sequences. Choose the
                mode when you create the store, before adding sequences.
            ValueError: If a sequence cannot be encoded with its stored
                alphabet. The store's alphabet metadata is wrong and the store
                must be re-imported. The store is left unchanged.
            ValueError: If mode is StorageMode.Zstd, which cannot be set from Python.

        Example::

            store = RefgetStore.in_memory()
            store.set_encoding_mode(StorageMode.Raw)
        """
        ...

    def enable_encoding(self) -> None:
        """Enable 2-bit encoding for space efficiency.

        Re-encodes any existing Raw sequences in memory.

        Raises:
            ValueError: If the store is on disk and holds sequences, or a
                sequence cannot be encoded with its stored alphabet (see
                set_encoding_mode).

        Example::

            store = RefgetStore.in_memory()
            store.disable_encoding()  # Switch to Raw
            store.enable_encoding()   # Back to Encoded
        """
        ...

    def disable_encoding(self) -> None:
        """Disable encoding, use raw byte storage.

        Decodes any existing Encoded sequences in memory.

        Raises:
            ValueError: If the store is on disk and holds sequences (see
                set_encoding_mode).

        Example::

            store = RefgetStore.in_memory()
            store.disable_encoding()  # Switch to Raw mode
        """
        ...

    def set_quiet(self, quiet: bool) -> None:
        """Set whether to suppress progress output.

        When quiet is True, operations like add_sequence_collection_from_fasta
        will not print progress messages.

        Args:
            quiet: Whether to suppress progress output.

        Example::

            store = RefgetStore.in_memory()
            store.set_quiet(True)
            store.add_sequence_collection_from_fasta("genome.fa")  # No output
        """
        ...

    def enable_persistence(self, path: Union[str, PathLike]) -> None:
        """Enable disk persistence for this store.

        Sets up the store to write sequences to disk. Any in-memory Full sequences
        are flushed to disk and converted to Stubs.

        Args:
            path: Directory for storing sequences and metadata.

        Raises:
            IOError: If the directory cannot be created or written to.

        Example::

            store = RefgetStore.in_memory()
            store.add_sequence_collection_from_fasta("genome.fa")
            store.enable_persistence("/data/store")  # Flush to disk
        """
        ...

    def disable_persistence(self) -> None:
        """Disable disk persistence for this store.

        New sequences will be kept in memory only. Existing Stub sequences
        can still be loaded from disk if local_path is set.

        Example::

            store = RefgetStore.open_remote("/cache", "https://example.com")
            store.disable_persistence()  # Stop caching new sequences
        """
        ...

    def add_sequence_collection_from_fasta(
        self,
        file_path: Union[str, PathLike],
        force: bool = False,
        namespaces: Optional[List[str]] = None,
        collection_alias: Optional[str] = None,
        standalone_file_limit: Optional[int] = None,
    ) -> tuple[SequenceCollectionMetadata, bool]:
        """Add a sequence collection from a FASTA file.

        Reads a FASTA file, digests the sequences, creates a SequenceCollection,
        and adds it to the store along with all its sequences.

        Args:
            file_path: Path to the FASTA file to import.
            force: If True, overwrite existing collections/sequences.
                If False (default), skip duplicates.
            namespaces: Optional list of namespace prefixes to extract aliases from
                FASTA headers. For example, ["ncbi", "refseq"] will scan headers
                for tokens like ``ncbi:NC_000001.11`` and register them as aliases.
            collection_alias: Register the imported collection under this
                collection alias, as ``"NAMESPACE:ALIAS"`` (e.g. ``"ucsc:hg38"``).
                This names the collection as a whole and is distinct from
                ``namespaces``. Errors if the alias already names a different
                collection, unless ``force`` is set.
            standalone_file_limit: Most ``.seq`` files a standard on-disk
                store may hold after the import. None means the default,
                500,000. The import stops before writing anything if it would
                go over. 0 is not special; pass a large number to lift the
                limit. ``force`` does not skip it. Packed stores ignore it.

        Returns:
            A tuple containing:
                - SequenceCollectionMetadata: Metadata for the collection.
                - bool: True if the collection was newly added, False if it already existed.

        Raises:
            IOError: If the file cannot be read or processed, or the import
                would go over ``standalone_file_limit``.

        Example::

            store = RefgetStore.in_memory()
            metadata, was_new = store.add_sequence_collection_from_fasta("genome.fa")
            print(f"{'Added' if was_new else 'Skipped'}: {metadata.digest}")

            # Extract aliases from FASTA headers
            metadata, was_new = store.add_sequence_collection_from_fasta(
                "genome.fa", namespaces=["ncbi", "refseq"]
            )
        """
        ...

    def add_sequence_collections_from_fastas(
        self,
        fastas: Union[str, PathLike, List[Union[str, PathLike]]],
        file_list: Optional[Union[str, PathLike]] = None,
        jobs: int = 0,
        force: bool = False,
        namespaces: Optional[List[str]] = None,
        standalone_file_limit: Optional[int] = None,
    ) -> ImportReport:
        """Import multiple FASTA files into the store.

        ``fastas`` accepts a single path, a glob pattern (e.g. "fasta/*.fa.gz"),
        a directory of FASTAs, or a list mixing any of these. ``file_list`` points
        at a file-of-filenames (one path per line; blank lines and #-comments
        ignored; may itself contain globs/directories). Inputs are expanded by
        gtars into a de-duplicated, deterministic order (explicit paths first,
        then file_list lines; directory/glob matches sorted lexicographically).
        ``jobs`` is the number of files imported concurrently (0 = auto, 1 =
        serial); it does not affect ordering or the resulting store.

        Args:
            fastas: A path, glob, directory, or list of any of these.
            file_list: Optional path to a file-of-filenames.
            jobs: Number of files imported concurrently (0 = auto, 1 = serial).
            force: If True, overwrite existing collections/sequences.
            namespaces: Optional namespace prefixes to extract aliases from headers.
            standalone_file_limit: Most ``.seq`` files a standard on-disk
                store may hold after the import. None means the default,
                500,000. The import stops before writing anything if it would
                go over. 0 is not special; pass a large number to lift the
                limit. ``force`` does not skip it. Packed stores ignore it.

        Returns:
            An :class:`ImportReport`. ``report.collections`` is a list of
            ``(SequenceCollectionMetadata, bool)`` tuples in expanded-input
            order (the bool is True if newly added);
            ``report.n_sequences_written``, ``report.n_sequences_deduped``, and
            ``report.n_collections_new`` are per-run ingest counters. Use these
            — not ``store.stats()`` — to report what an import actually added.

        Raises:
            ValueError: If the inputs cannot be expanded (e.g. glob matches nothing).
            IOError: If a file cannot be read or processed.

        Example::

            store = RefgetStore.in_memory()
            report = store.add_sequence_collections_from_fastas("data/*.fa.gz", jobs=4)
            print(report.n_collections_new, report.n_sequences_written)
        """
        ...

    def add_sequence_collection(
        self, collection: SequenceCollection, force: bool = False
    ) -> None:
        """Add a pre-built SequenceCollection to the store.

        Adds a SequenceCollection (created via ``digest_fasta()`` or programmatically)
        directly to the store without reading from a FASTA file.

        Args:
            collection: A SequenceCollection to add.
            force: If True, overwrite existing collections/sequences.
                If False (default), skip duplicates.

        Raises:
            IOError: If the collection cannot be stored.

        Example::

            from gtars.refget import RefgetStore, digest_fasta
            store = RefgetStore.in_memory()
            collection = digest_fasta("genome.fa")
            store.add_sequence_collection(collection)
        """
        ...

    def add_sequence(self, sequence: SequenceRecord, force: bool = False) -> None:
        """Add a sequence to the store without collection association.

        The sequence can be created using ``digest_sequence()`` and later
        retrieved by its digest via ``get_sequence()``.

        Args:
            sequence: A SequenceRecord created by ``digest_sequence()``.
            force: If True, overwrite existing. If False (default), skip duplicates.

        Raises:
            IOError: If the sequence cannot be stored.

        Example::

            from gtars.refget import RefgetStore, digest_sequence
            store = RefgetStore.in_memory()
            seq = digest_sequence(b"ACGTACGT")
            store.add_sequence(seq)
            retrieved = store.get_sequence(seq.metadata.sha512t24u)
        """
        ...

    # =========================================================================
    # Collection API
    # =========================================================================

    def list_collections(
        self,
        page: int = 0,
        page_size: int = 100,
        filters: Optional[Dict[str, str]] = None,
    ) -> Dict[str, Any]:
        """List collections with pagination and optional attribute filtering.

        Args:
            page: 0-indexed page number.
            page_size: Number of results per page.
            filters: Optional attribute filters (AND logic). Keys are attribute
                names (names, lengths, sequences, name_length_pairs,
                sorted_name_length_pairs, sorted_sequences), values are digests.

        Returns:
            Dict with "results" (list of SequenceCollectionMetadata) and
            "pagination" (dict with page, page_size, total).

        Example::

            # Get first page of all collections
            result = store.list_collections()
            for meta in result["results"]:
                print(f"{meta.digest}: {meta.n_sequences} sequences")
            print(f"Total: {result['pagination']['total']}")

            # Filter by names digest
            result = store.list_collections(filters={"names": "abc123"})
        """
        ...

    def remove_collection(
        self, digest: str, remove_orphan_sequences: bool = False
    ) -> bool:
        """Remove a collection from the store.

        Args:
            digest: The collection's SHA-512/24u digest string.
            remove_orphan_sequences: If True, also remove sequences no longer
                referenced by any remaining collection. Default: False.

        Returns:
            True if the collection was found and removed, False if not found.
        """
        ...

    def get_collection_metadata(
        self, collection_digest: str
    ) -> Optional[SequenceCollectionMetadata]:
        """Get metadata for a collection by digest.

        Returns lightweight metadata without loading the full collection.
        Use this for quick lookups of collection information.

        Args:
            collection_digest: The collection's SHA-512/24u digest.

        Returns:
            Collection metadata if found, None otherwise.

        Example::

            meta = store.get_collection_metadata("uC_UorBNf3YUu1YIDainBhI94CedlNeH")
            if meta:
                print(f"Collection has {meta.n_sequences} sequences")
        """
        ...

    def get_collection(self, collection_digest: str) -> SequenceCollection:
        """Get a collection by digest with all sequences loaded.

        Loads the collection and all its sequence data into memory.
        Use this when you need full access to sequence content.

        Args:
            collection_digest: The collection's SHA-512/24u digest.

        Returns:
            The collection with all sequence data loaded.

        Raises:
            IOError: If the collection cannot be loaded.

        Example::

            collection = store.get_collection("uC_UorBNf3YUu1YIDainBhI94CedlNeH")
            for seq in collection.sequences:
                print(f"{seq.metadata.name}: {seq.decode()[:20]}...")
        """
        ...

    def iter_collections(self) -> List[SequenceCollection]:
        """Iterate over all collections with their sequences loaded.

        This loads all collection data upfront and returns a list of
        SequenceCollection objects with full sequence data.

        For browsing without loading data, use list_collections() instead.

        Returns:
            List of all collections with loaded sequences.

        Example::

            for coll in store.iter_collections():
                print(f"{coll.digest}: {len(coll.sequences)} sequences")
        """
        ...

    def is_collection_loaded(self, collection_digest: str) -> bool:
        """Check if a collection is fully loaded.

        Returns True if the collection's sequence list is loaded in memory,
        False if it's only metadata (stub).

        Args:
            collection_digest: The collection's SHA-512/24u digest.

        Returns:
            True if loaded, False otherwise.
        """
        ...

    # =========================================================================
    # Sequence API
    # =========================================================================

    def list_sequences(self) -> List[SequenceMetadata]:
        """List all sequence metadata in the store.

        Returns metadata for all sequences without loading sequence data.
        Use this for browsing/inventory operations.

        Returns:
            List of metadata for all sequences in the store.

        Example::

            for meta in store.list_sequences():
                print(f"{meta.name}: {meta.length} bp")
        """
        ...

    def get_sequence_metadata(self, seq_digest: str) -> Optional[SequenceMetadata]:
        """Get metadata for a sequence by digest (no data loaded).

        Use this for lightweight lookups when you don't need the actual sequence.
        Automatically strips "SQ." prefix from digest if present.

        Args:
            seq_digest: The sequence's SHA-512/24u digest, optionally with "SQ." prefix.

        Returns:
            Sequence metadata if found, None otherwise.
        """
        ...

    def get_sequence(self, digest: str) -> SequenceRecord:
        """Retrieve a sequence record by its digest (SHA-512/24u or MD5).

        Loads the sequence data if not already in memory. Supports lookup
        by either SHA-512/24u (preferred) or MD5 digest. Automatically
        strips "SQ." prefix if present (case-insensitive).

        Args:
            digest: Sequence digest (SHA-512/24u base64url or MD5 hex string),
                optionally with "SQ." prefix.

        Returns:
            The sequence record with data.

        Raises:
            KeyError: If the sequence is not found.

        Example::

            record = store.get_sequence("aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2")
            print(f"Found: {record.metadata.name}")
            # Also works with SQ. prefix
            record = store.get_sequence("SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2")
        """
        ...

    def get_sequence_by_name(
        self, collection_digest: str, sequence_name: str
    ) -> SequenceRecord:
        """Retrieve a sequence by collection digest and sequence name.

        Looks up a sequence within a specific collection using its name
        (e.g., "chr1", "chrM"). Loads the sequence data if needed.
        Automatically strips "SQ." prefix from collection digest if present.

        Args:
            collection_digest: The collection's SHA-512/24u digest, optionally
                with "SQ." prefix.
            sequence_name: Name of the sequence within that collection.

        Returns:
            The sequence record with data.

        Raises:
            KeyError: If the sequence is not found.

        Example::

            record = store.get_sequence_by_name(
                "uC_UorBNf3YUu1YIDainBhI94CedlNeH",
                "chr1"
            )
            print(f"Sequence: {record.decode()[:50]}...")
        """
        ...

    def iter_sequences(self) -> List[SequenceRecord]:
        """Iterate over all sequences with their data loaded.

        This ensures all sequence data is loaded and returns a list of
        SequenceRecord objects with full sequence data.

        For browsing without loading data, use list_sequences() instead.

        Returns:
            List of all sequences with loaded data.

        Example::

            for seq in store.iter_sequences():
                print(f"{seq.metadata.name}: {seq.decode()[:20]}...")
        """
        ...

    def get_substring(self, seq_digest: str, start: int, end: int) -> str:
        """Extract a substring from a sequence (flow 1: lean partial read).

        Retrieves a specific region using 0-based, half-open coordinates
        [start, end), reading only the bytes that cover the region. Source
        resolution is resident -> local ``.seq`` -> remote HTTP byte-range, so a
        remote-backed store is served directly with no manual preload and
        without downloading or caching the whole sequence. For repeat-heavy
        access call ``load_sequence()`` (flow 3) first. Automatically strips
        "SQ." prefix from digest if present.

        Args:
            seq_digest: Sequence digest (SHA-512/24u), optionally with "SQ." prefix.
            start: Start position (0-based, inclusive).
            end: End position (0-based, exclusive).

        Returns:
            The substring sequence.

        Raises:
            KeyError: If the sequence is not found.

        Example::

            # Get first 1000 bases of chr1
            seq = store.get_substring("chr1_digest", 0, 1000)
            print(f"First 50bp: {seq[:50]}")
        """
        ...

    def stream_sequence(
        self,
        seq_digest: str,
        start: Optional[int] = None,
        end: Optional[int] = None,
        chunk_size: int = 65536,
    ) -> SequenceStream:
        """Stream a (sub)sequence as decoded bases without loading it (flow 2).

        Returns a :class:`SequenceStream` that yields ``str`` chunks lazily,
        reading from resident bytes, a local ``.seq``, or a remote HTTP
        byte-range as needed. Peak memory is O(1) in the region length. Omit
        ``start``/``end`` to stream the whole sequence.

        Args:
            seq_digest: Sequence digest (SHA-512/24u), optionally with "SQ." prefix.
            start: Start position (0-based, inclusive). Defaults to 0.
            end: End position (0-based, exclusive). Defaults to the sequence length.
            chunk_size: Bytes read per chunk (default 64 KiB).

        Returns:
            A SequenceStream iterator of decoded base chunks.
        """
        ...

    # =========================================================================
    # Store Management
    # =========================================================================

    def stats(self) -> dict:
        """Returns statistics about the store.

        Returns:
            dict with keys:
                - 'n_sequences': Total number of sequences (Stub + Full)
                - 'n_sequences_in_memory': Number of sequences whose bytes are
                  currently held in RAM (Full)
                - 'n_collections': Total number of collections (Stub + Full)
                - 'n_collections_in_memory': Number of collections whose
                  sequence list is currently held in RAM (Full)
                - 'storage_mode': Storage mode ('Raw' or 'Encoded')

        Note:
            These are a snapshot of CURRENT RAM residency, not a record of what
            an import run did. n_sequences_in_memory is structurally always 0
            for a disk-backed store: importing writes bytes to disk and keeps
            only a stub in memory. n_collections_in_memory only reflects
            collections fully loaded in memory; it resets on process start and
            also counts collections merely touched by a read, so it is not a
            count of collections ingested. For remote stores, collections are
            loaded on-demand when accessed. For per-run ingest counts, use the
            ImportReport returned by add_sequence_collections_from_fastas.

        Example::

            stats = store.stats()
            print(f"Store has {stats['n_sequences']} sequences")
            print(f"Collections: {stats['n_collections']} total, {stats['n_collections_in_memory']} in memory")
        """
        ...

    def write(self) -> None:
        """Write the store using its configured paths.

        Convenience method for disk-backed stores. Uses the store's own
        local_path and seqdata_path_template.

        Raises:
            IOError: If the store cannot be written.
        """
        ...

    def write_store_to_dir(
        self,
        root_path: Union[str, PathLike],
        seqdata_path_template: Optional[str] = None,
    ) -> None:
        """Write the store to a directory on disk.

        Persists the store with all sequences and metadata to disk using the
        RefgetStore directory format.

        Args:
            root_path: Directory path to write the store to.
            seqdata_path_template: Optional path template for sequence files (e.g.,
                "sequences/%s2/%s.seq" where %s2 = first 2 chars of digest,
                %s = full digest). Uses default if not specified.

        Example::

            store.write_store_to_dir("/data/my_store")
            store.write_store_to_dir("/data/my_store", "sequences/%s2/%s.seq")
        """
        ...

    # =========================================================================
    # Seqcol Features
    # =========================================================================

    def get_collection_level1(self, digest: str) -> dict:
        """Get level 1 representation (attribute digests) for a collection.

        Args:
            digest: Collection digest.

        Returns:
            dict with spec-compliant field names (names, lengths, sequences,
            plus optional name_length_pairs, sorted_name_length_pairs, sorted_sequences).
        """
        ...

    def get_collection_level2(self, digest: str) -> dict:
        """Get level 2 representation (full arrays, spec format) for a collection.

        Args:
            digest: Collection digest.

        Returns:
            dict with names (list[str]), lengths (list[int]), sequences (list[str]).
        """
        ...

    def match_sequence_names(self, digest_a: str, digest_b: str) -> dict[str, Any]:
        """Match collection-local names by sequence content.

        Returns:
            A mapping with collection_a, collection_b, matches, a_only, and
            b_only. Each row has digest, length, names_a, and names_b; repeated
            content may have many names.

        Raises:
            KeyError: If either collection digest is unknown.
        """
        ...

    def compare(self, digest_a: str, digest_b: str) -> dict:
        """Compare two collections by digest.

        Args:
            digest_a: First collection digest.
            digest_b: Second collection digest.

        Returns:
            dict with keys: digests, attributes, array_elements.
        """
        ...

    def find_collections_by_attribute(
        self, attr_name: str, attr_digest: str
    ) -> List[str]:
        """Find collections by attribute digest.

        Args:
            attr_name: Attribute name (names, lengths, sequences,
                name_length_pairs, sorted_name_length_pairs, sorted_sequences).
            attr_digest: The digest to search for.

        Returns:
            List of collection digests that have the matching attribute.
        """
        ...

    def get_attribute(self, attr_name: str, attr_digest: str) -> Optional[list]:
        """Get attribute array by digest.

        Args:
            attr_name: Attribute name (names, lengths, or sequences).
            attr_digest: The digest to search for.

        Returns:
            The attribute array, or None if not found.
        """
        ...

    def enable_ancillary_digests(self) -> None:
        """Enable computation of ancillary digests."""
        ...

    def disable_ancillary_digests(self) -> None:
        """Disable computation of ancillary digests."""
        ...

    def has_ancillary_digests(self) -> bool:
        """Returns whether ancillary digests are enabled."""
        ...

    def has_attribute_index(self) -> bool:
        """Returns whether the on-disk attribute index is enabled."""
        ...

    def enable_attribute_index(self) -> None:
        """Enable indexed attribute lookup (not yet implemented)."""
        ...

    def disable_attribute_index(self) -> None:
        """Disable indexed attribute lookup, using brute-force scan instead."""
        ...

    # =========================================================================
    # BED/FASTA Export
    # =========================================================================

    def export_fasta_from_regions(
        self,
        collection_digest: str,
        bed_file_path: Union[str, PathLike],
        output_file_path: Union[str, PathLike],
        label: str = "{name}",
    ) -> Dict[str, int]:
        """Export sequences from BED file regions to a FASTA file.

        Writes one record per region, labeled by ``label`` (see
        ``export_fasta``) with ``:start-end`` appended. The default label is
        the sequence name, so headers look like ``>chr1:0-10``.

        Args:
            collection_digest: The collection's SHA-512/24u digest.
            bed_file_path: Path to BED file defining regions.
            output_file_path: Path to write the output FASTA file; "-" writes to stdout.
            label: Label template (default "{name}"). Pass "{seq}" to label
                regions by sequence digest.

        Returns:
            Summary counts: n_records, n_bases, n_fallbacks, n_deduplicated.

        Raises:
            ValueError: If the label template is invalid.
            IOError: If files cannot be read/written or sequences not found.

        Example::

            store.export_fasta_from_regions(
                "uC_UorBNf3YUu1YIDainBhI94CedlNeH",
                "regions.bed",
                "output.fa",
            )
        """
        ...

    def substrings_from_regions(
        self, collection_digest: str, bed_file_path: Union[str, PathLike]
    ) -> List[RetrievedSequence]:
        """Get substrings for BED file regions as a list.

        Reads a BED file and returns a list of sequences for each region.

        Args:
            collection_digest: The collection's SHA-512/24u digest.
            bed_file_path: Path to BED file defining regions.

        Returns:
            List of retrieved sequence segments.

        Raises:
            IOError: If files cannot be read or sequences not found.

        Example::

            sequences = store.substrings_from_regions(
                "uC_UorBNf3YUu1YIDainBhI94CedlNeH",
                "regions.bed"
            )
            for seq in sequences:
                print(f"{seq.chrom_name}:{seq.start}-{seq.end}")
        """
        ...

    def export_fasta(
        self,
        output_path: Union[str, PathLike],
        collections: Optional[Union[str, List[str]]] = None,
        names: Optional[List[str]] = None,
        seq_digests: Optional[List[str]] = None,
        all: bool = False,
        label: str = "{seq}",
        molecule: Optional[Literal["dna", "protein"]] = None,
        line_width: int = 80,
    ) -> Dict[str, int]:
        """Export sequences as FASTA, to a file or to stdout.

        Choose records with exactly one of ``collections``, ``seq_digests`` or
        ``all``; choose how they are labeled with ``label``. Exports stream one
        sequence at a time and leave the store's loaded state unchanged; a
        remote store's sequences are not cached to disk.

        Label fields: ``{seq}`` sequence digest as a refget ID (``SQ.…``, the
        default), ``{seq:NS}`` the sequence's alias in namespace NS, ``{col}``
        collection digest, ``{col:NS}`` the collection's alias in namespace
        NS, ``{name}`` the sequence's name in its collection. Literal text is
        copied as-is. A missing alias falls back to the digest; records with
        no collection get ``{seq}``. The same label for the same sequence is
        written once; the same label for different sequences raises ValueError
        before any output.

        Args:
            output_path: FASTA path ('.gz' compresses); "-" writes to stdout.
            collections: Collection digest(s) to export.
            names: Only these sequence names in each selected collection.
            seq_digests: Sequence digests to export (no collection context).
            all: Export every collection plus sequences in no collection.
            label: Label template (default "{seq}").
            molecule: "dna" or "protein" to keep only that molecule type.
            line_width: Bases per line (default 80; 0 = one line per sequence).

        Returns:
            Summary counts: n_records, n_bases, n_fallbacks, n_deduplicated.

        Raises:
            ValueError: Bad selection, label template, namespace, molecule, or a label clash.
            BrokenPipeError: The reader closed stdout (for example ``| head``).
            IOError: If the file cannot be written or sequences are not found.

        Example::

            store.export_fasta("hg38.fa", collections=[digest], label="{name}")
            store.export_fasta("-", all=True)
            store.export_fasta("all.fa", all=True, label="{col:ucsc}/{name}")
        """
        ...

    # =========================================================================
    # Alias API
    # =========================================================================

    # Sequence aliases
    def add_sequence_alias(self, namespace: str, alias: str, digest: str) -> None:
        """Add a sequence alias: namespace/alias maps to sequence digest."""
        ...
    def get_sequence_metadata_by_alias(
        self, namespace: str, alias: str
    ) -> Optional[SequenceMetadata]:
        """Resolve a sequence alias to sequence metadata (no data loading)."""
        ...
    def get_sequence_by_alias(
        self, namespace: str, alias: str
    ) -> Optional[SequenceRecord]:
        """Resolve a sequence alias and return the loaded sequence record.

        Returns None if the alias is not found.
        """
        ...
    def get_aliases_for_sequence(self, digest: str) -> list[tuple[str, str]]:
        """Reverse lookup: find all (namespace, alias) pairs pointing to this sequence digest."""
        ...
    def list_sequence_alias_namespaces(self) -> list[str]:
        """List all sequence alias namespaces."""
        ...
    def list_sequence_aliases(self, namespace: str) -> Optional[list[str]]:
        """List all aliases in a sequence alias namespace."""
        ...
    def remove_sequence_alias(self, namespace: str, alias: str) -> bool:
        """Remove a single sequence alias. Returns True if it existed."""
        ...
    def load_sequence_aliases(self, namespace: str, path: str) -> int:
        """Load sequence aliases from a TSV file (alias\\tdigest per line)."""
        ...

    # Collection aliases
    def add_collection_alias(self, namespace: str, alias: str, digest: str) -> None:
        """Add a collection alias: namespace/alias maps to collection digest."""
        ...
    def get_collection_metadata_by_alias(
        self, namespace: str, alias: str
    ) -> Optional[SequenceCollectionMetadata]:
        """Resolve a collection alias to collection metadata (no data loading)."""
        ...
    def get_collection_by_alias(
        self, namespace: str, alias: str
    ) -> Optional[SequenceCollection]:
        """Resolve a collection alias and return the loaded collection.

        Returns None if the alias is not found.
        """
        ...
    def get_aliases_for_collection(self, digest: str) -> list[tuple[str, str]]:
        """Reverse lookup: find all (namespace, alias) pairs pointing to this collection digest."""
        ...
    def list_collection_alias_namespaces(self) -> list[str]:
        """List all collection alias namespaces."""
        ...
    def list_collection_aliases(self, namespace: str) -> Optional[list[str]]:
        """List all aliases in a collection alias namespace."""
        ...
    def remove_collection_alias(self, namespace: str, alias: str) -> bool:
        """Remove a single collection alias. Returns True if it existed."""
        ...
    def load_collection_aliases(self, namespace: str, path: str) -> int:
        """Load collection aliases from a TSV file (alias\\tdigest per line)."""
        ...

    # FHR metadata
    def set_fhr_metadata(self, collection_digest: str, metadata: FhrMetadata) -> None:
        """Set FHR metadata for a collection."""
        ...
    def get_fhr_metadata(self, collection_digest: str) -> Optional[FhrMetadata]:
        """Get FHR metadata for a collection. Returns None if missing."""
        ...
    def remove_fhr_metadata(self, collection_digest: str) -> bool:
        """Remove FHR metadata for a collection."""
        ...
    def list_fhr_metadata(self) -> list[str]:
        """List all collection digests that have FHR metadata."""
        ...
    def load_fhr_metadata(self, collection_digest: str, path: str) -> None:
        """Load FHR metadata from a JSON file and attach it to a collection."""
        ...

    def cache_sequences(self, digests: List[str], jobs: int = 0) -> CacheReport:
        """Download sequences from the remote into the local cache directory,
        in parallel, without loading them into memory.

        Run this once before starting workers that read these sequences: after
        it returns, their reads make no remote requests. Duplicates are
        collapsed, sequences already cached are skipped, and the largest
        downloads start first. Works with standalone and packed remotes.

        Unknown digests and failed downloads are listed in ``failed``, not
        raised. On a store with no remote this does nothing and counts every
        known digest as ``already_cached``. Byte counts are checked; digests
        are not (use :meth:`verify`). Safe to run in several processes on one
        cache: files are published by rename, so no reader sees a partial
        file. The download runs without the GIL and without holding the store, so other threads can keep using it.

        Args:
            digests: Sequence digests: SHA-512/24u (with or without "SQ."
                prefix) or MD5.
            jobs: Parallel downloads. 0 (default) = auto (8).

        Returns:
            CacheReport: Counts plus ``(digest, reason)`` for each failure.

        Raises:
            IOError: If the sequence index cannot be loaded or a remote store
                has no cache directory.

        Example::

            report = store.cache_sequences(digests, jobs=16)
            for digest, reason in report.failed:
                print(digest, reason)
        """
        ...

    def verify(
        self,
        digests: Optional[List[str]] = None,
        collection: Optional[str] = None,
        jobs: int = 0,
        check_md5: bool = True,
    ) -> VerifyReport:
        """Verify sequences against their stored digests.

        Streams each sequence's decoded bytes through the normal decode path
        and recomputes its sha512t24u (and md5, when one is stored) to check
        that the stored bytes still hash to the digest they are stored
        under.

        Args:
            digests: Only verify these sequence digests (sha512t24u or md5,
                "SQ." prefix optional). Mutually exclusive with
                ``collection``. Default (``None``) with ``collection`` also
                ``None``: verify every sequence in the store.
            collection: Only verify the sequences belonging to this
                collection: a digest, or ``"NAMESPACE:ALIAS"``. Mutually
                exclusive with ``digests``.
            jobs: Worker threads. 0 (default) = auto, 1 = serial.
            check_md5: Also recompute and compare md5 when the store has one
                recorded (default True).

        Returns:
            VerifyReport: Summary counts plus one VerifyFailure per bad
            sequence.

        Raises:
            ValueError: If both ``digests`` and ``collection`` are given.
            KeyError: If a requested digest, alias, or collection is not
                found.

        Example::

            report = store.verify()
            if not report.ok:
                for f in report.failures:
                    print(f.digest, f.kind)
        """
        ...

    def into_readonly(self) -> "ReadonlyRefgetStore":
        """Convert to a ReadonlyRefgetStore for concurrent read access.

        Consumes this store (replacing it with an empty in-memory store)
        and returns a ReadonlyRefgetStore whose read methods all use ``&self``
        (no mutable borrow), making it suitable for ``Arc<ReadonlyRefgetStore>``
        in servers.

        Call ``load_all_collections()`` or ``load_collection()`` before
        converting, since ReadonlyRefgetStore cannot lazy-load.

        Returns:
            ReadonlyRefgetStore: An immutable store suitable for concurrent access.

        Example::

            store = RefgetStore.open_remote("/cache", "https://example.com")
            store.load_all_collections()
            readonly = store.into_readonly()
            coll = readonly.get_collection("abc123")
        """
        ...

    def compute_vrs_ids(
        self,
        collection_digest: str,
        vcf_path: str,
        vrs_version: str = "2.0",
        skip_bad_lines: bool = False,
    ) -> List[Dict[str, Any]]:
        """Compute GA4GH VRS Allele identifiers for variants in a VCF file.

        Args:
            collection_digest: Digest of the sequence collection (genome assembly).
            vcf_path: Path to a VCF file (plain, gzip, or BGZF).
            vrs_version: VRS version the identifiers follow: "1.0" to "1.3",
                "2.0" or "2.1".
            skip_bad_lines: What to do with a line gtars cannot use: its
                chromosome is not in the genome, it cannot be parsed, or its REF
                does not match the genome. False raises an error that names the
                line. True leaves such lines out and gives one warning with the
                number skipped for each reason.

        Returns:
            One dict per ALT that is a sequence, with keys ``chrom``, ``pos``,
            ``ref``, ``alt`` and ``vrs_id``. ``pos`` is 0-based: the VCF's POS
            minus 1. ``ref`` and ``alt`` are as the VCF wrote them. Other ALTs
            (``<DEL>``, ``*``, ``.``, breakends) have no VRS ID and give no dict,
            whatever ``skip_bad_lines`` is.

        Raises:
            RuntimeError: If a line cannot be used and ``skip_bad_lines`` is False.
        """
        ...

    def compute_vrs_ids_parallel(
        self,
        collection_digest: str,
        vcf_path: str,
        output_path: str,
        threads: Optional[int] = None,
        vrs_version: str = "2.0",
        skip_bad_lines: bool = False,
    ) -> int:
        """Compute GA4GH VRS Allele identifiers in parallel and stream them to a TSV.

        Makes the collection's sequences resident (2-bit encoded, decoded on
        the fly), then runs worker threads with the GIL released. BGZF input
        uses the block-parallel reader; plain or gzip input uses a single
        reader. Rows are written in VCF order, identical to ``compute_vrs_ids``.

        Args:
            collection_digest: Digest of the sequence collection (genome assembly).
            vcf_path: Path to a VCF file (plain, gzip, or BGZF).
            output_path: Destination TSV. A header row
                ``chrom pos ref alt vrs_id`` is written first.
            threads: Worker threads. Defaults to available cores.
            vrs_version: VRS version the identifiers follow: "1.0" to "1.3",
                "2.0" or "2.1".
            skip_bad_lines: As for ``compute_vrs_ids``. After an error the TSV
                holds the rows of the lines before the bad one.

        Returns:
            Number of VRS results written.
        """
        ...

    def __len__(self) -> int: ...
    def __iter__(self) -> Iterator[SequenceMetadata]: ...
    def __str__(self) -> str: ...
    def __repr__(self) -> str: ...

class ReadonlyRefgetStore:
    """An immutable RefgetStore for concurrent read access.

    All read methods use immutable references, making this suitable for
    concurrent access patterns (e.g., shared across threads in a server).

    This type has NO write methods and NO constructors -- it is only
    obtainable via ``RefgetStore.into_readonly()``.

    Read methods that require preloaded data (e.g., ``get_collection()``)
    will error if the data was not loaded before conversion.

    Attributes:
        cache_path: Local directory path where the store is located or cached.
            None for in-memory stores.
        remote_url: Remote URL of the store if loaded remotely, None otherwise.
        storage_mode: Current storage mode (Raw, Encoded, or Zstd).

    Example::

        store = RefgetStore.open_remote("/cache", "https://example.com")
        store.load_all_collections()
        readonly = store.into_readonly()
        coll = readonly.get_collection("abc123")
    """

    cache_path: Optional[str]
    remote_url: Optional[str]

    @property
    def storage_mode(self) -> StorageMode:
        """Current storage mode (Raw, Encoded, or Zstd)."""
        ...

    # =========================================================================
    # Collection API
    # =========================================================================

    def list_collections(
        self,
        page: int = 0,
        page_size: int = 100,
        filters: Optional[Dict[str, str]] = None,
    ) -> Dict[str, Any]:
        """List collections with pagination and optional attribute filtering."""
        ...

    def get_collection_metadata(
        self, collection_digest: str
    ) -> Optional[SequenceCollectionMetadata]:
        """Get metadata for a collection by digest."""
        ...

    def get_collection(self, collection_digest: str) -> SequenceCollection:
        """Get a collection by digest with all sequences loaded.

        Requires that the collection was preloaded before conversion.

        Args:
            collection_digest: The collection's SHA-512/24u digest.

        Returns:
            The collection with all sequence data loaded.

        Raises:
            IOError: If the collection was not preloaded.
        """
        ...

    def is_collection_loaded(self, collection_digest: str) -> bool:
        """Check if a collection is fully loaded."""
        ...

    # =========================================================================
    # Seqcol Features
    # =========================================================================

    def get_collection_level1(self, digest: str) -> dict:
        """Get level 1 representation (attribute digests) for a collection."""
        ...

    def get_collection_level2(self, digest: str) -> dict:
        """Get level 2 representation (full arrays) for a collection."""
        ...

    def match_sequence_names(self, digest_a: str, digest_b: str) -> dict[str, Any]:
        """Match collection-local names by sequence content.

        Each result row has digest, length, names_a, and names_b.

        Raises:
            KeyError: If either collection digest is unknown.
        """
        ...

    def compare(self, digest_a: str, digest_b: str) -> dict:
        """Compare two collections by digest."""
        ...

    def find_collections_by_attribute(
        self, attr_name: str, attr_digest: str
    ) -> List[str]:
        """Find collections by attribute digest."""
        ...

    def get_attribute(self, attr_name: str, attr_digest: str) -> Optional[list]:
        """Get attribute array by digest."""
        ...

    def has_ancillary_digests(self) -> bool:
        """Returns whether ancillary digests are enabled."""
        ...

    def has_attribute_index(self) -> bool:
        """Returns whether the on-disk attribute index is enabled."""
        ...

    # =========================================================================
    # Sequence API
    # =========================================================================

    def list_sequences(self) -> List[SequenceMetadata]:
        """List all sequence metadata in the store."""
        ...

    def get_sequence_metadata(self, seq_digest: str) -> Optional[SequenceMetadata]:
        """Get metadata for a sequence by digest."""
        ...

    def get_sequence(self, digest: str) -> SequenceRecord:
        """Retrieve a sequence record by its digest.

        Args:
            digest: Sequence digest (SHA-512/24u or MD5).

        Returns:
            The sequence record with data.

        Raises:
            KeyError: If the sequence is not found.
        """
        ...

    def get_sequence_by_name(
        self, collection_digest: str, sequence_name: str
    ) -> SequenceRecord:
        """Retrieve a sequence by collection digest and sequence name.

        Args:
            collection_digest: The collection's SHA-512/24u digest.
            sequence_name: Name of the sequence within that collection.

        Returns:
            The sequence record with data.

        Raises:
            KeyError: If the sequence is not found.
        """
        ...

    def get_substring(self, seq_digest: str, start: int, end: int) -> str:
        """Extract a substring from a sequence (flow 1: lean partial read).

        Source resolution is resident -> local ``.seq`` -> remote HTTP
        byte-range; remote stores are served with no preload and without
        downloading whole sequences.

        Args:
            seq_digest: Sequence digest (SHA-512/24u).
            start: Start position (0-based, inclusive).
            end: End position (0-based, exclusive).

        Returns:
            The substring sequence.

        Raises:
            KeyError: If the sequence is not found.
        """
        ...

    def stream_sequence(
        self,
        seq_digest: str,
        start: Optional[int] = None,
        end: Optional[int] = None,
        chunk_size: int = 65536,
    ) -> SequenceStream:
        """Stream a (sub)sequence as decoded bases without loading it (flow 2).

        Returns a :class:`SequenceStream` yielding ``str`` chunks lazily from
        resident bytes, a local ``.seq``, or a remote HTTP byte-range. Peak
        memory is O(1) in the region length. Omit ``start``/``end`` to stream
        the whole sequence.
        """
        ...

    # =========================================================================
    # Store Info
    # =========================================================================

    def stats(self) -> dict:
        """Returns statistics about the store."""
        ...

    # =========================================================================
    # Alias API (read-only)
    # =========================================================================

    def get_sequence_metadata_by_alias(
        self, namespace: str, alias: str
    ) -> Optional[SequenceMetadata]:
        """Resolve a sequence alias to sequence metadata."""
        ...

    def get_sequence_by_alias(
        self, namespace: str, alias: str
    ) -> Optional[SequenceRecord]:
        """Resolve a sequence alias and return the loaded sequence record."""
        ...

    def get_aliases_for_sequence(self, digest: str) -> list[tuple[str, str]]:
        """Reverse lookup: find all (namespace, alias) pairs for this sequence."""
        ...

    def list_sequence_alias_namespaces(self) -> list[str]:
        """List all sequence alias namespaces."""
        ...

    def list_sequence_aliases(self, namespace: str) -> Optional[list[str]]:
        """List all aliases in a sequence alias namespace."""
        ...

    def get_collection_metadata_by_alias(
        self, namespace: str, alias: str
    ) -> Optional[SequenceCollectionMetadata]:
        """Resolve a collection alias to collection metadata."""
        ...

    def get_collection_by_alias(
        self, namespace: str, alias: str
    ) -> Optional[SequenceCollection]:
        """Resolve a collection alias and return the loaded collection."""
        ...

    def get_aliases_for_collection(self, digest: str) -> list[tuple[str, str]]:
        """Reverse lookup: find all (namespace, alias) pairs for this collection."""
        ...

    def list_collection_alias_namespaces(self) -> list[str]:
        """List all collection alias namespaces."""
        ...

    def list_collection_aliases(self, namespace: str) -> Optional[list[str]]:
        """List all aliases in a collection alias namespace."""
        ...

    # =========================================================================
    # FHR Metadata (read-only)
    # =========================================================================

    def get_fhr_metadata(self, collection_digest: str) -> Optional[FhrMetadata]:
        """Get FHR metadata for a collection."""
        ...

    def list_fhr_metadata(self) -> list[str]:
        """List all collection digests that have FHR metadata."""
        ...

    def cache_sequences(self, digests: List[str], jobs: int = 0) -> CacheReport:
        """Download sequences from the remote into the local cache directory,
        in parallel, without loading them into memory.

        Run this once before starting workers that read these sequences: after
        it returns, their reads make no remote requests. Duplicates are
        collapsed, sequences already cached are skipped, and the largest
        downloads start first. Works with standalone and packed remotes.

        Unknown digests and failed downloads are listed in ``failed``, not
        raised. On a store with no remote this does nothing and counts every
        known digest as ``already_cached``. Byte counts are checked; digests
        are not (use :meth:`verify`). Safe to run in several processes on one
        cache: files are published by rename, so no reader sees a partial
        file. The download runs without the GIL.

        Args:
            digests: Sequence digests: SHA-512/24u (with or without "SQ."
                prefix) or MD5.
            jobs: Parallel downloads. 0 (default) = auto (8).

        Returns:
            CacheReport: Counts plus ``(digest, reason)`` for each failure.

        Raises:
            IOError: If the sequence index cannot be loaded or a remote store
                has no cache directory.

        Example::

            report = store.cache_sequences(digests, jobs=16)
            for digest, reason in report.failed:
                print(digest, reason)
        """
        ...

    def verify(
        self,
        digests: Optional[List[str]] = None,
        jobs: int = 0,
        check_md5: bool = True,
    ) -> VerifyReport:
        """Verify sequences against their stored digests.

        See :meth:`RefgetStore.verify` for what this checks. This requires
        no preloading: it works directly off the store's sequence index.

        Args:
            digests: Only verify these sequence digests (sha512t24u or md5,
                "SQ." prefix optional). Default (``None``): verify every
                sequence in the store.
            jobs: Worker threads. 0 (default) = auto, 1 = serial.
            check_md5: Also recompute and compare md5 when the store has one
                recorded (default True).

        Returns:
            VerifyReport: Summary counts plus one VerifyFailure per bad
            sequence.

        Raises:
            KeyError: If a requested digest is not found.
        """
        ...

    def __len__(self) -> int: ...
    def __str__(self) -> str: ...
    def __repr__(self) -> str: ...

def sha512t24u_digest(readable: Union[str, bytes]) -> str:
    """Compute the GA4GH SHA-512/24u digest for a sequence.

    This function computes the GA4GH refget standard digest (truncated SHA-512,
    base64url encoded) for a given sequence string or bytes.

    Args:
        readable: Input sequence as str or bytes.

    Returns:
        The SHA-512/24u digest (32 character base64url string).

    Raises:
        TypeError: If input is not str or bytes.

    Example::
        from gtars.refget import sha512t24u_digest
        digest = sha512t24u_digest("ACGT")
        print(digest)
        # Output: 'aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2'
    """
    ...

def md5_digest(readable: Union[str, bytes]) -> str:
    """Compute the MD5 digest for a sequence.

    This function computes the MD5 hash for a given sequence string or bytes.
    MD5 is supported for backward compatibility with legacy systems.

    Args:
        readable: Input sequence as str or bytes.

    Returns:
        The MD5 digest (32 character hexadecimal string).

    Raises:
        TypeError: If input is not str or bytes.

    Example::
        from gtars.refget import md5_digest
        digest = md5_digest("ACGT")
        print(digest)
        # Output: 'f1f8f4bf413b16ad135722aa4591043e'
    """
    ...

def digest_fasta(fasta: Union[str, PathLike]) -> SequenceCollection:
    """Digest all sequences in a FASTA file and compute collection-level digests.

    This function reads a FASTA file and computes GA4GH-compliant digests for
    each sequence, as well as collection-level digests (Level 1 and Level 2)
    following the GA4GH refget specification.

    Args:
        fasta: Path to FASTA file (str or PathLike).

    Returns:
        Collection containing all sequences with their metadata and computed digests.

    Raises:
        IOError: If the FASTA file cannot be read or parsed.

    Example::
        from gtars.refget import digest_fasta
        collection = digest_fasta("genome.fa")
        print(f"Collection digest: {collection.digest}")
        print(f"Number of sequences: {len(collection)}")
    """
    ...

def compute_fai(fasta: Union[str, PathLike]) -> List[FaiRecord]:
    """Compute FASTA index (FAI) metadata for all sequences in a FASTA file.

    This function computes the FAI index metadata (offset, line_bases, line_bytes)
    for each sequence in a FASTA file, compatible with samtools faidx format.
    Only works with uncompressed FASTA files.

    Args:
        fasta: Path to FASTA file (str or PathLike). Must be uncompressed.

    Returns:
        List of FAI records, one per sequence, containing name, length,
        and FAI metadata (offset, line_bases, line_bytes).

    Raises:
        IOError: If the FASTA file cannot be read or is compressed.

    Example::
        from gtars.refget import compute_fai
        fai_records = compute_fai("genome.fa")
        for record in fai_records:
            print(f"{record.name}: {record.length} bp")
    """
    ...

def load_fasta(fasta: Union[str, PathLike]) -> SequenceCollection:
    """Load a FASTA file with sequence data into a SequenceCollection.

    This function reads a FASTA file and loads all sequences with their data
    into memory. Unlike digest_fasta(), this includes the actual sequence data,
    not just metadata.

    Args:
        fasta: Path to FASTA file (str or PathLike).

    Returns:
        Collection containing all sequences with their metadata and sequence data loaded.

    Raises:
        IOError: If the FASTA file cannot be read or parsed.

    Example::
        from gtars.refget import load_fasta
        collection = load_fasta("genome.fa")
        first_seq = collection[0]
        print(f"Sequence: {first_seq.decode()[:50]}...")
    """
    ...

def digest_sequence(
    data: bytes,
    name: Optional[str] = None,
    description: Optional[str] = None,
) -> SequenceRecord:
    """Create a SequenceRecord from raw data, computing all metadata.

    This is the sequence-level parallel to digest_fasta() for collections.
    It computes the GA4GH sha512t24u digest, MD5 digest, detects the alphabet,
    and returns a SequenceRecord with computed metadata and the original data.

    The input data is automatically uppercased to ensure consistent digest
    computation (matching FASTA processing behavior).

    Args:
        data: The raw sequence bytes (e.g., b"ACGTACGT").
        name: Optional sequence name (e.g., "chr1"). Defaults to "" if not provided.
        description: Optional description text for the sequence.

    Returns:
        A SequenceRecord with computed metadata and the original data (uppercased).

    Example::
        from gtars.refget import digest_sequence
        seq = digest_sequence(b"ACGTACGT")
        print(seq.metadata.length)
        # Output: 8

        seq = digest_sequence(b"ACGT", name="chr1")
        print(seq.metadata.name, seq.metadata.length)
        # Output: chr1 4

        # With description
        seq2 = digest_sequence(b"ACGT", name="chr1", description="Chromosome 1")
        print(seq2.metadata.description)
        # Output: Chromosome 1
    """
    ...

def compare_seqcols(
    a: Dict[str, List[Any]],
    b: Dict[str, List[Any]],
    digest_a: Optional[str] = None,
    digest_b: Optional[str] = None,
) -> Dict[str, Any]:
    """Compare two level-2 sequence collections, following the seqcol spec.

    Neither collection needs to be in a store. Every attribute is compared
    and must be a list; elements may be strings, numbers, or dicts (such as
    name_length_pairs), and dicts compare by content.

    Args:
        a: Level-2 collection A (attribute name -> list).
        b: Level-2 collection B.
        digest_a: Optional digest of A, copied into the result.
        digest_b: Optional digest of B, copied into the result.

    Returns:
        The spec comparison dict with keys digests, attributes and
        array_elements. a_and_b_same_order is None for an attribute when
        fewer than 2 elements are shared or duplicates are unbalanced.

    Raises:
        ValueError: If an attribute value is not a list.

    Example::
        from gtars.refget import compare_seqcols
        a = {"names": ["chr1", "chr2"], "lengths": [10, 20]}
        b = {"names": ["chr2", "chr1"], "lengths": [20, 10]}
        compare_seqcols(a, b)["array_elements"]["a_and_b_same_order"]
        # {'lengths': False, 'names': False}
    """
    ...
