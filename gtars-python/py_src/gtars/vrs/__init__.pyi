"""Type stubs for the gtars.vrs module."""

from typing import Any, Dict, Optional


def vrs_digest(
    seq_digest: str, start: int, end: int, alt: str, repeat_subunit_length: Optional[int]
) -> str: ...
def vrs_id(
    seq_digest: str, start: int, end: int, alt: str, repeat_subunit_length: Optional[int]
) -> str: ...
def normalize_allele(
    sequence: str,
    start: int,
    ref_allele: str,
    alt_allele: str,
    vrs_version: str = "2.0",
) -> Dict[str, Any]: ...
def location_digest(seq_digest: str, start: int, end: int) -> str: ...
