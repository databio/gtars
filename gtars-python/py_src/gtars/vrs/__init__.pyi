"""Type stubs for the gtars.vrs module.

Every `seq_digest` is a full refget accession: "SQ." followed by the 32-character
sha512t24u digest, such as "SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl". Anything else,
a digest without the prefix included, raises ValueError.
"""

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
