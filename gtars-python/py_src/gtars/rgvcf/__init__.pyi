"""Type stubs for the gtars.rgvcf module."""

from typing import Dict, List, Optional, Union


def encode_vcf(
    vcf: str, store_path: str, out: str, collection: Optional[str] = None
) -> Dict[str, Union[int, str, List[str], None]]: ...
