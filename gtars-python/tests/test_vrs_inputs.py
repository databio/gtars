"""gtars must refuse VRS input that is wrong, never return an ID for it."""

import pytest

from gtars.refget import RefgetStore
from gtars.vrs import vrs_id


@pytest.fixture
def vrs_ids(tmp_path):
    """Compute the IDs of a VCF, given as text, on a genome of one short chromosome."""
    (tmp_path / "g.fa").write_text(">chr1\nGATTACA\n")
    store = RefgetStore.in_memory()
    genome, _ = store.add_sequence_collection_from_fasta(str(tmp_path / "g.fa"))
    vcf = tmp_path / "in.vcf"

    def run(text, **kwargs):
        vcf.write_text(text)
        return [r["vrs_id"] for r in store.compute_vrs_ids(genome.digest, str(vcf), **kwargs)]

    return run


def test_digest_without_sq_is_refused():
    with pytest.raises(ValueError, match='"SQ." followed by 32'):
        vrs_id("IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl", 3, 4, "T", None)


def test_lowercase_alt_gets_the_same_id(vrs_ids):
    [upper] = vrs_ids("chr1\t3\t.\tT\tG\n")
    assert vrs_ids("chr1\t3\t.\tT\tg\n") == [upper]


def test_breakend_gets_no_id(vrs_ids):
    assert vrs_ids("chr1\t3\t.\tT\tT]chr2:5]\n") == []


def test_unknown_chromosome_is_an_error_unless_skipped(vrs_ids):
    vcf = "1\t3\t.\tT\tG\nchr1\t3\t.\tT\tG\n"
    with pytest.raises(RuntimeError, match='VCF line 1: chromosome "1" is not in this genome'):
        vrs_ids(vcf)
    with pytest.warns(UserWarning, match="skipped 1 VCF line: 1 on a chromosome"):
        assert len(vrs_ids(vcf, skip_bad_lines=True)) == 1
