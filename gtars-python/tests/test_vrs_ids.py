"""The Python entry points must give the VRS IDs that vrs-python computes.

Expected IDs: gtars-vrs/tests/fixtures/vrs_python (see its generate.py).
"""

from pathlib import Path

import pytest

from gtars.refget import RefgetStore
from gtars.vrs import normalize_allele, vrs_id

FIXTURES = Path(__file__).parents[2] / "gtars-vrs/tests/fixtures/vrs_python"
ROWS = [line.split("\t") for line in (FIXTURES / "small.tsv").read_text().splitlines()[1:]]


@pytest.fixture(scope="module")
def store():
    s = RefgetStore.in_memory()
    s.set_quiet(True)
    s.add_sequence_collection_from_fasta(str(FIXTURES / "small.fa"))
    return s, s.list_collections(0, 1, {})["results"][0].digest


@pytest.mark.parametrize("version, column", [("2.0", 4), ("2.1", 5)])
def test_ids_match_vrs_python(store, tmp_path, version, column):
    store, collection = store
    vcf, tsv = tmp_path / "in.vcf", tmp_path / "out.tsv"
    vcf.write_text("".join(f"{c}\t{p}\t.\t{r}\t{a}\t.\t.\t.\n" for c, p, r, a, *_ in ROWS))
    expected = [row[column] for row in ROWS]

    serial = store.compute_vrs_ids(collection, str(vcf), vrs_version=version)
    assert [r["vrs_id"] for r in serial] == expected

    store.compute_vrs_ids_parallel(collection, str(vcf), str(tsv), vrs_version=version)
    assert [line.split("\t")[4] for line in tsv.read_text().splitlines()[1:]] == expected

    seqs = {s.metadata.name: s for s in store.get_collection(collection).sequences}
    for (chrom, pos, ref, alt, *_), want in zip(ROWS, expected):
        n = normalize_allele(seqs[chrom].decode(), int(pos) - 1, ref, alt, vrs_version=version)
        accession = "SQ." + seqs[chrom].metadata.sha512t24u
        got = vrs_id(accession, n["start"], n["end"], n["allele"], n["repeat_subunit_length"])
        assert got == want, (chrom, pos, ref, alt)
