"""Add a column of VRS 1.0 IDs, computed by vrs-python 0.6.4 (2021), to examples.tsv
and small.tsv.

Run after generate.py, which writes both files without them.

    uv run --python 3.9 --with ga4gh.vrs==0.6.4 --with "jsonschema<4" \\
        --with "setuptools<60" --with bioutils generate_1_0.py
"""
import base64
import hashlib
from pathlib import Path

from ga4gh.core import ga4gh_identify
from ga4gh.vrs import models, normalize

HERE = Path(__file__).resolve().parent


class OneSequence:
    """The lookups vrs-python's normalizer makes, for a single sequence."""

    def __init__(self, seq):
        self.seq = seq

    def get_sequence(self, identifier, start=None, end=None):
        return self.seq[start:end]

    def get_metadata(self, identifier):
        return {"length": len(self.seq), "aliases": []}


def vrs_1_0_id(seq, start, ref, alt):
    digest = base64.urlsafe_b64encode(hashlib.sha512(seq.encode()).digest()[:24]).decode()
    allele = models.Allele(
        location=models.SequenceLocation(
            sequence_id="ga4gh:SQ." + digest,
            interval=models.SimpleInterval(start=start, end=start + len(ref))),
        state=models.SequenceState(sequence=alt))
    return ga4gh_identify(normalize(allele, data_proxy=OneSequence(seq)))


def add_column(name, allele):
    """Append the VRS 1.0 ID of `allele(row)` = (sequence, 1-based position, REF, ALT)."""
    header, *rows = (HERE / name).read_text().splitlines()
    assert "vrs_1_0_id" not in header, f"{name} already has VRS 1.0 IDs: run generate.py first"
    with open(HERE / name, "w") as out:
        out.write(header + "\tvrs_1_0_id\n")
        for row in rows:
            seq, pos, ref, alt = allele(row.split("\t"))
            out.write(f"{row}\t{vrs_1_0_id(seq, int(pos) - 1, ref, alt)}\n")


fasta = (HERE / "small.fa").read_text().split()
seqs = {name[1:]: seq for name, seq in zip(fasta[::2], fasta[1::2])}
add_column("examples.tsv", lambda row: row[1:5])
add_column("small.tsv", lambda row: (seqs[row[0]], *row[1:4]))
