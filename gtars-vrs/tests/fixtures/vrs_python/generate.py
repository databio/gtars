"""Write the VRS ID fixtures used by tests/vrs_ids_match_reference.rs.

  small.fa, small.tsv   VRS 2.0 and 2.1 IDs computed by vrs-python for indels in
                        short repeats
  gnomad.tsv            IDs published in gnomAD v4.1.1 (VRS 2.0)

No gtars code is used, so the IDs are an independent check.

No release of vrs-python computes VRS 2.1 IDs yet, so this uses the branch of
ga4gh/vrs-python#690. Its 2.0 IDs are the same as those of release 2.3.3.

    uv run --with git+https://github.com/ga4gh/vrs-python@83550c8bb \
        --with bioutils --with pysam generate.py
"""
import base64
import hashlib
import json
import os
import tempfile
import urllib.request
from collections import Counter
from itertools import product
from pathlib import Path

import pysam
from ga4gh.core import PrevVrsVersion, ga4gh_identify
from ga4gh.vrs import models, normalize
from ga4gh.vrs.dataproxy import _DataProxy

HERE = Path(__file__).resolve().parent


def accession(seq):
    return "SQ." + base64.urlsafe_b64encode(hashlib.sha512(seq.encode()).digest()[:24]).decode()


class OneSequence(_DataProxy):
    """The lookups vrs-python's normalizer makes, for a single sequence."""

    def __init__(self, seq):
        super().__init__()
        self.seq = seq

    def get_sequence(self, identifier, start=None, end=None):
        return self.seq[start:end]

    def get_metadata(self, identifier):
        return {"length": len(self.seq), "aliases": []}


def vrs_python_ids(seq, start, ref, alt):
    """The allele's (VRS 2.0, VRS 2.1) IDs."""
    allele = models.Allele(
        location=models.SequenceLocation(
            sequenceReference=models.SequenceReference(refgetAccession=accession(seq)),
            start=start, end=start + len(ref)),
        state=models.LiteralSequenceExpression(sequence=alt))
    allele = normalize(allele, data_proxy=OneSequence(seq))
    return ga4gh_identify(allele, as_version=PrevVrsVersion.V2_0), ga4gh_identify(allele)


def small():
    contigs, rows = [], []
    # Insertions and deletions of whole repeat units in tandem repeats.
    for unit in ("A", "AC", "ACC", "ACAT"):
        for copies in range(5):
            for partial in range(len(unit)):
                name = f"rep_{unit}_{copies}_{partial}"
                contigs.append((name, "GTG" + unit * copies + unit[:partial] + "GTG"))
                for k in range(1, 7):
                    rows.append((name, 2, "G", "G" + unit * k))
                    if k <= copies:
                        rows.append((name, 2, "G" + unit * k, "G"))
    # Every edit of 1-2 bases to 1-3 bases, REF == ALT included, where shifting
    # can run into either end of the sequence.
    for name, seq in (("short_AAAA", "AAAA"), ("short_ACAC", "ACAC"), ("short_AACA", "AACA")):
        contigs.append((name, seq))
        for start, n, m in product(range(4), (1, 2), (1, 2, 3)):
            if start + n <= 4:
                for alt in map("".join, product("AC", repeat=m)):
                    rows.append((name, start, seq[start:start + n], alt))
    (HERE / "small.fa").write_text("".join(f">{n}\n{s}\n" for n, s in contigs))
    seqs = dict(contigs)
    with open(HERE / "small.tsv", "w") as out:
        out.write("chrom\tpos\tref\talt\tvrs_2_0_id\tvrs_2_1_id\n")
        for name, start, ref, alt in rows:
            ids = vrs_python_ids(seqs[name], start, ref, alt)
            out.write("\t".join((name, str(start + 1), ref, alt, *ids)) + "\n")


def gnomad(per_kind=12):
    """Up to `per_kind` alleles of each kind from one region, with 300 bp of reference."""
    chrom, lo, hi, flank = "chr21", 33_000_000, 33_020_000, 150
    chr21 = "SQ.5ZUqxCmDDgN4xTRbaSjN8LwgZironmB8"  # GRCh38 chr21
    url = f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1.1/vcf/genomes/gnomad.genomes.v4.1.1.sites.{chrom}.vcf.bgz"
    ucsc = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={chrom};start={lo - 1000};end={hi + 1000}"
    seq = json.load(urllib.request.urlopen(ucsc))["dna"].upper()
    seen = Counter()
    with open(HERE / "gnomad.tsv", "w") as out:
        out.write("kind\taccession\twindow_start\twindow\tpos\tref\talt\tvrs_id\n")
        for rec in pysam.VariantFile(url).fetch(chrom, lo, hi):
            if rec.pos <= lo:
                continue
            for i, alt in enumerate((rec.ref, *rec.alts)):
                length, unit = rec.info["VRS_Lengths"][i], rec.info["VRS_RepeatSubunitLengths"][i]
                if i == 0:
                    kind = "reference"
                elif len(alt) < len(rec.ref):
                    kind = "deletion"
                elif len(alt) == len(rec.ref):
                    kind = "substitution"
                elif length is not None:
                    short = rec.info["VRS_Ends"][i] - rec.info["VRS_Starts"][i] < len(alt) - len(rec.ref)
                    kind = "insertion_partial_unit" if short else "insertion_repeat"
                else:
                    rolled = rec.info["VRS_Ends"][i] > rec.info["VRS_Starts"][i]
                    kind = "insertion_rolled_literal" if rolled else "insertion_literal"
                seen[kind] += 1
                if seen[kind] > per_kind:
                    continue
                start = rec.pos - 1 - flank
                window = seq[start - (lo - 1000):rec.pos - 1 + len(rec.ref) + flank - (lo - 1000)]
                out.write(f"{kind}\t{chr21}\t{start}\t{window}\t{rec.pos - 1}\t{rec.ref}\t{alt}\t{rec.info['VRS_Allele_IDs'][i]}\n")
    print(dict(seen))


small()
with tempfile.TemporaryDirectory() as tmp:
    os.chdir(tmp)  # pysam leaves the remote index in the working directory
    gnomad()
