# VRS IDs for variants

`gtars-vrs` computes [GA4GH VRS](https://vrs.ga4gh.org/) allele IDs, such as
`ga4gh:VA.0AePZIWZUNsUlQTamyLrjm2HWUw2opLt`. Two tools that use the same reference
sequence and the same VRS version give a variant the same ID, however it was written.

## From a VCF

```python
from gtars.refget import RefgetStore

store = RefgetStore.in_memory()
store.add_sequence_collection_from_fasta("genome.fa")
genome = store.list_collections()["results"][0].digest

for row in store.compute_vrs_ids(genome, "variants.vcf"):
    print(row["chrom"], row["pos"], row["ref"], row["alt"], row["vrs_id"])
```

For a large VCF, `store.compute_vrs_ids_parallel(genome, "variants.vcf", "ids.tsv")`
uses several threads and writes a table. `row["pos"]` counts from 0, one less than
the position in the VCF.

Use the exact genome you want to match. Some GRCh38 downloads mask regions or replace
rare letters with `N`, which changes the ID of every variant on those chromosomes.

## Choosing the VRS version

The same variant has a different ID in VRS 1.0, 1.2 and 2.0, so use the version of the
data you want to look variants up in. Pass it as `vrs_version`:

```python
store.compute_vrs_ids(genome, "variants.vcf", vrs_version="1.3")
```

| `vrs_version` | Used by |
|---|---|
| `"1.0"`, `"1.1"` | same IDs as each other |
| `"1.2"`, `"1.3"` | same IDs as each other; gnomAD v4.1 |
| `"2.0"` (default) | gnomAD v4.1.1, vrs-python 2.0 to 2.3 |
| `"2.1"` | same as 2.0 except for some insertions into repeats |

`gtars.vrs.hgvs.hgvs_to_vrs_id` computes an ID from an HGVS name and takes
`vrs_version` too.

## One variant at a time

`vrs_id` only hashes what it is given. Normalize the variant first, or an insertion or
deletion gets an ID that matches nothing:

```python
from gtars.vrs import normalize_allele, vrs_id

chrom = store.get_sequence_by_name(genome, "chr1").metadata.sha512t24u
bases = store.get_substring(chrom, 0, 1000)
n = normalize_allele(bases, 99, "G", "GA")   # position counts from 0
vrs_id(f"SQ.{chrom}", n["start"], n["end"], n["allele"], n["repeat_subunit_length"])
```

These two functions cover VRS 2.x only.

## IDs from gtars 0.12.0 and earlier

Before gtars 0.12.1, the IDs of deletions, reference alleles and most insertions into
repeats were wrong. Compute those again. IDs of substitutions were right.
