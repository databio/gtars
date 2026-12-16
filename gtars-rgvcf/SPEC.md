# The rgvcf format, version 2

rgvcf (refget-anchored VCF) holds the positions and alleles of a VCF, and
nothing else: no IDs, quality, INFO or genotypes. A file belongs to one refget
sequence collection, named by its digest, and each chromosome is named by its
sequence digest. Single-base substitutions are stored without REF, which the
named sequence gives.

The records are in compressed pages of 1,024, with an index of the pages for
each chromosome. A file can be read over a network: the end of the file opens
it, and after that a reader needs one small index for a chromosome and the pages
around the region it wants.

Version 1 files have no index and cannot be read. Their VCF must be encoded
again.

## 1. Conventions

- Integers are little-endian. A `varint` is unsigned LEB128, at most 64 bits.
- Positions are 1-based, as in VCF. Position 0 is not allowed.
- A digest is 32 ASCII characters: the GA4GH sha512t24u digest, without an
  `SQ.` prefix. 32 zero bytes stand for "no digest".
- A frame is exactly one zstd frame that states its content size, has a content
  checksum, and names no dictionary. Nothing comes after it in its place.
- A reader must check every offset and length against the file before using it,
  check every rule for frames, and refuse a file that breaks a rule of this
  document.

## 2. Records

A record is one allele pair: `(position, REF, ALT)`. A VCF line with three ALTs
becomes three records, and several records may have the same position. Within a
chromosome the records are sorted by position, then REF, then ALT, comparing
bytes. A pair that the VCF repeats at one position is stored once.

Alleles are kept as the VCF wrote them, with one exception: an allele made of
letters only is stored in upper case. Symbolic and breakend alleles keep their
case. An ALT of `.` is kept as an allele. The encoder does not normalize, and it
does not check REF against the genome.

A chromosome that is not in the sequence collection has no sequence digest. REF
cannot be looked up for it, so it is stored for every record.

## 3. File

| part | bytes |
|---|---|
| header | `RGVC`, then the version as a u8: 2 |
| pages | the pages of each chromosome |
| page indexes | one for each chromosome |
| directory | the digests and the chromosome table |
| footer | 17 bytes |

The parts follow each other without gaps. Pages and page indexes are in the
order of the chromosome table, so their lengths in the directory give every
offset.

### Footer

| type | field |
|---|---|
| u64 | file offset of the directory |
| u32 | length of the directory in bytes |
| u8 | version: 2 |
| 4 bytes | `CFGR` |

The directory ends where the footer starts. In version 1 the byte before `CFGR`
is always 0, so the end of a file is enough to tell the versions apart.

### Directory

One frame. Its content is:

| type | field |
|---|---|
| digest | sequence collection |
| digest | set of sites (section 4), or no digest |
| u32 | number of chromosomes |

then for each chromosome:

| type | field |
|---|---|
| u8, bytes | length of the name, and the name in UTF-8 |
| digest | sequence, or no digest |
| u64 | number of records |
| u64 | length of all its pages in bytes |
| u64 | length of its page index in bytes |

### Page

Every page holds 1,024 records, except that the last one of a chromosome may
hold fewer. A page is one frame. Its content is three columns, one after the
other:

1. **Positions:** one varint per record. The first is the position itself, the
   others are the difference from the record before.
2. **Allele codes:** one byte per record. 0, 1, 2 and 3 are an SNV with ALT A, C,
   G and T. Its REF is one of A, C, G and T, and is not stored. 4 means that the
   alleles are in the text column.
3. **Text:** REF, a tab, ALT and a newline for each record with code 4.

### Page index

One frame. Its content is:

| type | field |
|---|---|
| varint per page | position of the page's first record, as the difference from the page before (for the first page, the position itself) |
| varint | position of the chromosome's last record, as the difference from the last page's first |
| varint per page | length of the page in bytes |

For a chromosome without records the content is the single varint 0.

To read positions `start` to `end` (not included), a reader needs the pages from
the last one that starts before `start` (or the first page) to the last one that
starts before `end`. The page before `start` matters even when the next page
starts exactly at `start`, because records at one position may be on both sides
of a page edge.

The index alone is enough to draw the density of a wide region: the records of a
page lie between its first position and the next page's.

### Compression

Any zstd level gives a valid file. The encoder uses level 19 unless told
otherwise. It ends a zstd block after each column, which makes the frames
smaller; a reader does not need to know.

## 4. Site-set digest

The digest names the set of sites in the file, whatever the compression level or
the order of the chromosomes. It is the rule of qtlstore's variant catalogs
(section 5 of `SPEC.md` in databio/qtl-browser), so a catalog and an rgvcf file
with the same sites have the same digest:

```
sha512t24u( for every record: "<sequence digest>\t<position>\t<REF>\t<ALT>\n" )
```

The chromosomes go in the order of their sequence digests, and the records of
each in file order. The position is in decimal. REF is written for SNVs too; the
encoder takes it from the VCF. A reader that has the genome can compute the
digest again, and a difference means that REF in the VCF was not what the genome
reads.

A file has no digest when the rule does not define one: a chromosome has no
sequence digest, or two chromosomes have the same one.

The sites `chr1 10177 A>AC`, `chr1 10352 T>TA` and `chr1 11012 C>G` on the
sequence `Ya6Rs7DHhDeg7YaOSg1EoNi3U_nQ9SvO` give
`uTMqNy84_Lfiat_iu8W7UfLNxVOSbehb`.
