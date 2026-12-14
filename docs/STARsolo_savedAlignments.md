STARsolo saved alignments: the grouped alignment file (format version 1)
========================================================================

Status: draft, 2026-12-13, branch `alignsave` (off STAR 2.7.11b).

With `--soloOutAlign Grouped`, STARsolo writes one compact file that stores the alignments of every
read that has a corrected whitelist barcode, grouped by cell barcode → UMI → run → read →
alignments. The file is designed for re-counting: running Solo's counting again later (new
annotation, isoforms, other features) without mapping again. It is about a tenth of the size of
the SRA object of the same reads.

This document is the format specification. Section 9 lists the choices made while writing it.

## 1. What is stored, and what is not

A read is written if and only if all of these hold:

1. STAR reports it as mapped: unique, or multimapping to at most `--outFilterMultimapNmax` loci
   (the reads counted as "mapped" in `Log.final.out`).
2. Its cell barcode resolves to a whitelist barcode by Solo's own rules
   (`--soloCBmatchWLtype`). This is exactly the barcode Solo counts the read under, and the
   barcode STAR writes as the `CB` tag of a coordinate-sorted BAM. Solo rejects reads with an N
   or a homopolymer in the UMI (`noNinUMI`, `noUMIhomopolymer`), so they are not written.

For each written read the file stores:

| item | stored as |
|---|---|
| cell barcode | index into the whitelist (section 3.3) |
| UMI | the raw (uncorrected) UMI, 2 bits per base |
| run | index of the input file group the read came from (section 3.4) |
| alignments | all of them: reference, start, strand, CIGAR, mismatches |

Not stored: read sequence, qualities and names; soft-clipped and inserted bases; unmapped reads;
reads without a whitelist barcode; reads mapping to more than `--outFilterMultimapNmax` loci;
chimeric alignments; STAR's primary-alignment flag, alignment order, `AS` and `nM` values.

Identical reads (same UMI, run and alignments) are written as separate reads, not merged.

Why these fields are sufficient for re-counting:

* Barcode correction (`1MM_multi*`) uses the exact-match counts of all reads with a valid UMI,
  with no reference to genes, so the corrected barcode does not depend on the annotation.
* UMI correction (`1MM_CR`, `1MM_Directional*`) and `MultiGeneUMI*` filtering work per gene and
  per read, so they need the raw UMI and every read.
* Gene assignment uses the genomic blocks, junction-versus-indel gaps and the strand of each
  alignment; multi-gene counting (`--soloMultiMappers`) needs all alignments of a read, linked.
* Exception, the `SJ` feature: Solo counts only the junctions of the run's filtered junction list,
  which STAR writes as `SJ.out.tab` and filters over all mapped reads, including reads not in this
  file. To re-count `SJ` exactly, keep the run's `SJ.out.tab` with the file.

## 2. Turning it on

```
--soloOutAlign  None | Grouped      default: None
```

`Grouped` writes `<outFileNamePrefix><soloOutFileNames[0]>Aligned.grouped.sga`, by default
`Solo.out/Aligned.grouped.sga`. It does not depend on `--outSAMtype` (it works with
`--outSAMtype None`) or on `--soloFeatures`. It holds every alignment STAR reports for a read;
`--outSAMmultNmax` and `--outSAMfilter` limit only the SAM/BAM output.

Requirements (STAR exits with a parameter error otherwise): `--soloType CB_UMI_Simple`, a
whitelist (`--soloCBwhitelist` not `None`), a single-end cDNA read (the barcode read separate,
`--soloBarcodeMate 0`), a genome index generated without transformation and not a
SuperTranscriptome (checked after the genome is loaded), the standard `STAR` build (not
`STARlong`). With `--twopassMode Basic` the file is written in the second pass only (Solo is off
in the first).

Runs: give each input file group a name with STAR's existing read-group option, one entry per
comma-separated file of `--readFilesIn`, e.g. for an experiment of two runs

```
--readFilesIn r2_SRR1.fq,r2_SRR2.fq r1_SRR1.fq,r1_SRR2.fq  --outSAMattrRGline ID:SRR1 , ID:SRR2
```

The run index of a read is the index of its file in `--readFilesIn` (STAR's `readFilesIndex`);
the header lists the file names and, when given, the read-group IDs (section 4).

## 3. Conventions

### 3.1 Integers

* All fixed-width integers are little-endian.
* `varint`: unsigned LEB128 — 7 bits per byte, least significant group first, high bit set on
  every byte except the last.
* `zigzag`: a signed 64-bit value `v` is stored as the varint of `(u << 1) ^ (0 − (u >> 63))`,
  where `u` is `v` reinterpreted as unsigned 64-bit (two's complement): 0, −1, 1, −2 … become
  0, 1, 2, 3 ….
* A varint occupies at most 10 bytes and its value fits in 64 bits; for columns of 32-bit
  quantities (barcode, UMI, run, counts) it fits in 32 bits. Readers reject anything else.

### 3.2 Nucleotides

A, C, G, T are 0, 1, 2, 3. A sequence of length L is packed into an integer with the first base
in the most significant bits, so numeric order equals lexicographic order (STAR's
`convertNuclStrToInt64`).

### 3.3 Cell barcodes

A barcode is stored as its 0-based index in the whitelist as STAR processes it: sequences packed
(section 3.2), sorted, duplicates removed. This is the order of the rows of Solo's raw
`barcodes.tsv`. The header records the whitelist files, the number of barcodes and a checksum of
the processed list (section 4), so a reader can verify that it rebuilt the same list.

Sequences with non-ACGT characters are packed as STAR 2.7.11b packs them (`ParametersSolo.cpp`
tests the return value of `convertNuclStrToInt64`, the position of the non-ACGT character, as a
boolean): a sequence is skipped only when its one non-ACGT character is the first; one later
non-ACGT character is packed as A; packing stops at a second one, keeping the value of the
characters before it. A sequence of the wrong length stops STAR.

### 3.4 Runs

Runs are numbered 0 … R−1 in the order of the files in `--readFilesIn`. A file with R = 1 is a
single-run file; its blocks have no run columns (section 5.2) and every read has run 0.

### 3.5 Alignment coordinates

* Reference: 0-based index into the header's `references` list (STAR's chromosome order).
* Start: 0-based position of the first aligned (M) base on the reference, as in BAM's `pos`.
* Strand: 0 = forward, 1 = reverse (BAM flag 0x10).
* CIGAR: exactly the CIGAR STAR writes to BAM for this alignment, using the operations M, I, D,
  N, S (soft clips include the bases clipped by `--clipAdapterType` and by `--clip3p*/--clip5p*`;
  zero-length M blocks are omitted, as in STAR's BAM output — its text SAM output can differ).
  N marks a splice junction, D a deletion.
* Mismatches: every position in an M operation where the read base differs from the reference
  base, or either base is N (STAR turns every non-ACGT read character into N before aligning).
  This is the definition of STAR's `MD` tag
  (`ReadAlign::samAttrNM_MD`), so the `MD` tag can be rebuilt from the mismatches, the CIGAR and
  the genome.
  * position: 0-based offset in the read as it appears in SAM's SEQ field (reverse-complemented
    for reverse-strand alignments), counting soft-clipped and inserted bases;
  * substitution code, 1 byte: if the read base `r` and reference base `g` are both A/C/G/T,
    `(r − g) mod 4` (1, 2 or 3); otherwise `4 + r` with N = 4 (codes 4–8).

## 4. File layout

```
offset  size  content
0       8     magic "STARsga\0"
8       4     u32 format version = 1
12      4     u32 flags = 0 (reserved)
16      8     u64 H = length of the header
24      H     header: JSON, UTF-8
...           block 0, block 1, ... (section 5)
...           block index (section 6)
end-16  8     u64 file offset of the block index
end-8   8     magic "STARsga\0"
```

A reader can stream the file from the start (each block header gives its own size), or read the
footer and the block index for random access.

The header is a JSON object. Readers must ignore keys they do not know. Keys of version 1:

| key | content |
|---|---|
| `format` | `"STARsolo grouped alignments"` |
| `formatVersion` | 1 |
| `STAR` | `version`, `build` (compilation time/place, git branch/commit), `commandLine`, `commandLineFull` |
| `genome` | `dir`; `versionGenome`; `parameters` (text of `genomeParameters.txt`); `references`: array of `[name, length]` |
| `annotation` | `gtf`: the GTF the genome was generated with (`sjdbGTFfile` of `genomeParameters.txt`) |
| `whitelist` | `files`; `size` (barcodes after processing); `fnv1a64`: FNV-1a 64-bit hash, as 16 hex digits, of the processed sequences each followed by `\n` (the content of raw `barcodes.tsv`) |
| `solo` | `type`, `cbLen`, `umiLen`, `cbMatchWLtype`, `strand`, `umiDedup`, `umiFiltering`, `multiMappers`, `features`, `clipAdapterType`, `outFilterMultimapNmax` |
| `runs` | array, one object per run: `index`, `id` (read-group ID, or `null`), `files` (all files of the run: cDNA, then barcode) |
| `totals` | run totals for Solo's `Summary.csv`, below |
| `encoding` | `refBytes` (1, 2 or 4: width of the `ref` column), `zstdLevel`, `zstdWindowLogMax`, `zstdLDM` |

`totals` (all integers, over all input reads, including those not written):

| key | STAR source | used for |
|---|---|---|
| `readsInput` | `Number of input reads` | Number of Reads |
| `mappedUnique`, `mappedMultiple` | uniquely mapped; mapped to multiple loci | Reads Mapped to Genome |
| `unmappedTooManyLoci`, `unmappedMismatches`, `unmappedShort`, `unmappedOther` | the unmapped categories of `Log.final.out` | |
| `barcodes` | object: the counters of `Solo.out/Barcodes.stats` by name (`noNoAdapter` … `yesMultWLmatchWithMM`) | Reads With Valid Barcodes |
| `q30CBUMI` | `[bases with Q ≥ 30, all bases]` in CB+UMI | Q30 Bases in CB+UMI |
| `q30RNA` | `[bases with Q ≥ 30, all bases]` in the cDNA read after clipping (STAR's histogram) | Q30 Bases in RNA read |

"Reads With Valid Barcodes" in `Summary.csv` also subtracts reads whose 1-mismatch barcode was
rejected later; that part depends on the feature and can only be approximated from the file.

## 5. Blocks

A block holds the reads of a range of whole cell barcodes; barcodes increase strictly within a
block and from block to block. Blocks are independent: each can be decoded without the others.
The writer sorts the reads in bins of barcode ranges and groups whole bins into blocks of about
1 GiB of reads in its internal record format; readers must accept any block sizes. A block holds
at least one read.

### 5.1 Block header

```
size  content
4     magic "SGAB"
4     u32 C = number of column entries
4     u32 number of barcodes
4     u32 first barcode (whitelist index)
4     u32 last barcode
4     u32 reserved = 0
8     u64 number of UMIs
8     u64 number of run groups
8     u64 number of reads
8     u64 number of alignments
8     u64 number of mismatches
C × 24 per column: u32 column id, u32 reserved = 0, u64 compressed size, u64 decompressed size
```

A version-1 block lists each of the column ids 0–15 exactly once, in increasing order. The column
data follow the header in the order of the entries. Each column is one zstd frame (content size
and checksum flags set) of the given compressed size; size 0 means an empty column (no frame).
In a single-run file columns 3 and 4 are empty and the number of run groups equals the number of
UMIs. Readers reject a block that lacks one of the ids 0–15 or repeats one, and skip entries with
ids above 15 (reserved for later versions).

### 5.2 Columns

Order of the data: barcodes in increasing order; within a barcode, its UMIs in increasing order;
within a UMI, its reads in groups by run (increasing run index); within a group, its reads; for
each read, its alignments; for each alignment, its mismatches.

| id | name | one value per | type | value |
|---|---|---|---|---|
| 0 | `CB` | barcode | varint | first barcode of the block: its index; others: index − previous index |
| 1 | `CBnUMI` | barcode | varint | number of UMIs of the barcode (≥ 1) |
| 2 | `UMI` | UMI | varint | first UMI of a barcode: its packed value; others: value − previous value |
| 3 | `UMInGroup` | UMI | varint | number of run groups of the UMI (≥ 1). Multi-run files only |
| 4 | `run` | run group | varint | first group of a UMI: run index; others: index − previous index − 1. Multi-run files only |
| 5 | `nRead` | run group | varint | number of reads of the group (≥ 1); in a single-run file, of the UMI |
| 6 | `nAlign` | read | varint | number of alignments of the read (1 … `outFilterMultimapNmax`) |
| 7 | `ref` | alignment | u8, u16 or u32 (`refBytes`) | reference index |
| 8 | `strand` | alignment | u8 | 0 or 1 |
| 9 | `startAbs` | alignment without anchor | u32 | start |
| 10 | `startDelta` | alignment with anchor | zigzag | start − anchor's start |
| 11 | `cigar` | alignment | varint | CIGAR id: index into `cigarDict` |
| 12 | `cigarDict` | block | text | the block's distinct CIGAR strings in id order, each followed by `\n` |
| 13 | `mmN` | alignment | varint | number of mismatches |
| 14 | `mmPos` | mismatch | varint | first mismatch of an alignment: position; others: position − previous position − 1 |
| 15 | `mmSub` | mismatch | u8 | substitution code (section 3.5) |

**Anchor.** Let read j be the j-th read of a UMI (counted over all its run groups, 0-based) and
alignment k its k-th alignment. Its anchor is:

1. alignment k of read j−1 of the same UMI, if j > 0, read j−1 has more than k alignments, and
   that alignment is on the same reference; otherwise
2. alignment k−1 of read j, if k > 0 and it is on the same reference; otherwise
3. none: the start is in `startAbs`.

A decoder knows the reference of alignment k before its start (columns are separate), so it
applies the same rule to choose between `startAbs` and `startDelta`.

**Sort order (writer).** Decoders do not depend on it beyond the grouping above; it is fixed so
that the blocks are deterministic: the same input and parameters give byte-identical blocks for
any `--runThreadN` (the header records the command line, so the file as a whole differs when the
command line does).

* Alignments of a read: increasing by (reference, start, strand, CIGAR, mismatches), where a CIGAR
  compares as its sequence of BAM-encoded operations (`length << 4 | op`) and mismatches as their
  sequence of (position, code) pairs.
* Reads of a run group: increasing by their alignment lists (compared alignment by alignment, a
  shorter list first when it is a prefix of the other). Reads that compare equal are identical
  in every stored field, so their relative order does not change the file; identical reads are
  adjacent.
* CIGAR ids: CIGAR strings ranked by their number of alignments in the block, most frequent first;
  ties by string order.

## 6. Block index

```
size  content
4     magic "SGAI"
4     u32 reserved = 0
8     u64 N = number of blocks
N × 32 per block: u64 file offset of the block header, u64 block size in bytes (header and
       columns), u32 first barcode, u32 last barcode, u64 number of reads
```

The totals of written barcodes, UMIs, reads and alignments are the sums over the block headers.

## 7. Decoding

`col[name].next()` reads the next value of a column; `multi` = the file has more than one run.

```
read magic, version (reject any version other than 1), header
for each block:
    decompress its columns; dict = lines of col[cigarDict]
    for b in 0 .. nBarcodes-1:
        cb = col[CB].next() if b == 0 else cb + col[CB].next()
        for u in 0 .. col[CBnUMI].next()-1:
            umi = col[UMI].next() if u == 0 else umi + col[UMI].next()
            nGroups = col[UMInGroup].next() if multi else 1
            prev = []                        # alignments of the previous read of this UMI
            for g in 0 .. nGroups-1:
                if not multi:  run = 0
                elif g == 0:   run = col[run].next()
                else:          run = run + 1 + col[run].next()
                for r in 0 .. col[nRead].next()-1:
                    cur = []
                    for k in 0 .. col[nAlign].next()-1:
                        ref = col[ref].next();  strand = col[strand].next()
                        if k < len(prev) and prev[k].ref == ref:  start = prev[k].start  + col[startDelta].next()
                        elif k > 0 and cur[k-1].ref == ref:       start = cur[k-1].start + col[startDelta].next()
                        else:                                     start = col[startAbs].next()
                        cigar = dict[col[cigar].next()]
                        mm = [];  p = -1
                        for m in 0 .. col[mmN].next()-1:
                            p = p + 1 + col[mmPos].next();  mm.append((p, col[mmSub].next()))
                        cur.append((ref, start, strand, cigar, mm))
                    emit read(cb, umi, run, cur)
                    prev = cur
```

At the end of a block every cursor must be exactly at the end of its column, and the counts must
match the block header; anything else is a corrupt file.

To rebuild SAM records (without SEQ and QUAL): FLAG 0x10 for reverse strand, 0x100 for every
alignment but the first; POS = start + 1; MAPQ from the number of alignments as STAR does it
(`--outSAMmapqUnique` for 1, 3 for 2, 1 for 3–4, 0 for ≥ 5); tags `NH` (number of alignments),
`HI` (rank in the file, 1-based; not STAR's order), `MD` (from the mismatches, CIGAR and genome),
`CB` (whitelist sequence), `UR` (UMI sequence), `RG` (run ID).

The reference decoder is `extras/scripts/soloSavedAlignments.py`.

## 8. Size

Measured with a throwaway encoder of the same columns (zstd level 19, window log 27, long-distance
matching, each column compressed whole), on 1/8 subsamples of two 10x 3' v3 human runs mapped with
`--outFilterMultimapNmax 50`, and written by the STAR writer from the same subsamples (one block
each), in bytes per input read:

| field | SRR29637189 (151 nt): measured | writer | SRR27843191 (88 nt): measured | writer |
|---|---|---|---|---|
| barcode | 0.028 | 0.028 | 0.016 | 0.016 |
| UMI | 1.511 | 1.511 | 1.911 | 1.911 |
| reads per UMI | 0.114 | 0.114 | 0.042 | 0.042 |
| alignments per read | 0.094 | 0.094 | 0.084 | 0.084 |
| reference | 0.504 | 0.504 | 0.570 | 0.570 |
| start | 2.644 | 2.644 | 3.088 | 3.088 |
| strand | 0.144 | 0.144 | 0.140 | 0.140 |
| CIGAR | 1.477 | 1.394 | 0.778 | 0.742 |
| mismatches | 0.595 | 0.700 | 0.388 | 0.451 |
| **total** | **7.110** | **7.134** | **7.017** | **7.045** |

The writer's totals are whole files: header, block headers and index add under 0.001 B per read.
The measuring encoder stored mismatches of the primary alignment only; this format stores them for
every alignment, which adds a little for multimapping reads.

At full depth the measuring encoder gave 4.04 and 5.39 bytes per input read with at most 10 loci
(more reads per UMI). The writer gave 4.172 bytes per input read for the whole SRR29637189 (79.0M
reads, at most 50 loci, 3 blocks).

Run groups cost 0.122 B per input read for SRR27843191's subsample split into two runs by odd/even
spot (7.167 vs 7.045; the reads of a UMI fall into the two runs at random, the worst case), and
0.242 B per input read for the four runs of SRX15390082 (1/8 subsamples, 18.1M reads; 8.072 vs 7.830
for the same reads as one run). Single-run files pay nothing for them.

## 9. Choices made while writing this specification

1. Header as JSON (extensible, readable with any JSON library); binary block layout.
2. Independent blocks of whole barcodes, with an index: parallel compression and decoding, random
   access by barcode range. Blocks large enough (about 1 GiB of reads in the writer's record
   format, roughly 25 million reads) that the compression stays close to the whole-column
   measurement. Checked: the subsamples' one-block files are within 0.4% of it, and cutting
   them into 2, 4 or 8 blocks would cost 0.6–1.0%, 1.3–2.4% or 2.4–4.1% (mostly the CIGAR
   dictionary repeated in each block).
3. Alignments of a read sorted by position (as measured), not STAR's order; STAR's primary flag is
   not stored. Decoders mark the first alignment primary.
4. Start 0-based, as in BAM's binary `pos`.
5. Reference column width 1, 2 or 4 bytes by the number of references (1 byte for the 10x human
   and mouse references).
6. CIGAR dictionary per block, ids by frequency.
7. Mismatch definition, position and code as measured; equal to STAR's `MD` definition.
8. Run groups as columns 3–5, present only in multi-run files; run names from `--outSAMattrRGline`.
9. File name `Solo.out/Aligned.grouped.sga`.
10. Whitelist identified by file names, size and an FNV-1a 64 checksum, not stored in the file.
11. zstd for every column: level 19, window log up to 27, long-distance matching.
