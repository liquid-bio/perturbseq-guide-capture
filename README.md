# grna-capture

Count CRISPR guide UMIs per cell from 10x Genomics single-cell CRISPR screen FASTQs.

`extract_grna.py` is a replacement for the guide capture step of Cell Ranger. It reads R1/R2 FASTQ pairs and a Cell Ranger feature reference, and writes a per-cell, per-guide UMI count table. Guide calling (deciding which cells carry which guide) is left to downstream tools.

Cell Ranger looks for each feature on one read only, with one capture pattern per feature and exact or near-exact matching. Libraries where guide sequences appear on both reads or after several different capture sequences, or with many sequencing errors near the protospacer, lose most of their guide reads. This tool keeps Cell Ranger's cell barcode correction and UMI collapsing but loosens these limits:

- scans **both R1 and R2**, with any number of capture patterns per read;
- `(BC)` can be at the **start or end** of a pattern, and protospacers in different capture groups can have **different lengths**;
- allows **mismatches** in the capture sequence and protospacer, and an optional **indel** fallback via [edlib](https://github.com/Martinsos/edlib);
- for dual-spacer vectors with a separate construct barcode, can let **two agreeing spacers override a conflicting barcode** (`--barcode-captures`).

## Installation

Python 3 (tested with 3.12), standard library only. `edlib` is needed for `--allow-indel`:

```bash
pip install -r requirements.txt
```

## Inputs

**Feature reference** (`--ref-csv`): a Cell Ranger feature reference CSV. The columns used are `id`, `name`, `read`, `pattern`, `sequence`, `target_gene_id`, `target_gene_name`. Rows sharing the same `read` and `pattern` form one capture group. Unlike Cell Ranger, one guide name can have rows on R1 and R2 and under several patterns. Counts are reported per `name`, so all rows of one construct must share the same name.

```csv
id,name,read,pattern,sequence,feature_type,target_gene_id,target_gene_name
Gene01-BC1,Gene01,R1,(BC)TGGAATTCTCGGGTGCCAAGG,ACGTACGTACGTACG,CRISPR Guide Capture,ENSG01,Gene01
Gene01-BC2,Gene01,R2,CCTTGGCACCCGAGAATTCCA(BC),CGTACGTACGTACGT,CRISPR Guide Capture,ENSG01,Gene01
Gene01-1,Gene01,R2,TAATTTCTACTCTTGTAGAT(BC),ACGTTGCAAGCTTGACCATGGTA,CRISPR Guide Capture,ENSG01,Gene01
Gene01-2,Gene01,R2,TAATTTCTACTGTCGTAGAT(BC),TGCATGCAGTCAGTACGATCGAT,CRISPR Guide Capture,ENSG01,Gene01
```

`(BC)TGGAATTC…` means the guide sequence lies immediately before the capture sequence; `TAATTTCTAC…(BC)` means it lies immediately after.

**Library list** (`--lib-list`): a TSV with columns `name`, `r1`, `r2` (plain or gzipped FASTQ). Rows with the same name, or names starting with `FC` or with `GE` (for example `FC_L001`, `FC_L002`), are merged into one logical library. Libraries named in `--fc-library-names` are treated as Feature Barcode libraries; all others as Gene Expression libraries.

**Cell barcode whitelists**: the uncompressed 10x 3M-february-2018 whitelist and its translation table, both shipped with Cell Ranger:

```bash
CR=/path/to/cellranger
zcat $CR/lib/python/cellranger/barcodes/3M-february-2018.txt.gz > 3M-february-2018_TRU.txt
zcat $CR/lib/python/cellranger/barcodes/translation/3M-february-2018.txt.gz > 3M-february-2018_NXT.txt
```

The read structure assumed is 10x 3′ v3: R1 = 16 bp cell barcode + 12 bp UMI.

## Usage

```bash
python extract_grna.py \
  --ref-csv feature_reference.csv \
  --lib-list libraries.tsv \
  --output-dir out \
  --whitelist-tru 3M-february-2018_TRU.txt \
  --translation-nxt 3M-february-2018_NXT.txt \
  --fc-library-names FC \
  --pattern-mm 10% --sequence-mm 10% --max-n-bases 2 \
  --allow-indel --max-indel 1 --indel-sub-mm 2 \
  --barcode-captures TGGAATTCTCGGGTGCCAAGG,CCTTGGCACCCGAGAATTCCA \
  --workers 16 --chunk-size 500000
```

| Option | Default | Meaning |
|---|---|---|
| `--pattern-mm` | `10%` | Mismatches allowed in the capture sequence; an integer or a percentage of its length (rounded, at least 1) |
| `--sequence-mm` | `10%` | Mismatches allowed in the protospacer, same format |
| `--max-n-bases` | `0` | N bases allowed in the capture or protospacer region; each N is expanded to A/C/G/T |
| `--allow-indel` | off | Enable the edlib fallback for protospacers with insertions/deletions |
| `--max-indel` | `1` | Maximum insertions + deletions in the fallback |
| `--indel-sub-mm` | `2` | Maximum substitutions in the fallback |
| `--bc-confidence-threshold` | `0.975` | Posterior confidence needed to correct a cell barcode (Cell Ranger default) |
| `--barcode-captures` | off | Capture sequences (pattern without `(BC)`) that read the construct barcode; see below |
| `--workers` / `--chunk-size` | `1` / `200000` | Worker processes and read pairs per chunk |

With 16 workers and `--allow-indel`, throughput is about 150,000 read pairs per second (10–12 minutes per 100 million read pairs).

## How it works

1. **Cell barcode correction**: a re-implementation of Cell Ranger's `1MM_multi_Nbase_pseudocounts`. A first pass over R1 counts exact whitelist hits as the prior. Barcodes not in the whitelist are corrected to a 1-mismatch neighbour if its posterior confidence (prior with pseudocount 1 × base error probability from Q capped at 33) exceeds 0.975. Feature Barcode libraries are corrected against the Nextera list and translated to TruSeq barcodes, so both library types share one barcode space.
2. **Capture search**: on each read end, every capture group is searched with up to `--pattern-mm` mismatches. Exact and 1-mismatch hits come from a precomputed variant table; 2-mismatch hits come from a 3-segment pigeonhole index. The best capture group is used. If two groups tie, the read end is dropped.
3. **Protospacer matching, substitution first**: the sequence next to the capture is matched by exact lookup, then 1 and 2 mismatches. A unique hit is final. Only if this gives no match, or a tie, is edlib run (semi-global alignment). Bases trimmed for free next to the capture are counted as indels. Ties are rejected at every stage; a tie is never broken at random. Substitutions are tried first because Illumina errors are mostly substitutions. If the two were ranked together, a spurious 1-indel hit could outrank a true 2-substitution hit.
4. **UMI resolution**: each read end gives at most one guide name. Votes from R1 and R2 and from all reads of a (cell barcode, UMI) are pooled across chunks. The UMI goes to the name with the most supporting read ends. Ties are broken by best (mismatch + indel, mismatch), and UMIs still tied are discarded. UMIs containing N are excluded.

### Spacer priority (`--barcode-captures`)

In vectors that carry two spacers and a separate construct barcode, the barcode can disagree with the spacers because of PCR template switching or mis-assembled plasmids. When `--barcode-captures` is given, every feature found through those capture sequences counts as the *barcode slot*, and every other capture sequence is one *spacer slot*. Before the read-count vote, a UMI is assigned to construct B if:

- reads from at least two spacer slots were seen,
- every spacer slot read only construct B,
- and the barcode slot read some construct other than B.

All other UMIs are resolved by the vote as before. Without the option, results are identical to the plain vote. The log reports how many UMIs the rule was applied to and how many of them differ from the vote.

## Outputs

Per logical library, in `--output-dir`:

| File | Content |
|---|---|
| `output_by_gene_{lib}.csv` | UMI count per (cell barcode, guide name), split into `perfect_match`, `sub_1`, `sub_2`, … and `indel_1` by the best match of each UMI |
| `output_raw_reads_{lib}.csv` | Every matched read end before UMI collapsing: barcode, UMI, feature id/name, observed and reference sequence, mismatches, indels, source read, read name |
| `output_stats_{lib}.csv` | Counts before deduplication (barcode correction, capture and match results per read end) and after (UMIs, mismatch distribution, spacer priority) |
| `output_log_{lib}.log` | The same statistics in readable form |

Unmatched read ends are counted separately as `no_match` (no candidate within the thresholds) and `ambiguous` (tied candidates). Many `no_match` suggests thresholds that are too strict; many `ambiguous`, too loose.

## Test

`tests/run_test.sh` builds a synthetic dual-spacer library (60 cells, 24 constructs, ~2,600 read pairs). The reads include substitutions, 1 bp deletions, cell barcode errors, junk reads and chimeric UMIs. The script runs the tool with and without `--barcode-captures` and checks the counts exactly against the known truth.

```bash
PYTHON=python3 tests/run_test.sh
```

## Limitations

- R1 layout is fixed to 16 bp barcode + 12 bp UMI.
- The edlib fallback aligns against every reference sequence of the capture group, so it is slow for very large libraries (a warning is printed above 5,000 sequences).
- All matched read ends are held in memory until the library is written.
