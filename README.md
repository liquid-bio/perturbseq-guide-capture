# perturbseq-guide-capture

Count CRISPR guide UMIs per cell from 10x Genomics single-cell CRISPR screen FASTQs.

> **Work in progress.** This tool is under active development, and options and output formats may still change. Bug reports, questions and suggestions are very welcome; please open an issue.

`perturbseq-guide-capture` replaces the guide capture step of Cell Ranger. It reads R1/R2 FASTQ pairs and a Cell Ranger feature reference, and writes per-cell, per-guide UMI counts as a CSV table and as a 10x-format matrix. Guide calling (deciding which cells carry which guide) is left to downstream tools.

Cell Ranger looks for each feature on one read only, with one capture pattern per feature and near-exact matching. Libraries where guide sequences appear on both reads or after several different capture sequences, or with sequencing errors near the protospacer, lose many guide reads. perturbseq-guide-capture keeps Cell Ranger's cell barcode correction and UMI collapsing but loosens these limits:

- scans **both R1 and R2**, with any number of capture patterns per read;
- `(BC)` can be at the **start or end** of a pattern, and protospacers in different capture groups can have **different lengths**;
- allows **mismatches** in the capture sequence and protospacer, and an optional **indel** fallback via [edlib](https://github.com/Martinsos/edlib);
- for constructs read in several places (for example two spacers and a construct barcode), resolves conflicting reads of one UMI by **the majority of those places**, or by a priority you choose (`--slot-rule`).

## Installation

Python ≥ 3.9 (tested with 3.12). The only dependency is [edlib](https://github.com/Martinsos/edlib).

```bash
python -m pip install --upgrade pip   # old pip versions cannot build the package
pip install git+https://github.com/liquid-bio/perturbseq-guide-capture
```

This installs two commands: `perturbseq-guide-capture` (also available as `python -m perturbseq_guide_capture`) and `perturbseq-guide-capture-demo`.

## Quick start

`perturbseq-guide-capture-demo` writes a small synthetic library into a directory. The library has 60 cells, 24 constructs (two spacers and a construct barcode each) and about 2,800 read pairs, together with a mock Cell Ranger directory holding its barcode whitelist. It prints the command to run:

```bash
perturbseq-guide-capture-demo demo
perturbseq-guide-capture --feature-ref demo/feature_reference.csv --libraries demo/libraries.tsv \
    --cellranger demo/cellranger --output-dir demo/out
```

The results are in `demo/out/guides/` (see [Outputs](#outputs)). For real data, replace the three input files and point `--cellranger` to a Cell Ranger installation.

## Supported chemistries

`--chemistry` sets the UMI length and which cell barcode files `--cellranger` looks up. Values follow Cell Ranger's `chemistry_defs.json`.

| `--chemistry` | 10x kit | UMI | Whitelist | CS1 → polyA translation | Tested on |
|---|---|---:|---|---|---|
| `SC3Pv2` | 3′ v2 | 10 | `737K-august-2016` | – | synthetic |
| `SC3Pv3` (default) | 3′ v3, v3.1, v3 HT | 12 | `3M-february-2018` | yes | real and synthetic |
| `SC3Pv3LT` | 3′ v3 LT | 12 | `9K-LT-march-2021` | yes | synthetic |
| `SC3Pv4` | GEM-X 3′ v4 | 12 | `3M-3pgex-may-2023` | yes | synthetic |
| `SC5P` | 5′ v1, v2, HT | 10 | `737K-august-2016` | – | synthetic |
| `SC5Pv3` | GEM-X 5′ v3 | 12 | `3M-5pgex-jan-2023` | – | synthetic |

"Synthetic" means simulated reads with known truth (see Tests). For every chemistry, the barcode files shipped with Cell Ranger 10.0 were also checked to load and translate correctly. Only `SC3Pv3` has been run on real sequencing data.

R1 must start with the 16 bp cell barcode followed by the UMI. On 3′ kits, guides captured by capture sequence 1 (CS1) carry a different cell barcode from the polyA-captured mRNA of the same bead. CRISPR Guide Capture libraries are therefore corrected against the CS1 barcode list and translated to the polyA barcode, so their barcodes match the gene expression library. On 5′ kits, guides are captured by the template switch oligo with the same barcode as mRNA, and no translation is used. Feature barcoding with Flex (fixed RNA profiling) uses probe barcodes and is not supported.

## Inputs

**Feature reference** (`--feature-ref`): a Cell Ranger feature reference CSV. The columns used are `id`, `name`, `read`, `pattern`, `sequence`, `target_gene_id` and `target_gene_name`. Rows with the same `read` and `pattern` form one capture group. Unlike Cell Ranger, one construct can have rows on R1 and R2 and under several patterns. Counts are reported per `name`, so all rows of one construct must share the same name. Only rows with `feature_type` `CRISPR Guide Capture` are used, and other feature types are skipped with a message. A pattern must be one `(BC)`, at its start or end, plus a capture sequence of A/C/G/T. Cell Ranger's `N` and `^` pattern symbols are not supported and stop the run with an error. Two features with the same sequence under the same pattern but different names also stop the run.

```csv
id,name,read,pattern,sequence,feature_type,target_gene_id,target_gene_name
Gene01-BC1,Gene01,R1,(BC)TGGAATTCTCGGGTGCCAAGG,ACGTACGTACGTACG,CRISPR Guide Capture,ENSG01,Gene01
Gene01-BC2,Gene01,R2,CCTTGGCACCCGAGAATTCCA(BC),CGTACGTACGTACGT,CRISPR Guide Capture,ENSG01,Gene01
Gene01-1,Gene01,R2,TAATTTCTACTCTTGTAGAT(BC),ACGTTGCAAGCTTGACCATGGTA,CRISPR Guide Capture,ENSG01,Gene01
Gene01-2,Gene01,R2,TAATTTCTACTGTCGTAGAT(BC),TGCATGCAGTCAGTACGATCGAT,CRISPR Guide Capture,ENSG01,Gene01
```

`(BC)TGGAATTC…` means the guide sequence lies immediately before the capture sequence; `TAATTTCTAC…(BC)` means it lies immediately after.

**Libraries** (`--libraries`): a tab-separated table with columns `library_id`, `library_type`, `fastq_r1` and `fastq_r2` (plain or gzipped FASTQ). Relative paths are taken relative to the directory of the table. `library_type` is `Gene Expression` or `CRISPR Guide Capture`, as in Cell Ranger. Rows with the same `library_id`, for example several lanes, are processed as one library. Gene Expression libraries are also searched for guide reads, which helps when guide transcripts are polyadenylated.

```tsv
library_id	library_type	fastq_r1	fastq_r2
GEX	Gene Expression	GEX_L001_R1.fastq.gz	GEX_L001_R2.fastq.gz
CRISPR	CRISPR Guide Capture	CRISPR_L001_R1.fastq.gz	CRISPR_L001_R2.fastq.gz
CRISPR	CRISPR Guide Capture	CRISPR_L002_R1.fastq.gz	CRISPR_L002_R2.fastq.gz
```

**Cell barcodes**: give `--cellranger /path/to/cellranger` to use the whitelist and translation table shipped with Cell Ranger (7.x and 10.x file names are both recognized). Alternatively, give the files with `--barcode-whitelist` and `--barcode-translation` (plain or gzipped). The translation table has two tab-separated columns in either order; the column that overlaps the whitelist more is taken as the polyA side. The 3′ v3 LT whitelist already contains both barcode forms and its translation table lists every pair in both directions, so each barcode is simply replaced by its partner.

## Usage

The minimal run needs four options; everything else has a default (3′ v3, up to 10% mismatches, no indels):

```bash
perturbseq-guide-capture --feature-ref feature_reference.csv --libraries libraries.tsv \
    --cellranger /path/to/cellranger --output-dir out
```

Add options as needed. For example, to tolerate N bases and indels and use 16 processes:

```bash
perturbseq-guide-capture --feature-ref feature_reference.csv --libraries libraries.tsv \
    --cellranger /path/to/cellranger --output-dir out \
    --max-n 2 --allow-indels --workers 16
```

Run `perturbseq-guide-capture --help` for the full list.

**Chemistry and cell barcodes**

| Option | Default | Meaning |
|---|---|---|
| `--chemistry` | `SC3Pv3` | 10x kit, see the table above |
| `--cellranger` | – | Cell Ranger directory used to find the barcode files for `--chemistry` |
| `--barcode-whitelist` / `--barcode-translation` | – | Barcode files given directly; override `--cellranger` |
| `--umi-length` | from `--chemistry` | UMI length after the cell barcode |
| `--cell-barcode-min-confidence` | `0.975` | Posterior confidence needed to correct a cell barcode (Cell Ranger default) |

**Matching**

| Option | Default | Meaning |
|---|---|---|
| `--capture-mismatches` | `10%` | Mismatches allowed in the capture sequence: an integer, or a percentage of its length rounded half up (10% of 15 bp = 2, 10% of 23 bp = 2, 0% = 0) |
| `--protospacer-mismatches` | `10%` | Mismatches allowed in the protospacer, same format |
| `--max-n` | `0` | N bases allowed in the capture or protospacer region; N matches any base |
| `--allow-indels` | off | Also match protospacers with insertions or deletions |
| `--max-indels` | `1` | Maximum insertions + deletions |
| `--indel-max-substitutions` | `2` | Maximum substitutions in a match with indels |
| `--slot-rule` | `majority` | How a UMI read in several slots is resolved before the read-count vote: `majority`, `priority` or `vote`; see [Slot rules](#slot-rules) |
| `--slot-priority` | – | For `--slot-rule priority`: slot numbers from highest to lowest tier, e.g. `2+3,1` |

**Run**

| Option | Default | Meaning |
|---|---|---|
| `--workers` | `1` | Worker processes |
| `--chunk-size` | `200000` | Read pairs per chunk |

With 16 workers and `--allow-indels`, throughput is about 70,000–160,000 read pairs per second, depending on node load and file system.

## How it works

1. **Cell barcode correction**: a re-implementation of Cell Ranger's `1MM_multi_Nbase_pseudocounts`. A first pass over R1 counts exact whitelist hits as the prior. A barcode not in the whitelist is corrected to a 1-mismatch neighbour if that neighbour's posterior confidence exceeds 0.975. The posterior uses the prior with a pseudocount of 1 and the base error probability from the quality score, capped at Q33.
2. **Capture search**: on each read end, every capture group is searched with up to `--capture-mismatches` mismatches, at positions that leave room for the protospacer. Exact and 1-mismatch hits come from a precomputed variant table; 2-mismatch hits come from a 3-segment pigeonhole index; higher thresholds scan every position. If nothing is found and the read contains N, every position is scanned again with N matching any base, up to `--max-n` per capture. The best capture group is used. If two groups tie, the read end is dropped.
3. **Protospacer matching, substitutions first**: the sequence next to the capture is matched by exact lookup, then with 1 and 2 mismatches, and a unique hit is final. Only if this gives no match or a tie is the indel fallback run. edlib preselects references within the edit distance limit. Each candidate is then aligned exactly, anchored next to the capture and free at the far end, with the fewest indels and then the fewest substitutions. Bases skipped next to the capture count as indels. The last reference base must align to a read base, so a terminal deletion cannot stand in for a substitution, unless the read ends inside the protospacer. An alignment with an indel is accepted only if it needs fewer substitutions than any alignment without one, so an indel is never added just to get under a threshold. With `--allow-indels`, a protospacer cut short by the end of the read by up to `--max-indels` bases can still match, and is counted as an indel. Ties are rejected at every stage; a tie is never broken at random. Substitutions go first because Illumina errors are mostly substitutions. If the two kinds of hit were ranked together, a spurious 1-indel hit could outrank a true 2-substitution hit.
4. **UMI resolution**: each read end gives at most one feature name. Votes from R1 and R2 and from all reads of a (cell barcode, UMI) are pooled across chunks. If the slot rule (below) does not decide, the UMI goes to the name with the most supporting read ends. Ties are broken by best (mismatches + indels, mismatches), and UMIs still tied are discarded. UMIs containing N are not counted.

### Slot rules

A construct can be read in several places, here called *slots*: for example a construct barcode and two spacers, each found through its own capture sequence. Slots are numbered from the feature reference, in order of first appearance, and listed at startup and in `summary.txt`:

```
slot 1: R1 (BC)TGGAATTCTCGGGTGCCAAGG + R2 CCTTGGCACCCGAGAATTCCA(BC)
slot 2: R2 TAATTTCTACTCTTGTAGAT(BC)
slot 3: R2 TAATTTCTACTGTCGTAGAT(BC)
```

Each capture pattern is one slot. The exception is two patterns that read the same sequence from the two ends of the molecule: their capture sequences are reverse complements, `(BC)` sits on opposite sides, and every feature's sequences are reverse complements too. These two patterns form one slot, like slot 1 above.

When the reads of one UMI disagree between slots, `--slot-rule` decides before the read-count vote:

- `majority` (default): construct B wins if at least two slots read only B, they are more than half of the slots read, and some slot read another construct. A library with a single slot is never affected.
- `priority`: `--slot-priority` lists slots from the highest tier down, tiers separated by `,` and slots of one tier by `+`; unlisted slots form the lowest tier. The highest tier with any slot read decides. If all its slots were read and all read only construct B, and a lower slot read another construct, B wins; otherwise the vote decides. For example, `2+3,1` lets two agreeing spacers override the construct barcode, but not one spacer alone.
- `vote`: the read-count vote only.

In vectors with two spacers and a construct barcode, the barcode can disagree with the spacers because of PCR template switching or mis-assembled plasmids. The summary reports how many UMIs the slot rule decided and how many of them differ from the vote.

## Outputs

One directory per library, `<output-dir>/<library_id>/`:

| File | Content |
|---|---|
| `guide_counts.csv` | UMIs per (cell barcode, feature name): `umi_count`, and the split by best match of each UMI into `umi_exact`, `umi_sub_1`, `umi_sub_2`, … and `umi_indel` |
| `feature_bc_matrix/` | The same counts in 10x MTX format (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`), with all features in the reference and barcodes suffixed `-1` as in Cell Ranger; the layout of Cell Ranger 3 and later; tested with `scanpy.read_10x_mtx(path, gex_only=False)` |
| `read_matches.csv.gz` | Every matched read end before UMI collapsing: cell barcode, UMI, feature id and name, target gene, read (R1/R2), capture sequence, slot, observed and reference sequence, substitutions, indels, read name |
| `summary.csv` | Read pair and UMI metrics, one per row |
| `summary.txt` | The parameters used and the same metrics in readable form |

Read ends where a capture sequence was found but no feature was assigned are counted as `no_match` (no candidate within the thresholds) or `ambiguous` (tied candidates). Many `no_match` suggests the thresholds are too strict; many `ambiguous`, too loose.

## Code layout

| Module | Content |
|---|---|
| `cli.py` | Command-line options and `main` |
| `chemistry.py` | Chemistry presets, Cell Ranger barcode file lookup |
| `reference.py` | Feature reference parsing and lookup tables |
| `barcodes.py` | Whitelist, CS1 → polyA translation, cell barcode correction |
| `fastq.py` | FASTQ pairs and the library table |
| `capture.py` | Capture sequence search |
| `matching.py` | Protospacer matching and the indel alignment |
| `umi.py` | Per-UMI vote and slot rules |
| `pipeline.py` | Chunking, worker processes, one library end to end |
| `output.py` | Output files |
| `demo.py` | The synthetic demo library (`perturbseq-guide-capture-demo`) |

## Tests

```bash
git clone https://github.com/liquid-bio/perturbseq-guide-capture
cd perturbseq-guide-capture
pip install ".[test]"
pytest
```

- `tests/test_end_to_end.py` uses the demo library: 60 cells, 24 constructs, about 2,800 read pairs in two FASTQ pairs. The reads include substitutions, 1 bp deletions, cell barcode errors, junk reads and chimeric UMIs. The test runs the command on this library for all six chemistries and all three slot rules, and checks the counts and the MTX exactly against the known truth. `SC3Pv3` finds its barcode files through `--cellranger`; the other chemistries get them directly.
- `tests/test_slots.py` checks the majority and priority rules on hand-made cases.
- `tests/test_alignment.py` compares the indel alignment with exhaustive enumeration of all alignments on random reads.
- `tests/test_thresholds.py` checks that mismatch thresholds are applied exactly. Capture sequences with exactly `--capture-mismatches` mismatches are always found, also above 2. An indel-free hit is never accepted beyond `--protospacer-mismatches`. Percentages are rounded half up.

## License

MIT, see [LICENSE](LICENSE).

## Limitations

- The cell barcode is fixed at 16 bp at the start of R1.
- The edlib fallback aligns against every reference sequence of the capture group, so it is slow for very large libraries; a warning is printed above 5,000 sequences.
- All matched read ends are held in memory until the library is written.
