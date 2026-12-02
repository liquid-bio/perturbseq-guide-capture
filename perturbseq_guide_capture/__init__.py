"""
perturbseq-guide-capture: count CRISPR guide UMIs per cell from 10x Genomics FASTQs.

Reads R1/R2 FASTQ pairs and a Cell Ranger feature reference, and writes
per-cell, per-feature UMI counts. Compared with Cell Ranger's guide capture it:

- scans both R1 and R2, with any number of capture patterns, (BC) at the start
  or end of the pattern, and protospacers of different lengths;
- allows mismatches in the capture sequence (--capture-mismatches) and
  protospacer (--protospacer-mismatches), Cell Ranger style N-base expansion
  (--max-n), and an optional edlib fallback for indels (--allow-indels);
- corrects cell barcodes with Cell Ranger's 1MM_multi_Nbase_pseudocounts
  posterior. For 3' chemistries, CRISPR Guide Capture libraries carry capture
  sequence (CS1) barcodes, which are corrected against the CS1 list and
  translated to polyA barcodes so they match the gene expression library.

Matching is substitution-first: a unique substitution-only hit (exact,
sub_1, sub_2) is final; the indel fallback (exact capture-anchored alignment,
with edlib as a prefilter) is used only when that layer gives no_match or
ambiguous. Ties at any stage are rejected rather than guessed.

UMI resolution: each (cell barcode, UMI) is assigned to one feature name by
read-count vote, ties broken by (mismatches + indels, mismatches), still-tied
UMIs discarded. With --construct-barcode-captures, two or more agreeing spacer
slots override a conflicting construct barcode before the vote.

Modules: cli (arguments, main) -> reference (feature reference) and
barcodes (whitelists) -> pipeline (chunks, workers) -> capture and matching
(per read end) -> umi (per-UMI assignment) -> output (files).
"""

__version__ = '0.2.1'
