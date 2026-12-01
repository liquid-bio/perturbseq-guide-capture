#!/bin/bash
# End-to-end test on synthetic data: read-count vote and spacer priority.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
D=$PWD/data
$PY make_synthetic.py "$D"
common=(--ref-csv "$D/feature_reference.csv" --lib-list "$D/libraries.tsv"
        --whitelist-tru "$D/whitelist_tru.txt" --translation-nxt "$D/translation_nxt.txt"
        --fc-library-names FC --max-n-bases 2 --allow-indel --max-indel 1 --indel-sub-mm 2
        --workers 2 --chunk-size 1000)
$PY ../extract_grna.py "${common[@]}" --output-dir "$D/out_vote" 2> "$D/out_vote.log"
$PY ../extract_grna.py "${common[@]}" --output-dir "$D/out_priority" \
    --barcode-captures TGGAATTCTCGGGTGCCAAGG,CCTTGGCACCCGAGAATTCCA 2> "$D/out_priority.log"
$PY check.py "$D/out_vote" "$D/expected_vote.csv"
$PY check.py "$D/out_priority" "$D/expected_spacer_priority.csv"
grep "Spacer priority" "$D/out_priority/output_log_FC.log"
echo "All tests passed."
