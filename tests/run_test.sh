#!/bin/bash
# End-to-end tests on synthetic data: three chemistries, read-count vote and
# spacer priority, compared exactly with the known truth.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
CAPTURES=TGGAATTCTCGGGTGCCAAGG,CCTTGGCACCCGAGAATTCCA
matching=(--max-n 2 --allow-indels --max-indels 1 --indel-max-substitutions 2
          --workers 2 --chunk-size 1000)

run_case() {  # name chemistry umi_length translation|no-translation barcode-options...
    local name=$1 chem=$2 umi=$3 mode=$4; shift 4
    local d=$PWD/data/$name
    $PY make_synthetic.py "$d" "$umi" "$mode"
    for rule in vote spacer_priority; do
        local extra=()
        [[ $rule == spacer_priority ]] && extra=(--construct-barcode-captures "$CAPTURES")
        $PY ../perturbseq_guide_capture.py --feature-ref "$d/feature_reference.csv" \
            --libraries "$d/libraries.tsv" --output-dir "$d/out_$rule" \
            --chemistry "$chem" "$@" "${matching[@]}" ${extra[@]+"${extra[@]}"} 2> "$d/out_$rule.log"
        $PY check.py "$d/out_$rule/guides" "$d/expected_$rule.csv"
    done
}

WL=cellranger/lib/python/cellranger/barcodes/3M-february-2018_TRU.txt.gz
# 3' v3: CS1 barcodes, whitelist and translation found via --cellranger
run_case SC3Pv3 SC3Pv3 12 translation --cellranger "$PWD/data/SC3Pv3/cellranger"
# GEM-X 5' v3: polyA barcodes, no translation
run_case SC5Pv3 SC5Pv3 12 no-translation --barcode-whitelist "$PWD/data/SC5Pv3/$WL"
TR=cellranger/lib/python/cellranger/barcodes/translation/3M-february-2018_NXT.txt.gz
# 3' v3 LT and GEM-X 3' v4: CS1 barcodes, files given directly
run_case SC3Pv3LT SC3Pv3LT 12 translation \
    --barcode-whitelist "$PWD/data/SC3Pv3LT/$WL" --barcode-translation "$PWD/data/SC3Pv3LT/$TR"
run_case SC3Pv4 SC3Pv4 12 translation \
    --barcode-whitelist "$PWD/data/SC3Pv4/$WL" --barcode-translation "$PWD/data/SC3Pv4/$TR"
# 5' v1/v2 and 3' v2: 10 bp UMI, no translation
run_case SC5P SC5P 10 no-translation --barcode-whitelist "$PWD/data/SC5P/$WL"
run_case SC3Pv2 SC3Pv2 10 no-translation --barcode-whitelist "$PWD/data/SC3Pv2/$WL"
echo "All tests passed."
