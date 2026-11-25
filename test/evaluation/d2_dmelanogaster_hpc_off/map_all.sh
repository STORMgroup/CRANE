#!/bin/bash
set -e

THREAD=$1

PREFIX="d2_dmelanogaster"
PRESET="r10"
HPC="hpc_off"

bash ../../scripts/run_rawhash2_index.sh ${THREAD} ${PREFIX} ${PRESET} ${HPC}

# Map

# Event position files (end sample of each event) so RawHash2 maps chunk by chunk
DATA="../../data/crane_datasets/CRANE_data/${PREFIX}_small"

bash ../../scripts/run_rawhash2_corrected.sh ${THREAD} ${PREFIX} ${PRESET} ${HPC} scrappieR9 "${DATA}/${PREFIX}_scrappieR9_positions_corrected_${HPC}.tsv"

bash ../../scripts/run_rawhash2.sh ${THREAD} ${PREFIX} ${PRESET} ${HPC} scrappieR9 "${DATA}/${PREFIX}_scrappieR9_positions.tsv"

bash ../../scripts/run_rawhash2_corrected.sh ${THREAD} ${PREFIX} ${PRESET} ${HPC} scrappieR10 "${DATA}/${PREFIX}_scrappieR10_positions_corrected_${HPC}.tsv"

bash ../../scripts/run_rawhash2.sh ${THREAD} ${PREFIX} ${PRESET} ${HPC} scrappieR10 "${DATA}/${PREFIX}_scrappieR10_positions.tsv"

bash ../../scripts/run_rawhash2_corrected.sh ${THREAD} ${PREFIX} ${PRESET} ${HPC} campolina "${DATA}/${PREFIX}_campolina_positions_corrected_${HPC}.tsv"

bash ../../scripts/run_rawhash2.sh ${THREAD} ${PREFIX} ${PRESET} ${HPC} campolina "${DATA}/${PREFIX}_campolina_positions.tsv"

# Annotate

COMBINED="${PREFIX}_${PRESET}_${HPC}"

OUTDIR="results"
mkdir -p "${OUTDIR}"

TRUE_MAPPINGS="../../data/crane_datasets/CRANE_data/${PREFIX}_small/${PREFIX}_true_mappings.paf"

SEGMENTER="scrappieR9"

bash ../../scripts/annotate_paf.sh "${COMBINED}_${SEGMENTER}_corrected" "${TRUE_MAPPINGS}" "${OUTDIR}" "out_${SEGMENTER}_corrected/${PREFIX}_rawhash2_${PRESET}.paf"

bash ../../scripts/annotate_paf.sh "${COMBINED}_${SEGMENTER}" "${TRUE_MAPPINGS}" "${OUTDIR}" "out_${SEGMENTER}/${PREFIX}_rawhash2_${PRESET}.paf"

SEGMENTER="scrappieR10"

bash ../../scripts/annotate_paf.sh "${COMBINED}_${SEGMENTER}_corrected" "${TRUE_MAPPINGS}" "${OUTDIR}" "out_${SEGMENTER}_corrected/${PREFIX}_rawhash2_${PRESET}.paf"

bash ../../scripts/annotate_paf.sh "${COMBINED}_${SEGMENTER}" "${TRUE_MAPPINGS}" "${OUTDIR}" "out_${SEGMENTER}/${PREFIX}_rawhash2_${PRESET}.paf"

SEGMENTER="campolina"

bash ../../scripts/annotate_paf.sh "${COMBINED}_${SEGMENTER}_corrected" "${TRUE_MAPPINGS}" "${OUTDIR}" "out_${SEGMENTER}_corrected/${PREFIX}_rawhash2_${PRESET}.paf"

bash ../../scripts/annotate_paf.sh "${COMBINED}_${SEGMENTER}" "${TRUE_MAPPINGS}" "${OUTDIR}" "out_${SEGMENTER}/${PREFIX}_rawhash2_${PRESET}.paf"

# Summarize

OUTFILE="summary.txt"
> "$OUTFILE"   # clear previous output

find . -type f -name "*.throughput" | sort | while read -r file; do
    echo "File: $file" >> "$OUTFILE"

    if grep -q "Traceback" "$file"; then
        echo "out of memory" >> "$OUTFILE"
        echo "" >> "$OUTFILE"
        continue
    fi

    awk '
    /Summary:/ {
        reads=$2
        mapped=$4
        gsub(",", "", reads)
        gsub(",", "", mapped)
        summary=$0
    }

    /^T/ {
        TP=$2
        TN=$3
    }

    /^F/ {
        FP=$2
        FN=$3
    }

    /^NA:/ {
        NA=$2
    }

    /BP per sec:/ {
        bps_mean=$4
        bps_median=$5
    }

    /BP mapped:/ {
        bpm_mean=$3
        bpm_median=$4
    }

    /MS to map:/ {
        ms_mean=$4
        ms_median=$5
    }

    END {
        precision = (TP + FP > 0) ? TP / (TP + FP) : 0
        recall = (TP + FN > 0) ? TP / (TP + FN) : 0
        f1 = (precision + recall > 0) ? 2 * precision * recall / (precision + recall) : 0

        printf "%s\n", summary
        printf "TP: %.2f  FP: %.2f  FN: %.2f  TN: %.2f\n", TP, FP, FN, TN
        printf "Precision: %.4f\n", precision
        printf "Recall: %.4f\n", recall
        printf "F1 score: %.4f\n", f1
        printf "BP per sec (mean/median): %s / %s\n", bps_mean, bps_median
        printf "BP mapped (mean/median): %s / %s\n", bpm_mean, bpm_median
        printf "MS to map (mean/median): %s / %s\n", ms_mean, ms_median
        print ""
    }
    ' "$file" >> "$OUTFILE"

done

echo "Results written to $OUTFILE"