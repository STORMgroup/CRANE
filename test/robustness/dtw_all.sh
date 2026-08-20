#!/bin/bash
set -e

THREAD=$1

if [ -z "${THREAD}" ]; then
    echo "Usage: $0 <num_threads>" >&2
    exit 1
fi

PREFIX="d2_dmelanogaster"
SEGMENTER="scrappieR10"

DATA_DIR="../data/crane_datasets/CRANE_data/${PREFIX}_small"
FASTQ="${DATA_DIR}/${PREFIX}_reads.fastq"                                  
MODEL_FILE="../../extern/kmer_models/uncalled_r1041_model_only_means.txt"  

OUTDIR="results/dtw"
mkdir -p "${OUTDIR}"

OUTFILE="dtw_summary.txt"
> "$OUTFILE"   # clear previous output

PERTURBATIONS=(none ins_20 ins_40 del_20 del_40 shift_20 shift_40 comb_20 gaussian_0.5 gaussian_1 pink_0.5 pink_1)

run_dtw () {
    local label="$1"       # descriptive label for the summary
    local events_tsv="$2"
    local per_read_tsv="$3"
    local log_file="$4"

    echo "=== ${label} ===" >> "$OUTFILE"

    if [ ! -f "${events_tsv}" ]; then
        echo "MISSING events TSV: ${events_tsv}" >> "$OUTFILE"
        echo "" >> "$OUTFILE"
        return
    fi
    if [ ! -f "${MODEL_FILE}" ]; then
        echo "MISSING model file: ${MODEL_FILE}" >> "$OUTFILE"
        echo "" >> "$OUTFILE"
        return
    fi
    if [ ! -f "${FASTQ}" ]; then
        echo "MISSING fastq: ${FASTQ}" >> "$OUTFILE"
        echo "" >> "$OUTFILE"
        return
    fi

    if python3 ../scripts/compute_dtw.py "${events_tsv}" "${FASTQ}" "${MODEL_FILE}" \
        -j "${THREAD}" -o "${per_read_tsv}" > "${log_file}" 2>&1; then
        grep -E "^(Processed|Average DTW distance):" "${log_file}" >> "$OUTFILE"
    else
        echo "FAILED - see ${log_file}" >> "$OUTFILE"
    fi
    echo "" >> "$OUTFILE"
}

# Baseline: unperturbed, uncorrected (no corrected counterpart was generated for this one)
baseline_events="${DATA_DIR}/${PREFIX}_${SEGMENTER}_events.tsv"
run_dtw "baseline (unperturbed, uncorrected)" \
    "${baseline_events}" \
    "${OUTDIR}/${SEGMENTER}_baseline_per_read.tsv" \
    "${OUTDIR}/${SEGMENTER}_baseline_dtw.log"

# For each perturbation: uncorrected vs corrected
for perturb in "${PERTURBATIONS[@]}"; do
    uncorrected_events="${DATA_DIR}/${PREFIX}_${SEGMENTER}_events_${perturb}.tsv"
    corrected_events="${DATA_DIR}/${PREFIX}_${SEGMENTER}_events_${perturb}_corrected.tsv"

    uncorrected_per_read="${OUTDIR}/${SEGMENTER}_${perturb}_per_read.tsv"
    corrected_per_read="${OUTDIR}/${SEGMENTER}_${perturb}_corrected_per_read.tsv"

    run_dtw "${perturb} (uncorrected)" \
        "${uncorrected_events}" "${uncorrected_per_read}" "${OUTDIR}/${SEGMENTER}_${perturb}_dtw.log"

    run_dtw "${perturb} (corrected)" \
        "${corrected_events}" "${corrected_per_read}" "${OUTDIR}/${SEGMENTER}_${perturb}_corrected_dtw.log"

    echo "=== ${perturb} corrected vs. uncorrected ===" >> "$OUTFILE"
    if [ -f "${corrected_per_read}" ] && [ -f "${uncorrected_per_read}" ]; then
        python3 ../scripts/compare_dtw_variants.py "${corrected_per_read}" "${uncorrected_per_read}" >> "$OUTFILE"
    else
        echo "SKIPPED comparison - missing per-read TSV for corrected and/or uncorrected" >> "$OUTFILE"
    fi
    echo "" >> "$OUTFILE"
done

echo "DTW results written to ${OUTFILE}"