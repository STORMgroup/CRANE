#!/bin/bash
set -e

THREAD=$1

if [ -z "${THREAD}" ]; then
    echo "Usage: $0 <num_threads>" >&2
    exit 1
fi

PREFIX="d2_dmelanogaster"
HPC="hpc_off"

FASTQ="../../data/crane_datasets/CRANE_data/${PREFIX}_small/${PREFIX}_reads.fastq"

OUTDIR="results/dtw"
mkdir -p "${OUTDIR}"

OUTFILE="dtw_summary.txt"
> "$OUTFILE"   # clear previous output

run_dtw () {
    local segmenter="$1"
    local variant="$2"    # "corrected" or "uncorrected"
    local suffix="" events_tsv model_file log_file per_read_tsv

    if [ "${variant}" == "corrected" ]; then
        suffix="_corrected_${HPC}"
    fi

    events_tsv="../../data/crane_datasets/CRANE_data/${PREFIX}_small/${PREFIX}_${segmenter}_events${suffix}.tsv"
    model_file="../../../extern/kmer_models/uncalled_r1041_model_only_means.txt"
    log_file="${OUTDIR}/${segmenter}${suffix}_dtw.log"
    per_read_tsv="${OUTDIR}/${segmenter}${suffix}_per_read.tsv"

    echo "=== ${segmenter} (${variant}) ===" >> "$OUTFILE"

    if [ ! -f "${events_tsv}" ]; then
        echo "MISSING events TSV: ${events_tsv}" >> "$OUTFILE"
        echo "" >> "$OUTFILE"
        return
    fi
    if [ ! -f "${model_file}" ]; then
        echo "MISSING model file: ${model_file}" >> "$OUTFILE"
        echo "" >> "$OUTFILE"
        return
    fi
    if [ ! -f "${FASTQ}" ]; then
        echo "MISSING fastq: ${FASTQ}" >> "$OUTFILE"
        echo "" >> "$OUTFILE"
        return
    fi

    if python3 ../../scripts/compute_dtw.py "${events_tsv}" "${FASTQ}" "${model_file}" \
        -j "${THREAD}" -o "${per_read_tsv}" > "${log_file}" 2>&1; then
        # pull just the summary lines out of the script's stdout
        grep -E "^(Processed|Average DTW distance):" "${log_file}" >> "$OUTFILE"
    else
        echo "FAILED - see ${log_file}" >> "$OUTFILE"
    fi
    echo "" >> "$OUTFILE"
}

for SEGMENTER in scrappieR9 scrappieR10 campolina; do
    run_dtw "${SEGMENTER}" corrected
    run_dtw "${SEGMENTER}" uncorrected

    echo "=== ${SEGMENTER} corrected vs. uncorrected ===" >> "$OUTFILE"
    corrected_tsv="${OUTDIR}/${SEGMENTER}_corrected_${HPC}_per_read.tsv"
    uncorrected_tsv="${OUTDIR}/${SEGMENTER}_per_read.tsv"
    if [ -f "${corrected_tsv}" ] && [ -f "${uncorrected_tsv}" ]; then
        python3 ../../scripts/compare_dtw_variants.py "${corrected_tsv}" "${uncorrected_tsv}" >> "$OUTFILE"
    else
        echo "SKIPPED comparison - missing per-read TSV for corrected and/or uncorrected" >> "$OUTFILE"
    fi
    echo "" >> "$OUTFILE"
done

echo "DTW results written to ${OUTFILE}"