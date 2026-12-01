#!/bin/bash
set -e

# Helper: segments, (optionally) CRANE-corrects, and maps the training reads with a single
# rawhash2 call, then prints the F1 score ("F1 Score: <f1>").
#
# Usage:
#   bash correct_and_map_F1.sh <THREAD> <HMM|none> <RUN_ID> <HPC> <PSTAY> <PSKIP> <VARSCALE> <BLEND> campolina
#   bash correct_and_map_F1.sh <THREAD> <HMM|none> <RUN_ID> <HPC> <PSTAY> <PSKIP> <VARSCALE> <BLEND> <W1> <W2> <T1> <T2> <PEAK>
#
#   HMM=none     no CRANE correction (PSTAY..BLEND are ignored; pass "-")
#   campolina    segment with the Campolina GPU plugin
#   W1..PEAK     segment with RawHash2's built-in (scrappie) detector using these parameters:
#                --seg-window-length1/2, --seg-threshold1/2, --seg-peak-height
#   RUN_ID       unique tag (output directory) so parallel runs don't collide
#   HPC          hpc_on | hpc_off
#
# Environment overrides:
#   LIBCRANE          CRANE shared library     (default ../../src/libcrane.so)
#   CAMPOLINA_PLUGIN  Campolina GPU plugin     (default ../../test/crane_env/campolina_plugin/gpu/libseg_campolina.so)
#   CAMPOLINA_GPU     CUDA device for Campolina (default 0)

THREAD=$1
MODEL=$2
RUN_ID=$3
HPC=$4
PSTAY=$5
PSKIP=$6
VARSCALE=$7
BLEND=$8
shift 8

LIBCRANE=${LIBCRANE:-../../src/libcrane.so}
CAMPOLINA_PLUGIN=${CAMPOLINA_PLUGIN:-../../test/crane_env/campolina_plugin/gpu/libseg_campolina.so}
CAMPOLINA_GPU=${CAMPOLINA_GPU:-0}

# Segmentation
if [[ "$1" == "campolina" && $# -eq 1 ]]; then
    SEG_PARAMS="--seg-plugin ${CAMPOLINA_PLUGIN} --seg-plugin-args gpu=${CAMPOLINA_GPU}"
elif [[ $# -eq 5 ]]; then
    SEG_PARAMS="--seg-window-length1 $1 --seg-window-length2 $2 --seg-threshold1 $3 --seg-threshold2 $4 --seg-peak-height $5"
else
    echo "ERROR: expected 'campolina' or 5 scrappie parameters (W1 W2 T1 T2 PEAK), got: $*" >&2
    exit 1
fi

# CRANE correction (done inside rawhash2, per chunk, right after segmentation + normalization)
if [[ "$MODEL" == "none" ]]; then
    CRANE_PARAMS=""
else
    CRANE_PARAMS="--crane ${LIBCRANE} --crane-hmm ${MODEL} --crane-params ${PSTAY},${PSKIP},${VARSCALE},${BLEND}"
fi

# Map

INDEX="./indexes/rawhash2_training_index_${HPC}.ind"
SIGNALS="../../test/data/crane_datasets/CRANE_data/d0_ecoli_training/"
OUTDIR="out_rh2_${RUN_ID}"

PARAMS="-w 0"
if [[ "$HPC" == "hpc_off" ]]; then
    PARAMS="${PARAMS} --sig-diff -1"
fi

mkdir -p "$OUTDIR"

rawhash2 -x r10 -t ${THREAD} ${PARAMS} ${SEG_PARAMS} ${CRANE_PARAMS} \
-o "${OUTDIR}/corrected_rawhash2.paf" \
"${INDEX}" \
${SIGNALS}

# Get F1 score

GT="../../test/data/crane_datasets/CRANE_data/d0_ecoli_training/d0_ecoli_training_true_mappings.paf"
python ../../test/scripts/pafstats.py -r "$GT" --annotate "${OUTDIR}/corrected_rawhash2.paf" > "${OUTDIR}/annotated.paf" 2> "${OUTDIR}/throughput.txt"

F1=$(awk '
/^T/ { TP=$2 }
/^F/ { FP=$2; FN=$3 }

END {
    p = (TP+FP>0)?TP/(TP+FP):0
    r = (TP+FN>0)?TP/(TP+FN):0
    f1 = (p+r>0)?2*p*r/(p+r):0
    printf "%.6f", f1
}
' "${OUTDIR}/throughput.txt")

echo "F1 Score: ${F1}"
