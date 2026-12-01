#!/bin/bash
set -e

# Baseline F1 (no CRANE correction) on the training reads for each segmenter, each a single
# rawhash2 call (see correct_and_map_F1.sh):
#   scrappieR10  RawHash2's built-in segmenter with its -x r10 parameters (3 6 5.5 3.5 0.2)
#   campolina    the Campolina GPU segmentation plugin
#
# Usage: bash generate_training_baselines.sh <THREAD> <HPC>

THREAD=$1
HPC=$2

PORE="../../extern/kmer_models/uncalled_r1041_model_only_means.txt"

mkdir -p "indexes"

REF="../../test/data/crane_datasets/CRANE_data/d1_ecoli_small/d1_ecoli_ref.fa"

PARAMS="-w 0"

if [[ "$HPC" == "hpc_off" ]]; then
    PARAMS="${PARAMS} --sig-diff -1"
fi

# Same index (and naming) as crane_parameter_search.sh, shared between the two
if [ -f "indexes/rawhash2_training_index_${HPC}.ind" ]; then
  echo "Index already exists, continuing..."
else
  echo "Creating index..."
  rawhash2 -x r10 -t ${THREAD} -p "${PORE}" ${PARAMS} \
  -d "./indexes/rawhash2_training_index_${HPC}.ind" \
  ${REF}
fi

baseline() {
    local name=$1; shift
    local f1
    f1=$(bash correct_and_map_F1.sh "$THREAD" none "baseline_${name}_${HPC}" "$HPC" - - - - "$@" | grep "F1 Score:" | awk '{print $3}')
    echo "${name} F1 Score: ${f1}"
}

baseline scrappieR10 3 6 5.5 3.5 0.2
baseline campolina campolina
