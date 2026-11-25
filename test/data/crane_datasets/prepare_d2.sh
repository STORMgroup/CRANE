#!/bin/bash
set -e

# This requires Dorado v1.4.0

DATA_DIR="./CRANE_data/d2_dmelanogaster_small"
PREFIX="d2_dmelanogaster"

THREAD=$1

# Input / output files
POD5_FILE="${DATA_DIR}/${PREFIX}_small.pod5"
FASTQ_FILE="${DATA_DIR}/${PREFIX}_reads.fastq"
REF_FILE="${DATA_DIR}/${PREFIX}_ref.fa"
PAF_FILE="${DATA_DIR}/${PREFIX}_true_mappings.paf"

# Generate the ground truth mappings:

DORADO_PATH="../../crane_env/dorado-0.9.0-linux-x64/bin/dorado"

${DORADO_PATH} basecaller sup "$POD5_FILE" --emit-fastq > "$FASTQ_FILE"

minimap2 -x map-ont -t "${THREAD}" -o "$PAF_FILE" "$REF_FILE" "$FASTQ_FILE"

# Generate the segmentations:

# Generate events
SEGMENTER="../../../src/segmentation/bin/generate_events"

# Segment (and correct) each chunk of CHUNK_SIZE signal samples separately
CHUNK_SIZE=4000

"$SEGMENTER" -m rawhash  --r10 -i "$POD5_FILE" -o "${DATA_DIR}/${PREFIX}_scrappieR9_events.tsv" --chunk-size "$CHUNK_SIZE" --positions "${DATA_DIR}/${PREFIX}_scrappieR9_positions.tsv"

"$SEGMENTER" -m rawhash2 --r10 -i "$POD5_FILE" -o "${DATA_DIR}/${PREFIX}_scrappieR10_events.tsv" --chunk-size "$CHUNK_SIZE" --positions "${DATA_DIR}/${PREFIX}_scrappieR10_positions.tsv"

# Create campolina events

CAMPOLINA_PATH="../../crane_env/Campolina"

INFERENCE="${CAMPOLINA_PATH}/inference.py"
SIGNALS="${DATA_DIR}/"
MODEL="${CAMPOLINA_PATH}/weights/R10_model.pth"


python "${INFERENCE}" --pod5_dir "${SIGNALS}" --model_path "${MODEL}" --tgt_dir "${DATA_DIR}" --abbrev "${PREFIX}_campolina" --workers 1 --bs 256 --gpu 0

PARQTOE="../../scripts/convert_parquet_to_events.py"
TARGET="${DATA_DIR}/${PREFIX}_campolina_events.tsv"
PARQUET="${DATA_DIR}/${PREFIX}_campolina_events.parquet"

python "${PARQTOE}" --parquet "${PARQUET}" --pod5 "${SIGNALS}" --target "${TARGET}" --positions "${DATA_DIR}/${PREFIX}_campolina_positions.tsv"


CRANE_PATH="../../../src/crane"
MODEL_DIR="../../../train/models"

# Correct events with CRANE

# For RH2 without HPC (optimal hmm_256 parameters from train/tuning_parameters/results.tsv)
echo "Correcting scrappieR9 with hmm_256.tsv, P(stay)=0.27, P(skip)=0, var-scale=4, blend=0.5"
"$CRANE_PATH" "$MODEL_DIR/hmm_256.tsv" "${DATA_DIR}/${PREFIX}_scrappieR9_events.tsv" 0.27 0 -t $THREAD --var-scale 4 --blend 0.5 --positions-in "${DATA_DIR}/${PREFIX}_scrappieR9_positions.tsv" --chunk-size "$CHUNK_SIZE" --positions-out "${DATA_DIR}/${PREFIX}_scrappieR9_positions_corrected_hpc_off.tsv" > "${DATA_DIR}/${PREFIX}_scrappieR9_events_corrected_hpc_off.tsv"
echo "Correcting scrappieR10 with hmm_256.tsv, P(stay)=0.075, P(skip)=0.02, var-scale=4, blend=0.5"
"$CRANE_PATH" "$MODEL_DIR/hmm_256.tsv" "${DATA_DIR}/${PREFIX}_scrappieR10_events.tsv" 0.075 0.02 -t $THREAD --var-scale 4 --blend 0.5 --positions-in "${DATA_DIR}/${PREFIX}_scrappieR10_positions.tsv" --chunk-size "$CHUNK_SIZE" --positions-out "${DATA_DIR}/${PREFIX}_scrappieR10_positions_corrected_hpc_off.tsv" > "${DATA_DIR}/${PREFIX}_scrappieR10_events_corrected_hpc_off.tsv"
echo "Correcting campolina with hmm_256.tsv, P(stay)=0.055, P(skip)=0.07, var-scale=6, blend=0.7"
"$CRANE_PATH" "$MODEL_DIR/hmm_256.tsv" "$TARGET" 0.055 0.07 -t $THREAD --var-scale 6 --blend 0.7 --positions-in "${DATA_DIR}/${PREFIX}_campolina_positions.tsv" --chunk-size "$CHUNK_SIZE" --positions-out "${DATA_DIR}/${PREFIX}_campolina_positions_corrected_hpc_off.tsv" > "${DATA_DIR}/${PREFIX}_campolina_events_corrected_hpc_off.tsv"

# For RH2 with HPC (optimal hmm_256 parameters from train/tuning_parameters/results.tsv)
echo "Correcting scrappieR9 with hmm_256.tsv, P(stay)=0.28, P(skip)=0.035, var-scale=6, blend=0.4"
"$CRANE_PATH" "$MODEL_DIR/hmm_256.tsv" "${DATA_DIR}/${PREFIX}_scrappieR9_events.tsv" 0.28 0.035 -t $THREAD --var-scale 6 --blend 0.4 --positions-in "${DATA_DIR}/${PREFIX}_scrappieR9_positions.tsv" --chunk-size "$CHUNK_SIZE" --positions-out "${DATA_DIR}/${PREFIX}_scrappieR9_positions_corrected_hpc_on.tsv" > "${DATA_DIR}/${PREFIX}_scrappieR9_events_corrected_hpc_on.tsv"
echo "Correcting scrappieR10 with hmm_256.tsv, P(stay)=0.04, P(skip)=0.035, var-scale=8, blend=0.3"
"$CRANE_PATH" "$MODEL_DIR/hmm_256.tsv" "${DATA_DIR}/${PREFIX}_scrappieR10_events.tsv" 0.04 0.035 -t $THREAD --var-scale 8 --blend 0.3 --positions-in "${DATA_DIR}/${PREFIX}_scrappieR10_positions.tsv" --chunk-size "$CHUNK_SIZE" --positions-out "${DATA_DIR}/${PREFIX}_scrappieR10_positions_corrected_hpc_on.tsv" > "${DATA_DIR}/${PREFIX}_scrappieR10_events_corrected_hpc_on.tsv"
echo "Correcting campolina with hmm_256.tsv, P(stay)=0.01, P(skip)=0.025, var-scale=8, blend=0.4"
"$CRANE_PATH" "$MODEL_DIR/hmm_256.tsv" "$TARGET" 0.01 0.025 -t $THREAD --var-scale 8 --blend 0.4 --positions-in "${DATA_DIR}/${PREFIX}_campolina_positions.tsv" --chunk-size "$CHUNK_SIZE" --positions-out "${DATA_DIR}/${PREFIX}_campolina_positions_corrected_hpc_on.tsv" > "${DATA_DIR}/${PREFIX}_campolina_events_corrected_hpc_on.tsv"
