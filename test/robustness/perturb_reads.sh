#!/bin/bash
set -e

DATA_DIR="../data/crane_datasets/CRANE_data/d2_dmelanogaster_small"
PREFIX="d2_dmelanogaster"

THREAD=$1

# Input / output files
POD5_FILE="${DATA_DIR}/${PREFIX}_small.pod5"
SEGMENTER="../../src/segmentation/bin/generate_events"

# Generate the segmentations:

"$SEGMENTER" -m rawhash2 --r10 -i "$POD5_FILE" -o "${DATA_DIR}/${PREFIX}_scrappieR10_events_none.tsv"

"$SEGMENTER" -m rawhash2 --r10 -i "$POD5_FILE" --insert 20 -o "${DATA_DIR}/${PREFIX}_scrappieR10_events_ins_20.tsv" # ins 20

"$SEGMENTER" -m rawhash2 --r10 -i "$POD5_FILE" --insert 50 -o "${DATA_DIR}/${PREFIX}_scrappieR10_events_ins_40.tsv" # ins 40

"$SEGMENTER" -m rawhash2 --r10 -i "$POD5_FILE" --delete 20 -o "${DATA_DIR}/${PREFIX}_scrappieR10_events_del_20.tsv" # del 20

"$SEGMENTER" -m rawhash2 --r10 -i "$POD5_FILE" --delete 50 -o "${DATA_DIR}/${PREFIX}_scrappieR10_events_del_40.tsv" # del 40

"$SEGMENTER" -m rawhash2 --r10 -i "$POD5_FILE" --shift 20 -o "${DATA_DIR}/${PREFIX}_scrappieR10_events_shift_20.tsv" # shift 20

"$SEGMENTER" -m rawhash2 --r10 -i "$POD5_FILE" --shift 40 -o "${DATA_DIR}/${PREFIX}_scrappieR10_events_shift_40.tsv" # shift 40

"$SEGMENTER" -m rawhash2 --r10 -i "$POD5_FILE" --insert 20 --delete 20 --shift 20 -o "${DATA_DIR}/${PREFIX}_scrappieR10_events_comb_20.tsv" # combined 20

python ../scripts/insert_noise.py "${DATA_DIR}/${PREFIX}_scrappieR10_events.tsv" --level 0.5

python ../scripts/insert_noise.py "${DATA_DIR}/${PREFIX}_scrappieR10_events.tsv" --level 1


CRANE_PATH="../../src/crane"
for perturb in none ins_20 ins_40 del_20 del_40 shift_20 shift_40 comb_20 gaussian_0.5 gaussian_1 pink_0.5 pink_1; do
    echo "Correcting scrappieR10_${perturb} with hmm_128.tsv, P(stay)=0.05, P(skip)=0.02"
    "$CRANE_PATH" \
        "../../train/models/hmm_128.tsv" \
        "${DATA_DIR}/${PREFIX}_scrappieR10_events_${perturb}.tsv" \
        0.05 0.02 -t "$THREAD" \
        > "${DATA_DIR}/${PREFIX}_scrappieR10_events_${perturb}_corrected.tsv"
done