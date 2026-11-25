#!/bin/bash
set -e

THREAD=$1
MODEL=$2
SEGMENTER=$3
HPC=$4

START_TIME=$(date +%s)

# Derive a unique tag for this run so parallel runs don't collide
MODEL_TAG=$(basename "$MODEL" | sed 's/\.[^.]*$//')
RUN_ID="${MODEL_TAG}_${SEGMENTER}_${HPC}"

echo "========================================"
echo "Parameter search starting"
echo "  Model    : $MODEL  ($MODEL_TAG)"
echo "  Segmenter: $SEGMENTER"
echo "========================================"
echo ""

cd ../../test/data/crane_datasets

if [ -d "CRANE_data" ]; then
    echo "CRANE_data directory exists, continuing..."
else
    echo "CRANE_data not found, running download script..."
    bash download_crane_data.sh
fi

if [ -f "CRANE_data/d0_ecoli_training/d0_ecoli_training_true_mappings.paf" ]; then
  echo "Ground truth exists, continuing..."
else
  echo "Please run prepare_training.sh with GPU access"
  exit 1
fi

cd ../../../train/tuning_parameters

DATA_DIR="../../test/data/crane_datasets/CRANE_data/d0_ecoli_training/"

PORE="../../extern/kmer_models/uncalled_r1041_model_only_means.txt"

mkdir -p "indexes"

REF="../../test/data/crane_datasets/CRANE_data/d1_ecoli_small/d1_ecoli_ref.fa"

PARAMS="-w 0"

if [[ "$HPC" == "hpc_off" ]]; then
    PARAMS="${PARAMS} --sig-diff -1"
fi

if [ -f "indexes/rawhash2_training_index_${HPC}.ind" ]; then
  echo "Index already exists, continuing..."
else
  echo "Creating index..."
  rawhash2 -x r10 -t ${THREAD} -p "${PORE}" ${PARAMS} \
  -d "./indexes/rawhash2_training_index_${HPC}.ind" \
  ${REF}
fi

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

get_f1() {
    local pstay=$1 pskip=$2 winsize=$3 varscale=${4:-$VARSCALE} blend=${5:-$BLEND}
    local result f1
    local errlog="logs/helper_${RUN_ID}.err"
    mkdir -p logs
    result=$(bash correct_and_map_F1.sh "$pstay" "$pskip" "$winsize" "$THREAD" "$MODEL" "$SEGMENTER" "$RUN_ID" "$HPC" "$varscale" "$blend" 2>"$errlog") || true
    f1=$(echo "$result" | grep "F1 Score:" | awk '{print $3}')
    if [ -z "$f1" ]; then
        # fail fast (set -e aborts the search) instead of silently scoring nothing
        echo "ERROR: no F1 for PSTAY=$pstay PSKIP=$pskip WINDOWSIZE=$winsize VARSCALE=$varscale BLEND=$blend; see $errlog:" >&2
        tail -n 20 "$errlog" >&2
        return 1
    fi
    echo "$f1"
}

fp_gt() { awk -v a="$1" -v b="$2" 'BEGIN { exit !(a > b) }'; }
fp_add() { awk -v a="$1" -v b="$2" 'BEGIN { printf "%.6f", a + b }'; }
fp_sub() { awk -v a="$1" -v b="$2" 'BEGIN { printf "%.6f", a - b }'; }
fp_pos() { awk -v a="$1" 'BEGIN { exit !(a >= 0) }'; }  # returns true if >= 0

# ---------------------------------------------------------------------------
# Hill-climb for pstay/pskip at a fixed windowsize and starting point,
# with a given step size. Updates globals PSTAY, PSKIP, BEST_F1.
# ---------------------------------------------------------------------------
hillclimb_pstay_pskip() {
    local step=$1

    local PREV_PSTAY_DELTA="none"
    local PREV_PSKIP_DELTA="none"

    echo "  [Hill-climb] Starting from PSTAY=$PSTAY PSKIP=$PSKIP F1=$BEST_F1 step=$step"

    while true; do
        local PSTAY_UP PSTAY_DN PSKIP_UP PSKIP_DN
        PSTAY_UP=$(fp_add "$PSTAY" "$step")
        PSTAY_DN=$(fp_sub "$PSTAY" "$step")
        PSKIP_UP=$(fp_add "$PSKIP" "$step")
        PSKIP_DN=$(fp_sub "$PSKIP" "$step")

        local ADD_PSTAY_UP=true ADD_PSTAY_DN=true
        local ADD_PSKIP_UP=true ADD_PSKIP_DN=true

        [ "$PREV_PSTAY_DELTA" = "up"   ] && ADD_PSTAY_DN=false
        [ "$PREV_PSTAY_DELTA" = "down" ] && ADD_PSTAY_UP=false
        [ "$PREV_PSKIP_DELTA" = "up"   ] && ADD_PSKIP_DN=false
        [ "$PREV_PSKIP_DELTA" = "down" ] && ADD_PSKIP_UP=false

        local BEST_CANDIDATE_F1=$BEST_F1
        local BEST_CANDIDATE_PSTAY=$PSTAY
        local BEST_CANDIDATE_PSKIP=$PSKIP
        local BEST_CANDIDATE_PSTAY_DELTA="none"
        local BEST_CANDIDATE_PSKIP_DELTA="none"

        # Test pstay up
        if [ "$ADD_PSTAY_UP" = true ]; then
            echo "    Testing PSTAY=$PSTAY_UP PSKIP=$PSKIP..."
            local F1; F1=$(get_f1 "$PSTAY_UP" "$PSKIP" "$WINDOWSIZE")
            echo "      F1=$F1"
            if fp_gt "$F1" "$BEST_CANDIDATE_F1"; then
                BEST_CANDIDATE_F1=$F1
                BEST_CANDIDATE_PSTAY=$PSTAY_UP
                BEST_CANDIDATE_PSKIP=$PSKIP
                BEST_CANDIDATE_PSTAY_DELTA="up"
                BEST_CANDIDATE_PSKIP_DELTA="none"
            fi
            fp_gt "$F1" "$BEST_F1" && ADD_PSTAY_DN=false
        fi

        # Test pstay down
        if [ "$ADD_PSTAY_DN" = true ] && fp_pos "$PSTAY_DN"; then
            echo "    Testing PSTAY=$PSTAY_DN PSKIP=$PSKIP..."
            local F1; F1=$(get_f1 "$PSTAY_DN" "$PSKIP" "$WINDOWSIZE")
            echo "      F1=$F1"
            if fp_gt "$F1" "$BEST_CANDIDATE_F1"; then
                BEST_CANDIDATE_F1=$F1
                BEST_CANDIDATE_PSTAY=$PSTAY_DN
                BEST_CANDIDATE_PSKIP=$PSKIP
                BEST_CANDIDATE_PSTAY_DELTA="down"
                BEST_CANDIDATE_PSKIP_DELTA="none"
            fi
        fi

        # Test pskip up
        if [ "$ADD_PSKIP_UP" = true ]; then
            echo "    Testing PSTAY=$PSTAY PSKIP=$PSKIP_UP..."
            local F1; F1=$(get_f1 "$PSTAY" "$PSKIP_UP" "$WINDOWSIZE")
            echo "      F1=$F1"
            if fp_gt "$F1" "$BEST_CANDIDATE_F1"; then
                BEST_CANDIDATE_F1=$F1
                BEST_CANDIDATE_PSTAY=$PSTAY
                BEST_CANDIDATE_PSKIP=$PSKIP_UP
                BEST_CANDIDATE_PSTAY_DELTA="none"
                BEST_CANDIDATE_PSKIP_DELTA="up"
            fi
            fp_gt "$F1" "$BEST_F1" && ADD_PSKIP_DN=false
        fi

        # Test pskip down
        if [ "$ADD_PSKIP_DN" = true ] && fp_pos "$PSKIP_DN"; then
            echo "    Testing PSTAY=$PSTAY PSKIP=$PSKIP_DN..."
            local F1; F1=$(get_f1 "$PSTAY" "$PSKIP_DN" "$WINDOWSIZE")
            echo "      F1=$F1"
            if fp_gt "$F1" "$BEST_CANDIDATE_F1"; then
                BEST_CANDIDATE_F1=$F1
                BEST_CANDIDATE_PSTAY=$PSTAY
                BEST_CANDIDATE_PSKIP=$PSKIP_DN
                BEST_CANDIDATE_PSTAY_DELTA="none"
                BEST_CANDIDATE_PSKIP_DELTA="down"
            fi
        fi

        if fp_gt "$BEST_CANDIDATE_F1" "$BEST_F1"; then
            BEST_F1=$BEST_CANDIDATE_F1
            PSTAY=$BEST_CANDIDATE_PSTAY
            PSKIP=$BEST_CANDIDATE_PSKIP
            PREV_PSTAY_DELTA=$BEST_CANDIDATE_PSTAY_DELTA
            PREV_PSKIP_DELTA=$BEST_CANDIDATE_PSKIP_DELTA
            echo "    --> New best: PSTAY=$PSTAY PSKIP=$PSKIP F1=$BEST_F1"
        else
            echo "    Converged at step=$step"
            break
        fi
    done
}

# ---------------------------------------------------------------------------
# Phase 1: Grid search over {0, 0.1, 0.2, 0.3} x {0, 0.1, 0.2, 0.3}
# ---------------------------------------------------------------------------
echo "========================================"
echo "Phase 1: Grid search (WINDOWSIZE=20)"
echo "========================================"

WINDOWSIZE=20
VARSCALE=1
BLEND=0
GRID_VALS="0.0 0.025 0.05 0.1 0.2 0.3"

BEST_F1="-1"
PSTAY="0.1"
PSKIP="0.1"

for gs in $GRID_VALS; do
    for gk in $GRID_VALS; do
        echo "  Grid point PSTAY=$gs PSKIP=$gk..."
        F1=$(get_f1 "$gs" "$gk" "$WINDOWSIZE")
        echo "    F1=$F1"
        if fp_gt "$F1" "$BEST_F1"; then
            BEST_F1=$F1
            PSTAY=$gs
            PSKIP=$gk
            echo "    --> New grid best!"
        fi
    done
done

echo ""
echo "Grid search best: PSTAY=$PSTAY PSKIP=$PSKIP F1=$BEST_F1"

# ---------------------------------------------------------------------------
# Phase 2: Joint grid over variance scale x blend at the grid-best pstay/pskip
# (VARSCALE=1, BLEND=0 was already scored by Phase 1)
# ---------------------------------------------------------------------------
echo ""
echo "========================================"
echo "Phase 2: Joint VARSCALE x BLEND grid at P_STAY=$PSTAY P_SKIP=$PSKIP (WINDOWSIZE=$WINDOWSIZE)"
echo "========================================"

VARSCALE_VALS="0.75 1 1.5 2 3 4 6 8"
BLEND_VALS="0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8"

for VS in $VARSCALE_VALS; do
    for BL in $BLEND_VALS; do
        if [ "$VS" = "1" ] && [ "$BL" = "0" ]; then
            continue
        fi
        echo "  Testing VARSCALE=$VS BLEND=$BL..."
        F1=$(get_f1 "$PSTAY" "$PSKIP" "$WINDOWSIZE" "$VS" "$BL")
        echo "    F1=$F1"
        if fp_gt "$F1" "$BEST_F1"; then
            BEST_F1=$F1
            VARSCALE=$VS
            BLEND=$BL
            echo "    --> New best!"
        fi
    done
done

echo ""
echo "Best VARSCALE=$VARSCALE BLEND=$BLEND F1=$BEST_F1"

# ---------------------------------------------------------------------------
# Phase 3: Multi-scale hill-climb for pstay/pskip
# ---------------------------------------------------------------------------
echo ""
echo "========================================"
echo "Phase 3: Multi-scale hill-climb for P_STAY and P_SKIP (WINDOWSIZE=$WINDOWSIZE, VARSCALE=$VARSCALE, BLEND=$BLEND)"
echo "========================================"

for STEP in 0.02 0.01 0.005; do
    hillclimb_pstay_pskip "$STEP"
done

echo ""
echo "Best P_STAY=$PSTAY P_SKIP=$PSKIP F1=$BEST_F1 (WINDOWSIZE=$WINDOWSIZE)"

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

# ---------------------------------------------------------------------------
# Final results
# ---------------------------------------------------------------------------
echo ""
echo "========================================"
echo "FINAL RESULTS:"
echo "  Model     = $MODEL"
echo "  Segmenter = $SEGMENTER"
echo "  HPC       = $HPC"
echo "  Total time= ${ELAPSED} seconds"
echo "  P_STAY    = $PSTAY"
echo "  P_SKIP    = $PSKIP"
echo "  WINDOWSIZE= $WINDOWSIZE"
echo "  VARSCALE  = $VARSCALE"
echo "  BLEND     = $BLEND"
echo "  F1 Score  = $BEST_F1"
echo "========================================"