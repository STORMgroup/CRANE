#!/bin/bash
set -e

# Searches the CRANE parameters P(stay), P(skip), var-scale and blend for one segmentation.
# Every evaluation is a single rawhash2 call (segmentation + CRANE via --crane), see correct_and_map_F1.sh.
#
# Usage:
#   bash crane_parameter_search.sh <THREAD> <HMM> <HPC> scrappieR10
#   bash crane_parameter_search.sh <THREAD> <HMM> <HPC> campolina
#   bash crane_parameter_search.sh <THREAD> <HMM> <HPC> <W1> <W2> <T1> <T2> <PEAK>
#   ... [--warm <PSTAY> <PSKIP> <VARSCALE> <BLEND>]
#
#   scrappieR10  RawHash2's built-in segmenter with its -x r10 parameters (3 6 5.5 3.5 0.2)
#   campolina    the Campolina GPU segmentation plugin
#   W1..PEAK     RawHash2's built-in segmenter with these parameters
#   --warm       skip the grid searches: hill-climb all four CRANE parameters starting from the given
#                values (used by scrappie_parameter_search.sh for each candidate segmentation)
#
# Ends with a machine-readable line: "RESULT <F1> <PSTAY> <PSKIP> <VARSCALE> <BLEND>".
# F1 scores are cached in cache/f1_<hmm>_<HPC>.tsv, so a parameter point is never mapped twice.
# Set RUN_ID to override the output directory tag (out_rh2_<RUN_ID>).

THREAD=$1
MODEL=$2
HPC=$3
shift 3

SEG_ARGS=()
WARM=false
while [[ $# -gt 0 ]]; do
    if [[ "$1" == "--warm" ]]; then
        WARM=true
        PSTAY=$2; PSKIP=$3; VARSCALE=$4; BLEND=$5
        shift 5
    else
        SEG_ARGS+=("$1")
        shift
    fi
done

case "${SEG_ARGS[*]}" in
    scrappieR10) SEG_ARGS=(3 6 5.5 3.5 0.2) ;;
    campolina) ;;
    *)
        if [[ ${#SEG_ARGS[@]} -ne 5 ]]; then
            echo "ERROR: segmentation must be 'scrappieR10', 'campolina', or W1 W2 T1 T2 PEAK; got: ${SEG_ARGS[*]}" >&2
            exit 1
        fi ;;
esac
SEG_KEY=$(echo "${SEG_ARGS[*]}" | tr ' ' '_')

START_TIME=$(date +%s)

# Derive a unique tag for this run so parallel runs don't collide
MODEL_TAG=$(basename "$MODEL" | sed 's/\.[^.]*$//')
RUN_ID=${RUN_ID:-"${MODEL_TAG}_${SEG_KEY}_${HPC}"}

echo "========================================"
echo "CRANE parameter search starting"
echo "  Model       : $MODEL  ($MODEL_TAG)"
echo "  Segmentation: ${SEG_ARGS[*]}"
echo "  HPC         : $HPC"
[ "$WARM" = true ] && echo "  Warm start  : PSTAY=$PSTAY PSKIP=$PSKIP VARSCALE=$VARSCALE BLEND=$BLEND"
echo "========================================"
echo ""

# ---------------------------------------------------------------------------
# Inputs: data, ground truth, index, CRANE library, Campolina plugin
# ---------------------------------------------------------------------------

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

LIBCRANE=${LIBCRANE:-../../src/libcrane.so}
if [ ! -f "$LIBCRANE" ]; then
    echo "ERROR: $LIBCRANE not found; build it with: make -C ../../src libcrane.so" >&2
    exit 1
fi
CAMPOLINA_PLUGIN=${CAMPOLINA_PLUGIN:-../../test/crane_env/campolina_plugin/gpu/libseg_campolina.so}
if [[ "${SEG_ARGS[*]}" == "campolina" && ! -f "$CAMPOLINA_PLUGIN" ]]; then
    echo "ERROR: $CAMPOLINA_PLUGIN not found; build the GPU Campolina plugin (see ../../test/README.md)" >&2
    exit 1
fi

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

mkdir -p logs cache
CACHE="cache/f1_${MODEL_TAG}_${HPC}.tsv"
touch "$CACHE"

fmt() { awk -v a="$1" 'BEGIN { printf "%g", a }'; }  # canonical number format (cache keys, logs)

# F1 of one parameter point (cached)
get_f1() {
    local pstay pskip varscale blend key f1 result
    pstay=$(fmt "$1"); pskip=$(fmt "$2"); varscale=$(fmt "$3"); blend=$(fmt "$4")
    key="${SEG_KEY}"$'\t'"${pstay}"$'\t'"${pskip}"$'\t'"${varscale}"$'\t'"${blend}"
    f1=$(awk -F'\t' -v k="$key" '{ kk = $1 FS $2 FS $3 FS $4 FS $5 } kk == k { f = $6 } END { print f }' "$CACHE")
    if [ -n "$f1" ]; then
        echo "$f1"
        return 0
    fi
    local errlog="logs/helper_${RUN_ID}.err"
    result=$(bash correct_and_map_F1.sh "$THREAD" "$MODEL" "$RUN_ID" "$HPC" "$pstay" "$pskip" "$varscale" "$blend" "${SEG_ARGS[@]}" 2>"$errlog") || true
    f1=$(echo "$result" | grep "F1 Score:" | awk '{print $3}')
    if [ -z "$f1" ]; then
        # fail fast (set -e aborts the search) instead of silently scoring nothing
        echo "ERROR: no F1 for SEG=${SEG_ARGS[*]} PSTAY=$pstay PSKIP=$pskip VARSCALE=$varscale BLEND=$blend; see $errlog:" >&2
        tail -n 20 "$errlog" >&2
        return 1
    fi
    printf '%s\t%s\n' "$key" "$f1" >> "$CACHE"
    echo "$f1"
}

fp_gt() { awk -v a="$1" -v b="$2" 'BEGIN { exit !(a > b) }'; }
fp_add() { awk -v a="$1" -v b="$2" 'BEGIN { printf "%g", a + b }'; }

# Values crane_load accepts: p_stay, p_skip >= 0, p_stay + p_skip <= 1, var_scale > 0, blend in [0, 1]
valid() { awk -v s="$1" -v k="$2" -v v="$3" -v b="$4" 'BEGIN { exit !(s >= 0 && k >= 0 && s + k <= 1 && v > 0 && b >= 0 && b <= 1) }'; }

# ---------------------------------------------------------------------------
# Hill-climb over the CRANE parameters. Each round tests every parameter one step up and one
# step down (a step of 0 leaves that parameter fixed) and moves to the best improvement;
# stops when nothing improves. Updates globals PSTAY, PSKIP, VARSCALE, BLEND, BEST_F1.
# ---------------------------------------------------------------------------
hillclimb() {
    local steps=("$1" "$2" "$3" "$4")

    echo "  [Hill-climb] Starting from PSTAY=$PSTAY PSKIP=$PSKIP VARSCALE=$VARSCALE BLEND=$BLEND F1=$BEST_F1 steps=${steps[*]}"

    while true; do
        local cur=("$PSTAY" "$PSKIP" "$VARSCALE" "$BLEND")
        local best_f1=$BEST_F1 best=()
        local i d cand f1
        for i in 0 1 2 3; do
            [ "${steps[$i]}" = "0" ] && continue
            for d in "${steps[$i]}" "-${steps[$i]}"; do
                cand=("${cur[@]}")
                cand[$i]=$(fp_add "${cur[$i]}" "$d")
                valid "${cand[@]}" || continue
                echo "    Testing PSTAY=${cand[0]} PSKIP=${cand[1]} VARSCALE=${cand[2]} BLEND=${cand[3]}..."
                f1=$(get_f1 "${cand[@]}")
                echo "      F1=$f1"
                if fp_gt "$f1" "$best_f1"; then
                    best_f1=$f1
                    best=("${cand[@]}")
                fi
            done
        done

        if [ ${#best[@]} -gt 0 ]; then
            BEST_F1=$best_f1
            PSTAY=${best[0]}; PSKIP=${best[1]}; VARSCALE=${best[2]}; BLEND=${best[3]}
            echo "    --> New best: PSTAY=$PSTAY PSKIP=$PSKIP VARSCALE=$VARSCALE BLEND=$BLEND F1=$BEST_F1"
        else
            echo "    Converged"
            break
        fi
    done
}

if [ "$WARM" = true ]; then
    # -----------------------------------------------------------------------
    # Warm start: score the given CRANE parameters on this segmentation, then hill-climb all four
    # -----------------------------------------------------------------------
    echo "========================================"
    echo "Warm-start hill-climb"
    echo "========================================"

    PSTAY=$(fmt "$PSTAY"); PSKIP=$(fmt "$PSKIP"); VARSCALE=$(fmt "$VARSCALE"); BLEND=$(fmt "$BLEND")
    BEST_F1=$(get_f1 "$PSTAY" "$PSKIP" "$VARSCALE" "$BLEND")
    echo "  Start F1=$BEST_F1"

    hillclimb 0.01 0.01 0.5 0.1
else
    # -----------------------------------------------------------------------
    # Phase 1: Grid search over P_STAY x P_SKIP (VARSCALE=1, BLEND=0)
    # -----------------------------------------------------------------------
    echo "========================================"
    echo "Phase 1: P_STAY x P_SKIP grid"
    echo "========================================"

    VARSCALE=1
    BLEND=0
    GRID_VALS="0.0 0.025 0.05 0.1 0.2 0.3"

    BEST_F1="-1"
    PSTAY="0.1"
    PSKIP="0.1"

    for gs in $GRID_VALS; do
        for gk in $GRID_VALS; do
            echo "  Grid point PSTAY=$gs PSKIP=$gk..."
            F1=$(get_f1 "$gs" "$gk" "$VARSCALE" "$BLEND")
            echo "    F1=$F1"
            if fp_gt "$F1" "$BEST_F1"; then
                BEST_F1=$F1
                PSTAY=$(fmt "$gs")
                PSKIP=$(fmt "$gk")
                echo "    --> New grid best!"
            fi
        done
    done

    echo ""
    echo "Grid search best: PSTAY=$PSTAY PSKIP=$PSKIP F1=$BEST_F1"

    # -----------------------------------------------------------------------
    # Phase 2: Joint grid over variance scale x blend at the grid-best pstay/pskip
    # (VARSCALE=1, BLEND=0 was already scored by Phase 1)
    # -----------------------------------------------------------------------
    echo ""
    echo "========================================"
    echo "Phase 2: Joint VARSCALE x BLEND grid at P_STAY=$PSTAY P_SKIP=$PSKIP"
    echo "========================================"

    VARSCALE_VALS="0.75 1 1.5 2 3 4 6 8"
    BLEND_VALS="0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8"

    for VS in $VARSCALE_VALS; do
        for BL in $BLEND_VALS; do
            if [ "$VS" = "1" ] && [ "$BL" = "0" ]; then
                continue
            fi
            echo "  Testing VARSCALE=$VS BLEND=$BL..."
            F1=$(get_f1 "$PSTAY" "$PSKIP" "$VS" "$BL")
            echo "    F1=$F1"
            if fp_gt "$F1" "$BEST_F1"; then
                BEST_F1=$F1
                VARSCALE=$(fmt "$VS")
                BLEND=$(fmt "$BL")
                echo "    --> New best!"
            fi
        done
    done

    echo ""
    echo "Best VARSCALE=$VARSCALE BLEND=$BLEND F1=$BEST_F1"

    # -----------------------------------------------------------------------
    # Phase 3: Multi-scale hill-climb for pstay/pskip
    # -----------------------------------------------------------------------
    echo ""
    echo "========================================"
    echo "Phase 3: Multi-scale hill-climb for P_STAY and P_SKIP (VARSCALE=$VARSCALE, BLEND=$BLEND)"
    echo "========================================"

    for STEP in 0.02 0.01 0.005; do
        hillclimb "$STEP" "$STEP" 0 0
    done
fi

echo ""
echo "Best P_STAY=$PSTAY P_SKIP=$PSKIP VARSCALE=$VARSCALE BLEND=$BLEND F1=$BEST_F1"

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

# ---------------------------------------------------------------------------
# Final results
# ---------------------------------------------------------------------------
echo ""
echo "========================================"
echo "FINAL RESULTS:"
echo "  Model       = $MODEL"
echo "  Segmentation= ${SEG_ARGS[*]}"
echo "  HPC         = $HPC"
echo "  Total time  = ${ELAPSED} seconds"
echo "  P_STAY      = $PSTAY"
echo "  P_SKIP      = $PSKIP"
echo "  VARSCALE    = $VARSCALE"
echo "  BLEND       = $BLEND"
echo "  F1 Score    = $BEST_F1"
echo "========================================"
echo "RESULT $BEST_F1 $PSTAY $PSKIP $VARSCALE $BLEND"
