#!/bin/bash
set -e

# Jointly searches RawHash2's built-in (scrappie) segmentation parameters and the CRANE parameters.
#
# Usage:
#   bash scrappie_parameter_search.sh <THREAD> <HMM> <HPC>
#
# 1. Full CRANE search (crane_parameter_search.sh) at the scrappieR10 defaults
#    W1=3 W2=6 T1=5.5 T2=3.5 PEAK=0.2 (RawHash2 -x r10).
# 2. Coarse hill-climb over the segmentation: each round moves every parameter one step up and down
#    (W1, W2 +/-1; T1, T2 +/-0.5; PEAK +/-0.1, i.e. up to 10 candidates). Each candidate gets a
#    warm-start CRANE hill-climb from the current best CRANE parameters; the best candidate is kept
#    if it improves F1, until no candidate does.
# 3. Fine hill-climb over T1, T2 (+/-0.25) and PEAK (+/-0.05) the same way.
# 4. Full CRANE search at the best segmentation; the better of (3) and (4) is reported.
#
# Every candidate is logged to results/scrappie_search_<hmm>_<HPC>.tsv, and each CRANE search to
# logs/. F1 scores are cached by crane_parameter_search.sh, so repeated points are free.

THREAD=$1
MODEL=$2
HPC=$3

if [[ -z "$THREAD" || -z "$MODEL" || -z "$HPC" ]]; then
    echo "Usage: bash scrappie_parameter_search.sh <THREAD> <HMM> <HPC>" >&2
    exit 1
fi

# Search space limits
W1_MIN=2; W1_MAX=4   # short window; W2 must stay > W1

START_TIME=$(date +%s)

MODEL_TAG=$(basename "$MODEL" | sed 's/\.[^.]*$//')
# One output directory shared by all mapping runs of this search
export RUN_ID="${MODEL_TAG}_scrappie_search_${HPC}"

mkdir -p logs results
RESULTS="results/scrappie_search_${MODEL_TAG}_${HPC}.tsv"
printf 'phase\tW1\tW2\tT1\tT2\tPEAK\tF1\tPSTAY\tPSKIP\tVARSCALE\tBLEND\n' > "$RESULTS"

fmt() { awk -v a="$1" 'BEGIN { printf "%g", a }'; }
fp_gt() { awk -v a="$1" -v b="$2" 'BEGIN { exit !(a > b) }'; }
fp_add() { awk -v a="$1" -v b="$2" 'BEGIN { printf "%g", a + b }'; }

# W1, W2 integers with W1_MIN <= W1 <= W1_MAX and W2 > W1; T1, T2, PEAK > 0
valid_seg() {
    awk -v w1="$1" -v w2="$2" -v t1="$3" -v t2="$4" -v ph="$5" -v lo="$W1_MIN" -v hi="$W1_MAX" \
        'BEGIN { exit !(w1 >= lo && w1 <= hi && w2 > w1 && t1 > 0 && t2 > 0 && ph > 0) }'
}

# Runs crane_parameter_search.sh on one segmentation and sets R_F1 R_PSTAY R_PSKIP R_VARSCALE R_BLEND.
# Args: <phase> <W1> <W2> <T1> <T2> <PEAK> [--warm PSTAY PSKIP VARSCALE BLEND]
declare -A SEEN   # segmentation -> "F1 PSTAY PSKIP VARSCALE BLEND" (warm-start results, reused)
crane_search() {
    local phase=$1; shift
    local seg=("$1" "$2" "$3" "$4" "$5"); shift 5
    local key log result
    key=$(echo "${seg[*]}" | tr ' ' '_')

    if [[ "$phase" != "full"* && -n "${SEEN[$key]}" ]]; then
        result="RESULT ${SEEN[$key]}"
        echo "    (already evaluated)"
    else
        log="logs/scrappie_${MODEL_TAG}_${HPC}_${phase}_${key}.log"
        if ! bash crane_parameter_search.sh "$THREAD" "$MODEL" "$HPC" "${seg[@]}" "$@" > "$log" 2>&1; then
            echo "ERROR: crane_parameter_search.sh failed for segmentation ${seg[*]}; see $log:" >&2
            tail -n 20 "$log" >&2
            exit 1
        fi
        result=$(grep '^RESULT ' "$log" | tail -n 1)
    fi
    read -r _ R_F1 R_PSTAY R_PSKIP R_VARSCALE R_BLEND <<< "$result"
    [[ "$phase" != "full"* ]] && SEEN[$key]="$R_F1 $R_PSTAY $R_PSKIP $R_VARSCALE $R_BLEND"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$phase" "${seg[@]}" \
        "$R_F1" "$R_PSTAY" "$R_PSKIP" "$R_VARSCALE" "$R_BLEND" >> "$RESULTS"
}

# Hill-climb over the segmentation parameters with the given steps (0 = parameter fixed).
# Updates globals SEG, CRANE, BEST_F1.
seg_hillclimb() {
    local phase=$1; shift
    local steps=("$@")
    local names=(W1 W2 T1 T2 PEAK)

    echo "  [Hill-climb: $phase] steps W1=${steps[0]} W2=${steps[1]} T1=${steps[2]} T2=${steps[3]} PEAK=${steps[4]}"

    while true; do
        local best_f1=$BEST_F1 best_seg=() best_crane=()
        local i d cand
        for i in 0 1 2 3 4; do
            [ "${steps[$i]}" = "0" ] && continue
            for d in "${steps[$i]}" "-${steps[$i]}"; do
                cand=("${SEG[@]}")
                cand[$i]=$(fp_add "${SEG[$i]}" "$d")
                valid_seg "${cand[@]}" || continue
                echo "    Testing ${names[$i]} ${d}: W1=${cand[0]} W2=${cand[1]} T1=${cand[2]} T2=${cand[3]} PEAK=${cand[4]}..."
                crane_search "$phase" "${cand[@]}" --warm "${CRANE[@]}"
                echo "      F1=$R_F1 (PSTAY=$R_PSTAY PSKIP=$R_PSKIP VARSCALE=$R_VARSCALE BLEND=$R_BLEND)"
                if fp_gt "$R_F1" "$best_f1"; then
                    best_f1=$R_F1
                    best_seg=("${cand[@]}")
                    best_crane=("$R_PSTAY" "$R_PSKIP" "$R_VARSCALE" "$R_BLEND")
                fi
            done
        done

        if [ ${#best_seg[@]} -gt 0 ]; then
            BEST_F1=$best_f1
            SEG=("${best_seg[@]}")
            CRANE=("${best_crane[@]}")
            echo "    --> New best: W1=${SEG[0]} W2=${SEG[1]} T1=${SEG[2]} T2=${SEG[3]} PEAK=${SEG[4]} F1=$BEST_F1"
        else
            echo "    Converged"
            break
        fi
    done
}

echo "========================================"
echo "Scrappie + CRANE parameter search"
echo "  Model: $MODEL  ($MODEL_TAG)"
echo "  HPC  : $HPC"
echo "========================================"

# ---------------------------------------------------------------------------
# Phase 1: full CRANE search at the scrappieR10 defaults
# ---------------------------------------------------------------------------
SEG=(3 6 5.5 3.5 0.2)
echo ""
echo "Phase 1: full CRANE search at W1=${SEG[0]} W2=${SEG[1]} T1=${SEG[2]} T2=${SEG[3]} PEAK=${SEG[4]}"
crane_search full_start "${SEG[@]}"
BEST_F1=$R_F1
CRANE=("$R_PSTAY" "$R_PSKIP" "$R_VARSCALE" "$R_BLEND")
SEEN[$(echo "${SEG[*]}" | tr ' ' '_')]="$R_F1 ${CRANE[*]}"
echo "  F1=$BEST_F1 (PSTAY=${CRANE[0]} PSKIP=${CRANE[1]} VARSCALE=${CRANE[2]} BLEND=${CRANE[3]})"

# ---------------------------------------------------------------------------
# Phase 2: coarse segmentation hill-climb (all five parameters)
# ---------------------------------------------------------------------------
echo ""
echo "Phase 2: coarse segmentation hill-climb"
seg_hillclimb coarse 1 1 0.5 0.5 0.1

# ---------------------------------------------------------------------------
# Phase 3: fine segmentation hill-climb (thresholds and peak height, half steps)
# ---------------------------------------------------------------------------
echo ""
echo "Phase 3: fine segmentation hill-climb"
seg_hillclimb fine 0 0 0.25 0.25 0.05

# ---------------------------------------------------------------------------
# Phase 4: full CRANE search at the best segmentation
# ---------------------------------------------------------------------------
echo ""
echo "Phase 4: full CRANE search at W1=${SEG[0]} W2=${SEG[1]} T1=${SEG[2]} T2=${SEG[3]} PEAK=${SEG[4]}"
crane_search full_final "${SEG[@]}"
echo "  F1=$R_F1 (PSTAY=$R_PSTAY PSKIP=$R_PSKIP VARSCALE=$R_VARSCALE BLEND=$R_BLEND)"
if fp_gt "$R_F1" "$BEST_F1"; then
    BEST_F1=$R_F1
    CRANE=("$R_PSTAY" "$R_PSKIP" "$R_VARSCALE" "$R_BLEND")
fi

END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))

echo ""
echo "========================================"
echo "FINAL RESULTS:"
echo "  Model      = $MODEL"
echo "  HPC        = $HPC"
echo "  Total time = ${ELAPSED} seconds"
echo "  W1         = ${SEG[0]}"
echo "  W2         = ${SEG[1]}"
echo "  T1         = ${SEG[2]}"
echo "  T2         = ${SEG[3]}"
echo "  PEAK       = ${SEG[4]}"
echo "  P_STAY     = ${CRANE[0]}"
echo "  P_SKIP     = ${CRANE[1]}"
echo "  VARSCALE   = ${CRANE[2]}"
echo "  BLEND      = ${CRANE[3]}"
echo "  F1 Score   = $BEST_F1"
echo "  All candidates: $RESULTS"
echo "========================================"
echo "rawhash2 -x r10 --seg-window-length1 ${SEG[0]} --seg-window-length2 ${SEG[1]} --seg-threshold1 ${SEG[2]} --seg-threshold2 ${SEG[3]} --seg-peak-height ${SEG[4]} --crane libcrane.so --crane-hmm $MODEL --crane-params ${CRANE[0]},${CRANE[1]},${CRANE[2]},${CRANE[3]} ..."
