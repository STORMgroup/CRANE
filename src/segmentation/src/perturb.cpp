#include "perturb.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <random>
#include <vector>

namespace {

struct Segment {
    uint32_t left;
    uint32_t right;
    bool perturbed;
};

// Nondeterministic by default: reseeded from std::random_device every call.
std::mt19937_64 &rng() {
    static thread_local std::mt19937_64 gen(std::random_device{}());
    return gen;
}

// Return `k` distinct indices from [0, n), in random order.
std::vector<uint32_t> choose_indices(uint32_t n, uint32_t k) {
    std::vector<uint32_t> idx(n);
    for (uint32_t i = 0; i < n; ++i) idx[i] = i;
    if (k >= n) return idx;
    std::shuffle(idx.begin(), idx.end(), rng());
    idx.resize(k);
    return idx;
}

uint32_t pct_to_count(double pct, uint32_t n) {
    if (pct <= 0.0 || n == 0) return 0;
    double raw = pct / 100.0 * static_cast<double>(n);
    uint32_t k = static_cast<uint32_t>(std::llround(raw));
    return std::min(k, n);
}

// Removes delete_pct% of the n_borders original borders, merging adjacent
// segments. n_borders must match segs.size() - 1 on entry.
std::vector<Segment> apply_delete(std::vector<Segment> segs,
                                   uint32_t n_borders, double delete_pct) {
    if (n_borders == 0 || delete_pct <= 0.0) return segs;
    uint32_t k = pct_to_count(delete_pct, n_borders);
    if (k == 0) return segs;

    std::vector<bool> deleted(n_borders, false);
    for (uint32_t i : choose_indices(n_borders, k)) deleted[i] = true;

    std::vector<Segment> out;
    out.reserve(segs.size());
    out.push_back(segs[0]);
    for (uint32_t i = 0; i < n_borders; ++i) {
        if (deleted[i]) {
            out.back().right = segs[i + 1].right;
            out.back().perturbed = true;
        } else {
            out.push_back(segs[i + 1]);
        }
    }
    return out;
}

// Splits insert_pct% of eligible segments (length >= 2) at their midpoint.
// Segments shorter than 2 are never eligible, so no zero-length event can
// result.
std::vector<Segment> apply_insert(std::vector<Segment> segs, double insert_pct) {
    if (segs.empty() || insert_pct <= 0.0) return segs;

    std::vector<uint32_t> eligible;
    eligible.reserve(segs.size());
    for (uint32_t i = 0; i < segs.size(); ++i)
        if (segs[i].right - segs[i].left >= 2) eligible.push_back(i);
    if (eligible.empty()) return segs;

    uint32_t k = pct_to_count(insert_pct, static_cast<uint32_t>(segs.size()));
    k = std::min<uint32_t>(k, static_cast<uint32_t>(eligible.size()));
    if (k == 0) return segs;

    std::shuffle(eligible.begin(), eligible.end(), rng());
    eligible.resize(k);
    std::vector<bool> split(segs.size(), false);
    for (uint32_t i : eligible) split[i] = true;

    std::vector<Segment> out;
    out.reserve(segs.size() + k);
    for (uint32_t i = 0; i < segs.size(); ++i) {
        if (!split[i]) { out.push_back(segs[i]); continue; }
        uint32_t left = segs[i].left, right = segs[i].right;
        uint32_t mid = left + (right - left) / 2; // strictly left < mid < right
        out.push_back({left, mid, true});
        out.push_back({mid, right, true});
    }
    return out;
}

// Shifts shift_pct% of internal borders +/-1, only when the shift stays
// strictly between the border's neighbors. Borders squeezed with a gap of
// 1 on both sides have no valid direction and are left untouched, so no
// zero-length event can result and borders can never cross/reorder.
std::vector<Segment> apply_shift(std::vector<Segment> segs, double shift_pct) {
    uint32_t n_borders = segs.empty() ? 0 : static_cast<uint32_t>(segs.size()) - 1;
    if (n_borders == 0 || shift_pct <= 0.0) return segs;

    uint32_t k = pct_to_count(shift_pct, n_borders);
    if (k == 0) return segs;

    std::uniform_int_distribution<int> dir_dist(0, 1);

    for (uint32_t bi : choose_indices(n_borders, k)) {
        // Border bi sits between segs[bi] and segs[bi + 1]; re-read bounds
        // fresh each iteration since an earlier shift in this same pass
        // may have already moved a neighboring border.
        uint32_t lower = segs[bi].left;      // exclusive
        uint32_t upper = segs[bi + 1].right; // exclusive
        uint32_t cur = segs[bi].right;       // == segs[bi + 1].left

        int first_dir = dir_dist(rng()) == 0 ? -1 : 1;
        int second_dir = -first_dir;

        for (int dir : {first_dir, second_dir}) {
            long long cand = static_cast<long long>(cur) + dir;
            if (cand > static_cast<long long>(lower) &&
                cand < static_cast<long long>(upper)) {
                segs[bi].right = static_cast<uint32_t>(cand);
                segs[bi + 1].left = static_cast<uint32_t>(cand);
                segs[bi].perturbed = true;
                segs[bi + 1].perturbed = true;
                break;
            }
        }
        // Neither direction valid -> leave this border untouched.
    }
    return segs;
}

} // namespace

void perturb_peaks(const uint32_t *in_peaks, uint32_t n_in, uint32_t s_len,
                    double delete_pct, double insert_pct, double shift_pct,
                    uint32_t **out_peaks, uint32_t *out_n,
                    uint8_t **out_perturbed) {
    *out_peaks = nullptr;
    *out_n = 0;
    if (out_perturbed) *out_perturbed = nullptr;

    // Full segment list covering the whole signal: [0, in_peaks[0]), ...,
    // [in_peaks[n_in-1], s_len). With no input peaks, the whole signal is
    // one segment.
    std::vector<Segment> segs;
    if (n_in == 0) {
        segs.push_back({0, s_len, false});
    } else {
        segs.reserve(static_cast<size_t>(n_in) + 1);
        segs.push_back({0, in_peaks[0], false});
        for (uint32_t i = 1; i < n_in; ++i)
            segs.push_back({in_peaks[i - 1], in_peaks[i], false});
        segs.push_back({in_peaks[n_in - 1], s_len, false});
    }

    segs = apply_delete(std::move(segs), n_in, delete_pct);
    segs = apply_insert(std::move(segs), insert_pct);
    segs = apply_shift(std::move(segs), shift_pct);

    // Emit internal borders only (segs.back().right is always s_len, not a
    // real border) plus one perturbed flag per emitted event, aligned to
    // how gen_events() walks the peaks array: event pi covers
    // (previous border or 0, out_peaks[pi]) == segs[pi].
    uint32_t n_out = segs.empty() ? 0 : static_cast<uint32_t>(segs.size()) - 1;

    uint32_t *peaks_arr = nullptr;
    uint8_t *flags = nullptr;
    if (n_out > 0) {
        peaks_arr = static_cast<uint32_t *>(malloc(n_out * sizeof(uint32_t)));
        if (out_perturbed) flags = static_cast<uint8_t *>(malloc(n_out * sizeof(uint8_t)));
        for (uint32_t i = 0; i < n_out; ++i) {
            peaks_arr[i] = segs[i].right;
            if (flags) flags[i] = segs[i].perturbed ? 1 : 0;
        }
    }

    *out_peaks = peaks_arr;
    *out_n = n_out;
    if (out_perturbed) *out_perturbed = flags;
}

void perturb_free(void *ptr) { free(ptr); }