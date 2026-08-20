#ifndef PERTURB_H
#define PERTURB_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Apply --delete/--insert/--shift perturbations to a sorted array of
 * segmentation borders ("peaks").
 *
 * Semantics (percentages are evaluated against the *current* state, in
 * this order: delete, then insert, then shift):
 *
 *   delete_pct: remove delete_pct% of the input borders at random. The two
 *               segments on either side of a deleted border merge into one.
 *
 *   insert_pct: after delete, pick insert_pct% of the resulting events at
 *               random (including the implicit head event before the first
 *               border and tail event after the last border) and split each
 *               at its midpoint index, replacing it with two new segments.
 *               Segments of length < 2 (no valid interior midpoint) are
 *               never chosen, so this can never create a zero-length event.
 *
 *   shift_pct:  after insert, pick shift_pct% of the resulting borders at
 *               random and shift each +/-1 index. A shift is only applied
 *               if it stays strictly between the border's two neighbors
 *               (or the signal bounds); a border with no valid direction
 *               (squeezed on both sides) is left untouched. This can never
 *               create a zero-length event and never crosses/reorders
 *               borders.
 *
 * Assumes in_peaks is strictly increasing with all values in (0, s_len),
 * which is how gen_peaks() in rawhash_events.c / rawhash2_events.c
 * constructs it.
 *
 * Parameters:
 *   in_peaks       Original sorted borders (may be NULL if n_in == 0).
 *   n_in           Number of input borders.
 *   s_len          Length of the signal these borders segment.
 *   delete_pct     Percent in [0, 100] of existing borders to delete.
 *   insert_pct     Percent in [0, 100] of resulting events to split.
 *   shift_pct      Percent in [0, 100] of resulting borders to shift +/-1.
 *   out_peaks      [out] Newly malloc'd sorted border array (n_in may
 *                  grow/shrink). Caller must free with perturb_free().
 *   out_n          [out] Number of output borders.
 *   out_perturbed  [out, optional] Newly malloc'd array of length *out_n,
 *                  one flag per emitted event as consumed by gen_events()
 *                  in rawhash{,2}_events.c: entry pi is nonzero if the
 *                  segment ending at out_peaks[pi] (starting at the
 *                  previous border, or 0) was created or touched by
 *                  delete/insert/shift. Pass NULL to skip (out_perturbed
 *                  itself is left untouched if NULL is passed).
 *
 * Uses a nondeterministic RNG seeded from std::random_device on every call
 * -- there is no seed override, by design (results are not reproducible
 * run-to-run).
 */
void perturb_peaks(const uint32_t *in_peaks, uint32_t n_in, uint32_t s_len,
                    double delete_pct, double insert_pct, double shift_pct,
                    uint32_t **out_peaks, uint32_t *out_n,
                    uint8_t **out_perturbed);

/** Free memory returned by perturb_peaks() (out_peaks or out_perturbed). */
void perturb_free(void *ptr);

#ifdef __cplusplus
}
#endif

#endif // PERTURB_H