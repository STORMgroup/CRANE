#ifndef RAWHASH_EVENTS_H
#define RAWHASH_EVENTS_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Detect events using the RawHash v1.0 algorithm.
 *
 * NOTE: reconstructed from rawhash_events.c's usage -- adjust if this
 * doesn't match your original header (e.g. include guards, extra decls).
 *
 * delete_pct/insert_pct/shift_pct (each in [0, 100]) apply the
 * --delete/--insert/--shift border perturbations (see perturb.h) to the
 * detected peaks before events are computed. Pass 0.0 for no-op.
 */
float *rh1_detect_events(uint32_t s_len, const float *sig,
                         uint32_t *n_events,
                         uint32_t window_length1, uint32_t window_length2,
                         float threshold1, float threshold2,
                         float peak_height,
                         double delete_pct, double insert_pct, double shift_pct,
                         uint32_t **event_ends);

/** Free memory returned by rh1_detect_events. */
void rh1_free(void *ptr);

#ifdef __cplusplus
}
#endif

#endif // RAWHASH_EVENTS_H