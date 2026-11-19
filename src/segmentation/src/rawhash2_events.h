#ifndef RAWHASH2_EVENTS_H
#define RAWHASH2_EVENTS_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Detect events using the RawHash2 algorithm.
 *
 * NOTE: reconstructed from rawhash2_events.c's usage -- adjust if this
 * doesn't match your original header (e.g. include guards, extra decls).
 *
 * delete_pct/insert_pct/shift_pct (each in [0, 100]) apply the
 * --delete/--insert/--shift border perturbations (see perturb.h) to the
 * detected peaks before events are computed. Segments created or touched
 * by a perturbation bypass the min_seg_len/max_seg_len filter, so they are
 * kept even if pushed outside that range. Pass 0.0 for no-op.
 */
float *rh2_detect_events(uint32_t s_len, const float *sig,
                         uint32_t *n_events,
                         uint32_t window_length1, uint32_t window_length2,
                         float threshold1, float threshold2,
                         float peak_height,
                         uint32_t min_seg_len, uint32_t max_seg_len,
                         double *mean_sum, double *std_dev_sum,
                         uint32_t *n_events_sum,
                         double delete_pct, double insert_pct, double shift_pct,
                         uint32_t **event_ends);

float *rh2_events_from_peaks(uint32_t s_len, const float *sig,
                             const uint32_t *peaks, uint32_t n_peaks,
                             uint32_t min_seg_len, uint32_t max_seg_len,
                             double *mean_sum, double *std_dev_sum,
                             uint32_t *n_events_sum,
                             uint32_t *n_events, uint32_t **event_ends);

/** Free memory returned by rh2_detect_events. */
void rh2_free(void *ptr);

#ifdef __cplusplus
}
#endif

#endif // RAWHASH2_EVENTS_H