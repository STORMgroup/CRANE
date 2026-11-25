/* =============================================================================
 * CRANE shared-library interface (libcrane.so)
 *
 * Build: make -C src libcrane.so
 *
 *   crane_model* m = crane_load("hmm_64.tsv", 0.3f, 0.05f,
 *                               1.0f, 20, 0.0f, 1e-6f, 0.5f, 1, 1);
 *   float* out = malloc(n * sizeof(float));      // never more than n values
 *   int64_t n_out = crane_correct(m, events, n, out);
 *   ...
 *   crane_free(m);
 *
 * A model is read-only after loading, and crane_correct may be called on the
 * same model from several threads at once.
 * ===========================================================================*/
#ifndef CRANE_H
#define CRANE_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct crane_model crane_model;

/* Loads the HMM and precomputes everything one correction needs. The
 * parameters match the command-line options of the same names:
 *   p_stay, p_skip    stay / skip transition probabilities
 *   var_scale         multiply every state variance by this (CLI default 1)
 *   window_size       noise-removal window in merged events (20; 0 disables)
 *   blend             final = (1-blend)*corrected + blend*expected (0)
 *   prune_threshold   forward-probability pruning threshold (1e-6)
 *   stay_threshold    posterior stay probability needed to merge events (0.5)
 *   remove_noise      nonzero = apply the windowed noise correction (1)
 *   remove_stays      nonzero = merge stays; zero = one output per event (1)
 * Returns NULL on failure, and the reason goes to stderr. */
crane_model* crane_load(const char* hmm_file, float p_stay, float p_skip,
                        float var_scale, int window_size, float blend,
                        float prune_threshold, float stay_threshold,
                        int remove_noise, int remove_stays);

/* Corrects num_events events and writes the result to `corrected`. The caller
 * must allocate at least num_events floats there; the output is never longer
 * than the input. Returns the number of values written, or -1 on error. */
int64_t crane_correct(crane_model* model, const float* events, int64_t num_events,
                      float* corrected);

/* Releases a model from crane_load. NULL is allowed. */
void crane_free(crane_model* model);

#ifdef __cplusplus
}
#endif

#endif /* CRANE_H */
