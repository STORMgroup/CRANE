// =============================================================================
// CRANE
//
// Corrects nanopore event signals with a Gaussian-emission HMM. For each read:
//
//   1. Forward-backward gives the posterior over HMM states at every event.
//      Transitions use a fast heuristic: k-mer adjacency + self (stay) + a skip
//      from the single most likely state at the neighbouring event. Only
//      states whose forward probability exceeds --prune-threshold have their
//      transitions followed; every state still receives the skip.
//   2. Each event gets an expected value: the posterior-weighted mean of its
//      TOP_K most probable states.
//   3. Stay removal: consecutive events are merged (their signal and expected
//      values averaged) when the posterior probability that a self-transition
//      was taken between them exceeds --stay-threshold.
//   4. Noise removal: each merged event has the mean residual
//      (signal - expected value) of the window centred on it subtracted.
//   5. Optional blend: final = (1 - L) * corrected + L * expected value.
//
// Input : one read per line, "read_id<TAB>event<TAB>event...".
// Output: the same format on stdout, with corrected events.
//
// Positions (optional): --positions-in gives a file with one line per read,
// "read_id<TAB>pos<TAB>pos...", one signal coordinate per input event, in the
// same read order as the event file. --positions-out writes the positions of
// the output events in the same format; a merged event takes the position of
// the last event in its run.
//
// Build : g++ -O3 -std=c++17 -pthread -march=native -ffast-math -o crane crane.cpp -lm
//
// Library: the same file also builds as a shared library (libcrane.so) when
// compiled with -DCRANE_LIBRARY, which leaves out the command-line program
// (argument parsing, file I/O, threads, main) and exports the C API declared
// in crane.h: crane_load, crane_correct, crane_free.
//   g++ -O3 -std=c++17 -pthread -march=native -ffast-math -fPIC -shared
//       -fvisibility=hidden -DCRANE_LIBRARY -o libcrane.so crane.cpp -lm
// =============================================================================

#include "crane.h"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using Clock = std::chrono::steady_clock;

// Number of most probable states used for an event's expected value.
static constexpr int TOP_K = 4;

// =============================================================================
// Options (model parameters, plus the command-line-only settings)
// =============================================================================

struct Options {
    std::string hmm_file;
    std::string event_file;
    float p_stay       = 0.0f;
    float p_skip       = 0.0f;
    int   num_threads  = 1;
    int   window_size  = 20;
    float var_scale    = 1.0f;
    float blend        = 0.0f;
    float prune_threshold = 1e-6f;
    float stay_threshold  = 0.5f;
    bool  remove_noise = true;
    bool  remove_stays = true;
    std::string positions_in;
    std::string positions_out;
    uint32_t    chunk_size = 0;   // 0 = correct whole reads
};

// Checks the parameters shared by the program and the library.
static void validate_model_options(const Options& opt) {
    if (opt.p_stay < 0 || opt.p_skip < 0 || opt.p_stay + opt.p_skip > 1)
        throw std::runtime_error("need p_stay, p_skip >= 0 and p_stay + p_skip <= 1");
    if (opt.window_size < 0)                throw std::runtime_error("--window-size must be >= 0");
    if (!(opt.var_scale > 0))               throw std::runtime_error("--var-scale must be > 0");
    if (!(opt.blend >= 0 && opt.blend <= 1)) throw std::runtime_error("--blend must be in [0, 1]");
    if (!(opt.prune_threshold >= 0 && opt.prune_threshold < 1))
        throw std::runtime_error("--prune-threshold must be in [0, 1)");
    if (!(opt.stay_threshold >= 0 && opt.stay_threshold <= 1))
        throw std::runtime_error("--stay-threshold must be in [0, 1]");
}

#ifndef CRANE_LIBRARY

static const char* USAGE =
    "Usage: crane <hmm_file> <event_file> <p_stay> <p_skip> [options]\n"
    "\n"
    "Options:\n"
    "  -t N               worker threads (default 1)\n"
    "  --window-size N    noise-removal window in merged events (default 20;\n"
    "                     even sizes are rounded up to odd; 0 disables)\n"
    "  --var-scale X      multiply every state variance by X (default 1)\n"
    "  --blend L          final = (1-L)*corrected + L*expected, L in [0,1] (default 0)\n"
    "  --prune-threshold P  only follow transitions out of states whose forward\n"
    "                     probability exceeds P (default 1e-6; 0 = follow all)\n"
    "  --stay-threshold S merge consecutive events when the posterior probability\n"
    "                     of a self-transition between them exceeds S (default 0.5)\n"
    "  --no-noise-removal skip the windowed noise correction\n"
    "  --no-stay-removal  output one value per input event (noise is still\n"
    "                     estimated on the merged events)\n"
    "  --positions-in F   per-event signal coordinates, one line per read:\n"
    "                     read_id<TAB>pos<TAB>pos... (same read order as events)\n"
    "  --positions-out F  write the positions of the output events to F\n"
    "                     (requires --positions-in)\n"
    "  --chunk-size N     split each read into chunks of N signal samples by\n"
    "                     position (chunk = (pos - 1) / N) and correct each chunk\n"
    "                     independently (requires --positions-in; 0 = off)\n";

// =============================================================================
// Command-line parsing
// =============================================================================

static float parse_float(const std::string& name, const char* text) {
    char* end;
    float value = std::strtof(text, &end);
    if (end == text || *end != '\0')
        throw std::runtime_error(name + " expects a number, got '" + text + "'");
    return value;
}

static int parse_int(const std::string& name, const char* text) {
    char* end;
    long value = std::strtol(text, &end, 10);
    if (end == text || *end != '\0')
        throw std::runtime_error(name + " expects an integer, got '" + text + "'");
    return static_cast<int>(value);
}

static Options parse_args(int argc, char* argv[]) {
    if (argc < 5) throw std::runtime_error("missing required arguments");

    Options opt;
    opt.hmm_file   = argv[1];
    opt.event_file = argv[2];
    opt.p_stay     = parse_float("p_stay", argv[3]);
    opt.p_skip     = parse_float("p_skip", argv[4]);

    for (int i = 5; i < argc; ++i) {
        const std::string flag = argv[i];
        auto value = [&]() -> const char* {
            if (i + 1 >= argc) throw std::runtime_error(flag + " requires a value");
            return argv[++i];
        };

        if      (flag == "-t")                 opt.num_threads = parse_int(flag, value());
        else if (flag == "--window-size")      opt.window_size = parse_int(flag, value());
        else if (flag == "--var-scale")        opt.var_scale   = parse_float(flag, value());
        else if (flag == "--blend")            opt.blend       = parse_float(flag, value());
        else if (flag == "--prune-threshold")  opt.prune_threshold = parse_float(flag, value());
        else if (flag == "--stay-threshold")   opt.stay_threshold  = parse_float(flag, value());
        else if (flag == "--no-noise-removal") opt.remove_noise = false;
        else if (flag == "--no-stay-removal")  opt.remove_stays = false;
        else if (flag == "--positions-in")     opt.positions_in  = value();
        else if (flag == "--positions-out")    opt.positions_out = value();
        else if (flag == "--chunk-size") {
            const int n = parse_int(flag, value());
            if (n < 0) throw std::runtime_error("--chunk-size must be >= 0");
            opt.chunk_size = static_cast<uint32_t>(n);
        }
        else throw std::runtime_error("unknown option " + flag);
    }

    validate_model_options(opt);
    if (opt.num_threads < 1)                throw std::runtime_error("-t must be >= 1");
    if (!opt.positions_out.empty() && opt.positions_in.empty())
        throw std::runtime_error("--positions-out requires --positions-in");
    if (opt.chunk_size > 0 && opt.positions_in.empty())
        throw std::runtime_error("--chunk-size requires --positions-in");
    return opt;
}

#endif  // !CRANE_LIBRARY

// =============================================================================
// HMM
// =============================================================================

// Sparse per-state neighbour lists in a flat (CSR) layout, so the inner loops
// walk contiguous memory: the neighbours of state s are at indices
// [first[s], first[s + 1]) of `state`, with transition probabilities in `prob`.
struct NeighborList {
    std::vector<int>   first;
    std::vector<int>   state;
    std::vector<float> prob;
};

struct HMM {
    int num_states = 0;
    std::vector<float> mean;
    std::vector<float> log_norm;      // -0.5 * log(2 * pi * var)
    std::vector<float> inv_two_var;   // 1 / (2 * var)
    std::vector<float> stay_prob;     // P(s -> s)
    std::vector<float> skip_prob;     // P(s -> j) for every j that is not a neighbour
    NeighborList predecessors;        // states i with a model transition i -> s
    NeighborList successors;          // states j with a model transition s -> j
};

// Appends every number in the whitespace-separated text to `values`.
static void parse_floats(const char* text, std::vector<float>& values) {
    while (true) {
        char* end;
        float x = std::strtof(text, &end);
        if (end == text) return;
        values.push_back(x);
        text = end;
    }
}

static std::vector<float> read_float_line(std::ifstream& in, const char* what) {
    std::string line;
    if (!std::getline(in, line)) throw std::runtime_error(std::string("HMM file: missing ") + what);
    std::vector<float> values;
    parse_floats(line.c_str(), values);
    return values;
}

// HMM file: line 1 = state means, line 2 = variances, line 3 = N x N
// transition matrix (row-major). The non-zero off-diagonal entries of each row
// are its k-mer neighbours; they are rescaled to share 1 - p_stay - p_skip,
// the self transition becomes p_stay, and p_skip is spread evenly over all the
// remaining (non-neighbour) states.
static HMM load_hmm(const std::string& path, float p_stay, float p_skip, float var_scale) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("could not open HMM file " + path);

    const std::vector<float> means       = read_float_line(in, "means");
    const std::vector<float> variances   = read_float_line(in, "variances");
    const std::vector<float> transitions = read_float_line(in, "transitions");

    const int N = means.size();
    if (N == 0)                              throw std::runtime_error("HMM file: no states");
    if ((int)variances.size() != N)          throw std::runtime_error("HMM file: variance count != state count");
    if ((int)transitions.size() != N * N)    throw std::runtime_error("HMM file: transition matrix is not N x N");

    HMM hmm;
    hmm.num_states = N;
    hmm.mean = means;
    hmm.log_norm.resize(N);
    hmm.inv_two_var.resize(N);
    const float LOG_2PI = std::log(2.0f * (float)M_PI);
    for (int s = 0; s < N; ++s) {
        const float var = variances[s] * var_scale;
        if (!(var > 0)) throw std::runtime_error("HMM file: variances must be > 0");
        hmm.log_norm[s]    = -0.5f * (LOG_2PI + std::log(var));
        hmm.inv_two_var[s] = 1.0f / (2.0f * var);
    }

    const float p_move = 1.0f - p_stay - p_skip;   // shared by the k-mer neighbours
    hmm.stay_prob.assign(N, p_stay);
    hmm.skip_prob.resize(N);

    std::vector<std::vector<std::pair<int, float>>> incoming(N);   // (from, prob) per state
    hmm.successors.first.push_back(0);
    for (int i = 0; i < N; ++i) {
        const float* row = &transitions[(size_t)i * N];

        float neighbor_sum = 0.0f;
        int   num_neighbors = 0;
        for (int j = 0; j < N; ++j)
            if (j != i && row[j] > 0.0f) { neighbor_sum += row[j]; ++num_neighbors; }

        const int num_skip_targets = N - 1 - num_neighbors;
        hmm.skip_prob[i] = num_skip_targets > 0 ? p_skip / num_skip_targets : 0.0f;

        for (int j = 0; j < N; ++j) {
            if (j == i || !(row[j] > 0.0f)) continue;
            const float p = row[j] / neighbor_sum * p_move;
            hmm.successors.state.push_back(j);
            hmm.successors.prob.push_back(p);
            incoming[j].push_back({i, p});
        }
        hmm.successors.first.push_back(hmm.successors.state.size());
    }

    hmm.predecessors.first.push_back(0);
    for (int s = 0; s < N; ++s) {
        for (const auto& [from, p] : incoming[s]) {
            hmm.predecessors.state.push_back(from);
            hmm.predecessors.prob.push_back(p);
        }
        hmm.predecessors.first.push_back(hmm.predecessors.state.size());
    }
    return hmm;
}

// =============================================================================
// Small numeric helpers
// =============================================================================

// Scales v[0..n) to sum to 1. Returns false (v untouched) if the sum is not positive.
static inline bool normalize(float* v, int n) {
    float total = 0.0f;
    for (int i = 0; i < n; ++i) total += v[i];
    if (!(total > 0.0f)) return false;
    const float inv = 1.0f / total;
    for (int i = 0; i < n; ++i) v[i] *= inv;
    return true;
}

static inline int argmax(const float* v, int n) {
    int best = 0;
    for (int i = 1; i < n; ++i) if (v[i] > v[best]) best = i;
    return best;
}

// Keeps the TOP_K largest weights seen so far, sorted in descending order
// (ties keep the earlier state).
struct TopStates {
    float weight[TOP_K];
    int   state[TOP_K];
    int   count = 0;

    inline void offer(int s, float w) {
        if (count == TOP_K && !(w > weight[TOP_K - 1])) return;
        int i = (count < TOP_K) ? count++ : TOP_K - 1;
        while (i > 0 && weight[i - 1] < w) {
            weight[i] = weight[i - 1];
            state[i]  = state[i - 1];
            --i;
        }
        weight[i] = w;
        state[i]  = s;
    }
};

// =============================================================================
// Read correction
// =============================================================================

// Corrects one read at a time. Holds all scratch buffers so each worker
// thread reuses its memory across reads instead of reallocating.
class ReadCorrector {
public:
    ReadCorrector(const HMM& hmm, const Options& opt) : hmm_(hmm), opt_(opt) {}

    // If `positions` is given (one per input event), `out_positions` receives
    // one position per output value: the position of the last event of each
    // run, or the input positions unchanged with --no-stay-removal.
    void correct(const std::vector<float>& events, std::vector<float>& corrected,
                 const std::vector<uint32_t>* positions = nullptr,
                 std::vector<uint32_t>* out_positions = nullptr) {
        num_events_ = events.size();
        corrected.clear();
        if (out_positions) out_positions->clear();
        if (num_events_ == 0) return;

        forward_pass(events);
        backward_pass_and_posteriors(events);
        merge_stays(events);
        compute_noise_offsets();
        write_output(events, corrected);
        if (positions && out_positions) write_positions(*positions, *out_positions);
    }

private:
    const HMM&     hmm_;
    const Options& opt_;
    int num_events_ = 0;

    // T x N, row t = event t: forward probabilities, normalized per event
    std::vector<float> alpha_;

    // Active states: those with alpha_t(s) > prune threshold, the only ones
    // whose transitions are followed. Stored flat: the active states of event t
    // are active_states_[active_first_[t] .. active_first_[t + 1]).
    std::vector<int> active_first_;
    std::vector<int> active_states_;

    // length-N working rows
    std::vector<float> emission_;        // e_t(s) for the event being processed
    std::vector<float> skip_term_;       // backward: skip mass each state receives at this step
    std::vector<float> beta_;            // beta_t      (valid at the active states of t)
    std::vector<float> beta_previous_;   // beta_{t-1}  (valid at the active states of t-1)
    std::vector<float> emit_beta_;       // e_t(j) * beta_t(j), zero outside the active states

    // per input event
    std::vector<float> expected_value_;   // posterior mean over the TOP_K states
    std::vector<float> stay_posterior_;   // [t] = P(self-transition between events t-1 and t)

    // per merged event (run of events joined by likely self-transitions)
    std::vector<float> run_signal_;     // mean event value of the run
    std::vector<float> run_expected_;   // mean expected value of the run
    std::vector<int>   run_length_;     // number of input events in the run
    std::vector<float> noise_offset_;   // windowed mean residual to subtract

    float*       row(std::vector<float>& m, int t)             { return m.data() + (size_t)t * hmm_.num_states; }
    const float* row(const std::vector<float>& m, int t) const { return m.data() + (size_t)t * hmm_.num_states; }

    const int* active_begin(int t) const { return active_states_.data() + active_first_[t]; }
    const int* active_end(int t)   const { return active_states_.data() + active_first_[t + 1]; }

    inline float log_emission(int s, float x) const {
        const float diff = x - hmm_.mean[s];
        return hmm_.log_norm[s] - diff * diff * hmm_.inv_two_var[s];
    }

    // Gaussian emission likelihoods of one event for every state, rescaled by
    // the best state so they never underflow: e(s) = exp(log N(x | mu_s, var_s) - max).
    void compute_emission_row(float x, float* e) const {
        const int N = hmm_.num_states;
        float max_log = -INFINITY;
        for (int s = 0; s < N; ++s) {
            e[s] = log_emission(s, x);
            if (e[s] > max_log) max_log = e[s];
        }
        for (int s = 0; s < N; ++s) e[s] = std::exp(e[s] - max_log);
    }

    // The skip involving the most likely state b must not be double counted
    // for b itself or for the states already linked to b (`b_links`), so their
    // entry in v is zeroed. Lets the inner loops add the skip without a check.
    static void zero_linked(float* v, int b, const NeighborList& b_links) {
        for (int k = b_links.first[b]; k < b_links.first[b + 1]; ++k)
            v[b_links.state[k]] = 0.0f;
        v[b] = 0.0f;
    }

    // Records the active states of the alpha row just computed and returns its
    // most likely state (always active, so the set is never empty).
    int record_active_states(const float* alpha) {
        const int N = hmm_.num_states;
        const float threshold = opt_.prune_threshold;
        int best = 0;
        for (int s = 0; s < N; ++s) {
            if (alpha[s] > threshold) active_states_.push_back(s);
            if (alpha[s] > alpha[best]) best = s;
        }
        if ((int)active_states_.size() == active_first_.back()) active_states_.push_back(best);
        active_first_.push_back(active_states_.size());
        return best;
    }

    // alpha_t(s) ∝ e_t(s) * [ alpha_{t-1}(s) P(stay)
    //                         + sum over predecessors p of alpha_{t-1}(p) P(p -> s)
    //                         + alpha_{t-1}(b) P(skip) ]
    // where b is the most likely state at t-1 (the skip is only added if b is
    // not already s itself or one of its predecessors). Computed by pushing
    // mass forward from the active states of t-1 only; every other state just
    // receives the skip.
    void forward_pass(const std::vector<float>& events) {
        const int N = hmm_.num_states;
        const NeighborList& succs = hmm_.successors;
        alpha_.resize((size_t)num_events_ * N);
        emission_.resize(N);
        float* emit = emission_.data();
        active_first_.assign(1, 0);
        active_states_.clear();

        // first event: no start probabilities, emissions only
        float* first = row(alpha_, 0);
        compute_emission_row(events[0], first);
        normalize(first, N);
        int best_previous = record_active_states(first);

        for (int t = 1; t < num_events_; ++t) {
            const float* previous = row(alpha_, t - 1);
            float*       current  = row(alpha_, t);
            compute_emission_row(events[t], emit);

            // skip from b into every state not already linked to it
            const float skip_from_best = previous[best_previous] * hmm_.skip_prob[best_previous];
            for (int s = 0; s < N; ++s) current[s] = skip_from_best;
            zero_linked(current, best_previous, succs);

            // stays and k-mer transitions out of the active states
            for (const int* it = active_begin(t - 1); it != active_end(t - 1); ++it) {
                const int   p    = *it;
                const float mass = previous[p];
                current[p] += mass * hmm_.stay_prob[p];
                for (int k = succs.first[p]; k < succs.first[p + 1]; ++k)
                    current[succs.state[k]] += mass * succs.prob[k];
            }

            for (int s = 0; s < N; ++s) current[s] *= emit[s];
            if (!normalize(current, N)) {
                // underflow: restart from the emissions alone
                for (int s = 0; s < N; ++s) current[s] = emit[s];
                normalize(current, N);
            }
            best_previous = record_active_states(current);
        }
    }

    // Walks backwards computing, for the active states s of t-1,
    //   beta_{t-1}(s) ∝ P(stay) e_t(s) beta_t(s)
    //                 + sum over successors j of P(s -> j) e_t(j) beta_t(j)
    //                 + P(skip) e_t(b) beta_t(b)
    // (b = the active state of t with the largest e_t * beta_t, added only if
    // it is not already s or one of its successors), with beta_t taken as 0
    // outside the active states of t. Summarizes the posterior alpha_t * beta_t
    // at every event on the way, along with the posterior probability that a
    // self-transition was taken between events t-1 and t:
    //   P(stay) = sum_s alpha_{t-1}(s) P(s -> s) e_t(s) beta_t(s)
    //           / sum_s alpha_{t-1}(s) * [unnormalized beta_{t-1}(s)]
    // both sums running over the transitions followed (out of the active
    // states of t-1, into the active states of t, plus the skip).
    void backward_pass_and_posteriors(const std::vector<float>& events) {
        const int N = hmm_.num_states;
        const NeighborList& succs = hmm_.successors;
        beta_.assign(N, 1.0f);
        beta_previous_.resize(N);
        emit_beta_.assign(N, 0.0f);
        skip_term_.resize(N);
        expected_value_.resize(num_events_);
        stay_posterior_.assign(num_events_, 0.0f);
        float* emit = emission_.data();   // compact: emit[i] belongs to the i-th active state

        for (int t = num_events_ - 1; t >= 0; --t) {
            summarize_posterior(t);
            if (t == 0) break;

            // e_t * beta_t at the active states of t. Emissions are rescaled by
            // the best active state; any per-event scale cancels when beta is
            // normalized.
            const int* now_begin = active_begin(t);
            const int  num_now   = active_end(t) - now_begin;
            float max_log = -INFINITY;
            for (int i = 0; i < num_now; ++i) {
                emit[i] = log_emission(now_begin[i], events[t]);
                if (emit[i] > max_log) max_log = emit[i];
            }
            int best_next = now_begin[0];
            for (int i = 0; i < num_now; ++i) {
                const int j = now_begin[i];
                emit_beta_[j] = std::exp(emit[i] - max_log) * beta_[j];
                if (emit_beta_[j] > emit_beta_[best_next]) best_next = j;
            }

            // skip from every state into b, unless already linked to it
            const float best_next_term = emit_beta_[best_next];
            for (int s = 0; s < N; ++s) skip_term_[s] = hmm_.skip_prob[s] * best_next_term;
            zero_linked(skip_term_.data(), best_next, hmm_.predecessors);

            const float* alpha_previous = row(alpha_, t - 1);
            float total = 0.0f;
            float stay_mass = 0.0f, transition_mass = 0.0f;
            for (const int* it = active_begin(t - 1); it != active_end(t - 1); ++it) {
                const int s = *it;
                const float stay = hmm_.stay_prob[s] * emit_beta_[s];
                float outgoing = stay;
                for (int k = succs.first[s]; k < succs.first[s + 1]; ++k)
                    outgoing += succs.prob[k] * emit_beta_[succs.state[k]];
                outgoing += skip_term_[s];
                beta_previous_[s] = outgoing;
                total += outgoing;

                stay_mass       += alpha_previous[s] * stay;
                transition_mass += alpha_previous[s] * outgoing;
            }
            stay_posterior_[t] = transition_mass > 0.0f ? stay_mass / transition_mass : 0.0f;

            if (total > 0.0f) {
                const float inv = 1.0f / total;
                for (const int* it = active_begin(t - 1); it != active_end(t - 1); ++it)
                    beta_previous_[*it] *= inv;
            } else {
                // underflow: forget the future, the posterior falls back to alpha
                for (const int* it = active_begin(t - 1); it != active_end(t - 1); ++it)
                    beta_previous_[*it] = 1.0f;
            }

            for (int i = 0; i < num_now; ++i) emit_beta_[now_begin[i]] = 0.0f;
            beta_.swap(beta_previous_);
        }
    }

    // TOP_K expected value at event t from the posterior alpha_t * beta_t
    // (non-active states are treated as having zero posterior).
    void summarize_posterior(int t) {
        const float* alpha = row(alpha_, t);

        TopStates top;
        for (const int* it = active_begin(t); it != active_end(t); ++it)
            top.offer(*it, alpha[*it] * beta_[*it]);

        float weight_sum = 0.0f, weighted_mean_sum = 0.0f;
        for (int k = 0; k < top.count; ++k) {
            weight_sum        += top.weight[k];
            weighted_mean_sum += top.weight[k] * hmm_.mean[top.state[k]];
        }

        if (weight_sum > 0.0f) {
            expected_value_[t] = weighted_mean_sum / weight_sum;
        } else {
            // posterior underflowed: use the forward probabilities alone
            expected_value_[t] = hmm_.mean[argmax(alpha, hmm_.num_states)];
        }
    }

    // Groups consecutive events into runs, joining t-1 and t when the posterior
    // probability of a self-transition between them exceeds --stay-threshold,
    // and averages the signal and expected values of each run.
    void merge_stays(const std::vector<float>& events) {
        run_signal_.clear();
        run_expected_.clear();
        run_length_.clear();

        double signal_sum = 0.0, expected_sum = 0.0;
        int length = 0;
        auto close_run = [&]() {
            run_signal_.push_back(signal_sum / length);
            run_expected_.push_back(expected_sum / length);
            run_length_.push_back(length);
        };

        for (int t = 0; t < num_events_; ++t) {
            const bool same_run = t > 0 && stay_posterior_[t] > opt_.stay_threshold;
            if (!same_run) {
                if (length > 0) close_run();
                signal_sum = expected_sum = 0.0;
                length = 0;
            }
            signal_sum   += events[t];
            expected_sum += expected_value_[t];
            ++length;
        }
        close_run();
    }

    // Noise offset of each run = mean residual (signal - expected) over the
    // window of runs centred on it. Runs within half a window of either end,
    // or every run when the read is shorter than one window, get no offset.
    void compute_noise_offsets() {
        const int num_runs = run_signal_.size();
        noise_offset_.assign(num_runs, 0.0f);

        int window = opt_.window_size;
        if (!opt_.remove_noise || window == 0) return;
        if (window % 2 == 0) ++window;   // a centred window needs an odd size
        if (window > num_runs) return;
        const int half = window / 2;

        auto residual = [&](int k) { return (double)run_signal_[k] - run_expected_[k]; };

        double window_sum = 0.0;
        for (int k = 0; k < window; ++k) window_sum += residual(k);

        for (int start = 0; ; ++start) {
            noise_offset_[start + half] = window_sum / window;
            const int entering = start + window;
            if (entering >= num_runs) break;
            window_sum += residual(entering) - residual(start);
        }
    }

    // corrected = (1 - blend) * (signal - noise offset) + blend * expected value,
    // per run, or per input event with --no-stay-removal.
    void write_output(const std::vector<float>& events, std::vector<float>& corrected) const {
        const float keep  = 1.0f - opt_.blend;
        const float blend = opt_.blend;
        const int num_runs = run_signal_.size();

        if (opt_.remove_stays) {
            corrected.resize(num_runs);
            for (int k = 0; k < num_runs; ++k)
                corrected[k] = keep * (run_signal_[k] - noise_offset_[k]) + blend * run_expected_[k];
        } else {
            corrected.resize(num_events_);
            int t = 0;
            for (int k = 0; k < num_runs; ++k)
                for (int n = 0; n < run_length_[k]; ++n, ++t)
                    corrected[t] = keep * (events[t] - noise_offset_[k]) + blend * expected_value_[t];
        }
    }

    // Output positions, matching write_output: per run (the position of the
    // run's last event) or per input event with --no-stay-removal.
    void write_positions(const std::vector<uint32_t>& positions, std::vector<uint32_t>& out) const {
        if (!opt_.remove_stays) {
            out = positions;
            return;
        }
        out.resize(run_length_.size());
        int last = -1;
        for (size_t k = 0; k < run_length_.size(); ++k) {
            last += run_length_[k];
            out[k] = positions[last];
        }
    }
};

// =============================================================================
// Shared-library API (declared in crane.h)
// =============================================================================

#define CRANE_API extern "C" __attribute__((visibility("default")))

// A loaded HMM, its parameters, and a pool of idle correctors (each with its
// own scratch buffers), so concurrent crane_correct calls never share buffers
// and repeated calls reuse memory.
struct crane_model {
    HMM     hmm;
    Options opt;

    struct Worker {
        ReadCorrector      corrector;
        std::vector<float> events, corrected;
        Worker(const HMM& hmm, const Options& opt) : corrector(hmm, opt) {}
    };
    std::mutex                           pool_mutex;
    std::vector<std::unique_ptr<Worker>> idle_workers;

    std::unique_ptr<Worker> acquire() {
        {
            std::lock_guard<std::mutex> lock(pool_mutex);
            if (!idle_workers.empty()) {
                std::unique_ptr<Worker> w = std::move(idle_workers.back());
                idle_workers.pop_back();
                return w;
            }
        }
        return std::make_unique<Worker>(hmm, opt);
    }
    void release(std::unique_ptr<Worker> w) {
        std::lock_guard<std::mutex> lock(pool_mutex);
        idle_workers.push_back(std::move(w));
    }
};

CRANE_API crane_model* crane_load(const char* hmm_file, float p_stay, float p_skip,
                                  float var_scale, int window_size, float blend,
                                  float prune_threshold, float stay_threshold,
                                  int remove_noise, int remove_stays) {
    try {
        if (!hmm_file) throw std::runtime_error("hmm_file is NULL");
        auto model = std::make_unique<crane_model>();
        Options& opt = model->opt;
        opt.hmm_file        = hmm_file;
        opt.p_stay          = p_stay;
        opt.p_skip          = p_skip;
        opt.var_scale       = var_scale;
        opt.window_size     = window_size;
        opt.blend           = blend;
        opt.prune_threshold = prune_threshold;
        opt.stay_threshold  = stay_threshold;
        opt.remove_noise    = remove_noise != 0;
        opt.remove_stays    = remove_stays != 0;
        validate_model_options(opt);
        model->hmm = load_hmm(opt.hmm_file, opt.p_stay, opt.p_skip, opt.var_scale);
        return model.release();
    } catch (const std::exception& e) {
        std::fprintf(stderr, "crane_load: %s\n", e.what());
        return nullptr;
    }
}

CRANE_API int64_t crane_correct(crane_model* model, const float* events, int64_t num_events,
                                float* corrected) {
    if (!model || num_events < 0 || (num_events > 0 && (!events || !corrected))) return -1;
    try {
        std::unique_ptr<crane_model::Worker> w = model->acquire();
        w->events.assign(events, events + num_events);
        w->corrector.correct(w->events, w->corrected);
        const int64_t n = w->corrected.size();
        std::copy(w->corrected.begin(), w->corrected.end(), corrected);
        model->release(std::move(w));
        return n;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "crane_correct: %s\n", e.what());
        return -1;
    }
}

CRANE_API void crane_free(crane_model* model) {
    delete model;
}

#ifndef CRANE_LIBRARY

// =============================================================================
// Input / output shared between threads
// =============================================================================

// Hands out non-empty lines of the event file, one at a time, to any thread.
// With a positions file, the next non-empty positions line is handed out
// together with each event line, so the two stay paired.
class LineReader {
public:
    LineReader(const std::string& path, const std::string& positions_path) : in_(path) {
        if (!in_) throw std::runtime_error("could not open event file " + path);
        if (!positions_path.empty()) {
            positions_in_.open(positions_path);
            if (!positions_in_) throw std::runtime_error("could not open positions file " + positions_path);
        }
    }
    bool has_positions() const { return positions_in_.is_open(); }

    bool next(std::string& line, std::string& positions_line) {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!next_nonempty(in_, line)) return false;
        if (has_positions() && !next_nonempty(positions_in_, positions_line))
            positions_line.clear();   // positions file ran out; caught as an id mismatch
        return true;
    }
private:
    static bool next_nonempty(std::ifstream& in, std::string& line) {
        while (std::getline(in, line))
            if (!line.empty()) return true;
        return false;
    }
    std::ifstream in_;
    std::ifstream positions_in_;
    std::mutex    mutex_;
};

// Writes whole lines to stdout (and the positions file, if any) so output
// from different threads never interleaves and the two files stay in step.
class LineWriter {
public:
    explicit LineWriter(const std::string& positions_path) {
        if (!positions_path.empty()) {
            positions_out_.open(positions_path);
            if (!positions_out_) throw std::runtime_error("could not open positions output " + positions_path);
        }
    }
    bool has_positions() const { return positions_out_.is_open(); }

    void write(const std::string& line, const std::string* positions_line = nullptr) {
        std::lock_guard<std::mutex> lock(mutex_);
        std::fwrite(line.data(), 1, line.size(), stdout);
        if (positions_line && has_positions()) positions_out_ << *positions_line;
    }
    void flush() {
        std::fflush(stdout);
        if (has_positions()) positions_out_.flush();
    }
private:
    std::ofstream positions_out_;
    std::mutex    mutex_;
};

// "read_id<whitespace>v1 v2 ..." -> read_id, events
static void parse_read(const std::string& line, std::string& read_id, std::vector<float>& events) {
    read_id.clear();
    events.clear();
    const size_t id_start = line.find_first_not_of(" \t\r");
    if (id_start == std::string::npos) return;   // whitespace-only line
    const size_t id_end = line.find_first_of(" \t", id_start);
    read_id.assign(line, id_start, id_end - id_start);
    if (id_end != std::string::npos) parse_floats(line.c_str() + id_end, events);
}

// "read_id<whitespace>p1 p2 ..." -> read_id, positions (unsigned integers)
static void parse_positions(const std::string& line, std::string& read_id, std::vector<uint32_t>& positions) {
    read_id.clear();
    positions.clear();
    const size_t id_start = line.find_first_not_of(" \t\r");
    if (id_start == std::string::npos) return;
    const size_t id_end = line.find_first_of(" \t", id_start);
    read_id.assign(line, id_start, id_end - id_start);
    if (id_end == std::string::npos) return;
    const char* text = line.c_str() + id_end;
    while (true) {
        char* end;
        const unsigned long p = std::strtoul(text, &end, 10);
        if (end == text) return;
        positions.push_back(static_cast<uint32_t>(p));
        text = end;
    }
}

// "read_id\tp1\tp2...\n"
static void format_positions(const std::string& read_id, const std::vector<uint32_t>& positions, std::string& line) {
    line = read_id;
    char number[16];
    for (uint32_t p : positions) {
        const int n = std::snprintf(number, sizeof number, "\t%u", (unsigned)p);
        line.append(number, n);
    }
    line += '\n';
}

// "read_id\tv1\tv2...\n", numbers printed like std::cout (6 significant digits)
static void format_read(const std::string& read_id, const std::vector<float>& values, std::string& line) {
    line = read_id;
    char number[32];
    for (float v : values) {
        const int n = std::snprintf(number, sizeof number, "\t%g", v);
        line.append(number, n);
    }
    line += '\n';
}

// =============================================================================
// Worker threads
// =============================================================================

struct WorkerStats {
    double correction_ms   = 0.0;
    long   reads_processed = 0;
};

static void run_worker(const HMM& hmm, const Options& opt,
                       LineReader& input, LineWriter& output, WorkerStats& stats) {
    ReadCorrector corrector(hmm, opt);
    std::string line, read_id, output_line;
    std::string positions_line, positions_id, positions_output_line;
    std::vector<float> events, corrected;
    std::vector<uint32_t> positions, out_positions;
    std::vector<float>    piece_events, piece_corrected;          // --chunk-size buffers
    std::vector<uint32_t> piece_positions, piece_out_positions;
    const bool use_positions = input.has_positions();
    double correction_ms = 0.0;
    long   reads = 0;

    // Bad positions input is fatal (as in crane.cpp); a worker thread cannot
    // hand the error back to main, so report it and exit.
    auto fail = [](const std::string& message) {
        static std::mutex error_mutex;
        std::lock_guard<std::mutex> lock(error_mutex);
        std::cerr << "Error: " << message << "\n";
        std::exit(1);
    };

    while (input.next(line, positions_line)) {
        parse_read(line, read_id, events);

        if (use_positions) {
            parse_positions(positions_line, positions_id, positions);
            if (positions_id != read_id)
                fail("positions file out of sync (" + positions_id + " vs " + read_id + ")");
            if (positions.size() != events.size())
                fail("read " + read_id + " has " + std::to_string(events.size()) +
                     " events but " + std::to_string(positions.size()) + " positions");
            if (opt.chunk_size > 0)
                for (uint32_t p : positions)
                    if (p == 0) fail("read " + read_id + ": --chunk-size expects 1-based positions, got 0");
        }

        const auto start = Clock::now();
        if (opt.chunk_size > 0) {
            // Correct each run of consecutive events in the same chunk of
            // signal samples on its own, then concatenate the results.
            corrected.clear();
            out_positions.clear();
            const uint32_t C = opt.chunk_size;
            size_t i = 0;
            while (i < events.size()) {
                const uint32_t chunk = (positions[i] - 1) / C;
                size_t j = i + 1;
                while (j < events.size() && (positions[j] - 1) / C == chunk) ++j;
                piece_events.assign(events.begin() + i, events.begin() + j);
                piece_positions.assign(positions.begin() + i, positions.begin() + j);
                corrector.correct(piece_events, piece_corrected, &piece_positions, &piece_out_positions);
                corrected.insert(corrected.end(), piece_corrected.begin(), piece_corrected.end());
                out_positions.insert(out_positions.end(), piece_out_positions.begin(), piece_out_positions.end());
                i = j;
            }
        } else if (use_positions) {
            corrector.correct(events, corrected, &positions, &out_positions);
        } else {
            corrector.correct(events, corrected);
        }
        correction_ms += std::chrono::duration<double, std::milli>(Clock::now() - start).count();
        ++reads;

        format_read(read_id, corrected, output_line);
        if (output.has_positions()) {
            format_positions(read_id, out_positions, positions_output_line);
            output.write(output_line, &positions_output_line);
        } else {
            output.write(output_line);
        }
    }

    stats.correction_ms   = correction_ms;
    stats.reads_processed = reads;
}

static void print_summary(const std::vector<WorkerStats>& stats, Clock::time_point wall_start) {
    double correction_ms = 0.0;
    long   reads = 0;
    for (const WorkerStats& s : stats) {
        correction_ms += s.correction_ms;
        reads         += s.reads_processed;
    }
    const double wall_s = std::chrono::duration<double>(Clock::now() - wall_start).count();

    std::cerr << "\nTotal reads processed : " << reads << "\n"
              << "Wall time             : " << wall_s << " s\n"
              << "Avg correction time   : " << (reads > 0 ? correction_ms / reads : 0.0) << " ms/read\n";
}

// =============================================================================
// main
// =============================================================================

int main(int argc, char* argv[]) {
    const auto wall_start = Clock::now();

    Options opt;
    try {
        opt = parse_args(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n\n" << USAGE;
        return 1;
    }

    try {
        const HMM hmm = load_hmm(opt.hmm_file, opt.p_stay, opt.p_skip, opt.var_scale);
        LineReader input(opt.event_file, opt.positions_in);
        LineWriter output(opt.positions_out);

        std::vector<WorkerStats> stats(opt.num_threads);
        std::vector<std::thread> workers;
        for (int i = 0; i < opt.num_threads; ++i)
            workers.emplace_back(run_worker, std::cref(hmm), std::cref(opt),
                                 std::ref(input), std::ref(output), std::ref(stats[i]));
        for (std::thread& w : workers) w.join();

        output.flush();
        print_summary(stats, wall_start);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}

#endif  // !CRANE_LIBRARY
