#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <stdexcept>
#include <cmath>
#include <limits>
#include <chrono>
#include <cstdint>
#include <thread>
#include <mutex>
#include <atomic>

using namespace std;

struct StayRemoved {
    std::vector<float> events;
    std::vector<float> states;
};

struct HMM {
    vector<float> means;
    vector<float> variances;

    vector<float> log_norm;   // -0.5*(log(2pi)+log(var))
    vector<float> inv2_var;   // 1/(2*var)

    vector<vector<float>> transitions;
    vector<vector<float>> log_transitions;
    vector<vector<int>> to_adj_list;
};

/*
 * Utility: split space-separated line into floats
 */
static vector<float> parse_floats(const string& line) {
    vector<float> values;
    stringstream ss(line);
    float x;
    while (ss >> x) {
        values.push_back(x);
    }
    return values;
}

/*
 * Utility: split space-separated line into ints
 */
static vector<int> parse_ints(const string& line) {
    vector<int> values;
    stringstream ss(line);
    int x;
    while (ss >> x) {
        values.push_back(x);
    }
    return values;
}

HMM load_hmm(const string& filename, float p_stay, float p_skip) {
    ifstream fin(filename);
    if (!fin.is_open()) {
        throw runtime_error("Could not open HMM file: " + filename);
    }

    HMM hmm;
    string line;

    // ---- means ----
    if (!getline(fin, line)) throw runtime_error("Failed to read means line");
    hmm.means = parse_floats(line);
    int N = hmm.means.size();

    // ---- variances ----
    if (!getline(fin, line)) throw runtime_error("Failed to read variances line");
    hmm.variances = parse_floats(line);
    if ((int)hmm.variances.size() != N) throw runtime_error("Variances size mismatch");

    // ---- emission precompute ----
    const float LOG_2PI = log(2.0f * M_PI);
    hmm.log_norm.resize(N);
    hmm.inv2_var.resize(N);
    for (int s = 0; s < N; ++s) {
        float var = hmm.variances[s];
        if (var <= 0.0f) throw runtime_error("Variance must be > 0");
        hmm.log_norm[s] = -0.5f * (LOG_2PI + log(var));
        hmm.inv2_var[s] = 1.0f / (2.0f * var);
    }

    // ---- transitions (raw, from file) ----
    if (!getline(fin, line)) throw runtime_error("Failed to read transitions line");
    vector<float> flat_trans = parse_floats(line);
    if ((int)flat_trans.size() != N * N) throw runtime_error("Transition matrix size mismatch");

    hmm.transitions.resize(N, vector<float>(N));
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            hmm.transitions[i][j] = flat_trans[i * N + j];

    // ---- adjacency list from original non-zero off-diagonal entries ----
    hmm.to_adj_list.resize(N);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            if (i != j && hmm.transitions[i][j] > 0.0f)
                hmm.to_adj_list[j].push_back(i);

    // ---- apply p_stay and p_skip, then normalize ----
    for (int i = 0; i < N; ++i) {
        // count off-diagonal zeros
        int zero_count = 0;
        for (int j = 0; j < N; ++j)
            if (i != j && hmm.transitions[i][j] == 0.0f)
                ++zero_count;

        float p_skip_each = (zero_count > 0) ? (p_skip / zero_count) : 0.0f;

        // assign self-transition and distribute p_skip
        hmm.transitions[i][i] = p_stay;
        for (int j = 0; j < N; ++j)
            if (i != j && hmm.transitions[i][j] == 0.0f)
                hmm.transitions[i][j] = p_skip_each;

        // sum of original non-zero off-diagonal entries
        float orig_sum = 0.0f;
        for (int j = 0; j < N; ++j)
            if (i != j && flat_trans[i * N + j] > 0.0f)
                orig_sum += flat_trans[i * N + j];

        // remaining probability after p_stay and p_skip
        float remaining = 1.0f - p_stay - p_skip;

        // scale original non-zero off-diagonal entries
        for (int j = 0; j < N; ++j)
            if (i != j && flat_trans[i * N + j] > 0.0f)
                hmm.transitions[i][j] = (orig_sum > 0.0f)
                    ? flat_trans[i * N + j] / orig_sum * remaining
                    : 0.0f;
    }

    // ---- log transitions ----
    hmm.log_transitions.resize(N, vector<float>(N));
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            float p = hmm.transitions[i][j];
            hmm.log_transitions[i][j] = (p > 0.0f) ? log(p) : -INFINITY;
        }

    fin.close();
    return hmm;
}


vector<int> viterbi_fast(
    const HMM& hmm,
    const vector<float>& events,
    bool full_viterbi = false
) {
    int T = events.size();          // number of observations
    int N = hmm.means.size();       // number of states

    vector<int> path;

    // ================================
    // Log-space emission probabilities
    // Gaussian model
    // log N(x | μ, σ²)
    // ================================
    vector<vector<float>> log_emit(T, vector<float>(N));

    for (int t = 0; t < T; ++t) {
        float x = events[t];
        for (int s = 0; s < N; ++s) {
            float diff = x - hmm.means[s];
            log_emit[t][s] =
                hmm.log_norm[s]           // precomputed -0.5*(log(2π)+log(var))
                - diff * diff * hmm.inv2_var[s];  // precomputed 1/(2*var)
        }
    }

    // ================================
    // DP + backtracking matrices
    // ================================
    vector<vector<float>> dp(T, vector<float>(N, -INFINITY));
    vector<vector<int>> backptr(T, vector<int>(N, N));

    // ================================
    // Initialization (t = 0)
    // No start probabilities — only emissions
    // ================================
    int last_best_state = N;
    float last_best_score = -INFINITY;

    for (int s = 0; s < N; ++s) {
        dp[0][s] = log_emit[0][s];
        backptr[0][s] = N;   // no predecessor at t=0

        if (dp[0][s] > last_best_score) {
            last_best_score = dp[0][s];
            last_best_state = s;
        }
    }

    // ================================
    // Dynamic Programming
    // ================================
    for (int t = 1; t < T; ++t) {

        int new_last_best_state = N;
        float new_last_best_score = -INFINITY;

        for (int s = 0; s < N; ++s) {

            float best_score = -INFINITY;
            int best_prev = N;

            if (full_viterbi) {
                // ---- consider every possible predecessor state ----
                for (int p = 0; p < N; ++p) {
                    float score = dp[t-1][p] + hmm.log_transitions[p][s];
                    if (score > best_score) {
                        best_score = score;
                        best_prev = p;
                    }
                }
            } else {
                // ---- adjacency predecessors (sparse/approximate mode) ----
                const vector<int>& preds = hmm.to_adj_list[s];
                for (int k = 0; k < (int)preds.size(); ++k) {
                    int p = preds[k];

                    float score = dp[t-1][p] + hmm.log_transitions[p][s];
                    if (score > best_score) {
                        best_score = score;
                        best_prev = p;
                    }
                }
                // Also consider self
                float score = dp[t-1][s] + hmm.log_transitions[s][s];
                if (score > best_score) {
                    best_score = score;
                    best_prev = s;
                }

                // ---- also consider last_best_state ----
                if (last_best_state < N) {
                    int p = last_best_state;
                    float score2 = dp[t-1][p] + hmm.log_transitions[p][s];

                    if (score2 > best_score) {
                        best_score = score2;
                        best_prev = -p;
                    }
                }
            }

            // ---- emission + transition ----
            dp[t][s] = best_score + log_emit[t][s];
            backptr[t][s] = best_prev;

            // ---- track best state for next timestep ----
            if (dp[t][s] > new_last_best_score) {
                new_last_best_score = dp[t][s];
                new_last_best_state = s;
            }
        }

        // update for next iteration (unused when full_viterbi is true, harmless to keep)
        last_best_state = new_last_best_state;
    }
    // ================================
    // Backtracking
    // ================================
    path.resize(T);

    // start from best state at final time
    int cur_state = last_best_state;
    path[T-1] = cur_state;

    for (int t = T - 1; t > 0; --t) {

        int prev = backptr[t][std::abs(cur_state)];

        path[t-1] = prev;
        cur_state = prev;
        
    }
    
    return path;
}

std::pair<std::vector<float>, std::vector<int>>
remove_stays(const std::vector<int>& path,
             const std::vector<float>& events,
             const HMM& hmm,
             const std::vector<uint32_t>* pos_in = nullptr,
             std::vector<uint32_t>* pos_out = nullptr)
{
    if (pos_out) { pos_out->clear(); pos_out->reserve(path.size()); }
    std::vector<float> out_events;
    std::vector<int>   out_states;
    out_events.reserve(path.size());
    out_states.reserve(path.size());

    if (path.empty()) return {out_events, out_states};

    int prev_state = INT32_MIN;
    double accum = 0.0;
    size_t count = 0;

    // initial state push (same as original)
    out_states.push_back(path[0]);

    for (size_t i = 0; i < path.size(); ++i) {
        int state = path[i];
        int abs_state = (state < 0) ? -state : state;

        if (abs_state == prev_state && hmm.transitions[abs_state][abs_state] > 0.001) {
            accum += events[i];
            count++;
        } else {
            if (count > 0) {
                out_events.push_back(accum / count);
                out_states.push_back(state);
                if (pos_in && pos_out) pos_out->push_back((*pos_in)[i - 1]);
            }
            prev_state = abs_state;
            accum = events[i];
            count = 1;
        }
    }

    if (count > 0) {
        out_events.push_back(accum / count);
        if (pos_in && pos_out) pos_out->push_back((*pos_in)[path.size() - 1]);
    }

    return {out_events, out_states};
}

std::vector<float> remove_noise(
    const std::vector<float>& events,
    const std::vector<int>& states,
    const HMM& hmm,
    int window_size)
{
    int N = events.size();
    std::vector<float> corrected_events = events;  // start as copy

    if (N == 0 || window_size == 0) return corrected_events;

    // enforce odd window size
    if (window_size % 2 == 0) {
        window_size++;
    }
    if (window_size > N) return corrected_events;
    int halfW = (window_size - 1) / 2;

    float sum;
    float avg;
    // slide window
    sum = 0;

    // build windowed noise
    for (int j = 0; j < window_size; ++j)
    {
        sum += events[j] - hmm.means[std::abs(states[j])];
    }

    // Slide window
    for (int start = 0; start < N - window_size - 1; ++start)
    {
        avg = sum / window_size;
        int center = start + halfW;
        corrected_events[center] = events[center] - avg;
        sum -= events[start] - hmm.means[std::abs(states[start])];
        sum += events[start + window_size] - hmm.means[std::abs(states[start + window_size])];
    }
    avg = sum / window_size;
    int center = N - window_size + halfW;
    corrected_events[center] = events[center] - avg;

    return corrected_events;
}

std::vector<float> remove_noise_with_stays(
    const std::vector<float>& events,
    const std::vector<int>& states,
    const HMM& hmm,
    int window_size)
{
    int N = events.size();
    auto result = remove_stays(states, events, hmm);
    std::vector<float> stay_removed_events = std::move(result.first);
    std::vector<int> stay_removed_path = std::move(result.second);
    int N_stay_removed = stay_removed_events.size();
    int cur_events_idx = 0;
    int cur_stay_removed_events_idx = 0;


    std::vector<float> corrected_events = events;  // start as copy

    if (N_stay_removed == 0 || window_size == 0) return corrected_events;

    // enforce odd window size
    if (window_size % 2 == 0) {
        window_size++;
    }
    if (window_size > N_stay_removed) return corrected_events;
    int halfW = (window_size - 1) / 2;

    float sum;
    float avg;

    // prepare the indexes
    while (cur_stay_removed_events_idx < halfW) {
        while (cur_events_idx < N && std::abs(states[cur_events_idx]) == std::abs(stay_removed_path[cur_stay_removed_events_idx])) {
            cur_events_idx++;
        }
        cur_stay_removed_events_idx++;
    }

    // slide window
    for (int start = 0; start < N_stay_removed - window_size; ++start)
    {
        sum = 0;

        // build windowed noise
        for (int j = 0; j < window_size; ++j)
        {
            sum += stay_removed_events[start + j] - hmm.means[std::abs(stay_removed_path[start + j])];
        }

        avg = sum / window_size;

        int center = start + halfW;


        while (cur_events_idx < N && std::abs(stay_removed_path[center]) == std::abs(states[cur_events_idx])) {
            corrected_events[cur_events_idx] = events[cur_events_idx] - avg;
            cur_events_idx++;
        }

    }

    return corrected_events;
}

static void correct_events(const HMM& hmm, vector<float>& events, vector<uint32_t>* pos,
                           int window_size, bool removing_noise, bool removing_stays,
                           bool full_viterbi)
{
    if (events.empty()) return;
    vector<int> path = viterbi_fast(hmm, events, full_viterbi);

    if (removing_stays) {
        vector<uint32_t> new_pos;
        auto result = remove_stays(path, events, hmm, pos, pos ? &new_pos : nullptr);
        events = std::move(result.first);
        path   = std::move(result.second);
        if (pos) *pos = std::move(new_pos);
    }

    if (removing_noise) {
        if (removing_stays) {
            events = remove_noise(events, path, hmm, window_size);
        } else {
            events = remove_noise_with_stays(events, path, hmm, window_size);
        }
    }
}

// ================================
// Per-thread work function
// ================================

struct ThreadStats {
    double total_correction_ms = 0.0;
    long   reads_processed     = 0;
};

void worker_thread(
    const HMM&   hmm,
    ifstream&    fin,
    ifstream*    fpos_in,
    ofstream*    fpos_out,
    uint32_t     chunk_size,
    mutex&       input_mutex,
    mutex&       output_mutex,
    int          window_size,
    bool         removing_noise,
    bool         removing_stays,
    bool         full_viterbi,
    ThreadStats& stats)
{
    double thread_total_ms = 0.0;
    long   thread_reads    = 0;

    while (true) {
        // ---- grab next line under lock ----
        string line, pline;
        {
            lock_guard<mutex> lk(input_mutex);
            while (getline(fin, line)) {
                if (!line.empty()) break;
            }
            if (line.empty()) break;   // EOF
            if (fpos_in) {
                while (getline(*fpos_in, pline)) {
                    if (!pline.empty()) break;
                }
            }
        }

        // ---- parse ----
        stringstream ss(line);
        string read_id;
        ss >> read_id;

        vector<float> events;
        float val;
        while (ss >> val) {
            events.push_back(val);
        }

        vector<uint32_t> pos;
        if (fpos_in) {
            stringstream ps(pline);
            string pid;
            ps >> pid;
            if (pid != read_id) {
                lock_guard<mutex> lk(output_mutex);
                cerr << "Error: positions file out of sync (" << pid << " vs " << read_id << ")\n";
                exit(1);
            }
            uint32_t p;
            while (ps >> p) pos.push_back(p);
            if (pos.size() != events.size()) {
                lock_guard<mutex> lk(output_mutex);
                cerr << "Error: read " << read_id << " has " << events.size()
                     << " events but " << pos.size() << " positions\n";
                exit(1);
            }
        }

        // ---- time the correction work ----
        auto t0 = std::chrono::steady_clock::now();

        if (chunk_size > 0) {
            vector<float> out_ev;
            vector<uint32_t> out_pos;
            size_t i = 0;
            while (i < events.size()) {
                uint32_t c = (pos[i] - 1) / chunk_size;
                size_t j = i;
                while (j < events.size() && (pos[j] - 1) / chunk_size == c) ++j;
                vector<float> ce(events.begin() + i, events.begin() + j);
                vector<uint32_t> cp(pos.begin() + i, pos.begin() + j);
                correct_events(hmm, ce, &cp, window_size, removing_noise, removing_stays, full_viterbi);
                out_ev.insert(out_ev.end(), ce.begin(), ce.end());
                out_pos.insert(out_pos.end(), cp.begin(), cp.end());
                i = j;
            }
            events = std::move(out_ev);
            pos = std::move(out_pos);
        } else {
            correct_events(hmm, events, fpos_in ? &pos : nullptr, window_size,
                           removing_noise, removing_stays, full_viterbi);
        }

        auto t1 = std::chrono::steady_clock::now();
        std::chrono::duration<double, std::milli> elapsed = t1 - t0;
        thread_total_ms += elapsed.count();
        ++thread_reads;

        // ---- write output under lock (no interleaving) ----
        {
            lock_guard<mutex> lk(output_mutex);
            cout << read_id;
            for (float v : events) {
                cout << '\t' << v;
            }
            cout << '\n';
            if (fpos_out) {
                *fpos_out << read_id;
                for (uint32_t p : pos) *fpos_out << '\t' << p;
                *fpos_out << '\n';
            }
        }
    }

    stats.total_correction_ms = thread_total_ms;
    stats.reads_processed      = thread_reads;
}

int main(int argc, char* argv[]) {

    auto wall_start = std::chrono::steady_clock::now();

    // ---- defaults for optional args ----
    int  window_size    = 20;
    bool removing_noise = true;
    bool removing_stays = true;
    int  num_threads    = 1;
    bool full_viterbi   = false;
    string pos_in_file, pos_out_file;
    uint32_t chunk_size = 0;

    // ---- required positional args ----
    if (argc < 5) {
        cerr << "Usage: " << argv[0]
             << " <hmm_file> <event_file> <p_stay> <p_skip>"
             << " [-t COUNT]"
             << " [--window-size N]"
             << " [--no-noise-removal]"
             << " [--no-stay-removal]"
             << " [--full-viterbi]"
             << " [--positions-in FILE --positions-out FILE [--chunk-size SAMPLES]]\n";
        return 1;
    }

    string hmm_filename   = argv[1];
    string event_filename = argv[2];
    float  p_stay         = stof(argv[3]);
    float  p_skip         = stof(argv[4]);

    // ---- parse optional flags ----
    for (int i = 5; i < argc; ++i) {
        string arg = argv[i];

        if (arg == "-t") {
            if (i + 1 >= argc) { cerr << "Error: -t requires a value\n"; return 1; }
            num_threads = stoi(argv[++i]);
            if (num_threads < 1) { cerr << "Error: thread count must be >= 1\n"; return 1; }
        }
        else if (arg == "--window-size") {
            if (i + 1 >= argc) { cerr << "Error: --window-size requires a value\n"; return 1; }
            window_size = stoi(argv[++i]);
        }
        else if (arg == "--no-noise-removal") {
            removing_noise = false;
        }
        else if (arg == "--no-stay-removal") {
            removing_stays = false;
        }
        else if (arg == "--full-viterbi") {
            full_viterbi = true;
        }
        else if (arg == "--positions-in") {
            if (i + 1 >= argc) { cerr << "Error: --positions-in requires a value\n"; return 1; }
            pos_in_file = argv[++i];
        }
        else if (arg == "--positions-out") {
            if (i + 1 >= argc) { cerr << "Error: --positions-out requires a value\n"; return 1; }
            pos_out_file = argv[++i];
        }
        else if (arg == "--chunk-size") {
            if (i + 1 >= argc) { cerr << "Error: --chunk-size requires a value\n"; return 1; }
            chunk_size = (uint32_t)stoul(argv[++i]);
        }
        else {
            cerr << "Warning: unknown argument ignored: " << arg << "\n";
        }
    }

    // ---- load HMM once (shared, read-only after this point) ----
    HMM hmm = load_hmm(hmm_filename, p_stay, p_skip);

    // ---- open event file ----
    ifstream fin(event_filename);
    if (!fin.is_open()) {
        cerr << "Could not open event file: " << event_filename << "\n";
        return 1;
    }

    if (chunk_size > 0 && pos_in_file.empty()) {
        cerr << "Error: --chunk-size requires --positions-in\n";
        return 1;
    }
    ifstream fpos_in;
    ofstream fpos_out;
    if (!pos_in_file.empty()) {
        fpos_in.open(pos_in_file);
        if (!fpos_in.is_open()) { cerr << "Could not open positions file: " << pos_in_file << "\n"; return 1; }
    }
    if (!pos_out_file.empty()) {
        if (pos_in_file.empty()) { cerr << "Error: --positions-out requires --positions-in\n"; return 1; }
        fpos_out.open(pos_out_file);
        if (!fpos_out.is_open()) { cerr << "Could not open positions output: " << pos_out_file << "\n"; return 1; }
    }

    // ---- shared synchronisation primitives ----
    mutex input_mutex;   // guards fin
    mutex output_mutex;  // guards cout

    // ---- per-thread stats ----
    vector<ThreadStats> stats(num_threads);

    // ---- launch threads ----
    vector<thread> threads;
    threads.reserve(num_threads);

    for (int i = 0; i < num_threads; ++i) {
        threads.emplace_back(
            worker_thread,
            std::cref(hmm),
            std::ref(fin),
            fpos_in.is_open() ? &fpos_in : nullptr,
            fpos_out.is_open() ? &fpos_out : nullptr,
            chunk_size,
            std::ref(input_mutex),
            std::ref(output_mutex),
            window_size,
            removing_noise,
            removing_stays,
            full_viterbi,
            std::ref(stats[i])
        );
    }

    // ---- join threads ----
    for (auto& t : threads) {
        t.join();
    }

    fin.close();

    // ---- aggregate stats ----
    double total_correction_ms = 0.0;
    long   total_reads         = 0;

    for (int i = 0; i < num_threads; ++i) {
        total_correction_ms += stats[i].total_correction_ms;
        total_reads         += stats[i].reads_processed;
    }

    auto wall_end = std::chrono::steady_clock::now();
    std::chrono::duration<double, std::milli> wall_ms = wall_end - wall_start;

    cerr << "\nTotal reads processed : " << total_reads << "\n";
    cerr << "Wall time             : " << wall_ms.count() / 1000.0 << " s\n";
    cerr << "Avg correction time   : "
         << (total_reads > 0 ? total_correction_ms / total_reads : 0.0)
         << " ms/read\n";

    return 0;
}