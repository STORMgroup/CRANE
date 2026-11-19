// generate_events — CLI port of the old generate_events.py.
// Reads FAST5/POD5/SLOW5/BLOW5 signal files, runs RawHash or RawHash2 event
// detection, and writes a TSV of `read_id\tevent1\tevent2\t...\n` per read.

#include "rawhash_events.h"
#include "rawhash2_events.h"
#include "signal_reader.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <unordered_map>
#include <algorithm>
#include <optional>
#include <string>
#include <vector>

namespace {

// --- Default parameters (match python-legacy/event_detector.py) -------

struct RH1Params {
    uint32_t window_length1 = 3;
    uint32_t window_length2 = 6;
    float    threshold1     = 4.30265f;
    float    threshold2     = 2.57058f;
    float    peak_height    = 1.0f;
};

struct RH2Params {
    uint32_t window_length1     = 3;
    uint32_t window_length2     = 9;
    float    threshold1         = 4.0f;
    float    threshold2         = 3.5f;
    float    peak_height        = 0.4f;
    uint32_t min_segment_length = 0;
    uint32_t max_segment_length = 500;
};

// R10.4.1 preset (used when --r10 is passed). Matches
// python-legacy/event_detector.py::RH2_R10_DEFAULTS
RH2Params rh2_r10_defaults() {
    RH2Params p;
    p.window_length1 = 3;
    p.window_length2 = 6;
    p.threshold1     = 6.5f;
    p.threshold2     = 4.0f;
    p.peak_height    = 0.2f;
    p.min_segment_length = 0;
    p.max_segment_length = 500;
    return p;
}

// --- CLI parsing -----------------------------------------------------------

struct Args {
    std::string input;
    std::string output;
    std::string positions;
    uint32_t chunk_size = 0;
    std::string method = "rawhash2";
    std::string peaks_in;
    bool        r10    = false;

    // Segmentation-border perturbation, applied delete -> insert -> shift.
    // Each is a percentage in [0, 100]; 0 (the default) is a no-op.
    double delete_pct = 0.0;
    double insert_pct = 0.0;
    double shift_pct  = 0.0;

    // Per-method optional overrides. nullopt = use default.
    std::optional<uint32_t> rh1_w1, rh1_w2, rh2_w1, rh2_w2,
                             rh2_min_seg, rh2_max_seg;
    std::optional<float>    rh1_t1, rh1_t2, rh1_ph,
                             rh2_t1, rh2_t2, rh2_ph;
};

void print_usage(const char *prog) {
    std::cout <<
        "Usage: " << prog << " -i <input> -o <output> [options]\n"
        "\n"
        "Generate precomputed event values from nanopore signal files using\n"
        "RawHash or RawHash2 segmentation algorithms.\n"
        "\n"
        "Required:\n"
        "  -i, --input  <path>    Signal file (FAST5/POD5/SLOW5/BLOW5) or\n"
        "                         a directory of signal files.\n"
        "  -o, --output <path>    Output TSV file path.\n"
        "      --positions <path> Also write the exclusive end sample position of each event\n"
        "      --chunk-size <int> Segment each chunk of <int> samples separately (default 0: whole read)\n"
        "\n"
        "Common:\n"
        "  -m, --method {rawhash,rawhash2,peaks}  Algorithm (default: rawhash2)\n"
        "      --peaks-in <path>  Event borders per read for -m peaks\n"
        "      --r10                         Use RawHash2 R10.4.1 preset\n"
        "  -h, --help                        Show this message\n"
        "\n"
        "Segmentation-border perturbation (applied delete -> insert -> shift;\n"
        "each is a percent in [0, 100], default 0 = no-op; nondeterministic,\n"
        "no seed control):\n"
        "      --delete <pct>    %% of segmentation borders to randomly delete,\n"
        "                        merging the two adjacent events into one.\n"
        "      --insert <pct>    %% of events to randomly split in half with a\n"
        "                        new segmentation point at the midpoint.\n"
        "      --shift  <pct>    %% of segmentation borders to randomly shift\n"
        "                        left or right by one index.\n"
        "\n"
        "RawHash v1.0 parameters (override defaults 3/6/4.30265/2.57058/1.0):\n"
        "      --rh1-window1 <int>\n"
        "      --rh1-window2 <int>\n"
        "      --rh1-threshold1 <float>\n"
        "      --rh1-threshold2 <float>\n"
        "      --rh1-peak-height <float>\n"
        "\n"
        "RawHash2 parameters (defaults 3/9/4.0/3.5/0.4/0/500; --r10 changes them):\n"
        "      --rh2-window1 <int>\n"
        "      --rh2-window2 <int>\n"
        "      --rh2-threshold1 <float>\n"
        "      --rh2-threshold2 <float>\n"
        "      --rh2-peak-height <float>\n"
        "      --rh2-min-seg-len <int>\n"
        "      --rh2-max-seg-len <int>\n";
}

// Pull the next argv entry as a string, or die.
const char *next_arg(int argc, char **argv, int &i, const char *flag) {
    if (++i >= argc) {
        std::cerr << "Error: missing value for " << flag << "\n";
        std::exit(2);
    }
    return argv[i];
}

Args parse_args(int argc, char **argv) {
    Args a;
    for (int i = 1; i < argc; ++i) {
        std::string f = argv[i];
        if (f == "-h" || f == "--help") {
            print_usage(argv[0]);
            std::exit(0);
        } else if (f == "-i" || f == "--input") {
            a.input = next_arg(argc, argv, i, "--input");
        } else if (f == "-o" || f == "--output") {
            a.output = next_arg(argc, argv, i, "--output");
        } else if (f == "--peaks-in") {
            a.peaks_in = next_arg(argc, argv, i, "--peaks-in");
        } else if (f == "--chunk-size") {
            a.chunk_size = static_cast<uint32_t>(std::stoul(next_arg(argc, argv, i, "--chunk-size")));
        } else if (f == "--positions") {
            a.positions = next_arg(argc, argv, i, "--positions");
        } else if (f == "-m" || f == "--method") {
            a.method = next_arg(argc, argv, i, "--method");
        } else if (f == "--r10") {
            a.r10 = true;
        } else if (f == "--delete") {
            a.delete_pct = std::atof(next_arg(argc, argv, i, f.c_str()));
        } else if (f == "--insert") {
            a.insert_pct = std::atof(next_arg(argc, argv, i, f.c_str()));
        } else if (f == "--shift") {
            a.shift_pct = std::atof(next_arg(argc, argv, i, f.c_str()));
        } else if (f == "--rh1-window1") {
            a.rh1_w1 = static_cast<uint32_t>(std::atoi(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh1-window2") {
            a.rh1_w2 = static_cast<uint32_t>(std::atoi(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh1-threshold1") {
            a.rh1_t1 = static_cast<float>(std::atof(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh1-threshold2") {
            a.rh1_t2 = static_cast<float>(std::atof(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh1-peak-height") {
            a.rh1_ph = static_cast<float>(std::atof(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh2-window1") {
            a.rh2_w1 = static_cast<uint32_t>(std::atoi(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh2-window2") {
            a.rh2_w2 = static_cast<uint32_t>(std::atoi(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh2-threshold1") {
            a.rh2_t1 = static_cast<float>(std::atof(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh2-threshold2") {
            a.rh2_t2 = static_cast<float>(std::atof(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh2-peak-height") {
            a.rh2_ph = static_cast<float>(std::atof(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh2-min-seg-len") {
            a.rh2_min_seg = static_cast<uint32_t>(std::atoi(next_arg(argc, argv, i, f.c_str())));
        } else if (f == "--rh2-max-seg-len") {
            a.rh2_max_seg = static_cast<uint32_t>(std::atoi(next_arg(argc, argv, i, f.c_str())));
        } else {
            std::cerr << "Error: unknown argument: " << f << "\n\n";
            print_usage(argv[0]);
            std::exit(2);
        }
    }

    if (a.input.empty() || a.output.empty()) {
        std::cerr << "Error: --input and --output are required\n\n";
        print_usage(argv[0]);
        std::exit(2);
    }
    if (a.method == "peaks" && a.peaks_in.empty()) {
        std::cerr << "Error: -m peaks needs --peaks-in\n"; std::exit(2);
    }
    if (a.method != "rawhash" && a.method != "rawhash2" && a.method != "peaks") {
        std::cerr << "Error: --method must be 'rawhash', 'rawhash2' or 'peaks'\n";
        std::exit(2);
    }
    for (double pct : {a.delete_pct, a.insert_pct, a.shift_pct}) {
        if (pct < 0.0 || pct > 100.0) {
            std::cerr << "Error: --delete/--insert/--shift must be in [0, 100]\n";
            std::exit(2);
        }
    }
    return a;
}

// Write "read_id\tevent1\tevent2\t...\n" using the same %.6f format as
// python-legacy/generate_events.py so outputs stay byte-for-byte comparable.
void write_tsv_line(std::ostream &out, const std::string &read_id,
                    const float *events, size_t n) {
    out << read_id;
    char buf[32];
    for (size_t i = 0; i < n; ++i) {
        std::snprintf(buf, sizeof(buf), "%.6f", events[i]);
        out << '\t' << buf;
    }
    out << '\n';
}

void write_pos_line(std::ostream &out, const std::string &read_id,
                    const uint32_t *pos, size_t n) {
    out << read_id;
    for (size_t i = 0; i < n; ++i) out << '\t' << pos[i];
    out << '\n';
}

} // anonymous namespace

int main(int argc, char **argv) {
    Args args = parse_args(argc, argv);

    std::cout << "Reading signals from: " << args.input << std::endl;
    std::vector<segmentation::Read> reads;
    try {
        reads = segmentation::read_signal_path(args.input);
    } catch (const std::exception &e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    std::cout << "  Found " << reads.size() << " read(s)" << std::endl;
    if (reads.empty()) {
        std::cerr << "No reads found. Exiting.\n";
        return 1;
    }

    // Create the parent directory of the output path, matching the Python
    // wrapper's `output_path.parent.mkdir(parents=True, exist_ok=True)`.
    std::filesystem::path out_path(args.output);
    if (out_path.has_parent_path())
        std::filesystem::create_directories(out_path.parent_path());
    std::ofstream fout(out_path);
    if (!fout) {
        std::cerr << "Error: cannot open output file: " << args.output << "\n";
        return 1;
    }

    std::ofstream fpos;
    if (!args.positions.empty()) {
        fpos.open(args.positions);
        if (!fpos) { std::cerr << "Error: cannot open positions file: " << args.positions << "\n"; return 1; }
    }
    const bool want_pos = fpos.is_open();

    size_t n_written = 0, n_skipped = 0;

    if (args.method == "peaks") {
        RH2Params p = args.r10 ? rh2_r10_defaults() : RH2Params{};
        if (args.rh2_min_seg) p.min_segment_length = *args.rh2_min_seg;
        if (args.rh2_max_seg) p.max_segment_length = *args.rh2_max_seg;
        std::unordered_map<std::string, std::vector<uint32_t>> borders;
        {
            std::ifstream fp(args.peaks_in);
            if (!fp) { std::cerr << "Error: cannot open " << args.peaks_in << "\n"; return 1; }
            std::string line;
            while (std::getline(fp, line)) {
                std::istringstream ss(line); std::string id, tok;
                if (!std::getline(ss, id, '\t')) continue;
                auto &v = borders[id];
                while (std::getline(ss, tok, '\t')) if (!tok.empty()) v.push_back(static_cast<uint32_t>(std::stoul(tok)));
                std::sort(v.begin(), v.end());
            }
        }
        for (auto &r : reads) {
            auto it = borders.find(r.read_id);
            if (it == borders.end()) { ++n_skipped; continue; }
            const std::vector<uint32_t> &B = it->second;
            double mean_sum = 0.0, std_dev_sum = 0.0; uint32_t n_events_sum = 0;
            const uint32_t L = static_cast<uint32_t>(r.signal_pA.size());
            const uint32_t C = args.chunk_size ? args.chunk_size : L;
            std::vector<float> evv; std::vector<uint32_t> endv, local;
            for (uint32_t a0 = 0; a0 < L; a0 += C) {
                const uint32_t n = std::min(C, L - a0);
                local.clear();
                for (auto b = std::lower_bound(B.begin(), B.end(), a0); b != B.end() && *b < a0 + n; ++b)
                    local.push_back(*b - a0);
                uint32_t n_events = 0; uint32_t *ends = nullptr;
                float *ev = local.empty() ? nullptr :
                    rh2_events_from_peaks(n, r.signal_pA.data() + a0, local.data(), (uint32_t)local.size(),
                                          p.min_segment_length, p.max_segment_length,
                                          &mean_sum, &std_dev_sum, &n_events_sum, &n_events,
                                          want_pos ? &ends : nullptr);
                if (local.empty()) {
                    for (uint32_t i = 0; i < n; ++i) { mean_sum += r.signal_pA[a0 + i]; std_dev_sum += (double)r.signal_pA[a0 + i] * r.signal_pA[a0 + i]; }
                    n_events_sum += n;
                }
                if (ev && n_events) {
                    for (uint32_t k = 0; k < n_events; ++k) {
                        if (args.chunk_size && !std::isfinite(ev[k])) continue;
                        evv.push_back(ev[k]);
                        if (ends) endv.push_back(ends[k] + a0);
                    }
                }
                if (ev) rh2_free(ev);
                free(ends);
            }
            if (evv.empty()) { ++n_skipped; continue; }
            write_tsv_line(fout, r.read_id, evv.data(), evv.size());
            if (want_pos) write_pos_line(fpos, r.read_id, endv.data(), endv.size());
            ++n_written;
        }
    } else if (args.method == "rawhash") {
        RH1Params p;
        if (args.rh1_w1) p.window_length1 = *args.rh1_w1;
        if (args.rh1_w2) p.window_length2 = *args.rh1_w2;
        if (args.rh1_t1) p.threshold1     = *args.rh1_t1;
        if (args.rh1_t2) p.threshold2     = *args.rh1_t2;
        if (args.rh1_ph) p.peak_height    = *args.rh1_ph;

        for (auto &r : reads) {
            const uint32_t L = static_cast<uint32_t>(r.signal_pA.size());
            const uint32_t C = args.chunk_size ? args.chunk_size : L;
            std::vector<float> evv; std::vector<uint32_t> endv;
            for (uint32_t a0 = 0; a0 < L; a0 += C) {
                uint32_t n_events = 0;
                uint32_t *ends = nullptr;
                float *ev = rh1_detect_events(
                    std::min(C, L - a0), r.signal_pA.data() + a0, &n_events,
                    p.window_length1, p.window_length2,
                    p.threshold1, p.threshold2, p.peak_height,
                    args.delete_pct, args.insert_pct, args.shift_pct,
                    want_pos ? &ends : nullptr);
                if (ev && n_events) {
                    for (uint32_t k = 0; k < n_events; ++k) {
                        if (args.chunk_size && !std::isfinite(ev[k])) continue;
                        evv.push_back(ev[k]);
                        if (ends) endv.push_back(ends[k] + a0);
                    }
                }
                if (ev) rh1_free(ev);
                free(ends);
            }
            if (evv.empty()) { ++n_skipped; continue; }
            write_tsv_line(fout, r.read_id, evv.data(), evv.size());
            if (want_pos) write_pos_line(fpos, r.read_id, endv.data(), endv.size());
            ++n_written;
        }
    } else {
        RH2Params p = args.r10 ? rh2_r10_defaults() : RH2Params{};
        if (args.rh2_w1)      p.window_length1     = *args.rh2_w1;
        if (args.rh2_w2)      p.window_length2     = *args.rh2_w2;
        if (args.rh2_t1)      p.threshold1         = *args.rh2_t1;
        if (args.rh2_t2)      p.threshold2         = *args.rh2_t2;
        if (args.rh2_ph)      p.peak_height        = *args.rh2_ph;
        if (args.rh2_min_seg) p.min_segment_length = *args.rh2_min_seg;
        if (args.rh2_max_seg) p.max_segment_length = *args.rh2_max_seg;

        // Cumulative normalization state — each call to rh2_detect_events
        // updates these, and subsequent reads see the running statistics.
        // Matches detect_events_rawhash2() in python-legacy/event_detector.py
        // where the state is re-initialized per-call (so, per-read here to
        // preserve parity).
        for (auto &r : reads) {
            double   mean_sum     = 0.0;
            double   std_dev_sum  = 0.0;
            uint32_t n_events_sum = 0;
            const uint32_t L = static_cast<uint32_t>(r.signal_pA.size());
            const uint32_t C = args.chunk_size ? args.chunk_size : L;
            std::vector<float> evv; std::vector<uint32_t> endv;
            for (uint32_t a0 = 0; a0 < L; a0 += C) {
                uint32_t n_events = 0;
                uint32_t *ends    = nullptr;
                float *ev = rh2_detect_events(
                    std::min(C, L - a0), r.signal_pA.data() + a0, &n_events,
                    p.window_length1, p.window_length2,
                    p.threshold1, p.threshold2, p.peak_height,
                    p.min_segment_length, p.max_segment_length,
                    &mean_sum, &std_dev_sum, &n_events_sum,
                    args.delete_pct, args.insert_pct, args.shift_pct,
                    want_pos ? &ends : nullptr);
                if (ev && n_events) {
                    for (uint32_t k = 0; k < n_events; ++k) {
                        if (args.chunk_size && !std::isfinite(ev[k])) continue;
                        evv.push_back(ev[k]);
                        if (ends) endv.push_back(ends[k] + a0);
                    }
                }
                if (ev) rh2_free(ev);
                free(ends);
            }
            if (evv.empty()) { ++n_skipped; continue; }
            write_tsv_line(fout, r.read_id, evv.data(), evv.size());
            if (want_pos) write_pos_line(fpos, r.read_id, endv.data(), endv.size());
            ++n_written;
        }
    }

    std::cout << "Done. Wrote " << n_written << " read(s) to "
              << args.output << " (" << n_skipped << " skipped)\n";
    return 0;
}