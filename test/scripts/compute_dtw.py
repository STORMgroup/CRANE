#!/usr/bin/env python3
"""
compute_average_dtw.py

Inputs:
  - events.tsv : one row per read -> "<read_id>\\t<v1>\\t<v2>\\t...\\t<vN>"
                 (v1..vN are observed event values, floats)
  - reads.fastq: standard 4-line-per-record FASTQ, read IDs matching the TSV
  - model.tsv  : two columns -> "<kmer>\\t<expected_value>"
                 (k is inferred from the kmer string length)

For each read, the FASTQ sequence is converted into a "ground truth" event
sequence by sliding a k-length window across it and looking up each k-mer's
expected value in the model file. The DTW distance is then computed between
that ground-truth sequence and the read's observed event sequence from the
TSV. The average DTW distance across all reads is printed.

Usage:
    python compute_average_dtw.py events.tsv reads.fastq model.tsv [-j N]

Metric:
  - DTW cost accumulates the *absolute* difference |a[i] - b[j]| at each
    step (no squaring, no final sqrt) - this matches across all three
    backends below, so switching backends never changes what a distance
    number means.

Performance notes:
  - Uses dtaidistance's compiled DTW (distance()/use_c=True, inner_dist=
    'euclidean') if installed - by far the fastest option
    (pip install dtaidistance, or conda install -c conda-forge dtaidistance).
  - Falls back to a numba-jitted DTW if numba is installed.
  - Falls back further to a pure-Python DP implementation otherwise (slow;
    only intended as a correctness fallback for small inputs).
  - Per-read DTW computations are embarrassingly parallel, so they're
    distributed across a ProcessPoolExecutor. The (potentially large) model
    dict is sent to each worker once via an initializer, not once per task.
"""

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, Iterator, Optional, Tuple

import numpy as np

# ---------------------------------------------------------------------------
# DTW backend selection - pick the fastest implementation available.
# ---------------------------------------------------------------------------
_DTW_BACKEND = None

try:
    from dtaidistance import dtw as _dtaidtw

    def _dtw_distance(a: np.ndarray, b: np.ndarray) -> float:
        # inner_dist='euclidean' => per-step cost is abs(a[i]-b[j]), summed
        # with no final sqrt. distance_fast() always uses squared euclidean
        # with a final sqrt, so we call distance() with use_c=True instead
        # to get the matching absolute-difference metric. use_pruning=True
        # is an exact optimization (skips provably-suboptimal path branches,
        # never changes the result) - important once reads run into the
        # thousands of events, where it cuts runtime substantially.
        return _dtaidtw.distance(
            a, b, inner_dist="euclidean", use_c=True, use_pruning=True
        )

    _DTW_BACKEND = "dtaidistance (compiled, abs-diff cost)"
except ImportError:
    try:
        from numba import njit

        @njit(cache=True, fastmath=True)
        def _dtw_numba(a, b):
            n, m = len(a), len(b)
            INF = 1e18
            prev = np.full(m + 1, INF)
            curr = np.full(m + 1, INF)
            prev[0] = 0.0
            for i in range(1, n + 1):
                curr[0] = INF
                ai = a[i - 1]
                for j in range(1, m + 1):
                    cost = abs(ai - b[j - 1])
                    best = prev[j]
                    if prev[j - 1] < best:
                        best = prev[j - 1]
                    if curr[j - 1] < best:
                        best = curr[j - 1]
                    curr[j] = cost + best
                prev, curr = curr, prev
            return prev[m]

        def _dtw_distance(a: np.ndarray, b: np.ndarray) -> float:
            return float(_dtw_numba(a.astype(np.float64), b.astype(np.float64)))

        _DTW_BACKEND = "numba (JIT)"
    except ImportError:

        def _dtw_distance(a: np.ndarray, b: np.ndarray) -> float:
            n, m = len(a), len(b)
            prev = [float("inf")] * (m + 1)
            prev[0] = 0.0
            for i in range(1, n + 1):
                curr = [float("inf")] * (m + 1)
                ai = a[i - 1]
                for j in range(1, m + 1):
                    cost = abs(ai - b[j - 1])
                    curr[j] = cost + min(prev[j], prev[j - 1], curr[j - 1])
                prev = curr
            return prev[m]

        _DTW_BACKEND = "pure-python (slow fallback - consider `pip install dtaidistance`)"


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------
def parse_model(path: str) -> Tuple[Dict[str, float], int]:
    """Parse a two-column kmer -> expected_value model file. Infers k."""
    model: Dict[str, float] = {}
    k: Optional[int] = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) < 2:
                continue
            kmer, val = parts[0].upper(), parts[1]
            if k is None:
                k = len(kmer)
            model[kmer] = float(val)
    if k is None:
        raise ValueError(f"Model file '{path}' contained no usable rows.")
    return model, k


def parse_fastq(path: str) -> Dict[str, str]:
    """Parse a FASTQ file into {read_id: sequence}."""
    reads: Dict[str, str] = {}
    with open(path) as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().rstrip("\n")
            f.readline()  # '+' separator line
            f.readline()  # quality line
            if not header.startswith("@"):
                continue
            read_id = header[1:].split()[0].strip()
            reads[read_id] = seq.upper()
    return reads


def parse_events_tsv(path: str) -> Iterator[Tuple[str, np.ndarray]]:
    """Yield (read_id, observed_events) for each row of the events TSV."""
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) < 2:
                continue
            read_id = parts[0]
            values = np.array(parts[1:], dtype=np.float64)
            yield read_id, values


def sequence_to_events(seq: str, model: Dict[str, float], k: int) -> np.ndarray:
    """Slide a k-length window across `seq`, mapping each k-mer to its
    expected value via `model`. K-mers absent from the model (e.g.
    containing ambiguous bases) become NaN and should be filtered by the
    caller."""
    n = len(seq)
    if n < k:
        return np.array([], dtype=np.float64)
    events = np.empty(n - k + 1, dtype=np.float64)
    for i in range(n - k + 1):
        events[i] = model.get(seq[i:i + k], np.nan)
    return events


# ---------------------------------------------------------------------------
# Worker (each process gets the model/k once via the initializer, not once
# per task, to avoid re-pickling a potentially large dict repeatedly).
# ---------------------------------------------------------------------------
_worker_model: Optional[Dict[str, float]] = None
_worker_k: Optional[int] = None


def _init_worker(model: Dict[str, float], k: int) -> None:
    global _worker_model, _worker_k
    _worker_model = model
    _worker_k = k


def _process_read(task: Tuple[str, np.ndarray, Optional[str]]):
    read_id, observed, seq = task
    if seq is None:
        return read_id, None, "no matching FASTQ read"
    truth = sequence_to_events(seq, _worker_model, _worker_k)
    truth = truth[~np.isnan(truth)]
    if truth.size == 0:
        return read_id, None, "no valid k-mers found in model for this read"
    if observed.size == 0:
        return read_id, None, "empty observed event list"
    dist = _dtw_distance(observed, truth)
    return read_id, float(dist), None


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("events_tsv", help="TSV of read_id + observed event values")
    ap.add_argument("fastq", help="FASTQ file with matching read IDs")
    ap.add_argument("model", help="Nanopore model TSV: kmer + expected value")
    ap.add_argument("-j", "--jobs", type=int, default=None,
                     help="parallel worker processes (default: all CPUs)")
    ap.add_argument("-o", "--output-tsv", default=None,
                     help="optional path to write per-read DTW distances as "
                          "'read_id<TAB>distance' (one row per successfully "
                          "processed read, skipped reads omitted)")
    args = ap.parse_args()

    print(f"[info] DTW backend: {_DTW_BACKEND}", file=sys.stderr)
    t0 = time.time()

    model, k = parse_model(args.model)
    print(f"[info] loaded model: {len(model)} {k}-mers", file=sys.stderr)

    fastq_reads = parse_fastq(args.fastq)
    print(f"[info] loaded {len(fastq_reads)} FASTQ reads", file=sys.stderr)

    tasks = [
        (read_id, observed, fastq_reads.get(read_id))
        for read_id, observed in parse_events_tsv(args.events_tsv)
    ]
    print(f"[info] {len(tasks)} reads queued for DTW", file=sys.stderr)

    distances = []
    per_read = []
    skipped = 0
    with ProcessPoolExecutor(
        max_workers=args.jobs, initializer=_init_worker, initargs=(model, k)
    ) as executor:
        futures = {executor.submit(_process_read, t): t[0] for t in tasks}
        for fut in as_completed(futures):
            read_id, dist, err = fut.result()
            if err is not None:
                skipped += 1
                print(f"[warn] skipping {read_id}: {err}", file=sys.stderr)
            else:
                distances.append(dist)
                per_read.append((read_id, dist))

    elapsed = time.time() - t0
    if not distances:
        print("No valid reads could be compared.", file=sys.stderr)
        sys.exit(1)

    if args.output_tsv:
        with open(args.output_tsv, "w") as f:
            for read_id, dist in per_read:
                f.write(f"{read_id}\t{dist:.6f}\n")
        print(f"[info] wrote {len(per_read)} per-read distances to "
              f"{args.output_tsv}", file=sys.stderr)

    avg = sum(distances) / len(distances)
    print(f"Processed {len(distances)} reads ({skipped} skipped) in {elapsed:.2f}s")
    print(f"Average DTW distance: {avg:.6f}")


if __name__ == "__main__":
    main()