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
TSV. Each read's DTW distance is normalized by dividing by (n + m), where n
is the length of the observed event sequence and m is the length of the
ground-truth/reference event sequence (both measured post-homopolymer-
compression when --hpc is set). This is the standard way of making DTW
distances comparable across reads of different lengths (equivalent to the
'symmetric2' step-pattern normalization used e.g. by the R dtw package),
and unlike normalizing by the actual warping path length, it doesn't
require the path itself, so it's cheap and requires no extra memory beyond
the distance computation.

Usage:
    python compute_average_dtw.py events.tsv reads.fastq model.tsv [-j N]

Metric:
  - DTW cost accumulates the *absolute* difference |a[i] - b[j]| at each
    step (no squaring, no final sqrt), via dtaidistance's compiled
    distance() with inner_dist='euclidean'.
  - The raw DTW distance is then divided by (len(observed) + len(reference))
    to give a per-read, length-normalized score.

Performance notes:
  - Requires dtaidistance (pip install dtaidistance, or
    conda install -c conda-forge dtaidistance). Uses its compiled DTW
    (distance()/use_c=True, inner_dist='euclidean') with use_pruning=True,
    which is an exact optimization (skips provably-suboptimal path
    branches, never changes the result) - important once reads run into
    the thousands of events, where it cuts runtime substantially.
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
from dtaidistance import dtw as _dtaidtw

_DTW_BACKEND = "dtaidistance (compiled, abs-diff cost, pruning enabled)"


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

_worker_hpc: bool = False

def _init_worker(model: Dict[str, float], k: int, hpc: bool) -> None:
    global _worker_model, _worker_k, _worker_hpc
    _worker_model = model
    _worker_k = k
    _worker_hpc = hpc


def _process_read(task: Tuple[str, np.ndarray, Optional[str]]):
    read_id, observed, seq = task
    if seq is None:
        return read_id, None, None, "no matching FASTQ read"
    truth = sequence_to_events(seq, _worker_model, _worker_k)
    truth = truth[~np.isnan(truth)]

    if _worker_hpc:
        observed = homopolymer_compress(observed)
        truth = homopolymer_compress(truth)

    if truth.size == 0:
        return read_id, None, None, "no valid k-mers found in model for this read"
    if observed.size == 0:
        return read_id, None, None, "empty observed event list"
    dist = _dtw_distance(observed, truth)
    # Normalize by (len(observed) + len(truth)) so distances are comparable
    # across reads of different lengths. `observed` and `truth` here reflect
    # any --hpc compression already applied above, matching what was
    # actually passed to the DTW call.
    norm_dist = dist / (observed.size + truth.size)
    # Ratio of observed (read) length to reference/expected (ground-truth)
    # length - e.g. 1.1 means the observed sequence is 1.1x longer than the
    # expected sequence. Also reflects any --hpc compression applied above.
    length_ratio = observed.size / truth.size
    return read_id, float(norm_dist), float(length_ratio), None

def homopolymer_compress(events: np.ndarray, threshold: float = 0.3) -> np.ndarray:
    if len(events) == 0:
        return events

    out = [events[0]]
    prev = events[0]

    for x in events[1:]:
        if abs(x - prev) > threshold:
            out.append(x)
            prev = x
        # otherwise skip x, and importantly do NOT update prev

    return np.asarray(out, dtype=np.float64)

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
                          "'read_id<TAB>distance<TAB>length_ratio' (one row "
                          "per successfully processed read, skipped reads "
                          "omitted); length_ratio is observed/expected "
                          "sequence length")
    ap.add_argument(
        "--hpc",
        action="store_true",
        help="Apply homopolymer compression to observed and reference event sequences before DTW."
    )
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
        max_workers=args.jobs, initializer=_init_worker, initargs=(model, k, args.hpc)
    ) as executor:
        futures = {executor.submit(_process_read, t): t[0] for t in tasks}
        for fut in as_completed(futures):
            read_id, dist, length_ratio, err = fut.result()
            if err is not None:
                skipped += 1
                print(f"[warn] skipping {read_id}: {err}", file=sys.stderr)
            else:
                distances.append(dist)
                per_read.append((read_id, dist, length_ratio))

    elapsed = time.time() - t0
    if not distances:
        print("No valid reads could be compared.", file=sys.stderr)
        sys.exit(1)

    if args.output_tsv:
        with open(args.output_tsv, "w") as f:
            for read_id, dist, length_ratio in per_read:
                f.write(f"{read_id}\t{dist:.6f}\t{length_ratio:.6f}\n")
        print(f"[info] wrote {len(per_read)} per-read distances to "
              f"{args.output_tsv}", file=sys.stderr)

    avg = sum(distances) / len(distances)
    print(f"Processed {len(distances)} reads ({skipped} skipped) in {elapsed:.2f}s")
    print(f"Average DTW distance: {avg:.6f}")


if __name__ == "__main__":
    main()