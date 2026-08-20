#!/usr/bin/env python3
"""
compare_dtw_variants.py

Joins two per-read DTW distance TSVs (as produced by
`compute_average_dtw.py --output-tsv`) on read_id and reports:
  - average distance for each variant (over the joined/shared read set)
  - average length ratio for each variant (over the joined/shared read set)
  - the count of reads present in both files
  - percent of reads where corrected < uncorrected ("improved")
  - percent increased, percent unchanged (exact tie)
  - counts of reads present in only one file (reported, not silently dropped)

Usage:
    python compare_dtw_variants.py corrected.tsv uncorrected.tsv
"""

import argparse
import sys
from typing import Dict, Tuple


def load_tsv(path: str) -> Dict[str, Tuple[float, float]]:
    """Parse a per-read DTW TSV: read_id<TAB>distance<TAB>length_ratio.
    Returns {read_id: (distance, length_ratio)}."""
    out: Dict[str, Tuple[float, float]] = {}
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            out[parts[0]] = (float(parts[1]), float(parts[2]))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("corrected_tsv")
    ap.add_argument("uncorrected_tsv")
    args = ap.parse_args()

    corrected = load_tsv(args.corrected_tsv)
    uncorrected = load_tsv(args.uncorrected_tsv)

    shared_ids = sorted(set(corrected) & set(uncorrected))
    only_corrected = set(corrected) - set(uncorrected)
    only_uncorrected = set(uncorrected) - set(corrected)

    if not shared_ids:
        print("No shared read IDs between the two files - nothing to compare.")
        sys.exit(1)

    n_improved = 0
    n_worse = 0
    n_unchanged = 0
    corrected_sum = 0.0
    uncorrected_sum = 0.0
    corrected_ratio_sum = 0.0
    uncorrected_ratio_sum = 0.0

    for rid in shared_ids:
        c, c_ratio = corrected[rid]
        u, u_ratio = uncorrected[rid]
        corrected_sum += c
        uncorrected_sum += u
        corrected_ratio_sum += c_ratio
        uncorrected_ratio_sum += u_ratio
        if c < u:
            n_improved += 1
        elif c > u:
            n_worse += 1
        else:
            n_unchanged += 1

    n = len(shared_ids)
    print(f"Reads compared (present in both): {n}")
    if only_corrected:
        print(f"Reads only in corrected file (excluded): {len(only_corrected)}")
    if only_uncorrected:
        print(f"Reads only in uncorrected file (excluded): {len(only_uncorrected)}")
    print(f"Average corrected DTW distance:   {corrected_sum / n:.6f}")
    print(f"Average uncorrected DTW distance: {uncorrected_sum / n:.6f}")
    print(f"Average corrected length ratio:   {corrected_ratio_sum / n:.6f}")
    print(f"Average uncorrected length ratio: {uncorrected_ratio_sum / n:.6f}")
    print(f"Reads improved (corrected < uncorrected): {n_improved} ({100 * n_improved / n:.2f}%)")
    print(f"Reads worse   (corrected > uncorrected): {n_worse} ({100 * n_worse / n:.2f}%)")
    print(f"Reads unchanged (exact tie):              {n_unchanged} ({100 * n_unchanged / n:.2f}%)")


if __name__ == "__main__":
    main()