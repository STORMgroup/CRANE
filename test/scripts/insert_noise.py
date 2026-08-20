#!/usr/bin/env python3
"""
add_noise.py

Reads an event TSV file (one read per line: read_id\tval1\tval2\t...) and
writes two output files: one with Gaussian (white) noise added to every
read, and one with pink (1/f) noise added to every read. Noise is scaled
to `level` times each read's own standard deviation.

Usage:
    python add_noise.py path/to/X.tsv --level 0.1

Outputs:
    path/to/X_gaussian_<level>.tsv
    path/to/X_pink_<level>.tsv
"""

import argparse
import csv
from pathlib import Path

import numpy as np


def pink_noise(n, rng):
    """Unit-variance 1/f noise via spectral shaping of white noise."""
    if n < 2:
        return np.zeros(n)
    white = rng.normal(size=n)
    spectrum = np.fft.rfft(white)
    freqs = np.fft.rfftfreq(n)
    scale = np.ones_like(freqs)
    scale[1:] = 1.0 / np.sqrt(freqs[1:])
    scale[0] = 0.0  # drop DC: a constant offset is removed by z-normalisation
    shaped = np.fft.irfft(spectrum * scale, n=n)
    sd = shaped.std()
    return shaped / sd if sd > 0 else shaped


def add_noise(signal, kind, level, rng):
    """Add noise scaled to `level` times the signal's own standard deviation."""
    if kind == "none" or level <= 0:
        return signal.astype(np.float64)
    sig = signal.astype(np.float64)
    sd = sig.std()
    if sd <= 0:
        return sig
    if kind == "gaussian":
        noise = rng.normal(size=len(sig))
    elif kind == "pink":
        noise = pink_noise(len(sig), rng)
    else:
        raise ValueError(f"unknown noise kind: {kind}")
    return sig + noise * (level * sd)


def read_events_tsv(path):
    """Yield (read_id, np.ndarray of floats) for each line of the TSV."""
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if not row:
                continue
            read_id = row[0]
            values = np.array([float(v) for v in row[1:]], dtype=np.float64)
            yield read_id, values


def write_events_tsv(path, records):
    """Write (read_id, np.ndarray) records back out as TSV."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        for read_id, values in records:
            writer.writerow([read_id, *[f"{v:.6f}" for v in values]])


def format_level(level):
    """Format the noise level for use in a filename, trimming trailing zeros."""
    s = f"{level:.6f}".rstrip("0").rstrip(".")
    return s if s else "0"


def main():
    parser = argparse.ArgumentParser(
        description="Add Gaussian and pink (1/f) noise to a nanopore event TSV file."
    )
    parser.add_argument("input_tsv", type=Path, help="Path to the input event TSV file")
    parser.add_argument(
        "--level",
        "-l",
        type=float,
        default=0.1,
        help="Noise level, as a multiple of each read's own standard deviation (default: 0.1)",
    )
    args = parser.parse_args()

    input_path = args.input_tsv
    if not input_path.is_file():
        parser.error(f"input file not found: {input_path}")

    level_str = format_level(args.level)
    stem = input_path.stem  # X, from X.tsv
    parent = input_path.parent
    gaussian_out = parent / f"{stem}_gaussian_{level_str}.tsv"
    pink_out = parent / f"{stem}_pink_{level_str}.tsv"

    # Fresh, unseeded RNG each run.
    rng = np.random.default_rng()

    gaussian_records = []
    pink_records = []

    for read_id, values in read_events_tsv(input_path):
        gaussian_records.append(
            (read_id, add_noise(values, "gaussian", args.level, rng))
        )
        pink_records.append(
            (read_id, add_noise(values, "pink", args.level, rng))
        )

    write_events_tsv(gaussian_out, gaussian_records)
    write_events_tsv(pink_out, pink_records)

    print(f"Wrote: {gaussian_out}")
    print(f"Wrote: {pink_out}")


if __name__ == "__main__":
    main()