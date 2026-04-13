#!/usr/bin/env python3
"""
Convert angled muon pgun CSV outputs to a single HDF5 file.
Handles run_ig{N}_{angle}deg_mu_*_nt_MuonSteps.csv pattern.

Usage:
  python convert_angled.py angled_output "60deg" muon_60deg_center.hdf5
  python convert_angled.py angled_output "90deg" muon_90deg_center.hdf5
"""

import pandas as pd
import numpy as np
import h5py
import argparse
import os
import glob
import re

# Import convert logic from convert_pgun
from convert_pgun import convert_csv_to_hdf5


def find_angled_csvs(indir: str, pattern: str) -> list[tuple[str, int]]:
    """Find CSV files matching pattern, extract io_group number. Returns [(path, io_group), ...]."""
    full_pattern = os.path.join(indir, "run_ig*_nt_MuonSteps.csv")
    files = glob.glob(full_pattern)
    # Filter by pattern (e.g. 60deg, 90deg)
    if pattern and pattern.strip():
        files = [f for f in files if pattern.strip() in os.path.basename(f)]
    out = []
    pat = re.compile(r"run_ig(\d+)_")
    for f in files:
        m = pat.search(os.path.basename(f))
        if m:
            out.append((f, int(m.group(1))))
    out.sort(key=lambda x: x[1])
    return out


def main():
    parser = argparse.ArgumentParser(
        description="Convert angled muon pgun CSVs to a single HDF5."
    )
    parser.add_argument("indir", help="Directory containing run_ig*_*deg*_nt_MuonSteps.csv")
    parser.add_argument(
        "pattern",
        help='Substring to match in filename, e.g. "60deg" or "90deg"',
    )
    parser.add_argument("h5out", help="Output HDF5 path")
    parser.add_argument(
        "--eventid_stride",
        type=int,
        default=100,
        help="event_id_new = io_group * stride + g4_event_id. Default 100.",
    )
    parser.add_argument(
        "--xoffset",
        type=float,
        default=None,
        help="cm: shift x along drift before HDF5 (lifetime study; same as convert.py).",
    )
    args = parser.parse_args()

    pairs = find_angled_csvs(args.indir, args.pattern)
    if not pairs:
        full = os.path.join(args.indir, f"run_ig*{args.pattern}*_nt_MuonSteps.csv")
        raise FileNotFoundError(f"No files matching {full}")

    data_list = []
    for path, io_group in pairs:
        print("Processing:", path, "io_group", io_group)
        ds = convert_csv_to_hdf5(path, xoffset=args.xoffset)
        if ds is None or len(ds) == 0:
            print("  Skipping empty file")
            continue
        mult = args.eventid_stride
        ds = ds.copy()
        ds["event_id"] = io_group * mult + ds["event_id"]
        data_list.append(ds)

    if not data_list:
        raise ValueError("No data to write")

    data = np.concatenate(data_list, axis=0)
    os.makedirs(os.path.dirname(args.h5out) or ".", exist_ok=True)
    with h5py.File(args.h5out, "w") as f:
        f.create_dataset("segments", data=data)
    print("Wrote", args.h5out)


if __name__ == "__main__":
    main()
