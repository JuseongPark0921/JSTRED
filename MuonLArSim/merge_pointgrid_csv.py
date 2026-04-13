#!/usr/bin/env python3
"""
Merge per-shot Geant4 CSVs from prepare_pgun_pointgrid_5keV.py into one file per io_group.

Geant4's CSV writer closes the output file after each /run/beamOn 1, so each point must use a
unique /analysis/setFileName (run_igN_pointgrid5keV_shotXXXX). This script concatenates those
rows into run_igN_pointgrid5keV_nt_MuonSteps.csv and removes the shot files (unless --keep-shots).

Usage (from MuonLArSim/):
  python3 merge_pointgrid_csv.py pointgrid_5keV_run
"""

from __future__ import annotations

import argparse
import glob
import os
import re
import sys

import pandas as pd

SHOT_PAT = re.compile(
    r"run_ig(\d+)_pointgrid5keV_shot(\d+)_nt_MuonSteps\.csv$",
    re.IGNORECASE,
)


def merge_one_io_group(indir: str, ig: int, dry_run: bool, keep_shots: bool) -> int:
    pat = os.path.join(indir, f"run_ig{ig}_pointgrid5keV_shot*_nt_MuonSteps.csv")
    files = sorted(glob.glob(pat))
    if not files:
        return 0

    def shot_key(path: str) -> int:
        m = SHOT_PAT.search(os.path.basename(path))
        return int(m.group(2)) if m else 0

    files.sort(key=shot_key)

    names = [
        "EventID",
        "TrackID",
        "StepID",
        "x_start(cm)",
        "y_start(cm)",
        "z_start(cm)",
        "t0_start(us)",
        "x_end(cm)",
        "y_end(cm)",
        "z_end(cm)",
        "t0_end(us)",
        "Edep(MeV)",
        "KineticE(MeV)",
        "StepLength(cm)",
        "PDG_ID",
        "ParentID",
        "ProcessName",
    ]

    dfs = []
    for shot_idx, fp in enumerate(files):
        df = pd.read_csv(fp, comment="#", header=None)
        if df.shape[1] != len(names):
            raise ValueError(f"Bad column count in {fp}: {df.shape[1]}")
        df.columns = names
        # One primary per shot file; G4 uses EventID 0 for that run — renumber for merged file
        df["EventID"] = shot_idx
        dfs.append(df)

    merged = pd.concat(dfs, ignore_index=True)

    out = os.path.join(indir, f"run_ig{ig}_pointgrid5keV_nt_MuonSteps.csv")
    if dry_run:
        print(f"Would write {out} ({len(merged)} rows) from {len(files)} shots")
        return len(merged)

    # No header: convert_pgun expects raw G4-style rows or numeric first row
    merged.to_csv(out, index=False, header=False)
    print(f"Wrote {out} ({len(merged)} rows) from {len(files)} shots")

    if not keep_shots:
        for fp in files:
            os.remove(fp)
    return len(merged)


def main() -> int:
    ap = argparse.ArgumentParser(description="Merge pointgrid shot CSVs per io_group.")
    ap.add_argument("indir", help="Directory containing run_ig*_pointgrid5keV_shot*_nt_MuonSteps.csv")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--keep-shots", action="store_true", help="Do not delete shot CSVs after merge")
    args = ap.parse_args()

    indir = args.indir
    if not os.path.isdir(indir):
        print(f"Not a directory: {indir}", file=sys.stderr)
        return 1

    total = 0
    for ig in range(1, 9):
        total += merge_one_io_group(indir, ig, args.dry_run, args.keep_shots)
    if total == 0:
        print("No shot files found matching run_ig*_pointgrid5keV_shot*_nt_MuonSteps.csv", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
