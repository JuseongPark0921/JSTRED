#!/usr/bin/env python3
"""
Generate Geant4 macro(s) for low-energy electron “point” deposits on a y–z grid.

- Particle: e- at fixed kinetic energy (default 5 keV, matches typical TRED threshold scale).
- Plane: fixed drift distance from anode per io_group (default 20 cm), same convention as
  prepare_pgun_angled.get_position_at_distance_from_anode.
- Grid: spacing `--pitch-cm` (default 8 cm) along y and z, centered on each TPC center.

Output (under odir/):
  pgun_e_pointgrid_5keV.mac — run from MuonLArSim/: ./MuonLArSim <path/to/this.mac>

Geant4 closes the CSV after each /run/beamOn 1, so each point uses a unique output base name:
  run_ig{N}_pointgrid5keV_shotXXXX_nt_MuonSteps.csv

After the run, merge per io_group (required before convert_angled):
  python3 merge_pointgrid_csv.py <odir>

Then:
  python3 convert_angled.py <odir> pointgrid5keV muon_pointgrid5keV.hdf5

Usage:
  python3 prepare_pgun_pointgrid_5keV.py pointgrid_5keV
  python3 prepare_pgun_pointgrid_5keV.py pointgrid_5keV --distance-from-anode 20 --pitch-cm 8 --ny 5 --nz 5
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np

from prepare_pgun_angled import BOUNDARIES, get_position_at_distance_from_anode


def _drift_direction_unit(b) -> tuple[float, float, float]:
    """Unit vector from anode into bulk (along +x toward cathode) for this TPC box."""
    anode_x, cathode_x = float(b[0][0]), float(b[0][1])
    s = 1.0 if cathode_x > anode_x else -1.0
    return (s, 0.0, 0.0)


def _grid_1d(c0: float, pitch: float, n: int, lo: float, hi: float) -> list[float]:
    """n points centered on c0; clamp to [lo, hi]. n should be odd for symmetry."""
    if n < 1:
        return []
    half = (n - 1) // 2
    vals = [c0 + (i - half) * pitch for i in range(n)]
    tol = 1e-3
    return [float(min(max(v, lo + tol), hi - tol)) for v in vals]


def build_macro(
    odir_rel: str,
    distance_cm: float,
    energy_kev: float,
    pitch_cm: float,
    ny: int,
    nz: int,
) -> str:
    base_x = get_position_at_distance_from_anode(BOUNDARIES, distance_cm)
    lines = ["/run/initialize", ""]

    for ig in range(8):
        b = BOUNDARIES[ig]
        x = float(base_x[ig][0])
        y0 = float((b[1][0] + b[1][1]) / 2.0)
        z0 = float((b[2][0] + b[2][1]) / 2.0)
        y_lo, y_hi = float(b[1][0]), float(b[1][1])
        z_lo, z_hi = float(b[2][0]), float(b[2][1])

        ys = _grid_1d(y0, pitch_cm, ny, y_lo, y_hi)
        zs = _grid_1d(z0, pitch_cm, nz, z_lo, z_hi)
        if not ys or not zs:
            raise ValueError(f"io_group {ig+1}: empty y/z grid (check ny/nz and pitch)")

        dx, dy, dz = _drift_direction_unit(b)

        lines.append(f"# io_group {ig + 1}: {len(ys)} x {len(zs)} points at x={x:.6f} cm")

        n_events = 0
        shot_idx = 0
        for y in ys:
            for z in zs:
                tag = f"run_ig{ig + 1}_pointgrid5keV_shot{shot_idx:04d}"
                out_base = os.path.join(odir_rel, tag).replace("\\", "/")
                lines.append(f"/analysis/setFileName {out_base}")
                lines.append("/gun/particle e-")
                lines.append(f"/gun/energy {energy_kev} keV")
                lines.append(f"/gun/position {x:.6f} {y:.6f} {z:.6f} cm")
                lines.append(f"/gun/direction {dx} {dy} {dz}")
                lines.append("/run/beamOn 1")
                n_events += 1
                shot_idx += 1
                lines.append("")

        if n_events != len(ys) * len(zs):
            raise RuntimeError("internal grid count mismatch")

    return "\n".join(lines).rstrip() + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description="Write pgun_e_pointgrid_5keV.mac for MuonLArSim.")
    ap.add_argument(
        "odir",
        help="Output directory (created). Use a path relative to MuonLArSim when running G4.",
    )
    ap.add_argument("--distance-from-anode", type=float, default=20.0, help="cm (default 20)")
    ap.add_argument("--pitch-cm", type=float, default=8.0, help="y and z grid step (default 8)")
    ap.add_argument("--energy-kev", type=float, default=5.0, help="electron kinetic energy (default 5)")
    ap.add_argument("--ny", type=int, default=5, help="number of points along y (default 5)")
    ap.add_argument("--nz", type=int, default=5, help="number of points along z (default 5)")
    args = ap.parse_args()

    odir = args.odir
    os.makedirs(odir, exist_ok=True)

    odir_rel = os.path.normpath(odir)
    if odir_rel.startswith(os.sep) and os.path.commonpath([os.getcwd(), odir_rel]) == os.getcwd():
        try:
            odir_rel = os.path.relpath(odir_rel, os.getcwd())
        except ValueError:
            pass

    text = build_macro(
        odir_rel,
        distance_cm=args.distance_from_anode,
        energy_kev=args.energy_kev,
        pitch_cm=args.pitch_cm,
        ny=args.ny,
        nz=args.nz,
    )
    mac_path = os.path.join(odir, "pgun_e_pointgrid_5keV.mac")
    with open(mac_path, "w", encoding="utf-8") as f:
        f.write(text)

    n_per_tpc = args.ny * args.nz
    print(f"Wrote {mac_path}")
    print(f"  energy={args.energy_kev} keV, pitch={args.pitch_cm} cm, plane at {args.distance_from_anode} cm from anode")
    print(f"  grid {args.ny} x {args.nz} = {n_per_tpc} primaries per io_group, 8 io_groups")
    print(f"  Run:  cd <MuonLArSim> && ./MuonLArSim {os.path.join(odir_rel, 'pgun_e_pointgrid_5keV.mac')}")
    print(f"  Merge: python3 merge_pointgrid_csv.py {odir_rel}")
    print(f"  HDF5:  python3 convert_angled.py {odir_rel} pointgrid5keV muon_pointgrid5keV.hdf5")
    return 0


if __name__ == "__main__":
    sys.exit(main())
