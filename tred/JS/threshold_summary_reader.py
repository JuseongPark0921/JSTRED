#!/usr/bin/env python3

import argparse
import math

import h5py
import numpy as np
from scipy.spatial import KDTree


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Lookup Q from threshold_summary.hdf5 by (y, z, io_group). "
            "Uses nearest-neighbor lookup on (y_i, z_i)."
        )
    )
    parser.add_argument("y", type=float, help="y position (default unit: mm).")
    parser.add_argument("z", type=float, help="z position (default unit: mm).")
    parser.add_argument("io_group", type=int, help="io_group (1-8).")
    parser.add_argument(
        "--threshold-file",
        default="/home/icarus/NeutrinoLAB/tred/tred/JS/datas/threshold_summary.hdf5",
        help="Path to threshold_summary.hdf5.",
    )
    parser.add_argument(
        "--units",
        choices=["cm", "mm"],
        default="mm",
        help="Units for input y,z (default: mm).",
    )
    parser.add_argument(
        "--max-distance-mm",
        type=float,
        default=None,
        help="Optional max allowed distance in mm for nearest match.",
    )
    return parser.parse_args()


def main():
    args = parse_args()

    if args.io_group < 1 or args.io_group > 8:
        raise ValueError("io_group must be in [1, 8].")

    y_mm = args.y * 10.0 if args.units == "cm" else args.y
    z_mm = args.z * 10.0 if args.units == "cm" else args.z

    with h5py.File(args.threshold_file, "r") as f:
        group = f[f"io_group{args.io_group}"]
        dset = group["threshold"][:]

    points = np.stack([dset["y_i"].ravel(), dset["z_i"].ravel()], axis=-1)
    qvals = dset["Q"].ravel()

    tree = KDTree(points)
    dist, idx = tree.query([y_mm, z_mm])

    if args.max_distance_mm is not None and dist > args.max_distance_mm:
        raise ValueError(
            f"Nearest point is too far: {dist:.3f} mm > {args.max_distance_mm} mm."
        )

    q = qvals[idx]
    print(f"input y,z,io_group: {args.y} {args.z} {args.io_group}")
    print(f"nearest y_i,z_i (mm): {points[idx][0]} {points[idx][1]}")
    print(f"distance (mm): {dist:.3f}")
    if math.isfinite(q):
        print(f"Q: {q}")
    else:
        print("Q: NaN")


if __name__ == "__main__":
    main()
