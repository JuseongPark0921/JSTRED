#!/usr/bin/env python3

import argparse
import csv
import os

import numpy as np
import uproot


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Filter hits by trigger field and export CSV with "
            "y, z, io_group."
        )
    )
    parser.add_argument(
        "input_root",
        nargs="?",
        default="/home/icarus/NeutrinoLAB/tred/tred/datas/data_rootconv.root",
        help="Input ROOT file (default: datas/data_rootconv.root).",
    )
    parser.add_argument(
        "output_csv",
        help="Output CSV path.",
    )
    parser.add_argument(
        "--tree",
        default="selected_data/hits",
        help="ROOT tree path to filter (default: selected_data/hits).",
    )
    parser.add_argument(
        "--trigger-field",
        default="tindex",
        help="Field used to identify triggered channels (default: tindex).",
    )
    parser.add_argument(
        "--trigger-value",
        type=float,
        default=0,
        help="Value of trigger field to subtract (default: 0).",
    )
    parser.add_argument(
        "--keep-triggered",
        action="store_true",
        help="Keep triggered hits instead of subtracting them.",
    )
    return parser.parse_args()


def main():
    args = parse_args()

    if not os.path.exists(args.input_root):
        raise FileNotFoundError(f"Input file not found: {args.input_root}")

    with uproot.open(args.input_root) as fin:
        hits_tree = fin[args.tree]
        hits = hits_tree.arrays(library="np")

        if args.trigger_field not in hits:
            raise KeyError(
                f"Trigger field '{args.trigger_field}' not found in {args.tree}."
            )

        trigger_mask = hits[args.trigger_field] == args.trigger_value
        keep_mask = trigger_mask if args.keep_triggered else ~trigger_mask

        filtered_hits = {k: v[keep_mask] for k, v in hits.items()}

    required_fields = ["y", "z", "io_group"]
    missing = [f for f in required_fields if f not in filtered_hits]
    if missing:
        raise KeyError(f"Missing fields for CSV output: {missing}")

    rows = np.column_stack([filtered_hits[f] for f in required_fields])
    rows = np.unique(rows, axis=0)
    with open(args.output_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(required_fields)
        writer.writerows(rows)

    n_in = len(hits[args.trigger_field])
    n_out = len(filtered_hits[args.trigger_field])
    n_removed = n_in - n_out
    print(f"Input hits: {n_in}")
    print(f"Output hits: {n_out}")
    print(f"Removed hits: {n_removed}")
    if n_in > 0:
        print(f"Removed fraction: {n_removed / n_in:.3%}")


if __name__ == "__main__":
    main()
