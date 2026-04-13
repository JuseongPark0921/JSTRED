#!/usr/bin/env python3

import argparse
import csv
from collections import Counter

import matplotlib.pyplot as plt


def parse_args():
    parser = argparse.ArgumentParser(
        description="Plot io_group distribution from a CSV file."
    )
    parser.add_argument(
        "input_csv",
        help="Input CSV with io_group column.",
    )
    parser.add_argument(
        "output_png",
        help="Output PNG path.",
    )
    parser.add_argument(
        "--io-group-col",
        default="io_group",
        help="Column name for io_group (default: io_group).",
    )
    return parser.parse_args()


def main():
    args = parse_args()

    counts = Counter()
    with open(args.input_csv, "r", newline="") as f:
        reader = csv.DictReader(f)
        if args.io_group_col not in reader.fieldnames:
            raise KeyError(
                f"Missing column '{args.io_group_col}' in CSV header: {reader.fieldnames}"
            )
        for row in reader:
            value = row[args.io_group_col]
            if value is None or value == "":
                continue
            counts[int(float(value))] += 1

    if not counts:
        raise ValueError("No io_group values found in CSV.")

    io_groups = sorted(counts.keys())
    values = [counts[k] for k in io_groups]

    plt.figure(figsize=(8, 4))
    plt.bar([str(k) for k in io_groups], values)
    plt.xlabel("io_group")
    plt.ylabel("count")
    plt.title("io_group distribution")
    plt.tight_layout()
    plt.savefig(args.output_png, dpi=150)


if __name__ == "__main__":
    main()
