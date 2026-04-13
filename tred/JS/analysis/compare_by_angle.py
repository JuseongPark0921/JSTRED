#!/usr/bin/env python3
"""
Compare hit totQ histograms across angles (0deg, 30deg, 60deg, 90deg).

Uses same effq selection as effq group comparison:
  - Group A: effq totQ >= 5
  - Group B: effq totQ < 5
  - All

Overlays hits-only histograms from each angle on the same plot (3 plots total).
Uses norm_area (density, area=1) for fair comparison.

Usage:
  uv run compare_by_angle.py datadir
  uv run compare_by_angle.py /path/to/angled_tests
  uv run compare_by_angle.py datadir --angles 0deg 30deg 60deg 90deg
"""

import argparse
import glob
import os
import re
import numpy as np
import matplotlib.pyplot as plt

from analyze_events import (
    load_root_hits,
    _merge_hits_effq_both,
    sum_total_length,
    EFFQ_THRESH,
)


def find_angle_pairs(datadir: str, angles: list[str] | None = None) -> list[tuple[str, str, str]]:
    """
    Find (hits_path, effq_path, angle_label) for each angle.
    If angles is None, auto-detect from *deg*_hits.root files.
    """
    hits_glob = os.path.join(datadir, "*_hits.root")
    hits_files = glob.glob(hits_glob)
    pat = re.compile(r"(\d+deg|zdeg)", re.IGNORECASE)

    found = []
    for hpath in hits_files:
        bname = os.path.basename(hpath)
        m = pat.search(bname)
        if m:
            ang = m.group(1)
            epath = hpath.replace("_hits.root", "_effq.root")
            if not os.path.isfile(epath):
                continue
            if angles is not None and ang not in angles:
                continue
            found.append((hpath, epath, ang))

    # Sort by angle (0, 30, 60, 90, z)
    def _order(a):
        if a == "zdeg":
            return -1
        n = int(re.search(r"\d+", a).group()) if re.search(r"\d+", a) else 999
        return n

    found.sort(key=lambda x: _order(x[2]))
    return found


def main():
    parser = argparse.ArgumentParser(
        description="Compare hit totQ across angles (Group A, B, All)."
    )
    parser.add_argument("datadir", help="Directory with *deg*_hits.root and *_effq.root")
    parser.add_argument(
        "--angles",
        nargs="+",
        help="Angle labels to include (e.g. 0deg 30deg 60deg 90deg)",
    )
    parser.add_argument(
        "--no-io-group-correction",
        action="store_true",
        help="Skip io_group correction",
    )
    parser.add_argument(
        "--norm-area",
        action="store_true",
        default=True,
        help="Normalize so area=1 (default)",
    )
    parser.add_argument(
        "--no-norm-area",
        action="store_true",
        help="Use track length normalization instead",
    )
    parser.add_argument(
        "-o", "--output",
        default=None,
        help="Output directory (default: same as analyze_events output)",
    )
    args = parser.parse_args()

    pairs = find_angle_pairs(args.datadir, args.angles)
    if not pairs:
        raise FileNotFoundError(f"No hits/effq pairs found in {args.datadir}")

    norm_area = args.norm_area and not args.no_norm_area
    outdir = args.output or os.path.join(os.path.dirname(__file__), "output")
    os.makedirs(outdir, exist_ok=True)

    # Collect hit Q and totQ for Group A, B, All per angle
    data_a_Q, data_a_totQ = {}, {}
    data_b_Q, data_b_totQ = {}, {}
    data_all_Q, data_all_totQ = {}, {}

    for hits_path, effq_path, angle_label in pairs:
        hits_data = load_root_hits(hits_path, apply_io_group_correction=not args.no_io_group_correction)
        effq_data = load_root_hits(effq_path, apply_io_group_correction=not args.no_io_group_correction)
        hit_Q, hit_totQ, effq_totQ, _ = _merge_hits_effq_both(hits_data, effq_data)
        if len(hit_Q) == 0:
            print(f"  {angle_label}: no matched pixels, skipping")
            continue
        mask_a = effq_totQ >= EFFQ_THRESH
        mask_b = effq_totQ < EFFQ_THRESH
        data_a_Q[angle_label] = hit_Q[mask_a]
        data_a_totQ[angle_label] = hit_totQ[mask_a]
        data_b_Q[angle_label] = hit_Q[mask_b]
        data_b_totQ[angle_label] = hit_totQ[mask_b]
        data_all_Q[angle_label] = hit_Q
        data_all_totQ[angle_label] = hit_totQ
        print(f"  {angle_label}: n_A={np.sum(mask_a)}, n_B={np.sum(mask_b)}, n_all={len(hit_Q)}")

    bin_edges = np.linspace(0, 200, 81)
    edges_b = np.linspace(0, 10, 81)
    colors = plt.cm.tab10(np.linspace(0, 1, max(len(data_all_Q), 1)))
    ylabel = "Density (area=1)" if norm_area else "Counts / l (1/cm)"
    angle_to_hits = {a: h for h, e, a in pairs}

    def _plot_overlay_fixed(data_dict, title, fname, edges, hit_label):
        fig, ax = plt.subplots(figsize=(8, 5))
        for i, (angle_label, q_arr) in enumerate(data_dict.items()):
            if len(q_arr) == 0:
                continue
            c = colors[i % len(colors)]
            if norm_area:
                ax.hist(q_arr, bins=edges, histtype="step", color=c, linewidth=1.2, label=f"{angle_label} hits", density=True)
            else:
                hpath = angle_to_hits.get(angle_label)
                d = sum_total_length(hpath) if hpath else 1.0
                w = np.full(len(q_arr), 1.0 / d)
                ax.hist(q_arr, bins=edges, histtype="step", color=c, linewidth=1.2, label=f"{angle_label} hits", weights=w)
        ax.set_xlabel(f"Q (hit {hit_label})")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.legend()
        ax.grid(True, alpha=0.3)
        ax.set_xlim(edges[0], edges[-1])
        ax.set_ylim(bottom=0)
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, fname), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved {os.path.join(outdir, fname)}")

    print("Compare by angle (hits Q and totQ, x: 0-200, 80 bins; Group B: 0-10):")
    for data_a, data_b, data_all, hit_label, suffix in [
        (data_a_Q, data_b_Q, data_all_Q, "Q", "Q"),
        (data_a_totQ, data_b_totQ, data_all_totQ, "totQ", "totQ"),
    ]:
        _plot_overlay_fixed(data_a, f"Group A (effq totQ >= {EFFQ_THRESH})", f"compare_by_angle_A_{suffix}.png", bin_edges, hit_label)
        _plot_overlay_fixed(data_b, f"Group B (effq totQ < {EFFQ_THRESH})", f"compare_by_angle_B_{suffix}.png", edges_b, hit_label)
        _plot_overlay_fixed(data_all, "All", f"compare_by_angle_all_{suffix}.png", bin_edges, hit_label)


if __name__ == "__main__":
    main()
