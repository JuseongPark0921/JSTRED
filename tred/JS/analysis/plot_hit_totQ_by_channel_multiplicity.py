#!/usr/bin/env python3
"""
Per-pixel multiplicity (number of drift-time samples per channel) vs charge.

Channel = same convention as analyze_events: (event_id, io_group, y, z) with
rounded y,z. Each ROOT row is one hit in time (tindex); multiplicity = row count
per pixel.

For multiplicity 1, 2, 3 only:
  - **totQ per channel**: one value per pixel (totQ is identical across tindex for a pixel).
  - **Q per hit**: one entry per row (per time bin).

Expect three histograms / overlays to compare peak positions.

Usage (from JS/analysis):
  uv run python plot_hit_totQ_by_channel_multiplicity.py \\
    output/xoffset/datas/center_zdeg_xoff0p0_muon_TREDsim_hits.root

  uv run python plot_hit_totQ_by_channel_multiplicity.py path/to/hits.root -o output/xoffset
"""
from __future__ import annotations

import argparse
import os

import numpy as np
import matplotlib.pyplot as plt
import uproot

from analyze_events import _pixel_key

TREE = "selected_data/hits"


def analyze_hits(hits_data: dict) -> tuple[dict[int, list[float]], dict[int, list[float]]]:
    """
    Returns (totQ_by_mult, Q_by_mult) where keys are multiplicity 1,2,3 and values are lists.
    """
    eid = np.asarray(hits_data["event_id"])
    ig = np.asarray(hits_data["io_group"])
    y = np.asarray(hits_data["y"], dtype=float)
    z = np.asarray(hits_data["z"], dtype=float)
    Q = np.asarray(hits_data.get("Q", np.zeros(len(eid))), dtype=float)
    totQ = np.asarray(hits_data.get("totQ", Q), dtype=float)

    keys = _pixel_key(eid, ig, y, z)
    n = len(keys)
    from collections import defaultdict

    rows_per_pixel: dict[tuple, list[int]] = defaultdict(list)
    for i in range(n):
        rows_per_pixel[keys[i]].append(i)

    totQ_by_mult: dict[int, list[float]] = {1: [], 2: [], 3: []}
    Q_by_mult: dict[int, list[float]] = {1: [], 2: [], 3: []}

    for pix, idxs in rows_per_pixel.items():
        m = len(idxs)
        if m not in (1, 2, 3):
            continue
        # one totQ per channel (same for all rows)
        tq = float(totQ[idxs[0]])
        totQ_by_mult[m].append(tq)
        for j in idxs:
            Q_by_mult[m].append(float(Q[j]))

    return totQ_by_mult, Q_by_mult


def plot_overlay(
    totQ_by_mult: dict[int, list[float]],
    Q_by_mult: dict[int, list[float]],
    outpath: str,
    title_suffix: str,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    colors = {1: "tab:blue", 2: "tab:orange", 3: "tab:green"}
    labels = {1: "N=1 sample/pixel", 2: "N=2 samples/pixel", 3: "N=3 samples/pixel"}

    bins_tq = np.linspace(0, 50, 101)
    bins_q = np.linspace(0, 30, 91)

    ax = axes[0]
    for k in (1, 2, 3):
        arr = np.asarray(totQ_by_mult[k], dtype=float)
        arr = arr[np.isfinite(arr)]
        if len(arr) == 0:
            continue
        ax.hist(
            arr,
            bins=bins_tq,
            histtype="step",
            linewidth=1.6,
            color=colors[k],
            label=f"{labels[k]} (n_pix={len(arr)})",
            density=False,
        )
    ax.set_xlabel("totQ per channel (ke)")
    ax.set_ylabel("Pixels")
    ax.set_title(f"totQ per channel — {title_suffix}")
    ax.legend(fontsize=8)
    ax.set_xlim(0, 50)
    ax.grid(True, alpha=0.3)

    ax = axes[1]
    for k in (1, 2, 3):
        arr = np.asarray(Q_by_mult[k], dtype=float)
        arr = arr[np.isfinite(arr)]
        if len(arr) == 0:
            continue
        ax.hist(
            arr,
            bins=bins_q,
            histtype="step",
            linewidth=1.6,
            color=colors[k],
            label=f"{labels[k]} (n_hits={len(arr)})",
            density=False,
        )
    ax.set_xlabel("Q per hit (ke)")
    ax.set_ylabel("Hits")
    ax.set_title(f"Q per hit — {title_suffix}")
    ax.legend(fontsize=8)
    ax.set_xlim(0, 30)
    ax.grid(True, alpha=0.3)

    fig.suptitle(
        "Hits grouped by # of time samples per (event, TPC, y, z) pixel",
        fontsize=11,
        y=1.02,
    )
    fig.tight_layout()
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def plot_totq_separate_panels(
    totQ_by_mult: dict[int, list[float]],
    outpath: str,
    title_suffix: str,
) -> None:
    """Three subplots: totQ per channel for N=1, N=2, N=3 only (same x bins)."""
    colors = {1: "tab:blue", 2: "tab:orange", 3: "tab:green"}
    bins_tq = np.linspace(0, 50, 101)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), sharey=True)
    for ax, k in zip(axes, (1, 2, 3)):
        arr = np.asarray(totQ_by_mult[k], dtype=float)
        arr = arr[np.isfinite(arr)]
        if len(arr) == 0:
            ax.text(0.5, 0.5, "no pixels", ha="center", va="center", transform=ax.transAxes)
        else:
            ax.hist(
                arr,
                bins=bins_tq,
                color=colors[k],
                edgecolor=colors[k],
                alpha=0.55,
                linewidth=0.8,
                label=f"n_pix={len(arr)}",
            )
        ax.set_xlabel("totQ per channel (ke)")
        ax.set_xlim(0, 50)
        ax.set_title(f"N = {k} sample(s) / pixel")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8, loc="upper right")
    axes[0].set_ylabel("Pixels")
    fig.suptitle(
        f"totQ per channel by multiplicity — {title_suffix}",
        fontsize=11,
        y=1.05,
    )
    fig.tight_layout()
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def main() -> int:
    p = argparse.ArgumentParser(description="totQ and Q by per-pixel multiplicity (1,2,3)")
    p.add_argument("hits_root", help="Path to *_hits.root")
    p.add_argument(
        "-o",
        "--outdir",
        default="",
        help="Output directory (default: same dir as ROOT)",
    )
    p.add_argument(
        "--no-io-correct",
        action="store_true",
        help="Disable analyze_events correct_io_group (use raw io_group 0..7)",
    )
    p.add_argument(
        "--io-group",
        type=int,
        default=None,
        help="If set, keep only this raw io_group (0..7)",
    )
    args = p.parse_args()

    path = args.hits_root
    if not os.path.isfile(path):
        print(f"Not found: {path}")
        return 1

    with uproot.open(path) as f:
        tree = f[TREE]
        hits_data = tree.arrays(library="np")
    if "io_group" not in hits_data:
        print("No io_group in tree")
        return 1

    apply_corr = not args.no_io_correct
    if apply_corr:
        from analyze_events import correct_io_group

        hits_data["io_group"] = correct_io_group(hits_data["io_group"])
    if args.io_group is not None:
        m = hits_data["io_group"] == args.io_group
        hits_data = {k: v[m] if hasattr(v, "__len__") and len(v) == len(m) else v for k, v in hits_data.items()}

    totQ_by_mult, Q_by_mult = analyze_hits(hits_data)
    for k in (1, 2, 3):
        print(f"  multiplicity {k}: n_pixels={len(totQ_by_mult[k])}, n_hits={len(Q_by_mult[k])}")

    outdir = args.outdir or os.path.dirname(os.path.abspath(path))
    os.makedirs(outdir, exist_ok=True)
    base = os.path.splitext(os.path.basename(path))[0]
    suf = f"_io{args.io_group}" if args.io_group is not None else ""
    outpath = os.path.join(outdir, f"{base}_totQ_Q_by_mult123{suf}.png")
    title_suffix = os.path.basename(path)
    if args.io_group is not None:
        title_suffix += f" io_group={args.io_group}"
    plot_overlay(totQ_by_mult, Q_by_mult, outpath, title_suffix)
    outpath_totq = os.path.join(outdir, f"{base}_totQ_only_by_mult123{suf}.png")
    plot_totq_separate_panels(totQ_by_mult, outpath_totq, title_suffix)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
