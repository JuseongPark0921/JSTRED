#!/usr/bin/env python3
"""
draw_totQ_totN.C-style plots using xoffset ROOT files (output/xoffset/datas/).

Mirrors the ROOT macro: same binning, normalize by hit count or sum(distance),
output names comp_totQ.png, comp_totN.png, … under output/xoffset/yousenanalysis/.

Series: xoffset 0 / 3 / 5 / 7 cm (hits), replacing the macro’s 2x2 vs tred pair.
Optional effq overlays (totQ > 3, 5, 7) from the xoff=0 cm effq file — only when
both --norm-length and --effq-overlays (same as C useqeff && uselength).

By default io_group is **not** corrected (matches plain ROOT Draw). Use
--apply-io-correct for analyze_events-style mapping.
"""
from __future__ import annotations

import argparse
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import uproot

_ANALYSIS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ANALYSIS not in sys.path:
    sys.path.insert(0, _ANALYSIS)

from analyze_events import load_root_hits, _filter_tindex0  # noqa: E402
from plot_xoffset_hit_totQ_compare import (  # noqa: E402
    TARGET_XOFF_CM,
    _cm_in_targets,
    find_pairs,
)

SCRIPT_DIR = _ANALYSIS
DATADIR = os.path.join(SCRIPT_DIR, "output", "xoffset", "datas")
OUTDIR = os.path.join(SCRIPT_DIR, "output", "xoffset", "yousenanalysis")

TREE_HITS = "selected_data/hits"
TREE_DIST = "selected_data/distances"


def sum_distance(path: str) -> float:
    with uproot.open(path) as f:
        d = f[TREE_DIST]["distance"].array(library="np")
    return float(np.sum(d))


def hits_tindex0(path: str, apply_io: bool) -> dict:
    data = load_root_hits(path, apply_io_group_correction=apply_io)
    return _filter_tindex0(data)


def hist1d(
    values: np.ndarray,
    n_bins: int,
    vmin: float,
    vmax: float,
) -> tuple[np.ndarray, np.ndarray]:
    edges = np.linspace(vmin, vmax, n_bins + 1)
    h, _ = np.histogram(values, bins=edges)
    return h.astype(float), edges


def normalize_hist(
    hist: np.ndarray,
    n_entries: int,
    path: str,
    uselength: bool,
) -> np.ndarray:
    h = hist.copy()
    if uselength:
        d = sum_distance(path)
        if d <= 0:
            d = 1.0
        h /= d
    else:
        if n_entries <= 0:
            n_entries = 1
        h /= n_entries
    return h


def step_mid(ax, hist: np.ndarray, edges: np.ndarray, **kwargs) -> None:
    centers = 0.5 * (edges[:-1] + edges[1:])
    ax.step(centers, hist, where="mid", **kwargs)


def collect_pairs(datadir: str) -> list[tuple[str, str, float]]:
    all_p = find_pairs(datadir)
    pairs = [(h, e, c) for h, e, c in all_p if _cm_in_targets(c)]
    pairs.sort(key=lambda x: x[2])
    return pairs


def effq_path_xoff0(pairs: list[tuple[str, str, float]]) -> str | None:
    for hp, ep, cm in pairs:
        if abs(cm) < 1e-6:
            return ep
    return pairs[0][1] if pairs else None


def draw_totQ(
    pairs: list[tuple[str, str, float]],
    apply_io: bool,
    uselength: bool,
    useqeff: bool,
    outdir: str,
) -> None:
    n_bins, vmin, vmax = 45, 0.0, 45.0
    fig, ax = plt.subplots(figsize=(8, 6))
    cmap = plt.cm.tab10(np.linspace(0, 0.85, max(len(pairs), 1)))
    max_y = 0.0

    for i, (hits_path, _, cm) in enumerate(pairs):
        d = hits_tindex0(hits_path, apply_io)
        totq = np.asarray(d.get("totQ", d.get("Q")), dtype=float)
        totq = totq[np.isfinite(totq)]
        n_e = len(totq)
        h, edges = hist1d(totq, n_bins, vmin, vmax)
        h = normalize_hist(h, n_e, hits_path, uselength)
        max_y = max(max_y, float(np.max(h)))
        step_mid(
            ax,
            h,
            edges,
            color=cmap[i % 10],
            linewidth=1.4,
            label=f"xoff {cm:g} cm (n={n_e})",
        )

    if useqeff and uselength:
        ep = effq_path_xoff0(pairs)
        if ep and os.path.isfile(ep):
            d_eff = hits_tindex0(ep, apply_io)
            totq = np.asarray(d_eff.get("totQ", d_eff.get("Q")), dtype=float)
            tix = np.asarray(d_eff["tindex"]) if "tindex" in d_eff else np.zeros(len(totq), dtype=int)
            base = (tix == 0) & np.isfinite(totq)
            styles = [(5, "tab:green", "--", 2.0), (3, "olivedrab", ":", 1.8), (7, "darkgreen", "-.", 1.6)]
            for cut, color, ls, lw in styles:
                m = base & (totq > cut)
                v = totq[m]
                n_e = len(v)
                h, edges = hist1d(v, n_bins, vmin, vmax)
                h = normalize_hist(h, n_e, ep, uselength)
                max_y = max(max_y, float(np.max(h)))
                step_mid(
                    ax,
                    h,
                    edges,
                    color=color,
                    linestyle=ls,
                    linewidth=lw,
                    label=f"effq xoff0 totQ>{cut} (n={n_e})",
                )

    ax.set_title("total Q per pixel; totQ; normalized counts")
    ax.set_xlabel("totQ (ke)")
    ax.set_ylabel("normalized counts")
    ax.set_ylim(0, 1.2 * max(max_y, 1e-12))
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    name = "comp_totQ_norm_by_l.png" if uselength else "comp_totQ.png"
    fig.savefig(os.path.join(outdir, name), dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {name}")


def draw_variable(
    pairs: list[tuple[str, str, float]],
    apply_io: bool,
    uselength: bool,
    var: str,
    title: str,
    xlabel: str,
    n_bins: int,
    vmin: float,
    vmax: float,
    out_name: str,
    outdir: str,
    extra_mask: str | None = None,
) -> None:
    fig, ax = plt.subplots(figsize=(8, 6))
    cmap = plt.cm.tab10(np.linspace(0, 0.85, max(len(pairs), 1)))
    max_y = 0.0

    for i, (hits_path, _, cm) in enumerate(pairs):
        d = hits_tindex0(hits_path, apply_io)
        v = np.asarray(d[var], dtype=float)
        tix = np.asarray(d["tindex"])
        m = tix == 0
        if extra_mask == "totQ30":
            m = m & (np.asarray(d["totQ"], dtype=float) > 30)
        elif extra_mask == "totN1":
            m = m & (np.asarray(d["totN"]) == 1)
        elif extra_mask == "totN2":
            m = m & (np.asarray(d["totN"]) == 2)
        elif extra_mask == "totN3":
            m = m & (np.asarray(d["totN"]) == 3)
        v = v[m & np.isfinite(v)]
        n_e = len(v)
        h, edges = hist1d(v, n_bins, vmin, vmax)
        h = normalize_hist(h, n_e, hits_path, uselength)
        max_y = max(max_y, float(np.max(h)))
        step_mid(
            ax,
            h,
            edges,
            color=cmap[i % 10],
            linewidth=1.4,
            label=f"xoff {cm:g} cm (n={n_e})",
        )

    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("normalized counts")
    ax.set_ylim(0, 1.2 * max(max_y, 1e-12))
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    suffix = "_norm_by_l.png" if uselength else ".png"
    fig.savefig(os.path.join(outdir, out_name + suffix), dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {out_name}{suffix}")


def draw_dx(pairs: list[tuple[str, str, float]], apply_io: bool, outdir: str) -> None:
    # C draw_dx: selection "" (no tindex cut on dx)
    n_bins, vmin, vmax = 100, -2.0, 3.0
    fig, ax = plt.subplots(figsize=(8, 6))
    cmap = plt.cm.tab10(np.linspace(0, 0.85, max(len(pairs), 1)))
    max_y = 0.0
    for i, (hits_path, _, cm) in enumerate(pairs):
        d = load_root_hits(hits_path, apply_io_group_correction=apply_io)
        dx = np.asarray(d["dx"], dtype=float)
        dx = dx[np.isfinite(dx)]
        n_e = len(dx)
        h, edges = hist1d(dx, n_bins, vmin, vmax)
        if n_e <= 0:
            continue
        h = h.astype(float) / n_e
        max_y = max(max_y, float(np.max(h)))
        step_mid(
            ax,
            h,
            edges,
            color=cmap[i % 10],
            linewidth=1.4,
            label=f"xoff {cm:g} cm (n={n_e})",
        )
    ax.set_title("dx; normalized counts")
    ax.set_xlabel("dx")
    ax.set_ylabel("normalized counts")
    ax.set_ylim(0, 1.2 * max(max_y, 1e-12))
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "comp_dx.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("  Saved comp_dx.png")


def main() -> int:
    p = argparse.ArgumentParser(description="draw_totQ_totN.C-style plots for xoffset data")
    p.add_argument(
        "--norm-length",
        action="store_true",
        help="Scale by sum(distance) like C uselength=True",
    )
    p.add_argument(
        "--effq-overlays",
        action="store_true",
        help="On comp_totQ: add effq totQ>3,5,7 from xoff=0 (requires --norm-length)",
    )
    p.add_argument(
        "--apply-io-correct",
        action="store_true",
        help="Use analyze_events io_group correction (C macro does not)",
    )
    p.add_argument(
        "--datadir",
        default=DATADIR,
        help="Directory with *_muon_TREDsim_hits.root",
    )
    p.add_argument(
        "--outdir",
        default=OUTDIR,
        help="Output directory for PNGs",
    )
    args = p.parse_args()

    if not os.path.isdir(args.datadir):
        print(f"No datadir: {args.datadir}")
        return 1

    pairs = collect_pairs(args.datadir)
    if not pairs:
        print(f"No xoffset pairs for TARGET_XOFF_CM={TARGET_XOFF_CM} in {args.datadir}")
        return 1

    apply_io = args.apply_io_correct
    uselength = args.norm_length
    useqeff = args.effq_overlays and uselength

    os.makedirs(args.outdir, exist_ok=True)
    print(f"Pairs ({len(pairs)}): " + ", ".join(f"{c:g} cm" for _, _, c in pairs))
    print(f"  apply_io_correct={apply_io}  norm_length={uselength}  effq_overlays={useqeff}")
    print(f"Output: {args.outdir}")

    draw_totQ(pairs, apply_io, uselength, useqeff, args.outdir)

    draw_variable(
        pairs,
        apply_io,
        uselength,
        "totN",
        "total N per pixel; totN; normalized counts",
        "totN",
        5,
        -0.5,
        4.5,
        "comp_totN",
        args.outdir,
        None,
    )
    draw_variable(
        pairs,
        apply_io,
        uselength,
        "totN",
        "total N per pixel, totQ>30; totN; normalized counts",
        "totN",
        5,
        -0.5,
        4.5,
        "comp_totNtotQ30",
        args.outdir,
        "totQ30",
    )
    for name, em in [("comp_totQ_totN1", "totN1"), ("comp_totQ_totN2", "totN2"), ("comp_totQ_totN3", "totN3")]:
        draw_variable(
            pairs,
            apply_io,
            uselength,
            "totQ",
            f"total Q per pixel, totN=={name[-1]}; totQ; normalized counts",
            "totQ (ke)",
            45,
            0.0,
            45.0,
            name,
            args.outdir,
            em,
        )
    draw_variable(
        pairs,
        apply_io,
        uselength,
        "thres",
        "frequency of thresholds at each triggered channel; thres; normalized counts",
        "thres",
        45,
        0.0,
        45.0,
        "comp_thres",
        args.outdir,
        None,
    )
    draw_dx(pairs, apply_io, args.outdir)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
