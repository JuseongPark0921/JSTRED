#!/usr/bin/env python3
"""
Read hits and effq ROOT files, apply io_group correction, and analyze each event.

io_group correction (applied first):
  - Odd: unchanged (1→1, 3→3, 5→5, 7→7)
  - Even: add 2 (0→2, 2→4, 4→6, 6→8, 8→10)

Usage:
  uv run analyze_events.py hits.root effq.root
  uv run analyze_events.py --datadir ../JS/datas/angled_tests -o ../JS/datas/angled_tests/output
  uv run analyze_events.py --datadir . --effq-merge   # also plot hit vs effq on matched pixels
"""

import argparse
import glob
import os
import re
import numpy as np
import matplotlib.pyplot as plt
import uproot


TREE_PATH = "selected_data/hits"


def _angle_prefix(path: str) -> str:
    """Extract angle from filename (e.g. 60deg, 90deg), or return empty string."""
    bname = os.path.basename(path)
    m = re.search(r"(\d+deg)", bname, re.IGNORECASE)
    return m.group(1) if m else ""


def _prefix_from_path(path: str) -> str:
    """
    Extract angle + threshold from filename for output naming.
    angled_tests convention: _10ke in name → 10 ke threshold, else → 5 ke.
    Returns e.g. '0deg_10ke' or '0deg'.
    """
    angle = _angle_prefix(path)
    bname = os.path.basename(path)
    if "_10ke" in bname.lower():
        return f"{angle}_10ke" if angle else "10ke"
    return angle


def _thresh_from_path(path: str) -> float:
    """
    Infer effq threshold from filename (angled_tests convention).
    _10ke → 10 ke, else → 5 ke.
    """
    bname = os.path.basename(path)
    return 10.0 if "_10ke" in bname.lower() else 5.0


def correct_io_group(io_group: np.ndarray) -> np.ndarray:
    """
    Odd io_groups: unchanged.
    Even io_groups: add 2.
    Example: 0→2, 1→1, 2→4, 3→3, 4→6, 5→5, 6→8, 7→7, 8→10
    """
    out = np.asarray(io_group, dtype=np.int32).copy()
    even_mask = (out % 2) == 0
    out[even_mask] = out[even_mask] + 2
    return out


def load_root_hits(path: str, apply_io_group_correction: bool = True) -> dict:
    """Load hits from ROOT, optionally apply io_group correction."""
    with uproot.open(path) as f:
        tree = f[TREE_PATH]
        data = tree.arrays(library="np")

    if "io_group" not in data:
        raise KeyError(f"No 'io_group' in {path}")

    if apply_io_group_correction:
        data["io_group"] = correct_io_group(data["io_group"])

    return data


def split_by_event(hits: dict) -> list[tuple[int, dict]]:
    """
    Group hits by event.
    Returns list of (event_idx, hit_dict_for_event).
    """
    event_id = hits.get("event_id")
    if event_id is None:
        # fallback: treat as single event
        return [(0, hits)]

    uq, idx = np.unique(event_id, return_index=True)
    idx = list(idx) + [len(event_id)]
    out = []
    for i, eid in enumerate(uq):
        slc = slice(idx[i], idx[i + 1])
        ev_hits = {k: v[slc] for k, v in hits.items()}
        out.append((int(eid), ev_hits))
    return out


def analyze_event(event_id: int, ev_hits: dict) -> dict:
    """
    Analyze a single event. Override or extend for custom analysis.
    Returns dict of per-event quantities.
    """
    n_hits = len(ev_hits.get("x", []))
    io_groups = np.unique(ev_hits.get("io_group", []))
    totQ = np.sum(ev_hits.get("Q", np.array(0.0)))
    return {
        "event_id": event_id,
        "n_hits": n_hits,
        "n_io_groups": len(io_groups),
        "io_groups": io_groups,
        "totQ": totQ,
    }


def _filter_tindex0(data: dict) -> dict:
    """
    Filter to tindex==0 only, matching draw_totQ_totN.C and filter_data.py semantics.
    One entry per pixel (first hit in drift-time order). Returns a copy if filtered.
    """
    if "tindex" not in data:
        return data
    tindex = np.asarray(data["tindex"])
    mask = tindex == 0
    if np.all(mask):
        return data
    out = {}
    n = len(tindex)
    for k, v in data.items():
        arr = np.asarray(v)
        if hasattr(arr, "shape") and arr.shape and len(arr) == n:
            out[k] = arr[mask]
        else:
            out[k] = v
    return out


def _extract_q_data(data: dict) -> tuple[np.ndarray, np.ndarray]:
    """Extract Q and io_group from data dict. No cuts applied (only drop NaN/Inf)."""
    q_field = "Q" if "Q" in data else "totQ"
    Q = np.asarray(data[q_field], dtype=float)
    io_group = np.asarray(data["io_group"], dtype=int)
    valid = np.isfinite(Q)
    return Q[valid], io_group[valid]


def _pixel_key(event_id: np.ndarray, io_group: np.ndarray, y: np.ndarray, z: np.ndarray, ndec: int = 4) -> np.ndarray:
    """Create hashable keys for pixel (event_id, io_group, y, z)."""
    yy = np.round(np.asarray(y, dtype=float), ndec)
    zz = np.round(np.asarray(z, dtype=float), ndec)
    return list(zip(
        np.asarray(event_id, dtype=int),
        np.asarray(io_group, dtype=int),
        yy.astype("float32"),
        zz.astype("float32"),
    ))


def plot_effq_raw(
    effq_data: dict,
    outdir: str,
    angle_prefix: str,
    bins: int = 100,
    q_max: float = 50.0,
    effq_qmin: float = 0,
    effq_filter_tindex0: bool = True,
) -> None:
    """
    Plot raw effq totQ histogram, no selection (no merge with hits).
    Check if effq=0 or low-Q peak exists.
    Uses tindex==0 only to match draw_totQ_totN.C (one entry per pixel).
    effq_filter_tindex0: if False, use all effq entries (no tindex mask).
    effq_qmin: if > 0, apply totQ > effq_qmin cut (like draw_totQ_totN.C's effq; totQ>5ke-).
    """
    if effq_filter_tindex0:
        effq_data = _filter_tindex0(effq_data)
    q_field = "totQ" if "totQ" in effq_data else "Q"
    effq_Q = np.asarray(effq_data[q_field], dtype=np.float64)
    effq_Q = effq_Q[np.isfinite(effq_Q)]
    if effq_qmin > 0:
        effq_Q = effq_Q[effq_Q > effq_qmin]
    if len(effq_Q) == 0:
        print("  [effq raw] No data, skipping.")
        return
    os.makedirs(outdir, exist_ok=True)
    edges = np.linspace(0, q_max, bins + 1)
    fig, ax = plt.subplots(figsize=(8, 5))
    label = f"effq (n={len(effq_Q)})" + (f", totQ>{effq_qmin} ke" if effq_qmin > 0 else "")
    ax.hist(effq_Q, bins=edges, histtype="step", color="tab:green", linewidth=1.2, label=label)
    ax.set_xlabel("effq totQ (ke)")
    ax.set_ylabel("Counts")
    ax.set_title(f"Raw effq, no selection" + (f" (totQ > {effq_qmin} ke)" if effq_qmin > 0 else ""))
    ax.legend()
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, q_max)
    ax.set_ylim(bottom=0)
    fig.tight_layout()
    suffix = f"_totQ{effq_qmin:.0f}" if effq_qmin > 0 else ""
    fname = f"{angle_prefix}_effq_raw{suffix}.png" if angle_prefix else f"effq_raw{suffix}.png"
    fig.savefig(os.path.join(outdir, fname), dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {os.path.join(outdir, fname)}")


def _merge_hits_effq(
    hits_data: dict, effq_data: dict, effq_filter_tindex0: bool = True
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Merge hits and effq on (event_id, io_group, y, z).
    Returns (hit_totQ, effq_totQ, io_group) for matched pixels only.

    Follows draw_totQ_totN.C and filter_data.py: uses tindex==0 only (one entry per pixel).
    effq_filter_tindex0: if False, use all effq entries (no tindex mask).
    """
    hits_data = _filter_tindex0(hits_data)
    if effq_filter_tindex0:
        effq_data = _filter_tindex0(effq_data)

    h_eid = hits_data["event_id"]
    h_ig = hits_data["io_group"]
    h_y = hits_data["y"]
    h_z = hits_data["z"]
    h_totQ = hits_data.get("totQ", hits_data.get("Q", np.zeros(len(h_eid))))

    e_eid = effq_data["event_id"]
    e_ig = effq_data["io_group"]
    e_y = effq_data["y"]
    e_z = effq_data["z"]
    e_totQ = effq_data.get("totQ", effq_data.get("Q", np.zeros(len(e_eid))))

    keys_h = {k: (q, ig) for k, (q, ig) in zip(_pixel_key(h_eid, h_ig, h_y, h_z), zip(h_totQ, h_ig))}
    keys_e = _pixel_key(e_eid, e_ig, e_y, e_z)

    hit_q = []
    effq_totq = []
    io_grp = []
    for i, ke in enumerate(keys_e):
        if ke in keys_h:
            qh, ig = keys_h[ke]
            hit_q.append(qh)
            effq_totq.append(e_totQ[i])
            io_grp.append(ig)
    return np.array(hit_q), np.array(effq_totq), np.array(io_grp)


def _merge_hits_effq_both(
    hits_data: dict, effq_data: dict, effq_filter_tindex0: bool = True
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Merge hits and effq on (event_id, io_group, y, z).
    Returns (hit_Q, hit_totQ, effq_totQ, io_group) for matched pixels only.
    hit_Q = per-pixel first-hit charge; hit_totQ = per-pixel total charge.
    """
    hits_data = _filter_tindex0(hits_data)
    if effq_filter_tindex0:
        effq_data = _filter_tindex0(effq_data)

    h_eid = hits_data["event_id"]
    h_ig = hits_data["io_group"]
    h_y = hits_data["y"]
    h_z = hits_data["z"]
    h_Q = hits_data.get("Q", np.zeros(len(h_eid)))
    h_totQ = hits_data.get("totQ", h_Q)

    e_eid = effq_data["event_id"]
    e_ig = effq_data["io_group"]
    e_y = effq_data["y"]
    e_z = effq_data["z"]
    e_totQ = effq_data.get("totQ", effq_data.get("Q", np.zeros(len(e_eid))))

    keys_h = {
        k: (q, tq, ig)
        for k, q, tq, ig in zip(_pixel_key(h_eid, h_ig, h_y, h_z), h_Q, h_totQ, h_ig)
    }
    keys_e = _pixel_key(e_eid, e_ig, e_y, e_z)

    hit_Q_list, hit_totQ_list, effq_totq_list, io_grp_list = [], [], [], []
    for i, ke in enumerate(keys_e):
        if ke in keys_h:
            q, tq, ig = keys_h[ke]
            hit_Q_list.append(q)
            hit_totQ_list.append(tq)
            effq_totq_list.append(e_totQ[i])
            io_grp_list.append(ig)
    return (
        np.array(hit_Q_list),
        np.array(hit_totQ_list),
        np.array(effq_totq_list),
        np.array(io_grp_list),
    )


EFFQ_THRESH_DEFAULT = 10.0  # ke; effq totQ >= this -> Group A
EFFQ_THRESH = EFFQ_THRESH_DEFAULT  # backward compat for compare_by_angle, groupBanalysis


def plot_effq_only_group(
    effq_data: dict,
    outdir: str,
    bins: int = 50,
    angle_prefix: str = "",
    effq_thresh: float = EFFQ_THRESH_DEFAULT,
    effq_filter_tindex0: bool = True,
) -> None:
    """
    Plot effq totQ histogram by Group A/B/All, WITHOUT pixel merge/selection.
    Uses all effq entries directly, no matching with hits.
    effq_thresh: Group A = effq totQ >= thresh, Group B = < thresh.
    """
    if effq_filter_tindex0:
        effq_data = _filter_tindex0(effq_data)
    q_field = "totQ" if "totQ" in effq_data else "Q"
    effq_Q = np.asarray(effq_data[q_field], dtype=np.float64)
    effq_Q = effq_Q[np.isfinite(effq_Q)]
    if len(effq_Q) == 0:
        print("  [effq only] No data, skipping.")
        return

    mask_a = effq_Q >= effq_thresh
    mask_b = effq_Q < effq_thresh
    n_a, n_b = np.sum(mask_a), np.sum(mask_b)

    q_min, q_max = 0.0, 100.0 if effq_thresh >= 10.0 else 50.0
    bin_edges = np.linspace(q_min, q_max, bins + 1)
    edges_b = np.linspace(0, min(30, q_max), bins + 1) if effq_thresh >= 10 else np.linspace(0, 10, bins + 1)
    os.makedirs(outdir, exist_ok=True)

    def _plot_effq_only(q_arr, title, fname_suffix, edges):
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.hist(q_arr, bins=edges, histtype="step", color="tab:orange", linewidth=1.2, label="effq")
        ax.set_xlabel("effq totQ (ke)")
        ax.set_ylabel("Counts")
        ax.set_title(title)
        ax.legend()
        ax.grid(True, alpha=0.3)
        x0, x1 = float(edges[0]), float(edges[-1])
        ax.set_xlim(x0, x1)
        ax.set_ylim(bottom=0)
        fig.tight_layout()
        fname = f"{angle_prefix}_effq_only_group_{fname_suffix}.png" if angle_prefix else f"effq_only_group_{fname_suffix}.png"
        fig.savefig(os.path.join(outdir, fname), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved {os.path.join(outdir, fname)}")

    _plot_effq_only(effq_Q[mask_a], f"Group A (effq >= {effq_thresh} ke, n={n_a})", "A", bin_edges)
    _plot_effq_only(effq_Q[mask_b], f"Group B (effq < {effq_thresh} ke, n={n_b})", "B", edges_b)
    _plot_effq_only(effq_Q, f"All (n={len(effq_Q)}), no pixel selection", "all", bin_edges)


def plot_effq_group_overlay(
    hits_data: dict,
    effq_data: dict,
    outdir: str,
    bins: int = 50,
    angle_prefix: str = "",
    effq_thresh: float = EFFQ_THRESH_DEFAULT,
    effq_filter_tindex0: bool = True,
) -> None:
    """
    Group A, B, All: overlay effq totQ (non-selected, all effq) + hit Q/totQ (selected hits, pixel merge).
    Draws both hit Q and hit totQ as separate figures.
    """
    # effq: non-selected (all effq data)
    if effq_filter_tindex0:
        effq_f = _filter_tindex0(effq_data)
    else:
        effq_f = effq_data
    q_field = "totQ" if "totQ" in effq_f else "Q"
    effq_Q = np.asarray(effq_f[q_field], dtype=np.float64)
    effq_Q = effq_Q[np.isfinite(effq_Q)]
    mask_a_effq = effq_Q >= effq_thresh
    mask_b_effq = effq_Q < effq_thresh
    n_a_effq, n_b_effq = np.sum(mask_a_effq), np.sum(mask_b_effq)

    # hits: selected (from pixel merge) - both Q and totQ
    hit_Q, hit_totQ, effq_totQ, _ = _merge_hits_effq_both(
        hits_data, effq_data, effq_filter_tindex0=effq_filter_tindex0
    )
    if len(hit_Q) == 0:
        print("  [effq overlay] No matched pixels, skipping.")
        return
    mask_a_hit = effq_totQ >= effq_thresh
    mask_b_hit = effq_totQ < effq_thresh
    n_a_hit, n_b_hit = np.sum(mask_a_hit), np.sum(mask_b_hit)

    q_min, q_max = 0.0, 100.0 if effq_thresh >= 10.0 else 50.0
    bin_edges = np.linspace(q_min, q_max, bins + 1)
    edges_b = np.linspace(0, min(30, q_max), bins + 1) if effq_thresh >= 10 else np.linspace(0, 10, bins + 1)
    edges_all = np.linspace(0, 100, bins + 1) if effq_thresh >= 10.0 else np.linspace(0, 50, bins + 1)
    os.makedirs(outdir, exist_ok=True)

    def _draw_overlay(hit_data, hit_label, fname_suffix):
        fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=False)
        panels = [
            (effq_Q[mask_a_effq], hit_data[mask_a_hit], bin_edges, f"Group A (effq n={n_a_effq}, hit n={n_a_hit})"),
            (effq_Q[mask_b_effq], hit_data[mask_b_hit], edges_b, f"Group B (effq n={n_b_effq}, hit n={n_b_hit})"),
            (effq_Q, hit_data, edges_all, f"All (effq n={len(effq_Q)}, hit n={len(hit_data)})"),
        ]
        for ax, (q_effq, q_hit, edges, title) in zip(axes, panels):
            if len(q_effq) > 0:
                ax.hist(q_effq, bins=edges, histtype="step", color="tab:orange", linewidth=1.2, label="effq totQ (non-selected)")
            if len(q_hit) > 0:
                ax.hist(q_hit, bins=edges, histtype="step", color="tab:blue", linewidth=1.5, label=hit_label)
            ax.set_xlabel("Q (ke)")
            ax.set_ylabel("Counts")
            ax.set_title(title)
            ax.legend()
            ax.grid(True, alpha=0.3)
            x0, x1 = float(edges[0]), float(edges[-1])
            ax.set_xlim(x0, x1)
            ax.set_ylim(bottom=0)
        fig.suptitle(f"effq (non-selected) + hit {hit_label} (selected): Group A, B, All", fontsize=12)
        fig.tight_layout()
        fname = f"{angle_prefix}_effq_overlay_AB_{fname_suffix}.png" if angle_prefix else f"effq_overlay_AB_{fname_suffix}.png"
        fig.savefig(os.path.join(outdir, fname), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved {os.path.join(outdir, fname)}")

    _draw_overlay(hit_Q, "Q", "Q")
    _draw_overlay(hit_totQ, "totQ", "totQ")


def plot_hits_vs_effq_hist(
    hits_data: dict,
    effq_data: dict,
    outdir: str,
    bins: int = 50,
    angle_prefix: str = "",
    effq_thresh: float = EFFQ_THRESH_DEFAULT,
    effq_filter_tindex0: bool = True,
) -> None:
    """
    hit Q/totQ and effq totQ: two overlaid 1D histograms, Group A, B, All.
    Draws both hit Q and hit totQ as separate figures.
    """
    # effq: non-selected (all effq data)
    if effq_filter_tindex0:
        effq_f = _filter_tindex0(effq_data)
    else:
        effq_f = effq_data
    q_field = "totQ" if "totQ" in effq_f else "Q"
    effq_Q = np.asarray(effq_f[q_field], dtype=np.float64)
    effq_Q = effq_Q[np.isfinite(effq_Q)]
    mask_a_effq = effq_Q >= effq_thresh
    mask_b_effq = effq_Q < effq_thresh
    n_a_effq, n_b_effq = np.sum(mask_a_effq), np.sum(mask_b_effq)

    # hits: selected (from pixel merge) - both Q and totQ
    hit_Q, hit_totQ, effq_totQ, _ = _merge_hits_effq_both(
        hits_data, effq_data, effq_filter_tindex0=effq_filter_tindex0
    )
    if len(hit_Q) == 0:
        print("  [hits vs effq hist] No matched pixels, skipping.")
        return
    mask_a_hit = effq_totQ >= effq_thresh
    mask_b_hit = effq_totQ < effq_thresh
    n_a_hit, n_b_hit = np.sum(mask_a_hit), np.sum(mask_b_hit)

    q_min, q_max = 0.0, 100.0 if effq_thresh >= 10.0 else 50.0
    bin_edges = np.linspace(q_min, q_max, bins + 1)
    edges_b = np.linspace(0, min(30, q_max), bins + 1) if effq_thresh >= 10 else np.linspace(0, 10, bins + 1)
    edges_all = np.linspace(0, 100, bins + 1) if effq_thresh >= 10.0 else np.linspace(0, 50, bins + 1)
    os.makedirs(outdir, exist_ok=True)

    def _draw_hist(hit_data, hit_label, fname_suffix):
        fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=False)
        panels = [
            (hit_data[mask_a_hit], effq_Q[mask_a_effq], bin_edges, f"Group A (hit n={n_a_hit}, effq n={n_a_effq})"),
            (hit_data[mask_b_hit], effq_Q[mask_b_effq], edges_b, f"Group B (hit n={n_b_hit}, effq n={n_b_effq})"),
            (hit_data, effq_Q, edges_all, f"All (hit n={len(hit_data)}, effq n={len(effq_Q)})"),
        ]
        for ax, (hq, eq, edges, title) in zip(axes, panels):
            if len(hq) > 0:
                ax.hist(hq, bins=edges, histtype="step", color="tab:blue", linewidth=1.5, label=f"hit {hit_label} (selected)")
            if len(eq) > 0:
                ax.hist(eq, bins=edges, histtype="step", color="tab:orange", linewidth=1.2, label="effq totQ (non-selected)")
            ax.set_xlabel("Q (ke)")
            ax.set_ylabel("Counts")
            ax.set_title(title)
            ax.legend()
            ax.grid(True, alpha=0.3)
            x0, x1 = float(edges[0]), float(edges[-1])
            ax.set_xlim(x0, x1)
            ax.set_ylim(bottom=0)
        fig.suptitle(f"hit {hit_label} (selected) vs effq totQ (non-selected)", fontsize=12)
        fig.tight_layout()
        fname = f"{angle_prefix}_hits_vs_effq_hist_{fname_suffix}.png" if angle_prefix else f"hits_vs_effq_hist_{fname_suffix}.png"
        fig.savefig(os.path.join(outdir, fname), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved {os.path.join(outdir, fname)}")

    _draw_hist(hit_Q, "Q", "Q")
    _draw_hist(hit_totQ, "totQ", "totQ")


def plot_hitQ_all_vs_B_overlay(
    hits_data: dict,
    effq_data: dict,
    outdir: str,
    bins: int = 50,
    angle_prefix: str = "",
    effq_thresh: float = EFFQ_THRESH_DEFAULT,
    effq_filter_tindex0: bool = True,
) -> None:
    """
    Overlay: All hit Q/totQ, Group A, Group B on the same histogram.
    Draws both hit Q and hit totQ as separate figures.
    """
    hit_Q, hit_totQ, effq_totQ, _ = _merge_hits_effq_both(
        hits_data, effq_data, effq_filter_tindex0=effq_filter_tindex0
    )
    if len(hit_Q) == 0:
        print("  [hitQ All vs B overlay] No matched pixels, skipping.")
        return

    mask_a = effq_totQ >= effq_thresh
    mask_b = effq_totQ < effq_thresh
    n_a, n_b = np.sum(mask_a), np.sum(mask_b)
    q_max = 100.0 if effq_thresh >= 10.0 else 50.0
    edges = np.linspace(0, q_max, bins + 1)
    os.makedirs(outdir, exist_ok=True)

    def _draw_overlay(hit_data, hit_label, fname_suffix):
        fig, ax = plt.subplots(figsize=(8, 5))
        hit_A, hit_B = hit_data[mask_a], hit_data[mask_b]
        if len(hit_data) > 0:
            ax.hist(hit_data, bins=edges, histtype="step", color="tab:blue", linewidth=2, label=f"All hit {hit_label} (n={len(hit_data)})")
        if len(hit_A) > 0:
            ax.hist(hit_A, bins=edges, histtype="step", color="tab:orange", linewidth=1.5, label=f"Group A (n={n_a})")
        if len(hit_B) > 0:
            ax.hist(hit_B, bins=edges, histtype="step", color="tab:green", linewidth=1.5, label=f"Group B (n={n_b})")
        ax.set_xlabel("Q (ke)")
        ax.set_ylabel("Counts")
        ax.set_title(f"All / Group A / Group B hit {hit_label} (effq thresh {effq_thresh} ke)")
        ax.legend()
        ax.grid(True, alpha=0.3)
        ax.set_xlim(0, q_max)
        ax.set_ylim(bottom=0)
        fig.tight_layout()
        fname = f"{angle_prefix}_hitQ_all_vs_B_{fname_suffix}.png" if angle_prefix else f"hitQ_all_vs_B_{fname_suffix}.png"
        fig.savefig(os.path.join(outdir, fname), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved {os.path.join(outdir, fname)}")

    _draw_overlay(hit_Q, "Q", "Q")
    _draw_overlay(hit_totQ, "totQ", "totQ")


def plot_effq_group_comparison(
    hits_data: dict,
    effq_data: dict,
    outdir: str,
    bins: int = 50,
    hits_path: str = "",
    effq_path: str = "",
    angle_prefix: str = "",
    per_io_group: bool = False,
    effq_thresh: float = EFFQ_THRESH_DEFAULT,
    effq_filter_tindex0: bool = True,
) -> None:
    """
    Pixel = (y, z, io_group). Classify by effq totQ: Group A (>=thresh ke), Group B (<thresh).
    Plot hit Q and hit totQ (experiment) vs effq totQ (truth) for Group A, Group B, and All.
    Draws both hit Q and hit totQ as separate figure sets.
    """
    hit_Q, hit_totQ, effq_totQ, io_group = _merge_hits_effq_both(
        hits_data, effq_data, effq_filter_tindex0=effq_filter_tindex0
    )
    if len(hit_Q) == 0:
        print("  [effq group] No matched pixels, skipping.")
        return

    mask_a = effq_totQ >= effq_thresh
    mask_b = effq_totQ < effq_thresh
    n_a, n_b = np.sum(mask_a), np.sum(mask_b)

    all_q = np.concatenate([hit_totQ, effq_totQ])
    all_q = np.asarray(all_q, dtype=np.float64)
    valid = np.isfinite(all_q)
    if np.any(valid):
        q_min, q_max = np.nanpercentile(all_q[valid], [0.5, 99.5])
    else:
        q_min, q_max = 0.0, 1.0
    q_min = float(q_min) if np.isfinite(q_min) else 0.0
    q_max = float(q_max) if np.isfinite(q_max) else 10.0
    if q_min >= q_max:
        q_min, q_max = 0.0, max(10.0, q_min + 1.0)
    if effq_thresh >= 10.0:
        q_min, q_max = 0.0, 100.0
    bin_edges = np.linspace(q_min, q_max, bins + 1)
    os.makedirs(outdir, exist_ok=True)

    def _plot_pair(q_hit, q_effq, title, fname_suffix, hit_label):
        fig, ax = plt.subplots(figsize=(8, 5))
        if fname_suffix == "B":
            edges = np.linspace(max(0, q_min), min(10, q_max), bins + 1) if effq_thresh < 10 else np.linspace(0, 30, bins + 1)
        elif fname_suffix == "all" and effq_thresh >= 10.0:
            edges = np.linspace(0, 100, bins + 1)
        else:
            edges = bin_edges
        ax.hist(q_hit, bins=edges, histtype="step", color="tab:blue", linewidth=1.2, label=f"hit {hit_label}")
        ax.hist(q_effq, bins=edges, histtype="step", color="tab:orange", linewidth=0.8, label="effq")
        ax.set_xlabel("Q")
        ax.set_ylabel("Counts")
        ax.set_title(title)
        ax.legend()
        ax.grid(True, alpha=0.3)
        x0, x1 = float(edges[0]), float(edges[-1])
        if not (np.isfinite(x0) and np.isfinite(x1) and x0 < x1):
            x0, x1 = 0.0, 10.0
        ax.set_xlim(x0, x1)
        ax.set_ylim(bottom=0)
        fig.tight_layout()
        fname = f"{angle_prefix}_effq_group_{fname_suffix}_{hit_label}.png" if angle_prefix else f"effq_group_{fname_suffix}_{hit_label}.png"
        fig.savefig(os.path.join(outdir, fname), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved {os.path.join(outdir, fname)}")

    # Group A, B, All - both Q and totQ
    for hit_data, hit_label in [(hit_Q, "Q"), (hit_totQ, "totQ")]:
        _plot_pair(hit_data[mask_a], effq_totQ[mask_a], f"Group A (effq totQ >= {effq_thresh} ke, n={n_a})", "A", hit_label)
        _plot_pair(hit_data[mask_b], effq_totQ[mask_b], f"Group B (effq totQ < {effq_thresh} ke, n={n_b})", "B", hit_label)
        _plot_pair(hit_data, effq_totQ, f"All (n={len(hit_data)})", "all", hit_label)

    # Per io_group (optional)
    if per_io_group:
        for ig in np.unique(io_group):
            m = io_group == ig
            if np.sum(m) == 0:
                continue
            for hit_data, hit_label in [(hit_Q, "Q"), (hit_totQ, "totQ")]:
                _plot_pair(hit_data[m], effq_totQ[m], f"All, io_group {ig} (n={np.sum(m)})", f"all_io_group_{ig}", hit_label)


def plot_effq_threshold_comparison(
    hits_data: dict,
    effq_data: dict,
    outdir: str,
    bins: int = 50,
    hits_path: str = "",
    angle_prefix: str = "",
    thresh_lo: float = 5.0,
    thresh_hi: float = 10.0,
    effq_filter_tindex0: bool = True,
) -> None:
    """
    Compare Group A/B for two thresholds (e.g. 5 ke vs 10 ke).
    2x2 grid: [5ke A | 5ke B], [10ke A | 10ke B].
    Draws both hit Q and hit totQ as separate figures.
    """
    hit_Q, hit_totQ, effq_totQ, io_group = _merge_hits_effq_both(
        hits_data, effq_data, effq_filter_tindex0=effq_filter_tindex0
    )
    if len(hit_Q) == 0:
        print("  [threshold comparison] No matched pixels, skipping.")
        return

    os.makedirs(outdir, exist_ok=True)
    q_min, q_max = 0.0, 100.0
    bin_edges = np.linspace(q_min, q_max, bins + 1)

    def _draw_grid(hit_data, hit_label, fname_suffix):
        fig, axes = plt.subplots(2, 2, figsize=(12, 10), sharex=True)
        for row, thresh in enumerate([thresh_lo, thresh_hi]):
            mask_a = effq_totQ >= thresh
            mask_b = effq_totQ < thresh
            n_a, n_b = np.sum(mask_a), np.sum(mask_b)
            for col, (label, q_hit, q_effq, edges) in enumerate([
                (f"A (≥{thresh:.0f} ke, n={n_a})", hit_data[mask_a], effq_totQ[mask_a], bin_edges),
                (f"B (<{thresh:.0f} ke, n={n_b})", hit_data[mask_b], effq_totQ[mask_b], bin_edges),
            ]):
                ax = axes[row, col]
                ax.hist(q_hit, bins=edges, histtype="step", color="tab:blue", linewidth=1.2, label=f"hit {hit_label}")
                ax.hist(q_effq, bins=edges, histtype="step", color="tab:orange", linewidth=0.8, label="effq")
                ax.set_xlabel("Q (ke)" if col == 0 else "")
                ax.set_ylabel("Counts" if col == 0 else "")
                ax.set_title(label)
                ax.legend()
                ax.grid(True, alpha=0.3)
                x0, x1 = float(edges[0]), float(edges[-1])
                if not (np.isfinite(x0) and np.isfinite(x1) and x0 < x1):
                    x0, x1 = 0.0, 10.0
                ax.set_xlim(x0, x1)
                ax.set_ylim(bottom=0)
        fig.suptitle(f"Threshold comparison: {thresh_lo:.0f} vs {thresh_hi:.0f} ke (hit {hit_label})", fontsize=12)
        fig.tight_layout()
        fname = f"{angle_prefix}_effq_thresh_compare_{thresh_lo:.0f}vs{thresh_hi:.0f}ke_{fname_suffix}.png" if angle_prefix else f"effq_thresh_compare_{thresh_lo:.0f}vs{thresh_hi:.0f}ke_{fname_suffix}.png"
        fig.savefig(os.path.join(outdir, fname), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved {os.path.join(outdir, fname)}")

    _draw_grid(hit_Q, "Q", "Q")
    _draw_grid(hit_totQ, "totQ", "totQ")


def plot_10ke_5ke_comparison(
    hits_10ke: dict,
    effq_10ke: dict,
    hits_5ke: dict,
    effq_5ke: dict,
    outdir: str,
    angle: str,
    bins: int = 50,
    hits_path_10ke: str = "",
    hits_path_5ke: str = "",
    effq_filter_tindex0: bool = True,
) -> None:
    """
    Overlay 10 ke vs 5 ke sim data. 3 panels: Group A, Group B, All.
    10ke uses effq_thresh=10, 5ke uses effq_thresh=5.
    Draws both hit Q and hit totQ as separate figures.
    """
    h10_Q, h10_totQ, e10, _ = _merge_hits_effq_both(hits_10ke, effq_10ke, effq_filter_tindex0=effq_filter_tindex0)
    h5_Q, h5_totQ, e5, _ = _merge_hits_effq_both(hits_5ke, effq_5ke, effq_filter_tindex0=effq_filter_tindex0)
    if len(h10_totQ) == 0 and len(h5_totQ) == 0:
        print(f"  [10ke vs 5ke] No data for {angle}, skipping.")
        return

    bin_edges_a = np.linspace(0, 150, bins + 1)
    edges_b = np.linspace(0, 30, bins + 1)
    edges_all = np.linspace(0, 50, bins + 1)
    os.makedirs(outdir, exist_ok=True)

    mask_a_10, mask_b_10 = e10 >= 10.0, e10 < 10.0
    mask_a_5, mask_b_5 = e5 >= 5.0, e5 < 5.0

    def _draw_comparison(h10_arr, h5_arr, hit_label, fname_suffix):
        panels = [
            ("Group A", h10_arr[mask_a_10], h5_arr[mask_a_5], e10[mask_a_10], e5[mask_a_5], bin_edges_a, "effq ≥10 ke", "effq ≥5 ke"),
            ("Group B", h10_arr[mask_b_10], h5_arr[mask_b_5], e10[mask_b_10], e5[mask_b_5], edges_b, "effq <10 ke", "effq <5 ke"),
            ("All", h10_arr, h5_arr, e10, e5, edges_all, "10 ke sim", "5 ke sim"),
        ]
        # Hits only
        fig, axes = plt.subplots(1, 3, figsize=(14, 5), sharey=False)
        for ax, (title, q10, q5, _, _, edges, lab10, lab5) in zip(axes, panels):
            if len(q10) > 0:
                ax.hist(q10, bins=edges, histtype="step", color="tab:blue", linewidth=1.5, label=lab10)
            if len(q5) > 0:
                ax.hist(q5, bins=edges, histtype="step", color="tab:orange", linewidth=1.2, label=lab5)
            ax.set_xlabel("Q (ke)")
            ax.set_ylabel("Counts")
            ax.set_title(f"{title} (10ke n={len(q10)}, 5ke n={len(q5)})")
            ax.legend()
            ax.grid(True, alpha=0.3)
            x0, x1 = float(edges[0]), float(edges[-1])
            if not (np.isfinite(x0) and np.isfinite(x1) and x0 < x1):
                x0, x1 = 0.0, 10.0
            ax.set_xlim(x0, x1)
            ax.set_ylim(bottom=0)
        fig.suptitle(f"{angle}: 10 ke vs 5 ke (hit {hit_label})", fontsize=12)
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, f"{angle}_compare_10ke_vs_5ke_{fname_suffix}.png"), dpi=150, bbox_inches="tight")
        plt.close(fig)
        # Hits + effq overlay
        fig2, axes2 = plt.subplots(1, 3, figsize=(14, 5), sharey=False)
        for ax, (title, q10, q5, eq10, eq5, edges, lab10, lab5) in zip(axes2, panels):
            if len(eq10) > 0:
                ax.hist(eq10, bins=edges, histtype="step", color="tab:blue", linewidth=1.2, label=f"{lab10} (effq)", alpha=0.5, zorder=1)
            if len(eq5) > 0:
                ax.hist(eq5, bins=edges, histtype="step", color="tab:orange", linewidth=1.0, label=f"{lab5} (effq)", alpha=0.5, zorder=1)
            if len(q10) > 0:
                ax.hist(q10, bins=edges, histtype="step", color="tab:blue", linewidth=1.5, label=f"{lab10} (hit)", zorder=2)
            if len(q5) > 0:
                ax.hist(q5, bins=edges, histtype="step", color="tab:orange", linewidth=1.2, label=f"{lab5} (hit)", zorder=2)
            ax.set_xlabel("Q (ke)")
            ax.set_ylabel("Counts")
            ax.set_title(f"{title} (10ke n={len(q10)}, 5ke n={len(q5)})")
            ax.legend()
            ax.grid(True, alpha=0.3)
            x0, x1 = float(edges[0]), float(edges[-1])
            if not (np.isfinite(x0) and np.isfinite(x1) and x0 < x1):
                x0, x1 = 0.0, 10.0
            ax.set_xlim(x0, x1)
            ax.set_ylim(bottom=0)
        fig2.suptitle(f"{angle}: 10 ke vs 5 ke (hit {hit_label} + effq overlay)", fontsize=12)
        fig2.tight_layout()
        fig2.savefig(os.path.join(outdir, f"{angle}_compare_10ke_vs_5ke_effq_{fname_suffix}.png"), dpi=150, bbox_inches="tight")
        plt.close(fig2)
        print(f"  Saved {angle}_compare_10ke_vs_5ke_{fname_suffix}.png, {angle}_compare_10ke_vs_5ke_effq_{fname_suffix}.png")

    _draw_comparison(h10_Q, h5_Q, "Q", "Q")
    _draw_comparison(h10_totQ, h5_totQ, "totQ", "totQ")

    # Effq only: 10ke effq vs 5ke effq
    panels_effq = [
        ("Group A", e10[mask_a_10], e5[mask_a_5], bin_edges_a, "effq ≥10 ke", "effq ≥5 ke"),
        ("Group B", e10[mask_b_10], e5[mask_b_5], edges_b, "effq <10 ke", "effq <5 ke"),
        ("All", e10, e5, edges_all, "10 ke sim", "5 ke sim"),
    ]
    fig3, axes3 = plt.subplots(1, 3, figsize=(14, 5), sharey=False)
    for ax, (title, eq10, eq5, edges, lab10, lab5) in zip(axes3, panels_effq):
        if len(eq10) > 0:
            ax.hist(eq10, bins=edges, histtype="step", color="tab:blue", linewidth=1.5, label=lab10)
        if len(eq5) > 0:
            ax.hist(eq5, bins=edges, histtype="step", color="tab:orange", linewidth=1.2, label=lab5)
        ax.set_xlabel("Q (ke)")
        ax.set_ylabel("Counts")
        ax.set_title(f"{title} (10ke n={len(eq10)}, 5ke n={len(eq5)})")
        ax.legend()
        ax.grid(True, alpha=0.3)
        x0, x1 = float(edges[0]), float(edges[-1])
        if not (np.isfinite(x0) and np.isfinite(x1) and x0 < x1):
            x0, x1 = 0.0, 10.0
        ax.set_xlim(x0, x1)
        ax.set_ylim(bottom=0)

    fig3.suptitle(f"{angle}: 10 ke vs 5 ke (effq only)", fontsize=12)
    fig3.tight_layout()
    fname3 = f"{angle}_compare_10ke_vs_5ke_effq_only.png"
    fig3.savefig(os.path.join(outdir, fname3), dpi=150, bbox_inches="tight")
    plt.close(fig3)
    print(f"  Saved {os.path.join(outdir, fname3)}")

    # Overlay: Group A, B, All in one plot each for 10ke and 5ke (both Q and totQ)
    edges_overlay = np.linspace(0, 150, bins + 1)
    for h10_arr, h5_arr, hit_label, fname_suffix in [
        (h10_Q, h5_Q, "Q", "Q"),
        (h10_totQ, h5_totQ, "totQ", "totQ"),
    ]:
        fig4, axes4 = plt.subplots(1, 2, figsize=(10, 5), sharey=False)
        ax0, ax1 = axes4[0], axes4[1]
        if len(h10_arr[mask_a_10]) > 0:
            ax0.hist(h10_arr[mask_a_10], bins=edges_overlay, histtype="step", color="tab:blue", linewidth=1.5, label="Group A (hit)")
        if len(h10_arr[mask_b_10]) > 0:
            ax0.hist(h10_arr[mask_b_10], bins=edges_overlay, histtype="step", color="tab:green", linewidth=1.2, label="Group B (hit)")
        if len(h10_arr) > 0:
            ax0.hist(h10_arr, bins=edges_overlay, histtype="step", color="tab:red", linewidth=1.2, label="All (hit)")
        ax0.set_xlabel("Q (ke)")
        ax0.set_ylabel("Counts")
        ax0.set_title(f"10 ke sim (n_A={np.sum(mask_a_10)}, n_B={np.sum(mask_b_10)}, n_all={len(h10_arr)})")
        ax0.legend()
        ax0.grid(True, alpha=0.3)
        ax0.set_xlim(0, 150)
        ax0.set_ylim(bottom=0)
        if len(h5_arr[mask_a_5]) > 0:
            ax1.hist(h5_arr[mask_a_5], bins=edges_overlay, histtype="step", color="tab:blue", linewidth=1.5, label="Group A (hit)")
        if len(h5_arr[mask_b_5]) > 0:
            ax1.hist(h5_arr[mask_b_5], bins=edges_overlay, histtype="step", color="tab:green", linewidth=1.2, label="Group B (hit)")
        if len(h5_arr) > 0:
            ax1.hist(h5_arr, bins=edges_overlay, histtype="step", color="tab:red", linewidth=1.2, label="All (hit)")
        ax1.set_xlabel("Q (ke)")
        ax1.set_ylabel("Counts")
        ax1.set_title(f"5 ke sim (n_A={np.sum(mask_a_5)}, n_B={np.sum(mask_b_5)}, n_all={len(h5_arr)})")
        ax1.legend()
        ax1.grid(True, alpha=0.3)
        ax1.set_xlim(0, 150)
        ax1.set_ylim(bottom=0)
        fig4.suptitle(f"{angle}: Group A, B, All overlaid (hit {hit_label})", fontsize=12)
        fig4.tight_layout()
        fig4.savefig(os.path.join(outdir, f"{angle}_compare_10ke_vs_5ke_overlay_{fname_suffix}.png"), dpi=150, bbox_inches="tight")
        plt.close(fig4)
        print(f"  Saved {angle}_compare_10ke_vs_5ke_overlay_{fname_suffix}.png")


def plot_q_histograms_compare(
    hits_data: dict,
    effq_data: dict,
    outdir: str,
    bins: int = 80,
    effq_qmin: float = 0,
    hits_path: str = "",
    effq_path: str = "",
    hits_only: bool = True,
    angle_prefix: str = "",
) -> None:
    """
    Create 9 separate Q/totQ histogram plots: io_group 1-8 + all.
    Draws both Q and totQ as separate figures.
    Uses tindex==0 only to match draw_totQ_totN.C (one entry per pixel).
    """
    hits_data = _filter_tindex0(hits_data)
    ig_h = np.asarray(hits_data["io_group"], dtype=int)
    q_min, q_max = 0.0, 100.0
    bin_edges = np.linspace(q_min, q_max, bins + 1)
    os.makedirs(outdir, exist_ok=True)
    labels = [(ig, f"io_group_{ig}") for ig in range(1, 9)] + [(None, "all")]

    for q_field, q_label in [("Q", "Q"), ("totQ", "totQ")]:
        if q_field not in hits_data:
            continue
        q_h = np.asarray(hits_data[q_field], dtype=float)
        valid = np.isfinite(q_h)
        q_h = q_h[valid]
        ig_h_valid = ig_h[valid]
        if len(q_h) == 0:
            continue
        for ig, name in labels:
            if ig is not None:
                mask_h = ig_h_valid == ig
                q_h_ig = q_h[mask_h]
                title = f"io_group {ig} (hits n={len(q_h_ig)}, {q_label})"
            else:
                q_h_ig = q_h
                title = f"All io_groups (hits n={len(q_h_ig)}, {q_label})"
            fig, ax = plt.subplots(figsize=(8, 5))
            ax.hist(q_h_ig, bins=bin_edges, histtype="step", color="tab:blue", linewidth=2, label="hits")
            ax.set_xlabel(q_label)
            ax.set_ylabel("Counts")
            ax.set_title(title)
            ax.legend()
            ax.grid(True, alpha=0.3)
            ax.set_xlim(q_min, q_max)
            ax.set_ylim(bottom=0)
            fig.tight_layout()
            fname = f"{angle_prefix}_{q_label}_{name}.png" if angle_prefix else f"{q_label}_histogram_{name}.png"
            fig.savefig(os.path.join(outdir, fname), dpi=150, bbox_inches="tight")
            plt.close(fig)
            print(f"  Saved {os.path.join(outdir, fname)}")


def find_datadir_pairs(datadir: str) -> tuple[list[tuple[str, str, str, bool]], dict[str, tuple[str, str]]]:
    """
    Find all hits/effq pairs in datadir. Returns:
    - pairs: [(hits_path, effq_path, angle, is_10ke), ...]
    - by_angle: {angle: (hits_10ke_path, hits_5ke_path)} for angles that have both (effq inferred)
    """
    hits_glob = os.path.join(datadir, "*_hits.root")
    hits_files = glob.glob(hits_glob)
    pat = re.compile(r"(\d+deg|zdeg)", re.IGNORECASE)

    pairs = []
    by_angle = {}  # angle -> (hits_10ke, hits_5ke) or just one if only one exists
    for hpath in hits_files:
        bname = os.path.basename(hpath)
        m = pat.search(bname)
        if not m:
            continue
        ang = m.group(1)
        epath = hpath.replace("_hits.root", "_effq.root")
        if not os.path.isfile(epath):
            continue
        is_10ke = "_10ke" in bname.lower()
        pairs.append((hpath, epath, ang, is_10ke))

        if ang not in by_angle:
            by_angle[ang] = (None, None)
        h10, h5 = by_angle[ang]
        if is_10ke:
            by_angle[ang] = (hpath, h5)
        else:
            by_angle[ang] = (h10, hpath)

    def _order(a):
        if a.lower() == "zdeg":
            return -1
        n = int(re.search(r"\d+", a).group()) if re.search(r"\d+", a) else 999
        return n

    pairs.sort(key=lambda x: _order(x[2]))
    return pairs, by_angle


def main():
    parser = argparse.ArgumentParser(
        description="Read hits/effq ROOT, correct io_group, analyze events."
    )
    parser.add_argument("hits_root", nargs="?", help="Path to hits ROOT file")
    parser.add_argument("effq_root", nargs="?", help="Path to effq ROOT file")
    parser.add_argument(
        "--datadir",
        metavar="DIR",
        help="Directory with *_hits.root and *_effq.root. Processes all pairs and 10ke vs 5ke comparison.",
    )
    parser.add_argument(
        "-o", "--output",
        default=None,
        help="Output directory",
    )
    parser.add_argument(
        "--no-io-group-correction",
        action="store_true",
        help="Skip io_group correction",
    )
    parser.add_argument(
        "--effq-qmin",
        type=float,
        default=0,
        help="effq Q cut: only use entries with Q > this (default 0 = no cut)",
    )
    parser.add_argument(
        "--per-io-group",
        action="store_true",
        help="Also plot effq group comparison per io_group for the All case",
    )
    parser.add_argument(
        "--effq-thresh",
        type=float,
        default=None,
        metavar="KEV",
        help="effq totQ threshold in ke. Default: auto from filename (_10ke → 10, else 5)",
    )
    parser.add_argument(
        "--no-effq-mask",
        action="store_true",
        help="Do not apply tindex==0 mask to effq; use all effq entries when plotting",
    )
    parser.add_argument(
        "--effq-merge",
        action="store_true",
        help="Also plot effq with pixel merge (hit vs effq on matched pixels). Default: effq only, no merge.",
    )
    args = parser.parse_args()

    outdir = args.output
    if outdir is None and args.datadir:
        outdir = os.path.join(args.datadir, "output")
    if outdir is None:
        outdir = os.path.join(os.path.dirname(__file__), "output")

    def _run_single(hits_path: str, effq_path: str) -> None:
        hits_data = load_root_hits(hits_path, apply_io_group_correction=not args.no_io_group_correction)
        effq_data = load_root_hits(effq_path, apply_io_group_correction=not args.no_io_group_correction)
        hits_events = split_by_event(hits_data)
        angle_prefix = _prefix_from_path(hits_path)
        effq_thresh = args.effq_thresh if args.effq_thresh is not None else _thresh_from_path(hits_path)
        label = "10ke" if "_10ke" in os.path.basename(hits_path).lower() else "5ke"
        print(f"[{angle_prefix}] {label}: hits={len(hits_data.get('x', []))}, events={len(hits_events)}")
        plot_q_histograms_compare(
            hits_data, effq_data, outdir,
            effq_qmin=args.effq_qmin,
            hits_path=hits_path, effq_path=effq_path, angle_prefix=angle_prefix,
        )
        print("Effq (no pixel merge):")
        plot_effq_only_group(
            effq_data, outdir,
            angle_prefix=angle_prefix, effq_thresh=effq_thresh,
            effq_filter_tindex0=not args.no_effq_mask,
        )
        print("Effq Group A/B overlay (totQ + selected hits):")
        plot_effq_group_overlay(
            hits_data, effq_data, outdir,
            angle_prefix=angle_prefix, effq_thresh=effq_thresh,
            effq_filter_tindex0=not args.no_effq_mask,
        )
        print("hit Q vs effq totQ (Group A, B, All):")
        plot_hits_vs_effq_hist(
            hits_data, effq_data, outdir,
            angle_prefix=angle_prefix, effq_thresh=effq_thresh,
            effq_filter_tindex0=not args.no_effq_mask,
        )
        print("All hit Q vs Group B hit Q overlay:")
        plot_hitQ_all_vs_B_overlay(
            hits_data, effq_data, outdir,
            angle_prefix=angle_prefix, effq_thresh=effq_thresh,
            effq_filter_tindex0=not args.no_effq_mask,
        )
        if args.effq_merge:
            print(f"Effq with pixel merge (hit vs effq, totQ>={effq_thresh} ke):")
            plot_effq_group_comparison(
                hits_data, effq_data, outdir,
                hits_path=hits_path, angle_prefix=angle_prefix,
                per_io_group=args.per_io_group, effq_thresh=effq_thresh,
                effq_filter_tindex0=not args.no_effq_mask,
            )
            print("Threshold comparison (5 vs 10 ke, with merge):")
            plot_effq_threshold_comparison(
                hits_data, effq_data, outdir,
                hits_path=hits_path, angle_prefix=angle_prefix,
                thresh_lo=5.0, thresh_hi=10.0,
                effq_filter_tindex0=not args.no_effq_mask,
            )
        plot_effq_raw(effq_data, outdir, angle_prefix, effq_qmin=args.effq_qmin, effq_filter_tindex0=not args.no_effq_mask)
        if hits_events:
            for eid, ev_hits in hits_events[:3]:
                result = analyze_event(eid, ev_hits)
                print(f"  Event {eid}: n_hits={result['n_hits']}, totQ={result['totQ']:.2f}")

    if args.datadir:
        pairs, by_angle = find_datadir_pairs(args.datadir)
        if not pairs:
            raise FileNotFoundError(f"No hits/effq pairs in {args.datadir}")
        print(f"Found {len(pairs)} pairs in {args.datadir}")
        for hits_path, effq_path, ang, _ in pairs:
            _run_single(hits_path, effq_path)
        if args.effq_merge:
            print("10ke vs 5ke comparison (with merge):")
            for ang, (h10, h5) in by_angle.items():
                if h10 and h5:
                    e10 = h10.replace("_hits.root", "_effq.root")
                    e5 = h5.replace("_hits.root", "_effq.root")
                    if os.path.isfile(e10) and os.path.isfile(e5):
                        hits_10 = load_root_hits(h10, apply_io_group_correction=not args.no_io_group_correction)
                        effq_10 = load_root_hits(e10, apply_io_group_correction=not args.no_io_group_correction)
                        hits_5 = load_root_hits(h5, apply_io_group_correction=not args.no_io_group_correction)
                        effq_5 = load_root_hits(e5, apply_io_group_correction=not args.no_io_group_correction)
                        plot_10ke_5ke_comparison(
                            hits_10, effq_10, hits_5, effq_5,
                            outdir, ang,
                            hits_path_10ke=h10, hits_path_5ke=h5,
                            effq_filter_tindex0=not args.no_effq_mask,
                        )
        return

    if not args.hits_root or not args.effq_root:
        parser.error("Provide hits_root and effq_root, or use --datadir")
    hits_data = load_root_hits(args.hits_root, apply_io_group_correction=not args.no_io_group_correction)
    effq_data = load_root_hits(args.effq_root, apply_io_group_correction=not args.no_io_group_correction)
    hits_events = split_by_event(hits_data)
    print(f"Hits: {len(hits_data.get('x', []))} total, {len(hits_events)} events")
    print(f"Effq: {len(effq_data.get('x', []))} total")
    angle_prefix = _prefix_from_path(args.hits_root)
    effq_thresh = args.effq_thresh if args.effq_thresh is not None else _thresh_from_path(args.hits_root)
    if angle_prefix:
        print(f"  Prefix: {angle_prefix} (threshold: {effq_thresh} ke)")
    plot_q_histograms_compare(
        hits_data, effq_data, outdir,
        effq_qmin=args.effq_qmin,
        hits_path=args.hits_root, effq_path=args.effq_root, angle_prefix=angle_prefix,
    )
    print("Effq (no pixel merge):")
    plot_effq_only_group(
        effq_data, outdir,
        angle_prefix=angle_prefix, effq_thresh=effq_thresh,
        effq_filter_tindex0=not args.no_effq_mask,
    )
    print("Effq Group A/B overlay (totQ + selected hits):")
    plot_effq_group_overlay(
        hits_data, effq_data, outdir,
        angle_prefix=angle_prefix, effq_thresh=effq_thresh,
        effq_filter_tindex0=not args.no_effq_mask,
    )
    print("hit Q vs effq totQ (Group A, B, All):")
    plot_hits_vs_effq_hist(
        hits_data, effq_data, outdir,
        angle_prefix=angle_prefix, effq_thresh=effq_thresh,
        effq_filter_tindex0=not args.no_effq_mask,
    )
    print("All hit Q vs Group B hit Q overlay:")
    plot_hitQ_all_vs_B_overlay(
        hits_data, effq_data, outdir,
        angle_prefix=angle_prefix, effq_thresh=effq_thresh,
        effq_filter_tindex0=not args.no_effq_mask,
    )
    if args.effq_merge:
        print(f"Effq with pixel merge (hit vs effq, totQ>={effq_thresh} ke):")
        plot_effq_group_comparison(
            hits_data, effq_data, outdir,
            hits_path=args.hits_root, angle_prefix=angle_prefix,
            per_io_group=args.per_io_group, effq_thresh=effq_thresh,
            effq_filter_tindex0=not args.no_effq_mask,
        )
        print("Threshold comparison (5 vs 10 ke, with merge):")
        plot_effq_threshold_comparison(
            hits_data, effq_data, outdir,
            hits_path=args.hits_root, angle_prefix=angle_prefix,
            thresh_lo=5.0, thresh_hi=10.0,
            effq_filter_tindex0=not args.no_effq_mask,
        )
    print("Raw effq (no selection):")
    plot_effq_raw(effq_data, outdir, angle_prefix, effq_qmin=args.effq_qmin, effq_filter_tindex0=not args.no_effq_mask)
    for eid, ev_hits in hits_events[:5]:
        result = analyze_event(eid, ev_hits)
        print(f"  Event {eid}: n_hits={result['n_hits']}, totQ={result['totQ']:.2f}")


if __name__ == "__main__":
    main()
