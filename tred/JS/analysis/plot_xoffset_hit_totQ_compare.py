#!/usr/bin/env python3
"""
2×2 panels of totQ for xoffset runs under output/xoffset/datas/.

Each panel (0 / 3 / 5 / 7 cm): hits vs effq overlaid.

Per xoffset:
  - **hits**: totQ on pixels that exist in both hits and effq (pixel-matched), tindex==0.
  - **effq**: all effq totQ at tindex==0 (same io_group correction as hits).

Only offsets in TARGET_XOFF_CM are used; missing files leave an empty panel note.

Saves: output/xoffset/hit_totQ_compare_xoffset.png
"""
import os
import re
import glob
import numpy as np
import matplotlib.pyplot as plt

from analyze_events import load_root_hits, _filter_tindex0, _pixel_key

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATADIR = os.path.join(SCRIPT_DIR, "output", "xoffset", "datas")
OUTDIR = os.path.join(SCRIPT_DIR, "output", "xoffset")

# cm values to include (must match pipeline XOFFSETS / filename tags like xoff0p0, xoff3p0)
TARGET_XOFF_CM = (0.0, 3.0, 5.0, 7.0)
_TOL = 1e-6


def tag_to_cm(tag: str) -> float:
    """e.g. 0p0 -> 0.0, 0p5 -> 0.5, 1p0 -> 1.0, m1p0 -> -1.0"""
    if tag.startswith("m"):
        return -float(tag[1:].replace("p", "."))
    return float(tag.replace("p", "."))


def load_selected_hit_totQ(hits_path: str, effq_path: str) -> np.ndarray:
    hits_data = load_root_hits(hits_path, apply_io_group_correction=True)
    effq_data = load_root_hits(effq_path, apply_io_group_correction=True)
    hits_data = _filter_tindex0(hits_data)
    effq_data = _filter_tindex0(effq_data)

    h_eid = hits_data["event_id"]
    h_ig = hits_data["io_group"]
    h_y, h_z = hits_data["y"], hits_data["z"]
    h_Q = hits_data.get("Q", np.zeros(len(h_eid)))
    h_totQ = hits_data.get("totQ", h_Q)

    e_eid = effq_data["event_id"]
    e_ig = effq_data["io_group"]
    e_y, e_z = effq_data["y"], effq_data["z"]

    keys_h = {
        k: (q, tq)
        for k, q, tq in zip(_pixel_key(h_eid, h_ig, h_y, h_z), h_Q, h_totQ)
    }
    keys_e = _pixel_key(e_eid, e_ig, e_y, e_z)

    totq_list = []
    for ke in keys_e:
        if ke in keys_h:
            _, tq = keys_h[ke]
            totq_list.append(tq)
    return np.array(totq_list)


def load_effq_totQ(effq_path: str) -> np.ndarray:
    """All effq totQ at tindex==0 (one row per pixel after filter)."""
    effq_data = load_root_hits(effq_path, apply_io_group_correction=True)
    effq_data = _filter_tindex0(effq_data)
    totq = effq_data.get("totQ")
    if totq is None:
        totq = effq_data.get("Q")
    if totq is None:
        return np.array([])
    totq = np.asarray(totq, dtype=float)
    return totq[np.isfinite(totq)]


def find_pairs(datadir: str) -> list[tuple[str, str, float]]:
    """
    Returns list of (hits_root, effq_root, xoff_cm) sorted by xoffset (cm).
    """
    tag_pat = re.compile(r"_xoff([^_]+)_muon_TREDsim_hits\.root$")
    hits_files = glob.glob(os.path.join(datadir, "*_muon_TREDsim_hits.root"))
    out = []
    for hp in hits_files:
        base = os.path.basename(hp)
        m = tag_pat.search(base)
        if not m:
            continue
        tag = m.group(1)
        ep = hp.replace("_hits.root", "_effq.root")
        if not os.path.isfile(ep):
            print(f"  skip (no effq): {base}")
            continue
        try:
            cm = tag_to_cm(tag)
        except ValueError:
            cm = 0.0
        out.append((hp, ep, cm))
    out.sort(key=lambda x: x[2])
    return out


def _cm_in_targets(cm: float) -> bool:
    return any(abs(cm - t) < _TOL for t in TARGET_XOFF_CM)


def _lookup_by_cm(
    by_cm: dict[float, tuple[np.ndarray, np.ndarray]], target_cm: float
) -> tuple[np.ndarray, np.ndarray] | None:
    for cm, tup in by_cm.items():
        if abs(cm - target_cm) < _TOL:
            return tup
    return None


# (row, col) layout: top row 0,3 cm — bottom row 5,7 cm
PANEL_GRID: tuple[tuple[float, ...], ...] = ((0.0, 3.0), (5.0, 7.0))


def main():
    if not os.path.isdir(DATADIR):
        print(f"No directory: {DATADIR}")
        return 1

    all_pairs = find_pairs(DATADIR)
    pairs = [(hp, ep, cm) for hp, ep, cm in all_pairs if _cm_in_targets(cm)]
    if len(pairs) < 1:
        print(
            f"No *_muon_TREDsim_hits.root pairs in {DATADIR} "
            f"for TARGET_XOFF_CM={TARGET_XOFF_CM}"
        )
        return 1

    found = {cm for _, _, cm in pairs}
    for t in TARGET_XOFF_CM:
        if not any(abs(f - t) < _TOL for f in found):
            print(f"  (no data for {t:g} cm — run pipeline or copy ROOTs into datas/)")

    by_cm: dict[float, tuple[np.ndarray, np.ndarray]] = {}
    for hp, ep, cm in pairs:
        tq_hit = load_selected_hit_totQ(hp, ep)
        tq_effq = load_effq_totQ(ep)
        tag = os.path.basename(hp).split("_xoff")[1].split("_")[0]
        print(
            f"  xoff {tag} ({cm:g} cm): n_hits_matched={len(tq_hit)}, n_effq={len(tq_effq)}"
        )
        by_cm[cm] = (tq_hit, tq_effq)

    os.makedirs(OUTDIR, exist_ok=True)
    bins = np.linspace(2, 50, 121)

    ymax = 0.0
    for row in PANEL_GRID:
        for target_cm in row:
            got = _lookup_by_cm(by_cm, target_cm)
            if got is None:
                continue
            tq_hit, tq_effq = got
            ch, _ = np.histogram(tq_hit, bins=bins)
            ce, _ = np.histogram(tq_effq, bins=bins)
            ymax = max(ymax, float(np.max(ch)), float(np.max(ce)))
    y_top = max(ymax * 1.12, 1.0)

    fig, axes = plt.subplots(2, 2, figsize=(11, 9), sharex=True, sharey=True)
    for i, row_cms in enumerate(PANEL_GRID):
        for j, target_cm in enumerate(row_cms):
            ax = axes[i, j]
            got = _lookup_by_cm(by_cm, target_cm)
            if got is None:
                ax.text(
                    0.5,
                    0.5,
                    f"no data\n(xoff {target_cm:g} cm)",
                    ha="center",
                    va="center",
                    transform=ax.transAxes,
                    fontsize=11,
                )
                ax.set_title(f"xoffset = {target_cm:g} cm")
                ax.set_xlim(2, 50)
                ax.set_ylim(0, y_top)
                ax.grid(True, alpha=0.3)
                continue
            tq_hit, tq_effq = got
            ax.hist(
                tq_hit,
                bins=bins,
                histtype="step",
                color="tab:blue",
                linestyle="-",
                linewidth=1.5,
                label=f"hits matched (n={len(tq_hit)})",
                density=False,
            )
            ax.hist(
                tq_effq,
                bins=bins,
                histtype="step",
                color="tab:orange",
                linestyle="--",
                linewidth=1.5,
                label=f"effq (n={len(tq_effq)})",
                density=False,
            )
            ax.set_title(f"xoffset = {target_cm:g} cm")
            ax.legend(fontsize=8, loc="upper right")
            ax.set_xlim(2, 50)
            ax.set_ylim(0, y_top)
            ax.grid(True, alpha=0.3)

    fig.suptitle(
        "totQ: hits (matched) vs effq — 0° zdeg, center",
        fontsize=12,
        y=1.02,
    )
    axes[1, 0].set_xlabel("totQ (ke)")
    axes[1, 1].set_xlabel("totQ (ke)")
    axes[0, 0].set_ylabel("Counts")
    axes[1, 0].set_ylabel("Counts")
    fig.tight_layout()
    outpath = os.path.join(OUTDIR, "hit_totQ_compare_xoffset.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
