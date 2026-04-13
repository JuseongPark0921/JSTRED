#!/usr/bin/env python3
"""Compare selected hit Q and totQ (pixel-matched with effq) for center, 3cm, 5cm, 7cm tracks. Saves to output/center/."""
import os
import numpy as np
import matplotlib.pyplot as plt

from analyze_events import load_root_hits, _filter_tindex0, _pixel_key

DATADIR = os.path.join(os.path.dirname(__file__), "..", "datas", "angled_tests")
OUTDIR = os.path.join(os.path.dirname(__file__), "output", "center")


def load_selected_hit_Q_and_totQ(hits_path: str, effq_path: str) -> tuple[np.ndarray, np.ndarray]:
    """Return (hit Q, hit totQ) for pixels matched with effq (selected hits)."""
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

    hit_Q_list, hit_totQ_list = [], []
    for ke in keys_e:
        if ke in keys_h:
            q, tq = keys_h[ke]
            hit_Q_list.append(q)
            hit_totQ_list.append(tq)
    return np.array(hit_Q_list), np.array(hit_totQ_list)


def main():
    pairs = {
        "center": ("center_muon_TREDsim_hits.root", "center_muon_TREDsim_effq.root"),
        "3cm": ("zdeg_3cm_muon_TREDsim_hits.root", "zdeg_3cm_muon_TREDsim_effq.root"),
        "5cm": ("zdeg_5cm_muon_TREDsim_hits.root", "zdeg_5cm_muon_TREDsim_effq.root"),
        "7cm": ("zdeg_7cm_muon_TREDsim_hits.root", "zdeg_7cm_muon_TREDsim_effq.root"),
    }
    data_Q = {}
    data_totQ = {}
    for label, (hfn, efn) in pairs.items():
        hp = os.path.join(DATADIR, hfn)
        ep = os.path.join(DATADIR, efn)
        if os.path.exists(hp) and os.path.exists(ep):
            q, tq = load_selected_hit_Q_and_totQ(hp, ep)
            data_Q[label] = q
            data_totQ[label] = tq
            print(f"  {label}: n={len(q)} (selected)")
        else:
            print(f"  {label}: file not found {hp} or {ep}")

    if len(data_Q) < 2:
        print("Need at least 2 datasets")
        return

    os.makedirs(OUTDIR, exist_ok=True)
    bins = np.linspace(0, 50, 121)
    colors = {"center": "tab:red", "3cm": "tab:blue", "5cm": "tab:orange", "7cm": "tab:green"}
    labels_order = ["center", "3cm", "5cm", "7cm"]

    # Plot 1: Q
    fig, ax = plt.subplots(figsize=(8, 5))
    for label in labels_order:
        if label in data_Q:
            ax.hist(
                data_Q[label], bins=bins, histtype="step", color=colors[label],
                linewidth=1.5, label=f"{label} (n={len(data_Q[label])})", density=False
            )
    ax.set_xlabel("Selected hit Q (ke)")
    ax.set_ylabel("Counts")
    ax.set_title("Selected hit Q (pixel-matched): center vs 3cm vs 5cm vs 7cm from cathode (0° tracks)")
    ax.legend()
    ax.set_xlim(0, 50)
    fig.tight_layout()
    outpath_q = os.path.join(OUTDIR, "hits_Q_compare_center_3cm_5cm_7cm.png")
    fig.savefig(outpath_q, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath_q}")

    # Plot 2: totQ
    fig, ax = plt.subplots(figsize=(8, 5))
    for label in labels_order:
        if label in data_totQ:
            ax.hist(
                data_totQ[label], bins=bins, histtype="step", color=colors[label],
                linewidth=1.5, label=f"{label} (n={len(data_totQ[label])})", density=False
            )
    ax.set_xlabel("Selected hit totQ (ke)")
    ax.set_ylabel("Counts")
    ax.set_title("Selected hit totQ (pixel-matched): center vs 3cm vs 5cm vs 7cm from cathode (0° tracks)")
    ax.legend()
    ax.set_xlim(0, 50)
    fig.tight_layout()
    outpath_totq = os.path.join(OUTDIR, "hits_totQ_compare_center_3cm_5cm_7cm.png")
    fig.savefig(outpath_totq, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath_totq}")

if __name__ == "__main__":
    main()
