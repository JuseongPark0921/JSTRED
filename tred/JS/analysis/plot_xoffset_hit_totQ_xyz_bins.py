#!/usr/bin/env python3
"""
3D scatter: one TPC (``--io-group``) in **nominal Geant4 coordinates** — fixed
``prepare_pgun_angled.BOUNDARIES`` wireframe + fixed zdeg track from
``center/pgun_mu_zdeg_3p00GeV.mac`` — and hits colored by totQ bin inside that box.

ROOT hits from the xoffset pipeline have ``x`` shifted by ``convert_pgun``:
``x_root = x_nominal + xoffset_cm * drift_dir``. This script maps hits back to
nominal frame for plotting: ``x_nom = x_root - xoffset_cm * drift_dir`` (same
``tpc_direction`` as ``MuonLArSim/convert_pgun.py``), so Q-binned points sit in
the same frame as the **unmoved** box and track. y, z unchanged.

Default: **xoffset = 0 cm only** (center / no drift shift in convert). Use
``--all-xoffsets`` to combine all TARGET_XOFF_CM files, or ``--one-offset CM`` for
a single non-zero offset.

**io_group:** ROOT stores **raw** TPC indices **0..7** (same as macro io_group 1..8 →
index ``ig-1``). This script loads hits **without** ``correct_io_group`` so filters,
TPC boxes, drift direction, and zdeg tracks all use the same indexing as
``prepare_pgun_angled`` / ``convert_pgun``.

Also writes ``hit_totQ_xz_compare_io{N}.png``: **(x,z)** scatter (nominal **x**) comparing
``10 < totQ < 15`` ke vs ``totQ >= 15`` ke, with TPC **xz** outline and zdeg **gun**
position (track runs along **+y**, out of the xz plane). Default **z** axis **[30, 40] cm**
(``--yz-zmin`` / ``--yz-zmax``); ``--yz-z-auto`` uses full data range. Use ``--no-yz-compare`` to skip.

Saves: output/xoffset/hit_totQ_xyz_bins_io{N}.png (or ``hit_totQ_xyz_bins.png`` if --io-group -1)
"""
from __future__ import annotations

import argparse
import os

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 — registers 3d projection

from analyze_events import load_root_hits, _filter_tindex0, _pixel_key
from plot_xoffset_hit_totQ_compare import DATADIR, OUTDIR, TARGET_XOFF_CM, find_pairs

_TOL = 1e-6

# Same as MuonLArSim/convert_pgun.py tpc_direction (index 0..7 = ROOT raw io_group)
TPC_DRIFT_DIRECTION: tuple[int, ...] = (-1, 1, -1, 1, -1, 1, -1, 1)

# Same as MuonLArSim/prepare_pgun_angled.BOUNDARIES: [x anode/cathode], [y], [z] in cm
BOUNDARIES = np.array(
    [
        [[3.069, 33.34125], [-62.076, 62.076], [2.462, 64.538]],
        [[63.931, 33.65875], [-62.076, 62.076], [2.462, 64.538]],
        [[3.069, 33.34125], [-62.076, 62.076], [-64.538, -2.462]],
        [[63.931, 33.65875], [-62.076, 62.076], [-64.538, -2.462]],
        [[-63.931, -33.65875], [-62.076, 62.076], [2.462, 64.538]],
        [[-3.069, -33.34125], [-62.076, 62.076], [2.462, 64.538]],
        [[-63.931, -33.65875], [-62.076, 62.076], [-64.538, -2.462]],
        [[-3.069, -33.34125], [-62.076, 62.076], [-64.538, -2.462]],
    ]
)

# Gun (x, z) in cm for io_group 1..8 from center/pgun_mu_zdeg_3p00GeV.mac;
# direction is (0, 1, 0) for all (zdeg toward anode).
ZDEG_GUN_XZ_CM: list[tuple[float, float]] = [
    (18.205125000000002, 33.5),
    (48.794875, 33.5),
    (18.205125000000002, -33.5),
    (48.794875, -33.5),
    (-48.794875, 33.5),
    (-18.205125000000002, 33.5),
    (-48.794875, -33.5),
    (-18.205125000000002, -33.5),
]


def _cm_in_targets(cm: float) -> bool:
    return any(abs(cm - t) < _TOL for t in TARGET_XOFF_CM)


def load_hit_totQ_xyz(
    hits_path: str, effq_path: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Pixel-matched hits: totQ, (x,y,z), and **raw** io_group (0..7) per matched pixel."""
    hits_data = load_root_hits(hits_path, apply_io_group_correction=False)
    effq_data = load_root_hits(effq_path, apply_io_group_correction=False)
    hits_data = _filter_tindex0(hits_data)
    effq_data = _filter_tindex0(effq_data)

    h_eid = hits_data["event_id"]
    h_ig = hits_data["io_group"]
    h_y, h_z = hits_data["y"], hits_data["z"]
    h_x = hits_data["x"]
    h_Q = hits_data.get("Q", np.zeros(len(h_eid)))
    h_totQ = hits_data.get("totQ", h_Q)

    e_eid = effq_data["event_id"]
    e_ig = effq_data["io_group"]
    e_y, e_z = effq_data["y"], effq_data["z"]

    keys_h = {
        k: (tq, x, y, z)
        for k, tq, x, y, z in zip(
            _pixel_key(h_eid, h_ig, h_y, h_z), h_totQ, h_x, h_y, h_z
        )
    }
    keys_e = _pixel_key(e_eid, e_ig, e_y, e_z)

    tq_list, x_list, y_list, z_list, ig_list = [], [], [], [], []
    for ke in keys_e:
        if ke in keys_h:
            tq, x, y, z = keys_h[ke]
            tq_list.append(tq)
            x_list.append(x)
            y_list.append(y)
            z_list.append(z)
            ig_list.append(int(ke[1]))
    return (
        np.asarray(tq_list, dtype=np.float64),
        np.asarray(x_list, dtype=np.float64),
        np.asarray(y_list, dtype=np.float64),
        np.asarray(z_list, dtype=np.float64),
        np.asarray(ig_list, dtype=np.int32),
    )


def bin_masks(totq: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Bins: [0,10), [10,15)."""
    m0 = (totq >= 0.0) & (totq < 10.0)
    m1 = (totq >= 10.0) & (totq < 15.0)
    return m0, m1


def bin_masks_q_compare(totq: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """10 < totQ < 15 vs totQ >= 15 (hit totQ from ROOT)."""
    m_mid = (totq > 10.0) & (totq < 15.0)
    m_hi = totq >= 15.0
    return m_mid, m_hi


def plot_xz_totq_compare(
    xs_nom: np.ndarray,
    zs: np.ndarray,
    totq: np.ndarray,
    outpath: str,
    *,
    title: str,
    tpc_index: int | None,
    zlim: tuple[float, float] | None = (30.0, 40.0),
) -> None:
    """2D (x, z) scatter in nominal x: 10 < totQ < 15 vs totQ >= 15; TPC xz outline + zdeg gun (x0,z0).

    ``zlim`` sets the vertical (z) axis range in cm; ``None`` = auto from data + equal aspect.
    """
    m_mid, m_hi = bin_masks_q_compare(totq)
    fig, ax = plt.subplots(figsize=(8, 7))
    if np.any(m_mid):
        ax.scatter(
            xs_nom[m_mid],
            zs[m_mid],
            c="tab:blue",
            s=10,
            alpha=0.4,
            label=rf"$10 < \mathrm{{totQ}} < 15$ ke (n={np.sum(m_mid)})",
        )
    if np.any(m_hi):
        ax.scatter(
            xs_nom[m_hi],
            zs[m_hi],
            c="tab:orange",
            s=12,
            alpha=0.45,
            label=rf"$\mathrm{{totQ}} \geq 15$ ke (n={np.sum(m_hi)})",
        )
    if tpc_index is not None and 0 <= tpc_index < len(BOUNDARIES):
        b = BOUNDARIES[tpc_index]
        xmin, xmax = float(min(b[0])), float(max(b[0]))
        zmin, zmax = float(min(b[2])), float(max(b[2]))
        ax.plot(
            [xmin, xmax, xmax, xmin, xmin],
            [zmin, zmin, zmax, zmax, zmin],
            color="dimgray",
            linewidth=1.2,
            linestyle="-",
            label="TPC xz outline (prepare_pgun)",
        )
        x0, z0 = ZDEG_GUN_XZ_CM[tpc_index]
        ax.scatter(
            [x0],
            [z0],
            c="red",
            s=120,
            marker="*",
            zorder=6,
            label="zdeg gun (x, z); track along +y",
        )
    ax.set_xlabel("x (cm), nominal Geant4")
    ax.set_ylabel("z (cm)")
    ax.set_title(title)
    if zlim is not None:
        lo, hi = float(zlim[0]), float(zlim[1])
        if lo < hi:
            ax.set_ylim(lo, hi)
        ax.set_aspect("auto")
    else:
        ax.set_aspect("equal", adjustable="box")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def hits_to_nominal_x(
    xs: np.ndarray,
    xoffset_cm: np.ndarray,
    *,
    drift_dir: int,
) -> np.ndarray:
    """Undo convert_pgun x-shift: x_nom = x_root - xoffset_cm * drift_dir."""
    return np.asarray(xs, dtype=np.float64) - np.asarray(xoffset_cm, dtype=np.float64) * float(
        drift_dir
    )


def hits_to_nominal_x_mixed(
    xs: np.ndarray,
    xoffset_cm: np.ndarray,
    ios: np.ndarray,
) -> np.ndarray:
    """Per-hit drift direction from raw io_group 0..7 (for --io-group -1)."""
    out = np.asarray(xs, dtype=np.float64).copy()
    xoff = np.asarray(xoffset_cm, dtype=np.float64)
    for i in range(len(out)):
        tpc = int(ios[i])
        if not (0 <= tpc < len(TPC_DRIFT_DIRECTION)):
            continue
        d = float(TPC_DRIFT_DIRECTION[tpc])
        out[i] -= xoff[i] * d
    return out


def draw_zdeg_tracks_3d(
    ax,
    y_lo: float,
    y_hi: float,
    tpc_index: int | None,
) -> None:
    """+y zdeg track at nominal (x,z). tpc_index 0..7 = ROOT raw io_group; None = all TPCs."""
    if tpc_index is not None:
        if not (0 <= tpc_index < len(ZDEG_GUN_XZ_CM)):
            return
        lines = [ZDEG_GUN_XZ_CM[tpc_index]]
    else:
        lines = ZDEG_GUN_XZ_CM
    for x0, z0 in lines:
        ax.plot(
            [x0, x0],
            [y_lo, y_hi],
            [z0, z0],
            color="red",
            linewidth=1.8,
            alpha=0.95,
            zorder=5,
        )


def draw_tpc_wireframe_box(
    ax,
    b: np.ndarray,
    *,
    color: str = "dimgray",
    linewidth: float = 1.1,
    linestyle: str = "-",
) -> None:
    """Wireframe of one TPC: nominal ``prepare_pgun`` BOUNDARIES (no drift shift)."""
    xmin, xmax = float(min(b[0])), float(max(b[0]))
    ymin, ymax = float(min(b[1])), float(max(b[1]))
    zmin, zmax = float(min(b[2])), float(max(b[2]))
    kw = dict(color=color, linewidth=linewidth, linestyle=linestyle, alpha=0.9)
    xs = [xmin, xmax, xmax, xmin, xmin]
    ys = [ymin, ymin, ymax, ymax, ymin]
    ax.plot(xs, ys, [zmin] * 5, **kw)
    ax.plot(xs, ys, [zmax] * 5, **kw)
    for x0, y0 in ((xmin, ymin), (xmax, ymin), (xmax, ymax), (xmin, ymax)):
        ax.plot([x0, x0], [y0, y0], [zmin, zmax], **kw)


def main() -> int:
    p = argparse.ArgumentParser(description="3D scatter of hit totQ bins (xoffset datas)")
    p.add_argument(
        "--datadir",
        default=DATADIR,
        help=f"ROOT pair directory (default: {DATADIR})",
    )
    p.add_argument(
        "--outdir",
        default=OUTDIR,
        help=f"Output PNG directory (default: {OUTDIR})",
    )
    p.add_argument(
        "--one-offset",
        type=float,
        default=0.0,
        metavar="CM",
        help="Only use ROOT files for this xoffset (cm). Default: 0 (center, no offset).",
    )
    p.add_argument(
        "--all-xoffsets",
        action="store_true",
        help="Use every xoffset under TARGET_XOFF_CM (overrides --one-offset).",
    )
    p.add_argument(
        "--no-track-lines",
        action="store_true",
        help="Do not draw Geant4 zdeg track lines (red).",
    )
    p.add_argument(
        "--io-group",
        type=int,
        default=0,
        metavar="N",
        help="ROOT raw TPC index 0..7 (same as macro io_group 1..8 minus 1). "
        "Use -1 for all. Default: 0 (first TPC).",
    )
    p.add_argument(
        "--no-box",
        action="store_true",
        help="Do not draw TPC wireframe from prepare_pgun BOUNDARIES.",
    )
    p.add_argument(
        "--no-yz-compare",
        action="store_true",
        help="Do not save the extra (x,z) 2D totQ comparison figure.",
    )
    p.add_argument(
        "--yz-zmin",
        type=float,
        default=30.0,
        help="yz plot: z axis (vertical) minimum (cm). Default: 30.",
    )
    p.add_argument(
        "--yz-zmax",
        type=float,
        default=40.0,
        help="yz plot: z axis (vertical) maximum (cm). Default: 40.",
    )
    p.add_argument(
        "--yz-z-auto",
        action="store_true",
        help="yz plot: auto z limits and equal y/z aspect (ignore --yz-zmin/--yz-zmax).",
    )
    args = p.parse_args()

    if args.io_group < -1 or args.io_group > 7:
        print("ERROR: --io-group must be -1 or 0..7 (ROOT raw TPC index)")
        return 1
    if not args.yz_z_auto and args.yz_zmin >= args.yz_zmax:
        print("ERROR: require --yz-zmin < --yz-zmax (or use --yz-z-auto)")
        return 1

    datadir = args.datadir
    if not os.path.isdir(datadir):
        print(f"No directory: {datadir}")
        return 1

    all_pairs = find_pairs(datadir)
    pairs = [(hp, ep, cm) for hp, ep, cm in all_pairs if _cm_in_targets(cm)]
    if not args.all_xoffsets:
        pairs = [(hp, ep, cm) for hp, ep, cm in pairs if abs(cm - args.one_offset) < _TOL]
    if len(pairs) < 1:
        print(
            f"No ROOT pairs in {datadir} (check TARGET_XOFF_CM, --one-offset, or --all-xoffsets)"
        )
        return 1

    totq_all, x_all, y_all, z_all, ig_all, xoff_all = [], [], [], [], [], []
    for hp, ep, cm in pairs:
        tq, x, y, z, ig = load_hit_totQ_xyz(hp, ep)
        print(f"  xoff {cm:g} cm: n={len(tq)} matched pixels (before io_group filter)")
        totq_all.append(tq)
        x_all.append(x)
        y_all.append(y)
        z_all.append(z)
        ig_all.append(ig)
        xoff_all.append(np.full(len(tq), cm, dtype=np.float64))

    totq = np.concatenate(totq_all) if totq_all else np.array([])
    xs = np.concatenate(x_all) if x_all else np.array([])
    ys = np.concatenate(y_all) if y_all else np.array([])
    zs = np.concatenate(z_all) if z_all else np.array([])
    ios = np.concatenate(ig_all) if ig_all else np.array([], dtype=np.int32)
    xoffs = np.concatenate(xoff_all) if xoff_all else np.array([])

    if len(totq) == 0:
        print("No matched pixels.")
        return 1

    if args.io_group >= 0:
        sel = ios == args.io_group
        totq, xs, ys, zs, xoffs, ios = (
            totq[sel],
            xs[sel],
            ys[sel],
            zs[sel],
            xoffs[sel],
            ios[sel],
        )
        print(f"  After io_group == {args.io_group}: n={len(totq)}")
    if len(totq) == 0:
        print("No hits left after io_group filter.")
        return 1

    # Nominal Geant4 frame: box & track stay fixed; undo convert_pgun x drift on hits
    if args.io_group >= 0:
        drift_dir = TPC_DRIFT_DIRECTION[args.io_group]
        xs_plot = hits_to_nominal_x(xs, xoffs, drift_dir=drift_dir)
        print(
            f"  Nominal x: x' = x_root - xoffset_cm * drift_dir "
            f"(drift_dir={drift_dir} for ROOT io_group {args.io_group})"
        )
    else:
        xs_plot = hits_to_nominal_x_mixed(xs, xoffs, ios)
        print("  Nominal x: per-hit drift_dir from raw io_group 0..7")

    m0, m1 = bin_masks(totq)
    labels = [
        r"$0 \leq \mathrm{totQ} < 10$ ke",
        r"$10 \leq \mathrm{totQ} < 15$ ke",
    ]
    masks = [m0, m1]
    colors = ["tab:blue", "tab:orange"]
    sizes = [8, 8]

    y_lo, y_hi = float(np.min(ys)), float(np.max(ys))

    os.makedirs(args.outdir, exist_ok=True)
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection="3d")
    if not args.no_box and args.io_group >= 0:
        draw_tpc_wireframe_box(ax, BOUNDARIES[args.io_group])
    for mask, lab, c, s in zip(masks, labels, colors, sizes):
        ax.scatter(
            xs_plot[mask],
            ys[mask],
            zs[mask],
            c=c,
            s=s,
            alpha=0.35,
            depthshade=True,
            label=f"{lab} (n={np.sum(mask)})",
        )
    if not args.no_track_lines:
        track_tpc = args.io_group if args.io_group >= 0 else None
        draw_zdeg_tracks_3d(ax, y_lo, y_hi, track_tpc)

    ax.set_xlabel("x (cm), nominal Geant4")
    ax.set_ylabel("y (cm)")
    ax.set_zlabel("z (cm)")
    if args.all_xoffsets:
        off_lab = "all TARGET xoffsets (hits → nominal)"
    else:
        off_lab = f"xoffset = {args.one_offset:g} cm"
    ig_lab = "all io_group" if args.io_group < 0 else f"io_group {args.io_group} (ROOT raw 0..7)"
    ax.set_title(f"Q-binned hits vs zdeg track in TPC ({ig_lab}), nominal frame — {off_lab}")
    leg_handles, leg_labels = ax.get_legend_handles_labels()
    if not args.no_box and args.io_group >= 0:
        leg_handles.append(
            Line2D([0], [0], color="dimgray", linewidth=1.1, linestyle="-", label="TPC box (prepare_pgun)")
        )
        leg_labels.append("TPC box (prepare_pgun)")
    if not args.no_track_lines:
        tlab = (
            "Geant4 zdeg track (+y), all TPCs"
            if args.io_group < 0
            else f"zdeg track (+y), ROOT io_group {args.io_group}"
        )
        leg_handles.append(Line2D([0], [0], color="red", linewidth=1.8, label=tlab))
        leg_labels.append(tlab)
    ax.legend(leg_handles, leg_labels, loc="upper left", fontsize=8)
    fig.tight_layout()
    fname = (
        "hit_totQ_xyz_bins.png"
        if args.io_group < 0
        else f"hit_totQ_xyz_bins_io{args.io_group}.png"
    )
    outpath = os.path.join(args.outdir, fname)
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")

    if not args.no_yz_compare and args.io_group >= 0:
        xz_path = os.path.join(args.outdir, f"hit_totQ_xz_compare_io{args.io_group}.png")
        zlim = None if args.yz_z_auto else (args.yz_zmin, args.yz_zmax)
        zlim_note = "z auto" if zlim is None else f"z=[{zlim[0]:g},{zlim[1]:g}] cm"
        xz_title = (
            f"(x,z) hit totQ: $10 < Q < 15$ vs $Q \\geq 15$ ke — "
            f"io_group {args.io_group} — {off_lab} — {zlim_note}"
        )
        plot_xz_totq_compare(
            xs_plot,
            zs,
            totq,
            xz_path,
            title=xz_title,
            tpc_index=args.io_group,
            zlim=zlim,
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
