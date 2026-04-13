#!/usr/bin/env python3
"""
Group B angle comparison: fit each hit totQ histogram with Gaussian,
plot peak positions and vertical line at Q=5 for comparison.

Group B = pixels with effq totQ < 5.
Uses same data loading as compare_by_angle.

Usage:
  uv run groupBanalysis.py datadir
  uv run groupBanalysis.py /path/to/angled_tests
"""

import argparse
import glob
import os
import re
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

from analyze_events import (
    load_root_hits,
    _merge_hits_effq_both,
    EFFQ_THRESH,
)


def find_angle_pairs(datadir: str, angles: list[str] | None = None) -> list[tuple[str, str, str]]:
    """Find (hits_path, effq_path, angle_label) for each angle."""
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

    def _order(a):
        if a.lower() == "zdeg":
            return -1
        n = int(re.search(r"\d+", a).group()) if re.search(r"\d+", a) else 999
        return n

    found.sort(key=lambda x: _order(x[2]))
    return found


def gaussian_pdf(x, mu, sigma):
    """Normalized Gaussian PDF (integral=1)."""
    return np.exp(-0.5 * ((x - mu) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))


def gaussian_scaled(x, amp, mu, sigma):
    """Scaled Gaussian: amp * exp(-(x-mu)^2/(2*sigma^2)). Peak = amp at x=mu."""
    return amp * np.exp(-0.5 * ((x - mu) / sigma) ** 2)


def fit_gaussian_to_hist(bin_centers, hist_density, p0=None):
    """
    Fit Gaussian to histogram via least squares. Uses scaled form A*exp(...)
    so amplitude can match peak height. Returns (mu, sigma, amp).
    Peak position = mu.
    """
    valid = np.isfinite(hist_density) & (hist_density > 0)
    if np.sum(valid) < 3:
        return None
    x = bin_centers[valid]
    y = hist_density[valid]
    if p0 is None:
        peak_idx = np.argmax(y)
        mu0 = x[peak_idx]
        amp0 = y[peak_idx]
        sig0 = 1.0
        p0 = (amp0, mu0, sig0)
    try:
        popt, _ = curve_fit(
            gaussian_scaled,
            x,
            y,
            p0=p0,
            bounds=([0, 0, 0.1], [np.inf, 10, 5]),
            maxfev=10000,
        )
        return (popt[1], popt[2], popt[0])  # (mu, sigma, amp)
    except Exception:
        return None


def main():
    parser = argparse.ArgumentParser(
        description="Group B: Gaussian fit, peak position, Q=5 reference line."
    )
    parser.add_argument("datadir", help="Directory with *deg*_hits.root and *_effq.root")
    parser.add_argument(
        "--angles",
        nargs="+",
        help="Angle labels to include",
    )
    parser.add_argument(
        "--no-io-group-correction",
        action="store_true",
        help="Skip io_group correction",
    )
    parser.add_argument(
        "-o", "--output",
        default=None,
        help="Output directory",
    )
    args = parser.parse_args()

    pairs = find_angle_pairs(args.datadir, args.angles)
    if not pairs:
        raise FileNotFoundError(f"No hits/effq pairs found in {args.datadir}")

    outdir = args.output or os.path.join(os.path.dirname(__file__), "output")
    os.makedirs(outdir, exist_ok=True)

    # 피팅 구간: 0~10. 표시 히스토그램: 0~50.
    bin_edges_fit = np.linspace(0, 10, 81)
    bin_centers = (bin_edges_fit[:-1] + bin_edges_fit[1:]) / 2
    bin_edges_display = np.linspace(0, 20, 101)

    # Group B data per angle + histogram-based Gaussian fit (both Q and totQ)
    data_b_Q = {}
    data_b_totQ = {}
    fit_params_Q = {}
    fit_params_totQ = {}

    for hits_path, effq_path, angle_label in pairs:
        hits_data = load_root_hits(hits_path, apply_io_group_correction=not args.no_io_group_correction)
        effq_data = load_root_hits(effq_path, apply_io_group_correction=not args.no_io_group_correction)
        hit_Q, hit_totQ, effq_totQ, _ = _merge_hits_effq_both(hits_data, effq_data)
        if len(hit_Q) == 0:
            continue
        mask_b = effq_totQ < EFFQ_THRESH
        q_b_Q = hit_Q[mask_b]
        q_b_totQ = hit_totQ[mask_b]
        data_b_Q[angle_label] = q_b_Q
        data_b_totQ[angle_label] = q_b_totQ

        for q_b, fit_params in [(q_b_Q, fit_params_Q), (q_b_totQ, fit_params_totQ)]:
            if len(q_b) == 0:
                continue
            hist_density, _ = np.histogram(q_b, bins=bin_edges_fit, density=True)
            params = fit_gaussian_to_hist(bin_centers, hist_density)
            if params:
                mu, sigma, amp = params
                fit_params[angle_label] = (mu, sigma, amp)
                print(f"  {angle_label} ({'Q' if fit_params is fit_params_Q else 'totQ'}): n={len(q_b)}, peak μ={mu:.3f}, σ={sigma:.3f}")
            else:
                mu, sigma = np.mean(q_b), np.std(q_b) or 0.5
                fit_params[angle_label] = (mu, sigma, None)
                print(f"  {angle_label} ({'Q' if fit_params is fit_params_Q else 'totQ'}): n={len(q_b)}, fallback μ={mu:.3f}")

    def _draw_groupB_figure(data_b, fit_params, hit_label, fname_suffix):
        dev_params = {}
        print(f"\n  [편차: {hit_label}, Σ(q-μ)²/N (μ 기준)]")
        for angle_label, q_arr in data_b.items():
            if angle_label not in fit_params or len(q_arr) == 0:
                continue
            mu = fit_params[angle_label][0]
            q_above = q_arr[q_arr > mu]
            q_below = q_arr[q_arr < mu]
            dev_above = np.mean((q_above - mu) ** 2) if len(q_above) > 0 else np.nan
            dev_below = np.mean((mu - q_below) ** 2) if len(q_below) > 0 else np.nan
            dev_params[angle_label] = (dev_above, dev_below)
            print(f"    {angle_label}: μ={mu:.3f} | Q>μ Σ(q-μ)²/N={dev_above:.4f} | Q<μ Σ(μ-q)²/N={dev_below:.4f}")

        colors = plt.cm.tab10(np.linspace(0, 1, max(len(data_b), 1)))
        fig, ax = plt.subplots(figsize=(9, 6))
        for i, (angle_label, q_arr) in enumerate(data_b.items()):
            if len(q_arr) == 0:
                continue
            c = colors[i % len(colors)]
            alpha_hist = 0.3 if angle_label == "90deg" else 1.0
            alpha_gauss = 0.3 if angle_label == "90deg" else 1.0
            ax.hist(q_arr, bins=bin_edges_display, histtype="step", color=c, linewidth=1.0, linestyle="--",
                    alpha=alpha_hist, label=f"{angle_label} (μ={fit_params.get(angle_label, (0, 0, None))[0]:.3f})", density=True)
            if angle_label in fit_params:
                fp = fit_params[angle_label]
                mu, sigma, amp = fp[0], fp[1], fp[2] if len(fp) > 2 else None
                x_plot = np.linspace(0, 10, 300)
                curve = gaussian_scaled(x_plot, amp, mu, sigma) if amp is not None else gaussian_pdf(x_plot, mu, sigma)
                ax.plot(x_plot, curve, color=c, linestyle="-", linewidth=1.8, alpha=alpha_gauss)
        ax.axvline(5, color="black", linestyle="-", linewidth=1.5, label="Q=5")
        ax.set_xlabel(f"Q (hit {hit_label})")
        ax.set_ylabel("Density (area=1)")
        ax.set_title(f"Group B (effq totQ < {EFFQ_THRESH}): Gaussian fit, peak vs Q=5")
        ax.legend()
        ax.grid(True, alpha=0.3)
        ax.set_xlim(0, 20)
        ax.set_ylim(bottom=0)
        lines = ["Σ(q-μ)²/N (μ ref)", "-" * 22]
        for angle_label in data_b.keys():
            if angle_label not in dev_params:
                continue
            mu = fit_params[angle_label][0]
            da, db = dev_params[angle_label]
            lines.append(f"{angle_label}: μ={mu:.2f}  Q>μ:{da:.2f}  Q<μ:{db:.2f}")
        ax.text(0.98, 0.98, "\n".join(lines), transform=ax.transAxes, fontsize=8,
                verticalalignment="top", horizontalalignment="right",
                bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.9, edgecolor="gray"))
        fig.tight_layout()
        outpath = os.path.join(outdir, f"groupB_compare_gauss_{fname_suffix}.png")
        fig.savefig(outpath, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved {outpath}")

    _draw_groupB_figure(data_b_Q, fit_params_Q, "Q", "Q")
    _draw_groupB_figure(data_b_totQ, fit_params_totQ, "totQ", "totQ")


if __name__ == "__main__":
    main()
