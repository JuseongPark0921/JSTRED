"""
Main execution script for the unfolding workflow.
"""

from __future__ import annotations

from datetime import datetime

import numpy as np

import config
from unfolding.data_loader import load_charge_from_path, load_charge_angled_tests
from unfolding.tuning_log import TUNING_LOG_PATH, append_run as log_tuning
from unfolding.auto_tune import tune_alpha, tune_alpha_sigma
from unfolding.histogram import build_histogram
from unfolding.response import build_response_matrix, summarize_response_matrix
from unfolding.lasso_unfold import unfold_lasso
from unfolding.diagnostics import refold, residual_metrics
from unfolding.plotting import plot_unfold_result


def generate_toy_data() -> np.ndarray:
    """
    Generate toy measured charge samples for pipeline testing.

    Returns
    -------
    q_meas : np.ndarray
        Simulated measured charge samples.
    """
    rng = np.random.default_rng(config.TOY_RANDOM_SEED)

    q_true = rng.uniform(
        config.TOY_TRUE_LOW,
        config.TOY_TRUE_HIGH,
        size=config.TOY_N_SAMPLES,
    )

    q_meas = q_true + rng.normal(
        loc=0.0,
        scale=config.SIGMA,
        size=q_true.shape[0],
    )

    # Keep only physically non-negative measured charge
    q_meas = q_meas[q_meas >= 0.0]
    return q_meas


def load_input_charge(
    angles: list[str] | None = None,
    thresholds: list[str] | None = None,
) -> np.ndarray:
    """
    Load charge samples according to INPUT_MODE and DATA_SOURCE.

    For angled_tests with specific (angle, threshold), pass them explicitly.
    """
    if config.INPUT_MODE == "toy":
        return generate_toy_data()

    if config.INPUT_MODE == "real":
        source = getattr(config, "DATA_SOURCE", "single")
        if source == "angled_tests":
            ang = angles if angles is not None else config.ANGLES
            thres = thresholds if thresholds is not None else config.THRESHOLDS
            data = load_charge_angled_tests(
                config.ANGLED_TESTS_DIR,
                angles=ang,
                thresholds=thres,
                use_effq=getattr(config, "DATA_USE_EFFQ", False),
            )
            q_list = list(data.values())
            return np.concatenate(q_list) if len(q_list) > 1 else q_list[0]

        pattern = getattr(config, "DATA_PATTERN", None)
        use_effq = getattr(config, "DATA_USE_EFFQ", False)
        return load_charge_from_path(
            config.DATA_PATH,
            use_effq=use_effq,
            pattern=pattern,
        )

    raise NotImplementedError(
        f"Unsupported INPUT_MODE: {config.INPUT_MODE}. "
        "Use 'toy' or 'real'."
    )


def run_unfold_pipeline(
    q_hits: np.ndarray,
    condition_label: str | None = None,
    show_plot: bool | None = None,
    alpha: float | None = None,
    sigma: float | None = None,
    alpha_suffix: str = "",
    run_timestamp: str | None = None,
) -> dict:
    """
    Run full unfolding pipeline for one dataset.
    condition_label: used for plot title and output filename (e.g. "0deg_5ke").
    alpha: override config.ALPHA when provided.
    alpha_suffix: appended to condition for figure naming during alpha scan (e.g. "_a0.1").
    Returns dict of metrics for tuning log.
    """
    show = config.SHOW_PLOT if show_plot is None else show_plot
    a = alpha if alpha is not None else config.ALPHA
    sig = sigma if sigma is not None else config.SIGMA
    sigma_ke = sig / 1000.0 if config.Q_UNIT == "ke" else sig

    M, edges, centers, bin_width = build_histogram(
        q_hits=q_hits,
        qmin=config.QMIN,
        qmax=config.QMAX,
        nbins=config.NBINS,
    )

    R = build_response_matrix(
        bin_centers=centers,
        sigma=sigma_ke,
        normalize=config.NORMALIZE_RESPONSE,
    )

    S, _ = unfold_lasso(
        M=M,
        R=R,
        alpha=a,
        max_iter=config.MAX_ITER,
        tol=config.TOL,
    )

    M_pred = refold(R, S)
    metrics = residual_metrics(M, M_pred)

    print(f"  n_samples={len(q_hits)}, sum_M={M.sum():.0f}, "
          f"nonzero_S={np.count_nonzero(S)}, l2_norm={metrics['l2_norm']:.2f}")

    fig_name = config.FIGURE_NAME
    ts = run_timestamp or datetime.now().strftime("%Y%m%d_%H%M%S")
    label_full = (condition_label or "") + alpha_suffix
    stem, ext = fig_name.rsplit(".", 1) if "." in fig_name else (fig_name, "png")
    parts = [stem, ts]
    if label_full:
        parts.append(label_full)
    fig_name = "_".join(parts) + f".{ext}"
    figure_path = config.OUTPUT_DIR / fig_name
    fig_rel = str(config.OUTPUT_DIR.name + "/" + fig_name) if config.SAVE_FIGURE else ""

    title_suffix = f" | {label_full}" if label_full else ""
    plot_unfold_result(
        bin_centers=centers,
        M=M,
        S=S,
        M_pred=M_pred,
        title=f"Lasso unfolding | sigma={sig}e, alpha={a}{title_suffix}",
        save_path=figure_path if config.SAVE_FIGURE else None,
        show=show,
    )
    if config.SAVE_FIGURE:
        print(f"  Saved: {figure_path}")

    cond = condition_label or "single"
    if alpha_suffix:
        cond = cond + alpha_suffix
    return {
        "condition": cond,
        "alpha": a,
        "n_samples": len(q_hits),
        "sum_M": float(M.sum()),
        "nonzero_S": int(np.count_nonzero(S)),
        "l2_norm": float(metrics["l2_norm"]),
        "mse": float(metrics["mse"]),
        "mae": float(metrics["mae"]),
        "sum_M_pred": float(metrics["sum_M_pred"]),
        "figure": fig_rel,
    }


def main() -> None:
    """
    Run the full unfolding pipeline.
    """
    print("=" * 72)
    print("Starting unfolding workflow")
    print("=" * 72)
    run_ts = datetime.now().strftime("%Y%m%d_%H%M%S")

    source = getattr(config, "DATA_SOURCE", "single")
    if config.INPUT_MODE == "real" and source == "angled_tests":
        data = load_charge_angled_tests(
            config.ANGLED_TESTS_DIR,
            angles=config.ANGLES,
            thresholds=config.THRESHOLDS,
            use_effq=getattr(config, "DATA_USE_EFFQ", False),
        )
        alphas = getattr(config, "ALPHA_TUNE", None) or []
        alphas = [a for a in alphas if isinstance(a, (int, float))]
        auto_tune = getattr(config, "AUTO_TUNE", False)
        auto_tune_alpha = getattr(config, "AUTO_TUNE_ALPHA", False)
        tune_metric = getattr(config, "AUTO_TUNE_METRIC", "mse")

        sigma_tune = getattr(config, "SIGMA_TUNE", None) or []
        sigma_tune = [s for s in sigma_tune if isinstance(s, (int, float))]
        best_sigma_override = None

        # Sigma tune: search sigma with fixed alpha. Alpha tune: search alpha with fixed sigma.
        do_sigma_tune = auto_tune and sigma_tune
        do_alpha_tune = auto_tune and auto_tune_alpha and alphas

        if do_sigma_tune:
            q_tune = next(iter(data.values()))
            best_alpha, best_sigma, tune_info = tune_alpha_sigma(
                q_tune,
                alpha_candidates=[config.ALPHA],
                sigma_candidates=sigma_tune,
                qmin=config.QMIN,
                qmax=config.QMAX,
                nbins=config.NBINS,
                sigma_in_ke=False,
                max_iter=config.MAX_ITER,
                tol=config.TOL,
                metric=tune_metric,
            )
            print(f"Auto-tune sigma ({tune_metric}): best sigma={best_sigma}e (alpha={config.ALPHA} fixed)")
            for r in tune_info.get("grid", [])[:15]:
                mark = " <--" if r["sigma_ke"] * 1000 == best_sigma else ""
                m = r["metrics"]
                print(f"  sigma={r['sigma_ke']*1000:.0f}e: {tune_metric}={m.get(tune_metric, m['mse']):.2f}, nonzero={m['nonzero_S']}{mark}")
            alphas = [config.ALPHA]
            best_sigma_override = best_sigma
        elif do_alpha_tune:
            q_tune = next(iter(data.values()))
            best_alpha, tune_results = tune_alpha(
                q_tune,
                alpha_candidates=alphas,
                qmin=config.QMIN,
                qmax=config.QMAX,
                nbins=config.NBINS,
                sigma=config.SIGMA,
                sigma_in_ke=False,
                max_iter=config.MAX_ITER,
                tol=config.TOL,
                metric=tune_metric,
            )
            print(f"Auto-tune alpha ({tune_metric}): best alpha={best_alpha}")
            for a, m in tune_results.items():
                mark = " <--" if a == best_alpha else ""
                print(f"  alpha={a}: {tune_metric}={m.get(tune_metric, m['mse']):.2f}, nonzero_S={m['nonzero_S']}{mark}")
            alphas = [best_alpha]

        sigma_display = best_sigma_override if best_sigma_override is not None else config.SIGMA
        print(f"Conditions: {list(data.keys())}")
        print(f"Response: sigma={sigma_display}e, bins=[{config.QMIN},{config.QMAX}]/{config.NBINS}")
        if alphas and len(alphas) > 1:
            print(f"Alpha scan: {alphas}")
        else:
            print(f"Alpha: {alphas[0] if alphas else config.ALPHA}")
        print("-" * 72)

        for alpha_val in alphas or [config.ALPHA]:
            alpha_sfx = f"_a{alpha_val}" if alphas else ""
            if alphas:
                print(f"--- alpha={alpha_val} ---")
            entries = []
            for (angle, thres), q_hits in data.items():
                label = f"{angle}_{thres}"
                print(f"[{label}] ", end="")
                entry = run_unfold_pipeline(
                    q_hits,
                    condition_label=label,
                    show_plot=False,
                    alpha=alpha_val,
                    sigma=best_sigma_override,
                    alpha_suffix=alpha_sfx,
                    run_timestamp=run_ts,
                )
                entries.append(entry)
            if getattr(config, "LOG_TUNING", False) and entries:
                snap = _config_snapshot()
                snap["ALPHA"] = alpha_val
                if best_sigma_override is not None:
                    snap["SIGMA"] = best_sigma_override
                log_tuning(snap, entries)
                if not alphas:
                    print(f"  Logged to {TUNING_LOG_PATH.relative_to(config.BASE_DIR)}")
            if alphas:
                print()

        if alphas:
            print(f"  Logged {len(alphas)} runs to {TUNING_LOG_PATH.relative_to(config.BASE_DIR)}")
        print("=" * 72)
        print("Done")
        return

    q_hits = load_input_charge()
    print(f"Loaded {len(q_hits)} charge samples")

    auto_tune = getattr(config, "AUTO_TUNE", False)
    sigma_tune = getattr(config, "SIGMA_TUNE", None) or []
    sigma_tune = [s for s in sigma_tune if isinstance(s, (int, float))]
    best_sigma_override = None

    if auto_tune and sigma_tune:
        tune_metric = getattr(config, "AUTO_TUNE_METRIC", "mse")
        best_alpha, best_sigma, tune_info = tune_alpha_sigma(
            q_hits,
            alpha_candidates=[config.ALPHA],
            sigma_candidates=sigma_tune,
            qmin=config.QMIN,
            qmax=config.QMAX,
            nbins=config.NBINS,
            sigma_in_ke=False,
            max_iter=config.MAX_ITER,
            tol=config.TOL,
            metric=tune_metric,
        )
        print(f"Auto-tune sigma ({tune_metric}): best sigma={best_sigma}e (alpha={config.ALPHA} fixed)")
        for r in tune_info.get("grid", [])[:15]:
            mark = " <--" if r["sigma_ke"] * 1000 == best_sigma else ""
            m = r["metrics"]
            print(f"  sigma={r['sigma_ke']*1000:.0f}e: {tune_metric}={m.get(tune_metric, m['mse']):.2f}, nonzero={m['nonzero_S']}{mark}")
        best_sigma_override = best_sigma

    sigma_display = best_sigma_override if best_sigma_override is not None else config.SIGMA
    sigma = sigma_display / 1000.0 if config.Q_UNIT == "ke" else sigma_display
    centers = (
        np.linspace(config.QMIN, config.QMAX, config.NBINS + 1)[:-1]
        + (config.QMAX - config.QMIN) / (2 * config.NBINS)
    )
    summarize_response_matrix(
        build_response_matrix(centers, sigma=sigma, normalize=config.NORMALIZE_RESPONSE)
    )
    print(f"Response: sigma={sigma_display}e, bins=[{config.QMIN},{config.QMAX}]/{config.NBINS}")
    print("-" * 72)

    entry = run_unfold_pipeline(
        q_hits,
        condition_label=None,
        run_timestamp=run_ts,
        sigma=best_sigma_override,
    )
    if getattr(config, "LOG_TUNING", False):
        snap = _config_snapshot()
        if best_sigma_override is not None:
            snap["SIGMA"] = best_sigma_override
        log_tuning(snap, [entry])
        print(f"  Logged to {TUNING_LOG_PATH.relative_to(config.BASE_DIR)}")
    print("=" * 72)
    print("Done")
    print("=" * 72)


def _config_snapshot() -> dict:
    """Snapshot of key config for tuning log."""
    return {
        "SIGMA": config.SIGMA,
        "ALPHA": config.ALPHA,
        "QMIN": config.QMIN,
        "QMAX": config.QMAX,
        "NBINS": config.NBINS,
    }


if __name__ == "__main__":
    main()