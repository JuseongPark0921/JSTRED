"""
Auto-tune alpha (and optionally sigma) to minimize M vs M_pred discrepancy.
"""

from __future__ import annotations

from typing import Callable

import numpy as np

from .histogram import build_histogram
from .response import build_response_matrix
from .lasso_unfold import unfold_lasso
from .diagnostics import refold, residual_metrics


def _objective(
    q_hits: np.ndarray,
    qmin: float,
    qmax: float,
    nbins: int,
    sigma_ke: float,
    alpha: float,
    max_iter: int,
    tol: float,
    metric: str,
) -> float:
    """Compute discrepancy metric for given (sigma, alpha). Lower = better."""
    M, edges, centers, _ = build_histogram(q_hits, qmin, qmax, nbins)
    R = build_response_matrix(centers, sigma=sigma_ke, normalize="column")
    S, _ = unfold_lasso(M=M, R=R, alpha=alpha, max_iter=max_iter, tol=tol)
    M_pred = refold(R, S)
    m = residual_metrics(M, M_pred)
    return float(m[metric])


def tune_alpha(
    q_hits: np.ndarray,
    alpha_candidates: list[float],
    qmin: float,
    qmax: float,
    nbins: int,
    sigma: float,
    sigma_in_ke: bool = True,
    max_iter: int = 20000,
    tol: float = 1e-6,
    metric: str = "mse",
) -> tuple[float, dict]:
    """
    Find alpha that minimizes M vs M_pred discrepancy.

    Parameters
    ----------
    q_hits : np.ndarray
        Charge samples
    alpha_candidates : list[float]
        Alpha values to try
    sigma : float
        Response sigma (in ke if sigma_in_ke else electrons)
    metric : str
        "mse", "l2_norm", "mae", or "relative_mae"

    Returns
    -------
    best_alpha : float
    results : dict
        {alpha: {metric_val, l2_norm, mse, nonzero_S, ...}}
    """
    sigma_ke = sigma / 1000.0 if not sigma_in_ke else sigma
    results = {}
    best_alpha = alpha_candidates[0]
    best_val = float("inf")

    for a in alpha_candidates:
        M, edges, centers, _ = build_histogram(q_hits, qmin, qmax, nbins)
        R = build_response_matrix(centers, sigma=sigma_ke, normalize="column")
        S, _ = unfold_lasso(M=M, R=R, alpha=a, max_iter=max_iter, tol=tol)
        M_pred = refold(R, S)
        m = residual_metrics(M, M_pred)
        m["relative_mae"] = m["mae"] / m["sum_M"] if m["sum_M"] > 0 else 0.0
        m["nonzero_S"] = int(np.count_nonzero(S))
        results[a] = m
        val = m.get(metric, m["mse"])
        if val < best_val:
            best_val = val
            best_alpha = a

    return best_alpha, results


def tune_alpha_sigma(
    q_hits: np.ndarray,
    alpha_candidates: list[float],
    sigma_candidates: list[float],
    qmin: float,
    qmax: float,
    nbins: int,
    sigma_in_ke: bool = False,
    max_iter: int = 20000,
    tol: float = 1e-6,
    metric: str = "mse",
) -> tuple[float, float, dict]:
    """
    Find (alpha, sigma) that minimizes discrepancy (+ smoothness penalty).
    sigma_candidates in electrons if sigma_in_ke=False.
    """
    sigma_ke_list = [s / 1000.0 if not sigma_in_ke else s for s in sigma_candidates]
    best_alpha, best_sigma_ke = alpha_candidates[0], sigma_ke_list[0]
    best_val = float("inf")
    all_results = []

    for sigma_ke in sigma_ke_list:
        for a in alpha_candidates:
            M, edges, centers, _ = build_histogram(q_hits, qmin, qmax, nbins)
            R = build_response_matrix(centers, sigma=sigma_ke, normalize="column")
            S, _ = unfold_lasso(M=M, R=R, alpha=a, max_iter=max_iter, tol=tol)
            M_pred = refold(R, S)
            m = residual_metrics(M, M_pred)
            m["relative_mae"] = m["mae"] / m["sum_M"] if m["sum_M"] > 0 else 0.0
            m["nonzero_S"] = int(np.count_nonzero(S))
            val = m.get(metric, m["mse"])
            all_results.append({"alpha": a, "sigma_ke": sigma_ke, "metrics": m})
            if val < best_val:
                best_val = val
                best_alpha = a
                best_sigma_ke = sigma_ke

    sigma_out = best_sigma_ke * 1000 if not sigma_in_ke else best_sigma_ke
    return best_alpha, sigma_out, {"grid": all_results, "best_val": best_val}
