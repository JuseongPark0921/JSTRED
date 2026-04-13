"""
Diagnostics and forward checks.
"""

from __future__ import annotations

import numpy as np


def refold(R: np.ndarray, S: np.ndarray) -> np.ndarray:
    """
    Forward model:
        M_pred = R @ S

    Parameters
    ----------
    R : np.ndarray
        Response matrix
    S : np.ndarray
        Unfolded histogram

    Returns
    -------
    M_pred : np.ndarray
        Refolded measured prediction
    """
    return R @ S


def residual_metrics(M: np.ndarray, M_pred: np.ndarray) -> dict[str, float]:
    """
    Compute basic residual diagnostics.

    Parameters
    ----------
    M : np.ndarray
        Measured histogram
    M_pred : np.ndarray
        Refolded prediction

    Returns
    -------
    metrics : dict
        Dictionary of scalar metrics
    """
    if M.shape != M_pred.shape:
        raise ValueError("M and M_pred must have the same shape")

    resid = M - M_pred

    l2_norm = np.linalg.norm(resid)
    mse = np.mean(resid**2)
    mae = np.mean(np.abs(resid))

    return {
        "l2_norm": float(l2_norm),
        "mse": float(mse),
        "mae": float(mae),
        "sum_M": float(M.sum()),
        "sum_M_pred": float(M_pred.sum()),
    }


def discrepancy_metrics(M: np.ndarray, M_pred: np.ndarray, S: np.ndarray) -> dict[str, float]:
    """
    Quantify the difference between M (measured) and M_pred = R@S (refolded).
    Used as objective for auto-tuning.

    Returns
    -------
    metrics : dict
        - mse, l2_norm, mae: refolding error (lower = better)
        - relative_mae: MAE / sum(M) for scale invariance
        - chi2_per_bin: sum((M - M_pred)² / (M + eps)) style
    """
    base = residual_metrics(M, M_pred)
    s = float(M.sum())
    base["relative_mae"] = base["mae"] / s if s > 0 else 0.0
    return base