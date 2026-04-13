"""
Response matrix construction.

Convention:
    M = R @ S

where
    M[i] = measured histogram bin i
    S[j] = unfolded / true histogram bin j
    R[i, j] = response from true bin j to measured bin i
"""

from __future__ import annotations

import numpy as np


def gaussian_response_kernel(
    q_meas: np.ndarray,
    q_true: float,
    sigma: float,
) -> np.ndarray:
    """
    Evaluate a Gaussian response kernel.

    Parameters
    ----------
    q_meas : np.ndarray
        Measured-axis sample points.
    q_true : float
        One true-axis point.
    sigma : float
        Gaussian width.

    Returns
    -------
    np.ndarray
        Kernel values on the measured axis.
    """
    if sigma <= 0:
        raise ValueError("sigma must be positive")

    return np.exp(-0.5 * ((q_meas - q_true) / sigma) ** 2)


def build_response_matrix(
    bin_centers: np.ndarray,
    sigma: float,
    normalize: str = "column",
) -> np.ndarray:
    """
    Build response matrix R.

    Parameters
    ----------
    bin_centers : np.ndarray
        Bin centers used as both measured-axis and true-axis coordinates.
    sigma : float
        Gaussian smearing width.
    normalize : str
        Either "column" or "row".
        "column" is physically natural for M = R @ S.

    Returns
    -------
    R : np.ndarray
        Response matrix, shape (n_bins, n_bins)
    """
    n = len(bin_centers)
    R = np.zeros((n, n), dtype=float)

    for j, q_true in enumerate(bin_centers):
        R[:, j] = gaussian_response_kernel(
            q_meas=bin_centers,
            q_true=q_true,
            sigma=sigma,
        )

    if normalize == "column":
        sums = R.sum(axis=0, keepdims=True)
        sums[sums == 0.0] = 1.0
        R = R / sums
    elif normalize == "row":
        sums = R.sum(axis=1, keepdims=True)
        sums[sums == 0.0] = 1.0
        R = R / sums
    else:
        raise ValueError("normalize must be either 'column' or 'row'")

    return R


def summarize_response_matrix(R: np.ndarray) -> None:
    """
    Print basic sanity checks for the response matrix.
    """
    print("-" * 72)
    print("Response matrix summary")
    print("-" * 72)
    print(f"shape           : {R.shape}")
    print(f"min             : {R.min():.6g}")
    print(f"max             : {R.max():.6g}")
    print(f"first 5 col sums: {R.sum(axis=0)[:5]}")
    print(f"first 5 row sums: {R.sum(axis=1)[:5]}")
