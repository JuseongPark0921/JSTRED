"""
Lasso-based unfolding solver.
"""

from __future__ import annotations

import numpy as np
from sklearn.linear_model import Lasso


def unfold_lasso(
    M: np.ndarray,
    R: np.ndarray,
    alpha: float,
    max_iter: int = 20000,
    tol: float = 1e-6,
) -> tuple[np.ndarray, Lasso]:
    """
    Solve the unfolding problem using positive Lasso.

    Mathematical target:
        minimize_S  (1 / 2n) ||M - R S||_2^2 + alpha ||S||_1
        subject to  S >= 0

    sklearn convention:
        X = R
        y = M
        coef_ = S

    Parameters
    ----------
    M : np.ndarray
        Measured histogram, shape (n_bins,)
    R : np.ndarray
        Response matrix, shape (n_bins, n_bins)
    alpha : float
        L1 regularization strength
    max_iter : int
        Maximum iterations for Lasso
    tol : float
        Solver tolerance

    Returns
    -------
    S : np.ndarray
        Unfolded histogram
    model : Lasso
        Fitted sklearn model
    """
    if alpha < 0:
        raise ValueError("alpha must be non-negative")
    if R.ndim != 2:
        raise ValueError("R must be a 2D array")
    if M.ndim != 1:
        raise ValueError("M must be a 1D array")
    if R.shape[0] != M.shape[0]:
        raise ValueError("R.shape[0] must match len(M)")

    model = Lasso(
        alpha=alpha,
        fit_intercept=False,
        positive=True,
        max_iter=max_iter,
        tol=tol,
        selection="cyclic",
    )
    model.fit(R, M)
    S = model.coef_.copy()

    return S, model