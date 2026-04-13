"""
Histogram utilities.
"""

from __future__ import annotations

import numpy as np


def build_histogram(
    q_hits: np.ndarray,
    qmin: float,
    qmax: float,
    nbins: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """
    Build a 1D measured histogram from charge samples.

    Parameters
    ----------
    q_hits : np.ndarray
        Measured charge values.
    qmin : float
        Lower histogram boundary.
    qmax : float
        Upper histogram boundary.
    nbins : int
        Number of histogram bins.

    Returns
    -------
    M : np.ndarray
        Histogram counts, shape (nbins,)
    edges : np.ndarray
        Bin edges, shape (nbins + 1,)
    centers : np.ndarray
        Bin centers, shape (nbins,)
    bin_width : float
        Width of each bin
    """
    if qmax <= qmin:
        raise ValueError("qmax must be greater than qmin")
    if nbins <= 0:
        raise ValueError("nbins must be positive")

    edges = np.linspace(qmin, qmax, nbins + 1)
    M, _ = np.histogram(q_hits, bins=edges)
    M = M.astype(float)

    centers = 0.5 * (edges[:-1] + edges[1:])
    bin_width = edges[1] - edges[0]

    return M, edges, centers, bin_width