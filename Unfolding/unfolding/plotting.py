"""
Plotting helpers for unfolding results.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def plot_unfold_result(
    bin_centers: np.ndarray,
    M: np.ndarray,
    S: np.ndarray,
    M_pred: np.ndarray | None = None,
    title: str | None = None,
    save_path: str | Path | None = None,
    show: bool = True,
) -> None:
    """
    Plot measured histogram, unfolded histogram, and optional refolded prediction.

    Parameters
    ----------
    bin_centers : np.ndarray
        Histogram bin centers
    M : np.ndarray
        Measured histogram
    S : np.ndarray
        Unfolded histogram
    M_pred : np.ndarray | None
        Refolded histogram prediction
    title : str | None
        Plot title
    save_path : str | Path | None
        Path to save figure
    show : bool
        Whether to display the figure
    """
    plt.figure(figsize=(9, 5))

    plt.step(bin_centers, M, where="mid", label="Measured M")
    plt.step(bin_centers, S, where="mid", label="Unfolded S")

    if M_pred is not None:
        plt.step(
            bin_centers,
            M_pred,
            where="mid",
            linestyle="--",
            label="Refolded R @ S",
        )

    plt.xlabel("Charge Q")
    plt.ylabel("Counts")

    if title is not None:
        plt.title(title)

    plt.legend()
    plt.tight_layout()

    if save_path is not None:
        save_path = Path(save_path)
        save_path.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(save_path, dpi=150)

    if show:
        plt.show()
    else:
        plt.close()