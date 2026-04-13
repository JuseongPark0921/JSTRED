"""
Append tuning run records to tuning_log.md.
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

TUNING_LOG_PATH = Path(__file__).resolve().parent.parent / "docs" / "tuning_log.md"


def _format_float(x: float) -> str:
    if abs(x) >= 1000 or (1e-4 < abs(x) < 1 and abs(x) != 0):
        return f"{x:.4g}"
    return f"{x:.4f}"


def append_run(
    config_snapshot: dict,
    entries: list[dict],
    log_path: Path | None = None,
) -> None:
    """
    Append one tuning run to tuning_log.md.

    Parameters
    ----------
    config_snapshot : dict
        e.g. {"sigma": 800, "alpha": 0.01, "QMIN": 0, "QMAX": 50, "NBINS": 120, ...}
    entries : list[dict]
        Per-condition results. Each dict: condition, n_samples, sum_M, nonzero_S,
        l2_norm, mse, mae, sum_M_pred, figure (optional)
    log_path : Path | None
        Where to write. Default: docs/tuning_log.md
    """
    path = log_path or TUNING_LOG_PATH
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    cfg = config_snapshot
    cfg_line = (
        f"sigma={cfg.get('SIGMA', '?')}e "
        f"alpha={cfg.get('ALPHA', '?')} "
        f"Q=[{cfg.get('QMIN', '?')},{cfg.get('QMAX', '?')}]/{cfg.get('NBINS', '?')}"
    )

    lines = [
        "",
        "---",
        f"## {ts}",
        f"**Config:** {cfg_line}",
        "",
        "| condition | n_samples | sum_M | nonzero_S | l2_norm | mse | mae | figure |",
        "|-----------|-----------|-------|-----------|---------|-----|-----|--------|",
    ]

    for e in entries:
        cond = e.get("condition", "?")
        n = e.get("n_samples", 0)
        sm = e.get("sum_M", 0)
        nz = e.get("nonzero_S", 0)
        l2 = _format_float(e.get("l2_norm", 0))
        mse = _format_float(e.get("mse", 0))
        mae = _format_float(e.get("mae", 0))
        fig = e.get("figure", "") or ""
        lines.append(f"| {cond} | {n} | {sm:.0f} | {nz} | {l2} | {mse} | {mae} | {fig} |")

    lines.append("")

    path.parent.mkdir(parents=True, exist_ok=True)
    create_header = not path.exists()
    with open(path, "a", encoding="utf-8") as f:
        if create_header:
            f.write("# Unfolding Tuning Log\n\n")
            f.write("Run history: config snapshot + per-condition metrics.\n")
        f.write("\n".join(lines))
