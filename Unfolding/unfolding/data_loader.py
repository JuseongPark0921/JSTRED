"""
Load charge-per-hit data from ROOT or HDF5 files.

Supports:
- ROOT: tree at selected_data/hits, branch Q
- HDF5: datasets /hits, /selected/hits/data, /effq, /selected/effq/data

For unfolding, M (measured histogram) is typically built from HITS (reconstructed charge).
EFFQ (true ionization) can also be loaded for comparison or alternative studies.
"""

from __future__ import annotations

import fnmatch
from pathlib import Path

import numpy as np

# Optional deps: uproot for ROOT, h5py for HDF5
try:
    import uproot
except ImportError:
    uproot = None

try:
    import h5py
except ImportError:
    h5py = None


ROOT_TREE = "selected_data/hits"
HDF5_HITS_PATHS = ["/hits", "/selected/hits/data"]
HDF5_EFFQ_PATHS = ["/effq", "/selected/effq/data"]


def _load_root_q(path: str | Path) -> np.ndarray:
    """Load Q from ROOT file."""
    if uproot is None:
        raise ImportError("uproot is required for ROOT files. Install with: pip install uproot")
    path = Path(path)
    if not path.suffix.lower() == ".root":
        raise ValueError(f"Expected .root file, got {path}")
    with uproot.open(path) as f:
        if ROOT_TREE not in f:
            raise KeyError(f"Tree '{ROOT_TREE}' not found in {path}. Keys: {list(f.keys())}")
        tree = f[ROOT_TREE]
        data = tree.arrays(["Q"], library="np")
    q = np.asarray(data["Q"], dtype=np.float64)
    return q


def _load_hdf5_q(path: str | Path, use_effq: bool = False) -> np.ndarray:
    """Load Q from HDF5 file."""
    if h5py is None:
        raise ImportError("h5py is required for HDF5 files. Install with: pip install h5py")
    path = Path(path)
    paths_to_try = HDF5_EFFQ_PATHS if use_effq else HDF5_HITS_PATHS
    with h5py.File(path, "r") as f:
        for key in paths_to_try:
            if key in f:
                d = f[key][:]
                if "Q" in d.dtype.names:
                    return np.asarray(d["Q"], dtype=np.float64)
        raise KeyError(
            f"No hits/effq dataset with 'Q' found in {path}. "
            f"Searched: {paths_to_try}"
        )


def load_charge_from_file(
    path: str | Path,
    use_effq: bool = False,
) -> np.ndarray:
    """
    Load charge-per-hit (Q) from a single ROOT or HDF5 file.

    Parameters
    ----------
    path : str | Path
        Path to .root or .hdf5 file.
    use_effq : bool
        For HDF5 only: use effq dataset instead of hits.

    Returns
    -------
    q : np.ndarray
        1D array of charge values.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(path)

    suf = path.suffix.lower()
    if suf == ".root":
        return _load_root_q(path)
    if suf in (".h5", ".hdf5"):
        return _load_hdf5_q(path, use_effq=use_effq)
    raise ValueError(f"Unsupported format: {path}. Use .root or .hdf5/.h5")


def _collect_files(path: str | Path) -> list[Path]:
    """Collect ROOT and HDF5 files from a path (file or directory)."""
    path = Path(path)
    if path.is_file():
        return [path] if path.suffix.lower() in (".root", ".h5", ".hdf5") else []
    if path.is_dir():
        files = []
        for p in path.iterdir():
            if p.suffix.lower() in (".root", ".h5", ".hdf5"):
                files.append(p)
        return sorted(files)
    return []


# Angled-tests naming: 5ke has no threshold in name (TREDsim), 10ke has _10ke (TRED_10ke)
ANGLED_TESTS_THRESHOLD_PATTERNS = {
    "5ke": "*_TREDsim_hits.root",
    "10ke": "*_TRED_10ke_hits.root",
}


def load_charge_angled_tests(
    base_dir: str | Path,
    angles: list[str],
    thresholds: list[str],
    use_effq: bool = False,
) -> dict[tuple[str, str], np.ndarray]:
    """
    Load Q per hit from angled_tests for specified angles and thresholds.

    File naming:
      - 5ke: {angle}_muon_TREDsim_hits.root (no threshold in name)
      - 10ke: {angle}_muon_TRED_10ke_hits.root

    Parameters
    ----------
    base_dir : str | Path
        Path to angled_tests directory.
    angles : list[str]
        e.g. ["0deg", "30deg", "60deg"]
    thresholds : list[str]
        e.g. ["5ke", "10ke"] (keys of ANGLED_TESTS_THRESHOLD_PATTERNS)
    use_effq : bool
        Load effq instead of hits (replace 'hits' with 'effq' in pattern).

    Returns
    -------
    dict[(angle, threshold)] -> q : np.ndarray
        Charge array per (angle, threshold).
    """
    base_dir = Path(base_dir)
    result = {}

    for angle in angles:
        for thres in thresholds:
            pattern = ANGLED_TESTS_THRESHOLD_PATTERNS.get(thres)
            if not pattern:
                raise ValueError(
                    f"Unknown threshold '{thres}'. Use 5ke or 10ke."
                )
            if use_effq:
                pattern = pattern.replace("_hits.", "_effq.")

            files = list(base_dir.glob(pattern))
            # Filter by angle: e.g. 0deg_muon_TREDsim_hits.root
            angle_prefix = f"{angle}_"
            files = [f for f in files if f.name.startswith(angle_prefix)]

            if not files:
                raise FileNotFoundError(
                    f"No file for {angle} {thres} in {base_dir}. "
                    f"Expected pattern: {angle_prefix}*{pattern.lstrip('*')}"
                )
            if len(files) > 1:
                raise ValueError(f"Multiple files for {angle} {thres}: {files}")

            q = load_charge_from_file(files[0], use_effq=use_effq)
            result[(angle, thres)] = q

    return result


def load_charge_from_path(
    path: str | Path,
    use_effq: bool = False,
    pattern: str | None = None,
) -> np.ndarray:
    """
    Load charge-per-hit from file(s) at the given path.

    - If path is a file: load that file.
    - If path is a directory: load all .root and .hdf5/.h5 files inside.
    - Optional pattern: glob pattern (e.g. "*hits*", "*effq*") to filter files.

    Parameters
    ----------
    path : str | Path
        File or directory path.
    use_effq : bool
        For HDF5: use effq dataset. Ignored for ROOT (ROOT typically has one tree).
    pattern : str | None
        Glob pattern to filter files when path is a directory (e.g. "*hits*.root").

    Returns
    -------
    q : np.ndarray
        Concatenated charge array from all matching files.
    """
    path = Path(path)
    files = _collect_files(path)
    if pattern:
        files = [f for f in files if fnmatch.fnmatch(f.name, pattern)]
    if not files:
        raise FileNotFoundError(f"No ROOT or HDF5 files found at {path}" + (f" matching {pattern}" if pattern else ""))

    chunks = []
    for f in files:
        try:
            q = load_charge_from_file(f, use_effq=use_effq)
            chunks.append(q)
        except Exception as e:
            raise RuntimeError(f"Failed to load {f}: {e}") from e

    return np.concatenate(chunks)
