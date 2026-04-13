#!/usr/bin/env python3
"""
Convert many_muons.py TREDsim output (hits/effq HDF5) directly to ROOT.
No pick_pgun2, no track selection required.

Input: many_muons output e.g. 60deg_muon_TREDsim_hits.hdf5, 60deg_muon_TREDsim_effq.hdf5
       (datasets: hits or effq with event_id, io_group, x, y, z, Q, t_drift)
Output: ROOT with selected_data/hits, selected_data/distances

Uses MC mode: constant threshold (no threshold_summary.hdf5).

Usage:
  uv run tredsim_to_root.py 60deg_muon_TREDsim_hits.hdf5 60deg_muon_TREDsim_hits.root
  uv run tredsim_to_root.py 60deg_muon_TREDsim_effq.hdf5 60deg_muon_TREDsim_effq.root
  uv run tredsim_to_root.py in.hdf5 out.root --thres 5.0
"""

import warnings
warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

import sys
import os
import argparse
import numpy as np
import numpy.lib.recfunctions as rfn
import h5py
import uproot
from scipy.spatial.distance import pdist
from sklearn.cluster import DBSCAN
from sklearn.linear_model import LinearRegression


def normalized_dx(s_y, s_z):
    with np.errstate(divide="ignore", invalid="ignore"):
        inv_sy2 = 1.0 / s_y**2
        inv_sz2 = 1.0 / s_z**2
    denom = 1 + inv_sy2 + inv_sz2
    return 0.0 if np.isinf(denom) else 1 / np.sqrt(denom)


def split_sorted_dataset(keys):
    uqk, idx_split = np.unique(keys, return_index=True)
    idx_split = list(idx_split) + [len(keys)]
    for i, uq in enumerate(uqk):
        yield uq, slice(idx_split[i], idx_split[i + 1])


def line1D(X, y):
    reg = LinearRegression().fit(X.reshape(-1, 1), y)
    return reg.coef_[0], reg.intercept_


def yz_line(hits):
    k, b = line1D(hits["y"], hits["z"])
    return k, b, (1 / np.sqrt(1 + k**2), k / np.sqrt(1 + k**2))


def proj_yz(hits, k_yz, b_yz):
    tg_yz = np.array([1 / np.sqrt(1 + k_yz**2), k_yz / np.sqrt(1 + k_yz**2)])
    o_yz = (0, b_yz)
    points_yz = np.column_stack([hits["y"], hits["z"]]) - o_yz
    d_tg = np.dot(points_yz, tg_yz)
    d_nm = np.cross(points_yz, tg_yz)
    return d_tg, d_nm


def xline(hits, reflabel="y"):
    k, b = line1D(hits[reflabel], hits["x"])
    return k, b, (1 / np.sqrt(1 + k**2), k / np.sqrt(1 + k**2))


def sel_uni_pxl_mc(hits, att="Q", thres_const=0.0):
    """MC: constant threshold."""
    thres = np.full(hits.shape[0], thres_const, dtype=float)
    points_yz = np.column_stack([hits["io_group"], hits["y"], hits["z"]])
    clustering = DBSCAN(eps=0.0001, min_samples=1).fit(points_yz)
    selected_hit = []
    totQ = np.zeros(hits.shape[0], dtype=float)
    totN = np.zeros(hits.shape[0], dtype=int)
    totQ_cp = totQ.copy()
    totN_cp = totN.copy()
    accQ = np.zeros(hits.shape[0], dtype=float)
    avg_i = np.zeros(hits.shape[0], dtype=float)
    dt = np.zeros(hits.shape[0], dtype=float)
    tinterval = np.zeros(hits.shape[0], dtype=float)
    tindex = np.zeros(hits.shape[0], dtype=int)

    unique_labels = np.unique(clustering.labels_)
    for ilabel, ul in enumerate(unique_labels):
        m = clustering.labels_ == ul
        idxs = np.nonzero(m)[0]
        d = hits[m]
        selected_hit.append(d[np.argmax(d[att])])
        totQ[ilabel] = np.sum(d["Q"])
        totN[ilabel] = len(d)
        totQ_cp[m] = np.sum(d["Q"])
        totN_cp[m] = len(d)
        sorted_indices = np.argsort(d["t_drift"])
        dt[m] = hits["t_drift"][m] - selected_hit[-1]["t_drift"]
        for i in range(len(sorted_indices)):
            q = np.sum(d["Q"][sorted_indices[: i + 1]])
            accQ[idxs[sorted_indices[i]]] = np.float64(q)
            if i == 0:
                avg_i[idxs[sorted_indices[i]]] = (d["Q"][sorted_indices[i]] - thres_const) / 17.0
                tinterval[idxs[sorted_indices[i]]] = 17.0
            else:
                dt_diff = d["t_drift"][sorted_indices[i]] - d["t_drift"][sorted_indices[i - 1]]
                avg_i[idxs[sorted_indices[i]]] = d["Q"][sorted_indices[i]] / max(dt_diff, 0.01)
                tinterval[idxs[sorted_indices[i]]] = dt_diff
            tindex[idxs[sorted_indices[i]]] = i

    uni_pxl = np.array(selected_hit, dtype=hits.dtype)
    totQ, totN = totQ[: len(uni_pxl)], totN[: len(uni_pxl)]
    uni_pxl = rfn.append_fields(uni_pxl, names=["totQ", "totN"], data=[totQ, totN], usemask=False)
    ext = rfn.append_fields(hits, names=["totQ", "totN"], data=[totQ_cp, totN_cp], usemask=False)
    ext = rfn.append_fields(ext, names=["accQ", "dt", "avg_i", "thres"], data=[accQ, dt, avg_i, thres], usemask=False)
    ext = rfn.append_fields(ext, names=["tinterval", "tindex"], data=[tinterval, tindex], usemask=False)
    return uni_pxl, ext


def prep_per_event_mc(hits, thres_const=0.0):
    uni_pxls, extended_hits = sel_uni_pxl_mc(hits, att="Q", thres_const=thres_const)
    k_yz, b_yz, tg_yz = yz_line(uni_pxls)
    d_tg, d_nm = proj_yz(extended_hits, k_yz, b_yz)
    extended_hits = rfn.append_fields(extended_hits, names=("d_tg", "d_nm"), data=(d_tg, d_nm), usemask=False)
    xyhits = uni_pxls
    k_x, b_x, _ = xline(xyhits, reflabel="y")
    ref_x = k_x * extended_hits["y"] + b_x
    reg_xy = LinearRegression().fit(uni_pxls["y"][:, None], uni_pxls["x"])
    reg_xz = LinearRegression().fit(uni_pxls["z"][:, None], uni_pxls["x"])
    normalized_dx(reg_xy.coef_[0], reg_xz.coef_[0])
    dx = extended_hits["x"] - ref_x
    sign = np.where(extended_hits["io_group"] % 2, 1.0, -1.0)
    dx *= sign
    extended_hits = rfn.append_fields(extended_hits, names="dx", data=dx, usemask=False)
    return extended_hits


def main():
    parser = argparse.ArgumentParser(
        description="Convert many_muons TREDsim output (hits/effq HDF5) to ROOT."
    )
    parser.add_argument("inpath", nargs="?", help="Input HDF5 (hits or effq)")
    parser.add_argument("oroot", nargs="?", default="tredsim_track_data.root",
                        help="Output ROOT file (default: tredsim_track_data.root)")
    parser.add_argument("--thres", type=float, default=0.0,
                        help="Constant threshold for MC mode (default: 0.0)")
    args = parser.parse_args()

    inpath = args.inpath
    oroot = args.oroot

    if not inpath or not os.path.exists(inpath):
        parser.print_help()
        sys.exit(1)

    with h5py.File(inpath, "r") as f:
        if "hits" in f:
            data = f["hits"][:]
        elif "effq" in f:
            data = f["effq"][:]
        else:
            raise KeyError(f"No 'hits' or 'effq' dataset in {inpath}")

    # many_muons output has event_id, io_group, x, y, z, Q, t_drift (and optionally flatten_index, flatten_stride)
    data = data[np.argsort(data["event_id"])]
    groups = list(split_sorted_dataset(data["event_id"]))

    out_hits = []
    distances = []
    for g, slc in groups:
        dg = data[slc]
        for itpc in [0, 1, 2, 3, 4, 5, 6, 7]:
            inhits = dg[dg["io_group"] == itpc]
            if len(inhits) == 0:
                continue
            try:
                hits_ev = prep_per_event_mc(inhits, thres_const=args.thres)
            except Exception:
                continue
            xyz = np.vstack([hits_ev["x"], hits_ev["y"], hits_ev["z"]]).T
            if len(xyz) < 2:
                continue
            distances.append(float(np.max(pdist(xyz))))
            out_hits.append(hits_ev)

    with uproot.recreate(oroot) as f:
        f["selected_data/hits"] = np.concatenate(out_hits) if out_hits else np.array([], dtype=data.dtype)
        f["selected_data/distances"] = {"distance": np.array(distances)}

    print(f"Wrote {oroot}: {len(out_hits)} event/io_group entries")


if __name__ == "__main__":
    main()
