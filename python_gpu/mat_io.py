"""
Helpers for moving data between MATLAB (shimopt) and Python/PyTorch.

MATLAB's '-v7.3' MAT-files are just HDF5 files, so we read them with h5py.
The one wrinkle: MATLAB stores arrays column-major, and HDF5/h5py exposes
them row-major, so an array you declared as size (d1, d2, ..., dn) in
MATLAB shows up in h5py with shape (dn, ..., d2, d1). `_read_var` below
undoes that by reversing the axis order, so everything downstream can be
written assuming plain numpy/MATLAB-shape semantics.

The GPU presolve *output* (a handful of small arrays) is written back with
scipy.io.savemat in the classic (pre-7.3) format, which MATLAB's `load`
reads natively -- no need for h5py on the MATLAB side.
"""
from __future__ import annotations

import numpy as np
import h5py


def _read_var(f: h5py.File, name: str) -> np.ndarray:
    """Read one top-level variable out of a MATLAB v7.3 (HDF5) file and
    return it with MATLAB-shape semantics (i.e. as if you'd read it with
    scipy.io.loadmat on a pre-7.3 file)."""
    ds = f[name]

    # MATLAB encodes a genuinely empty array ([], zeros(0,3), ...) as a
    # small dataset holding its *dimensions*, plus a MATLAB_empty attribute.
    if ds.attrs.get("MATLAB_empty", 0):
        dims = np.array(ds).ravel().astype(int)
        return np.zeros(tuple(dims))

    arr = np.array(ds)
    if arr.ndim >= 2:
        arr = arr.transpose(tuple(range(arr.ndim))[::-1])
    return arr


def _scalar(arr: np.ndarray) -> float:
    return float(np.asarray(arr).ravel()[0])


def load_export(path: str) -> dict:
    """Load a file written by shimopt_gpu_export.m.

    Returns a dict of numpy arrays / scalars, already reoriented to
    MATLAB-shape semantics:

      ineq_A_red        (M, N_red)          or (0, 0) if there are no
                                             inequality constraints
      eq_A_red          (K, N_red)          or (0, 0) if there are no
                                             equality constraints
      Lap_red           (N_red, N_red)      normalized, boundary-reduced
                                             Laplacian
      C_all             (S, T_max, N_red)   per-subject data matrices,
                                             zero-padded to T_max rows
      d_all             (S, T_max)          per-subject targets, zero-padded
      t_counts          (S,)                true number of target points
                                             per subject (<= T_max)
      ConnectivityList  (T, 3)              1-based node indices (as in
                                             MATLAB) into the FULL mesh
      F                 (T, 3, 3)           current-density basis matrix
      full_to_reduced   (N_full,)           1-based reduced index per full
                                             node, 0 == boundary node
      non_zero_vect     (N_full,)           bool, True == free (non
                                             boundary) node
      num_nodes_full    int
      num_nodes_red     int
      jmax              float
      p_val             (P,)                continuation schedule for p
      lambda_lap        float
    """
    with h5py.File(path, "r") as f:
        out = {name: _read_var(f, name) for name in (
            "ineq_A_red", "eq_A_red", "Lap_red",
            "C_all", "d_all", "t_counts",
            "ConnectivityList", "F", "full_to_reduced", "non_zero_vect",
            "num_nodes_full", "num_nodes_red", "jmax", "p_val", "lambda_lap",
        )}

    out["ConnectivityList"] = out["ConnectivityList"].astype(np.int64)
    out["full_to_reduced"] = out["full_to_reduced"].astype(np.int64).ravel()
    out["non_zero_vect"] = out["non_zero_vect"].astype(bool).ravel()
    out["t_counts"] = out["t_counts"].astype(np.int64).ravel()
    out["p_val"] = out["p_val"].ravel()
    out["num_nodes_full"] = int(_scalar(out["num_nodes_full"]))
    out["num_nodes_red"] = int(_scalar(out["num_nodes_red"]))
    out["jmax"] = _scalar(out["jmax"])
    out["lambda_lap"] = _scalar(out["lambda_lap"])
    return out


def save_results(path: str, sf_vals_tot_all: np.ndarray, exit_flags: np.ndarray,
                  max_constraint_violation: np.ndarray, final_objective: np.ndarray) -> None:
    """Write results back in a format shimopt_gpu_import.m can `load()`
    directly (classic MAT-file, not HDF5 -- these arrays are tiny)."""
    from scipy.io import savemat

    savemat(path, {
        "sf_vals_tot_all": sf_vals_tot_all,
        "exit_flags": exit_flags,
        "max_constraint_violation": max_constraint_violation,
        "final_objective": final_objective,
    }, do_compression=True)
