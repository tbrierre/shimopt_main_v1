"""
Cross-check ShimProblem.objective/gradient against MATLAB's
objective_l2_reg_v2_lap_red.m on real, exported subject data.

This is a development/validation script, not part of the runtime pipeline.
It expects:
  - a GPU-export file produced by shimopt_gpu_export.m (`--export`)
  - a small .mat file containing the same `x_test` vector and `subject_no`
    (1-based) that was fed into objective_l2_reg_v2_lap_red.m in MATLAB,
    plus the MATLAB-computed `f` and `grad` for each p (`--reference`)

See python_gpu/README.md's "Validation" section for how the MATLAB-side
reference values were produced.
"""
from __future__ import annotations

import argparse
import sys

import numpy as np
import torch
from scipy.io import loadmat

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent.parent))
from mat_io import load_export
from shim_objective import ShimProblem


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", required=True)
    ap.add_argument("--xtest", required=True, help=".mat with x_test, subject_no")
    ap.add_argument("--p", type=float, nargs="+", default=[2, 4, 8, 16])
    ap.add_argument("--device", default="cpu")
    args = ap.parse_args()

    cc = loadmat(args.xtest)
    x_test = cc["x_test"].ravel()
    subject_no = int(cc["subject_no"].ravel()[0])

    d = load_export(args.export)
    s_idx = subject_no - 1
    conn_reduced = d["full_to_reduced"][d["ConnectivityList"] - 1]

    device = torch.device(args.device)
    dtype = torch.float64

    problem = ShimProblem(
        C=d["C_all"][s_idx:s_idx + 1], d=d["d_all"][s_idx:s_idx + 1],
        ineq_A=d["ineq_A_red"], eq_A=d["eq_A_red"], Lap=d["Lap_red"],
        connectivity_reduced=conn_reduced, F=d["F"],
        jmax=1.05 * d["jmax"], lambda_lap=d["lambda_lap"],
        device=device, dtype=dtype,
    )

    x = torch.tensor(x_test, device=device, dtype=dtype).unsqueeze(0).requires_grad_(True)

    for p in args.p:
        if x.grad is not None:
            x.grad = None
        f = problem.objective(x, p).sum()
        f.backward()
        g = x.grad[0].detach().cpu().numpy()
        print(f"p={p:g} f={f.item():.15g} grad_norm={np.linalg.norm(g):.15g} "
              f"grad0={g[0]:.15g} grad1={g[1]:.15g} grad_last={g[-1]:.15g}")


if __name__ == "__main__":
    main()
