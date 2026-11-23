#!/usr/bin/env python3
"""
GPU (PyTorch) replacement for
design/presolve_subject_optimal/shimopt_optimize_per_subject_l2_reg_lap_red_v2.m

Workflow
--------
1. In MATLAB, after building `shimopt.optimization` and
   `shimopt.former_meshes_combined` (i.e. everything up to where
   shimopt_do_sf_svd.m would normally call
   shimopt_optimize_per_subject_l2_reg_lap_red_v2), run:

       shimopt_gpu_export(shimopt.optimization, shimopt.former_meshes_combined, ...
           shimopt.coil_design.max_current_density, 'gpu_presolve_input.mat');

2. Here:

       python gpu_presolve.py --input gpu_presolve_input.mat --output gpu_presolve_output.mat

3. Back in MATLAB:

       subj_optimal_coils = shimopt_gpu_import('gpu_presolve_output.mat');
       shimopt.presolve.subj_optimal_coils = subj_optimal_coils;
       % ... continue exactly as the tail of shimopt_do_sf_svd.m does.

What it does differently from the MATLAB version
--------------------------------------------------
* ALL subjects are optimized *simultaneously* as one batched problem on the
  GPU (shape (S, N) instead of looping S times), since the constraint
  matrices and Laplacian are identical across subjects -- only the data
  term (C, d) differs per subject. This is where almost all of the speedup
  comes from.
* fmincon's interior-point solver is replaced by L-BFGS (torch.optim.LBFGS,
  history size 15 to mirror `HessianApproximation, {'lbfgs', 15}`) wrapped
  in an augmented-Lagrangian outer loop for the linear inequality/equality
  constraints (fmincon handles those constraints "for free"; on the GPU we
  enforce them via multiplier updates instead of re-deriving an interior-
  point / active-set method).
* The p in [2, 4, 8, 16] continuation and warm-starting between stages is
  preserved, matching the MATLAB code.
"""
from __future__ import annotations

import argparse
import sys
import time

import numpy as np
import torch

from mat_io import load_export, save_results
from shim_objective import ShimProblem


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="output of shimopt_gpu_export.m")
    ap.add_argument("--output", required=True, help="where to write results for shimopt_gpu_import.m")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--dtype", default="float64", choices=["float32", "float64"])
    ap.add_argument("--subjects-per-batch", type=int, default=0,
                     help="process this many subjects at a time (0 = all at once; "
                          "lower this if you run out of GPU memory)")
    ap.add_argument("--outer-iters", type=int, default=6,
                     help="augmented-Lagrangian multiplier updates per p-stage")
    ap.add_argument("--inner-iters", type=int, default=3000,
                     help="max L-BFGS iterations per outer (multiplier-update) step. The ALM loop "
                          "stops as soon as the iterate is feasible, so this budget must be large "
                          "enough for L-BFGS to converge (60 stopped far from the optimum: "
                          "subject-optimal SFs ~5-10x too small); L-BFGS stops earlier on its own "
                          "tolerances when converged")
    ap.add_argument("--history-size", type=int, default=15, help="L-BFGS history size")
    ap.add_argument("--rho-init", type=float, default=10.0)
    ap.add_argument("--rho-growth", type=float, default=3.0)
    ap.add_argument("--rho-max", type=float, default=1e6)
    ap.add_argument("--feasibility-tol", type=float, default=1e-3,
                     help="stop the ALM outer loop early once max constraint "
                          "violation drops below this")
    ap.add_argument("--verbose", action="store_true")
    return ap.parse_args()


def solve_batch(problem: ShimProblem, p_val, args, verbose_prefix=""):
    device, dtype = problem.device, problem.dtype
    S, N = problem.S, problem.N

    x = torch.zeros(S, N, device=device, dtype=dtype, requires_grad=True)

    g_ineq0, h_eq0 = problem.constraint_terms(x.detach())
    mu_ineq = torch.zeros_like(g_ineq0)
    mu_eq = torch.zeros_like(h_eq0)

    fval = torch.zeros(S, device=device, dtype=dtype)

    for p in p_val:
        rho = args.rho_init
        mu_ineq.zero_()
        mu_eq.zero_()

        for outer in range(args.outer_iters):
            optimizer = torch.optim.LBFGS(
                [x], max_iter=args.inner_iters, history_size=args.history_size,
                line_search_fn="strong_wolfe")

            def closure():
                optimizer.zero_grad()
                f = problem.objective(x, p)
                g_ineq, h_eq = problem.constraint_terms(x)

                aug = x.new_zeros(())
                if g_ineq.shape[1] > 0:
                    # standard augmented-Lagrangian term for g(x) <= 0:
                    # (1/2rho) * ( relu(mu + rho*g)^2 - mu^2 ), summed
                    z = torch.relu(mu_ineq + rho * g_ineq)
                    aug = aug + ((z ** 2 - mu_ineq ** 2) / (2 * rho)).sum(dim=1)
                if h_eq.shape[1] > 0:
                    aug = aug + (mu_eq * h_eq + 0.5 * rho * h_eq ** 2).sum(dim=1)

                loss = (f + aug).sum()
                loss.backward()
                return loss

            optimizer.step(closure)

            with torch.no_grad():
                g_ineq, h_eq = problem.constraint_terms(x)
                if g_ineq.shape[1] > 0:
                    mu_ineq = torch.relu(mu_ineq + rho * g_ineq)
                if h_eq.shape[1] > 0:
                    mu_eq = mu_eq + rho * h_eq
                rho = min(rho * args.rho_growth, args.rho_max)

                worst = problem.max_violation(x).max().item()
            if args.verbose:
                print(f"{verbose_prefix}p={p:>2} outer={outer + 1}/{args.outer_iters} "
                      f"rho={rho:.3g} max_violation={worst:.3g}")
            if worst < args.feasibility_tol:
                break

        with torch.no_grad():
            fval = problem.objective(x, p)

    with torch.no_grad():
        max_viol = problem.max_violation(x)

    return x.detach(), fval.detach(), max_viol


def main():
    # line-buffer stdout even when redirected to a file/pipe, so progress
    # (loss/violation per outer iteration, subject-batch progress) shows up
    # as it happens instead of only at exit
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except AttributeError:
        pass

    args = parse_args()
    dtype = torch.float32 if args.dtype == "float32" else torch.float64
    device = torch.device(args.device)

    print(f"[gpu_presolve] loading '{args.input}'...")
    data = load_export(args.input)

    S = data["C_all"].shape[0]
    N_full = data["num_nodes_full"]
    p_val = [float(p) for p in data["p_val"]]

    # full_to_reduced is 1-based with 0 == boundary node; keep the sentinel
    # as-is so index 0 of the zero-padded x vector is used for boundary
    # corners (see ShimProblem._current_density_norm)
    connectivity_reduced = data["full_to_reduced"][data["ConnectivityList"] - 1]

    print(f"[gpu_presolve] {S} subjects, {data['num_nodes_red']}/{N_full} free nodes, "
          f"{connectivity_reduced.shape[0]} triangles, device={device}, dtype={dtype}")

    batch_size = args.subjects_per_batch if args.subjects_per_batch > 0 else S

    sf_vals_tot_all = np.zeros((S, N_full), dtype=np.float64)
    exit_flags = np.ones((S,), dtype=np.int32)
    max_viol_all = np.zeros((S,), dtype=np.float64)
    fval_all = np.zeros((S,), dtype=np.float64)

    t_start = time.time()
    for lo in range(0, S, batch_size):
        hi = min(lo + batch_size, S)
        print(f"[gpu_presolve] subjects {lo + 1}-{hi} of {S}...")

        problem = ShimProblem(
            C=data["C_all"][lo:hi], d=data["d_all"][lo:hi],
            ineq_A=data["ineq_A_red"], eq_A=data["eq_A_red"], Lap=data["Lap_red"],
            connectivity_reduced=connectivity_reduced, F=data["F"],
            jmax=float(data.get("jmax_scale", 1.05)) * data["jmax"], lambda_lap=data["lambda_lap"],
            device=device, dtype=dtype,
        )

        x_red, fval, max_viol = solve_batch(problem, p_val, args, verbose_prefix=f"  [{lo + 1}-{hi}] ")

        x_red_np = x_red.cpu().double().numpy()
        # scatter reduced solution back into the full node vector (boundary
        # nodes stay 0), matching `sf_vals_tot(non_zero_vect) = sf_vals;` in
        # the MATLAB code
        sf_vals_tot_all[lo:hi, data["non_zero_vect"]] = x_red_np

        max_viol_np = max_viol.cpu().double().numpy()
        max_viol_all[lo:hi] = max_viol_np
        fval_all[lo:hi] = fval.cpu().double().numpy()
        exit_flags[lo:hi] = np.where(max_viol_np < args.feasibility_tol, 1, -1)

        for i, s in enumerate(range(lo, hi)):
            if exit_flags[s] <= 0:
                print(f"  WARNING: subject {s + 1} finished with max constraint "
                      f"violation {max_viol_np[i]:.3g} (tol={args.feasibility_tol:.3g})")

    print(f"[gpu_presolve] done in {time.time() - t_start:.1f} s. "
          f"Writing '{args.output}'...")
    save_results(args.output, sf_vals_tot_all, exit_flags, max_viol_all, fval_all)
    print("[gpu_presolve] done.")


if __name__ == "__main__":
    main()
