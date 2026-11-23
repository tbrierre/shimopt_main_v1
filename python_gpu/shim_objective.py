"""
Batched, GPU-friendly re-implementation of the per-subject stream-function
objective from design/presolve_subject_optimal/objective_l2_reg_v2_lap_red.m.

    f(x) = ||C x - d||_2^2                      (data term, f1)
         + mean_over_triangles[ (||J||_2 / Jmax)^(2p) ]   (current-density
                                                            regularization, f2)
         + lambda_lap * ||Lap x||_2^2           (Laplacian smoothing, f3)

Everything below is written with an explicit leading "subject" batch
dimension S, so ALL subjects are optimized simultaneously as one batched
problem on the GPU instead of looping subject-by-subject like the MATLAB
fmincon-based code does. The linear constraint matrices (ineq_A, eq_A) and
the Laplacian are identical for every subject (they only depend on the
former geometry), so they carry no batch dimension; only C, d and the
optimization variable x do.

We rely on PyTorch autograd for gradients instead of the hand-derived
grad1/grad2/grad3 formulas in the MATLAB code -- the forward pass below is
a direct transcription of the MATLAB math, so autograd gives the exact
same gradients "for free" and correctly, without re-deriving/re-verifying
them by hand.
"""
from __future__ import annotations

import torch


class ShimProblem:
    def __init__(self, C, d, ineq_A, eq_A, Lap, connectivity_reduced, F,
                 jmax, lambda_lap, device, dtype=torch.float32):
        """
        C:  (S, T, N)  per-subject data matrix, zero-padded to T rows
        d:  (S, T)     per-subject target values, zero-padded
        ineq_A: (M, N) or (0, *)  shared inequality matrix (-1 <= ineq_A x <= 1)
        eq_A:   (K, N) or (0, *)  shared equality matrix (eq_A x == 0)
        Lap: (N, N)    shared, boundary-reduced, operator-norm-normalized Laplacian
        connectivity_reduced: (T_tri, 3) long, 1-based reduced node index per
            triangle corner, 0 meaning "this corner is a boundary node -> zero
            stream function value" (mirrors `full_to_reduced` remapping in the
            MATLAB gradient code)
        F: (T_tri, 3, 3) current-density basis matrix (mesh.F in MATLAB);
           F[:, :, c] holds the 3-vector basis contribution of corner c
        jmax: scalar, the (already 1.05x-inflated) max current density
        lambda_lap: scalar, Laplacian regularization weight
        """
        self.device = device
        self.dtype = dtype

        self.S, self.T, self.N = C.shape
        self.jmax = jmax
        self.lambda_lap = lambda_lap

        # ---- normalize each subject's (C, d) pair by ||d||_2, exactly like
        # the MATLAB code's `scale_factor = vecnorm(d); d = d/scale_factor; ...`
        # (padded rows are all-zero, so they don't affect the norm) ----
        d = torch.as_tensor(d, device=device, dtype=dtype)
        C = torch.as_tensor(C, device=device, dtype=dtype)
        scale = d.norm(dim=1, keepdim=True)
        safe_scale = torch.where(scale == 0, torch.ones_like(scale), scale)
        self.d = d / safe_scale
        self.C = C / safe_scale.unsqueeze(-1)

        self.has_ineq = ineq_A is not None and ineq_A.shape[0] > 0
        self.has_eq = eq_A is not None and eq_A.shape[0] > 0
        self.ineq_A = torch.as_tensor(ineq_A, device=device, dtype=dtype) if self.has_ineq else None
        self.eq_A = torch.as_tensor(eq_A, device=device, dtype=dtype) if self.has_eq else None
        self.Lap = torch.as_tensor(Lap, device=device, dtype=dtype)

        # index 0 of the padded vector is a permanent zero -> handles
        # boundary-node corners with a plain gather, no scatter/mask needed
        self.connectivity_reduced = torch.as_tensor(
            connectivity_reduced, device=device, dtype=torch.long)
        F = torch.as_tensor(F, device=device, dtype=dtype)  # (T_tri, 3, 3)
        # rearrange so F_corner[c] is (T_tri, 3) -> basis vector per triangle
        # for corner c; keep as (T_tri, 3[dxyz], 3[corner]) for the einsum below
        self.F = F

    def _current_density_norm(self, x: torch.Tensor) -> torch.Tensor:
        """x: (S, N) -> j_norm: (S, T_tri)"""
        zero_col = torch.zeros(x.shape[0], 1, device=x.device, dtype=x.dtype)
        x_pad = torch.cat([zero_col, x], dim=1)  # (S, N+1); index 0 == boundary
        x_tri = x_pad[:, self.connectivity_reduced]  # (S, T_tri, 3)
        # j_vec[s, t, d] = sum_c F[t, d, c] * x_tri[s, t, c]
        j_vec = torch.einsum('tdc,stc->std', self.F, x_tri)  # (S, T_tri, 3)
        return j_vec.norm(dim=-1)  # (S, T_tri)

    def objective(self, x: torch.Tensor, p: float) -> torch.Tensor:
        """Per-subject objective value f1+f2+f3. x: (S, N) -> (S,)"""
        r = torch.einsum('stn,sn->st', self.C, x) - self.d
        f1 = (r ** 2).sum(dim=1)

        j_norm = self._current_density_norm(x)
        c = j_norm / self.jmax
        f2 = (c ** (2 * p)).mean(dim=1)

        Lx = x @ self.Lap.t()
        f3 = self.lambda_lap * (Lx ** 2).sum(dim=1)

        return f1 + f2 + f3

    def constraint_terms(self, x: torch.Tensor):
        """Returns (g_ineq, h_eq): the raw (unsquared) constraint residuals.

        g_ineq: (S, 2M) stacked [Ax - 1; -Ax - 1], feasible when <= 0
                (mirrors MATLAB's `-1 <= ineq_A*x <= 1` expressed as
                `[ineq_A; -ineq_A] * x <= 1`)
        h_eq:   (S, K) equality residual, feasible when == 0
        """
        S = x.shape[0]
        if self.has_ineq:
            Ax = x @ self.ineq_A.t()
            g_ineq = torch.cat([Ax - 1.0, -Ax - 1.0], dim=1)
        else:
            g_ineq = x.new_zeros(S, 0)

        if self.has_eq:
            h_eq = x @ self.eq_A.t()
        else:
            h_eq = x.new_zeros(S, 0)

        return g_ineq, h_eq

    def max_violation(self, x: torch.Tensor) -> torch.Tensor:
        """Per-subject worst-case constraint violation (0 == feasible)."""
        g_ineq, h_eq = self.constraint_terms(x)
        S = x.shape[0]
        viol = x.new_zeros(S)
        if g_ineq.shape[1] > 0:
            viol = torch.maximum(viol, g_ineq.clamp(min=0).max(dim=1).values)
        if h_eq.shape[1] > 0:
            viol = torch.maximum(viol, h_eq.abs().max(dim=1).values)
        return viol
