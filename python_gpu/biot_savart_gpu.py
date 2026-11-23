"""
Batched, GPU-friendly re-implementation of the wire-path field basis
computation from
common/shimming_and_wire_metrics/shimopt_target_points_wire_paths.m /
common/shimming_and_wire_metrics/shimopt_biot_savart_wire.m.

The MATLAB code loops over channels, then over every wire segment within a
channel, calling shimopt_biot_savart_wire once per segment (each call
already vectorized over target points and Gauss-Legendre quadrature points,
but the segment loop itself is a serial `for`, only lightly parallelized
across target-point chunks via `parfor`/CPU cores). For a coil with many
channels and/or a dense wire pattern (thousands of segments per channel),
this segment loop dominates runtime.

Here, ALL segments of ALL channels are flattened into one batch and the
Biot-Savart contribution of every (segment, quadrature point, target point)
triple is computed as a single set of batched tensor ops, chunked only over
target points to bound GPU memory. Per-segment contributions are then
summed per channel with `index_add_` (replacing the MATLAB per-channel
accumulation loop).

The math is transcribed directly from `biot_savart_integrand` in
shimopt_biot_savart_wire.m, including using the exact same (low-order)
Gauss-Legendre quadrature rule -- this is a batching/vectorization
speedup, not a different (e.g. closed-form) algorithm, so results match
the MATLAB function's approximation, not just its converged limit.
"""
from __future__ import annotations

import numpy as np
import torch

MU_0_OVER_FOURPI = 1e-7


def gauss_legendre(n: int):
    """Gauss-Legendre nodes/weights on [-1, 1], matching MATLAB's
    helper_scripts/gauss.m (both compute the standard Gauss-Legendre rule;
    verified to agree with MATLAB's Newton-iteration implementation to
    float64 precision for n up to at least 16)."""
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def wire_paths_field_basis(
    target_points: np.ndarray,
    seg_start: np.ndarray,
    seg_end: np.ndarray,
    seg_channel: np.ndarray,
    num_channels: int,
    gl_numpoints: int = 5,
    device=None,
    dtype=torch.float64,
    target_chunk_size: int = 4096,
):
    """
    target_points: (M, 3) meters
    seg_start, seg_end: (N, 3) meters -- ALL wire segments of ALL channels,
        concatenated
    seg_channel: (N,) int -- 0-based channel index of each segment
    num_channels: number of channels (== seg_channel.max() + 1, but passed
        explicitly so an all-zero-contribution channel isn't dropped)
    gl_numpoints: Gauss-Legendre quadrature order (must match the MATLAB
        call site, e.g. shimopt_target_points_wire_paths(..., 3))

    Returns (basis_x, basis_y, basis_z), each (M, num_channels) numpy
    arrays -- the same shape/meaning as MATLAB's [basis_x, basis_y, basis_z].
    """
    if device is None:
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    target_points = torch.as_tensor(target_points, device=device, dtype=dtype)
    seg_start = torch.as_tensor(seg_start, device=device, dtype=dtype)
    seg_end = torch.as_tensor(seg_end, device=device, dtype=dtype)
    seg_channel = torch.as_tensor(seg_channel, device=device, dtype=torch.long)

    M = target_points.shape[0]
    N = seg_start.shape[0]

    displacement = seg_end - seg_start                       # (N, 3)
    length = displacement.norm(dim=-1)                        # (N,)
    hat = displacement / length.unsqueeze(-1)                 # (N, 3)

    gx, gw = gauss_legendre(gl_numpoints)
    gx = torch.as_tensor(gx, device=device, dtype=dtype)       # (G,)
    gw = torch.as_tensor(gw, device=device, dtype=dtype)       # (G,)

    # per-segment quadrature points/weights, scaled onto [0, length]
    t = (length.unsqueeze(-1) / 2) * (gx.unsqueeze(0) + 1.0)   # (N, G)
    w = (length.unsqueeze(-1) / 2) * gw.unsqueeze(0)           # (N, G)

    # integration coordinates in 3-space: (N, G, 3)
    integ_coords = seg_start.unsqueeze(1) + hat.unsqueeze(1) * t.unsqueeze(-1)

    basis = torch.zeros(num_channels, M, 3, device=device, dtype=dtype)

    for lo in range(0, M, target_chunk_size):
        hi = min(lo + target_chunk_size, M)
        pts = target_points[lo:hi]                             # (Mc, 3)

        # r - r': (N, G, Mc, 3)
        diff = pts.view(1, 1, -1, 3) - integ_coords.unsqueeze(2)
        r = diff.norm(dim=-1)                                  # (N, G, Mc)
        r3 = r ** 3

        dl_hat = hat.view(N, 1, 1, 3).expand(-1, diff.shape[1], diff.shape[2], -1)
        field = torch.cross(dl_hat, diff, dim=-1) / r3.unsqueeze(-1)  # (N, G, Mc, 3)
        field = field * w.unsqueeze(-1).unsqueeze(-1)          # apply GL weights
        field = field.sum(dim=1) * MU_0_OVER_FOURPI            # sum over quad pts -> (N, Mc, 3)

        basis[:, lo:hi, :].index_add_(0, seg_channel, field)

    basis = basis.cpu().numpy()
    return basis[:, :, 0].T, basis[:, :, 1].T, basis[:, :, 2].T
