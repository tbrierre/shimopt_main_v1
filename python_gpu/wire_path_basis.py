#!/usr/bin/env python3
"""
GPU (PyTorch) replacement for the wire-path Biot-Savart field basis
computation in
common/shimming_and_wire_metrics/shimopt_target_points_wire_paths.m.

Usage (called by shimopt_target_points_wire_paths_py.m -- see that file
for the MATLAB-side drop-in replacement):

    python wire_path_basis.py --input wire_basis_input.mat --output wire_basis_output.mat

Input .mat (written by shimopt_target_points_wire_paths_py.m) must contain:
    target_points   (M, 3) meters
    seg_start       (N, 3) meters, ALL wire segments of ALL channels concatenated
    seg_end         (N, 3) meters
    seg_channel     (N,)   1-based channel index per segment (MATLAB convention)
    num_channels    scalar
    gl_numpoints    scalar

Output .mat contains:
    basis_x, basis_y, basis_z   (M, num_channels), matching
        [basis_x, basis_y, basis_z] = shimopt_target_points_wire_paths(...)
"""
from __future__ import annotations

import argparse
import sys
import time

import numpy as np
import torch
from scipy.io import loadmat, savemat

from biot_savart_gpu import wire_paths_field_basis


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--dtype", default="float64", choices=["float32", "float64"],
                     help="float64 recommended for closest match to MATLAB's double precision")
    ap.add_argument("--target-chunk-size", type=int, default=4096,
                     help="target points processed per GPU batch (lower this if you run out of memory)")
    return ap.parse_args()


def main():
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except AttributeError:
        pass

    args = parse_args()
    dtype = torch.float64 if args.dtype == "float64" else torch.float32
    device = torch.device(args.device)

    print(f"[wire_path_basis] loading '{args.input}'...")
    data = loadmat(args.input)

    target_points = np.asarray(data["target_points"], dtype=np.float64)
    seg_start = np.asarray(data["seg_start"], dtype=np.float64)
    seg_end = np.asarray(data["seg_end"], dtype=np.float64)
    seg_channel = np.asarray(data["seg_channel"]).ravel().astype(np.int64) - 1  # 1-based -> 0-based
    num_channels = int(np.asarray(data["num_channels"]).ravel()[0])
    gl_numpoints = int(np.asarray(data["gl_numpoints"]).ravel()[0])

    print(f"[wire_path_basis] {target_points.shape[0]} target points, {seg_start.shape[0]} segments, "
          f"{num_channels} channels, gl_numpoints={gl_numpoints}, device={device}, dtype={dtype}")

    t0 = time.time()
    basis_x, basis_y, basis_z = wire_paths_field_basis(
        target_points, seg_start, seg_end, seg_channel, num_channels,
        gl_numpoints=gl_numpoints, device=device, dtype=dtype,
        target_chunk_size=args.target_chunk_size,
    )
    print(f"[wire_path_basis] done in {time.time() - t0:.1f} s. Writing '{args.output}'...")

    savemat(args.output, {"basis_x": basis_x, "basis_y": basis_y, "basis_z": basis_z}, do_compression=True)
    print("[wire_path_basis] done.")


if __name__ == "__main__":
    main()
