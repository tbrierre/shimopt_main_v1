# python_gpu

GPU (PyTorch) versions of the two slow steps of the MATLAB code. MATLAB calls them through a `..._py.m` wrapper with the same inputs and outputs as the CPU function, so you can switch between CPU and GPU without changing anything else.

| Python script | Replaces (CPU) | MATLAB wrapper |
|---|---|---|
| `gpu_presolve.py` | `design/presolve_subject_optimal/shimopt_optimize_per_subject_l2_reg_lap_red_v2.m` (subject-optimal SFs, one `fmincon` per subject) | `shimopt_optimize_per_subject_l2_reg_lap_red_v2_py.m` |
| `wire_path_basis.py` | `common/shimming_and_wire_metrics/shimopt_target_points_wire_paths.m` (Biot-Savart field of a wire pattern) | `shimopt_target_points_wire_paths_py.m` |

`shim_objective.py`, `biot_savart_gpu.py` and `mat_io.py` are the modules the two scripts use. `tests/test_against_matlab.py` checks the objective and gradient against the MATLAB function.

## Install

```bash
pip install -r requirements.txt
pip install torch            # pick the CUDA build that matches your GPU: https://pytorch.org/get-started/locally/
```

Then set `global_design.python` in `design/shimopt_design.m` (and `python_exe` in `testing/test_global_gpu.m`) to this python.

## Subject-optimal presolve (`gpu_presolve.py`)

- All design subjects are solved at once, as one batched problem (the constraint matrices and the Laplacian are the same for every subject; only the target field changes).
- L-BFGS with an augmented-Lagrangian loop for the linear constraints (force, torque, boundary nodes), instead of `fmincon` interior-point.
- Same objective as the MATLAB function: field error + current-density barrier at `jmax_scale * Jmax` + Laplacian smoothing (`lambda_lap`), with the p-norm continuation p = 2, 4, 8, 16. `jmax_scale` and `lambda_lap` are read from the design (`shimopt_design.m`).
- Defaults: float64, 3000 L-BFGS iterations per stage. Fewer iterations or float32 stop before convergence and give subject-optimal SFs that are too small.
- Check `max_constraint_violation` in the output (MATLAB warns when a subject exceeds `--feasibility-tol`, default 1e-3).

Options: `python gpu_presolve.py --help`. Extra options can be passed from MATLAB with `global_design.gpu_options = {'ExtraArgs', '--inner-iters 5000'}` in `shimopt_design.m`.

Manual use (export, run on another machine, import):

```matlab
shimopt_gpu_export(shimopt.optimization, shimopt.former_meshes_combined, ...
    shimopt.coil_design.max_current_density, 'gpu_presolve_input.mat');
```
```bash
python gpu_presolve.py --input gpu_presolve_input.mat --output gpu_presolve_output.mat --verbose
```
```matlab
subj_optimal_coils = shimopt_gpu_import('gpu_presolve_output.mat');
```

## Wire-pattern field basis (`wire_path_basis.py`)

Computes the Biot-Savart field of every channel of a wire pattern at all target points in one GPU call (Gauss-Legendre quadrature on each segment, as in the MATLAB function). Used by `testing/test_global_gpu.m`. It gives the same result as `testing/test_global.m` to numerical precision, and is much faster for coils with many channels.
