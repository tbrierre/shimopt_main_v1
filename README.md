# shimopt_main_v1

MATLAB code to design stream-function (SF) B0 shim coils for the head and neck at 7 T, and to test wire patterns (global shimming, with spherical-harmonic baselines). The field maps are in the companion dataset `HN_database`.

You need:
- MATLAB (tested with R2026a) with the Optimization, Parallel Computing and Statistics toolboxes.
- Optional, for the GPU code: Python with PyTorch (see `python_gpu/README.md`).
- Optional: TOMLAB/SNOPT for the joint solve. Without it, `fmincon` is used.

## Structure

| Path | Content |
|---|---|
| `design/shimopt_design.m` | SF coil design (main script). All parameters are at the top; set to the coil `'1'` of the paper (Jmax = 6000 A/m, 30 A). Point `mesh_directory` to another folder of meshes to design another coil. |
| `testing/test_global.m` | Global shimming with a wire pattern, plus the SH2 baseline. |
| `testing/test_global_gpu.m` | Same as `test_global.m`, with the GPU Biot-Savart. |
| `testing/sh_global.m` | Spherical-harmonic shimming only (SH2 to SH8 ratings). |
| `common/` | Field maps, target points, Biot-Savart, shim solver, helpers, plots. |
| `python_gpu/` | GPU (PyTorch) versions of the subject-optimal SF presolve and of the wire Biot-Savart. |
| `data/meshes/<coil>/` | Former meshes (STL, mm, radius 175.8 mm) of the SF coils `'1'`, `'1-1-1-1'`, `'1-1-8'`, `'1-1-16'`, one file per channel: `L<k>_sym_10mm` = full layer, `S<kk>_<size>` = sector (positions in `data/meshes/README.md`). |
| `data/wire_patterns/sf_coils/` | Paper SF coils, 30 A·turn. `*_nopt_wp.mat` is the modal SF before the joint solve. |
| `data/wire_patterns/mca_conventional/` | Conventional loop arrays L8, L16, L32, L48. |
| `data/wire_patterns/mca_optimized/` | Optimized loop arrays Lopt8, Lopt16, Lopt32, Lopt48, 60 A·turn (20 turns × 3 A). |
| `results/` | Outputs of the scripts. |

## Use

1. Download `HN_database` and put it next to this folder: the scripts read `../HN_database/HN_database_matlab/` (design subjects `b0db_006`–`b0db_016`, test subjects `b0db_017`–`b0db_027`).
2. Open `design/shimopt_design.m`: all the parameters are at the top (meshes, field maps, wire, constraints, optimization, software). For the GPU code, set `global_design.python` to a python with PyTorch, or set `global_design.use_gpu = false` (slower).
3. In MATLAB, from this folder:

```matlab
shimopt_design      % design of the coil '1' -> results/
test_global         % test of the paper wire patterns on the test subjects -> results/
```

The joint solve uses SNOPT if `global_design.tomlab_dir` is set, `fmincon` otherwise; the `fmincon` designs are within about 0.5 Hz of the SNOPT designs of the paper. Set `solve_strategy = 'none'` to stop at the modal SF. Paper settings of the other coils: `mesh_is_symetric = [1 1 1 1]` and `presolve_strategy = 'lpm'` for `'1-1-1-1'`; `[1 1 zeros(1,8)]` / `[1 1 zeros(1,16)]` and `'sf_svd'` for `'1-1-8'` / `'1-1-16'`.

## License

GPL-3.0, see `LICENSE`. For the code from other projects, see `THIRD_PARTY.md`.
