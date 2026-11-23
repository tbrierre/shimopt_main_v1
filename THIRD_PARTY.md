# Third-party code

Parts of this repository come from, or are adapted from, other projects. Their original licenses apply to these files.

| File(s) | Origin | License |
|---|---|---|
| `design/post_processing/shimopt_check_mutual_loop_inclusion.m`, `design/post_processing/shimopt_topological_loop_grouping.m`, `common/helpers/calc_3d_rotation_matrix_by_vector.m` | CoilGen, P. Amrein (Uniklinik Freiburg), https://github.com/Philipp-MR/CoilGen | GPL-3.0 |
| `common/helpers/cotmatrix.m`, `common/helpers/massmatrix.m` | gptoolbox, A. Jacobson, https://github.com/alecjacobson/gptoolbox | MPL-2.0 |
| `common/helpers/colorcet.m` | Colorcet colour maps, P. Kovesi, https://colorcet.com | CC BY 4.0 |
| `common/helpers/subplot_tight.m` | MATLAB File Exchange | see the file |

Optional solver: the joint solve can use TOMLAB/SNOPT (commercial, not included). Without it, MATLAB `fmincon` is used.
