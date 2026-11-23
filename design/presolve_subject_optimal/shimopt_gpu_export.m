function shimopt_gpu_export(optimization_data, mesh, jmax, out_file)
% SHIMOPT_GPU_EXPORT  Export everything needed to run the per-subject
% stream-function presolve (normally done by
% shimopt_optimize_per_subject_l2_reg_lap_red_v2.m) in Python/PyTorch on a
% GPU instead of via fmincon.
%
% USAGE
%   Run the design pipeline (design/shimopt_design.m) up through the point where
%   you would normally call:
%
%       subj_optimal_coils = shimopt_optimize_per_subject_l2_reg_lap_red_v2( ...
%           shimopt.optimization, shimopt.former_meshes_combined, ...
%           shimopt.coil_design.max_current_density);
%
%   Instead, call:
%
%       shimopt_gpu_export(shimopt.optimization, shimopt.former_meshes_combined, ...
%           shimopt.coil_design.max_current_density, 'gpu_presolve_input.mat');
%
%   Then, in a terminal, run the python GPU presolve:
%
%       python python/gpu_presolve.py --input gpu_presolve_input.mat --output gpu_presolve_output.mat
%
%   Then back in MATLAB:
%
%       subj_optimal_coils = shimopt_gpu_import('gpu_presolve_output.mat');
%       shimopt.presolve.subj_optimal_coils = subj_optimal_coils;
%       % continue exactly as shimopt_do_sf_svd.m does after computing
%       % subj_optimal_coils (split_subj_opt_coils, dominant modes, etc.)
%
% This mirrors, node for node, the math done inside
% shimopt_optimize_per_subject_l2_reg_lap_red_v2.m / compute_sf_vals /
% objective_l2_reg_v2_lap_red.m -- except the parts that are IDENTICAL
% for every subject (removing boundary nodes from the constraint
% matrices and the Laplacian, normalizing the Laplacian) are done ONCE
% here instead of being needlessly recomputed inside the per-subject
% loop.

fprintf("[shimopt_gpu_export] Extracting constraints...");
ineq_A = optimization_data.all_Aineq;

if ~isfield(optimization_data, 'all_Aeq') || isempty(optimization_data.all_Aeq)
    eq_A = [];
else
    eq_A = optimization_data.all_Aeq;
end

% +/- Inf for all nodes except boundary nodes, which are pinned to 0
lb = optimization_data.all_lb;
fprintf("done.\n");

fprintf("[shimopt_gpu_export] Getting Laplacian...");
Lap = optimization_data.Lap;
Lap = full(Lap ./ normest(Lap));
fprintf("done.\n");

% ---- remove boundary ("zero") nodes ONCE for everybody ----
% (identical to the `remove_zero_nodes` local function in
% shimopt_optimize_per_subject_l2_reg_lap_red_v2.m)
non_zero_vect = full(lb ~= 0);
non_zero_vect = non_zero_vect(:);

if isempty(ineq_A)
    ineq_A_red = [];
else
    ineq_A_red = full(ineq_A(:, non_zero_vect));
end

if isempty(eq_A)
    eq_A_red = [];
else
    eq_A_red = full(eq_A(:, non_zero_vect));
end

Lap_red = Lap(non_zero_vect, non_zero_vect);

num_nodes_full = numel(non_zero_vect);
num_nodes_red  = nnz(non_zero_vect);

% mapping from full node index -> reduced node index (0 == boundary node)
full_to_reduced = zeros(num_nodes_full, 1);
full_to_reduced(non_zero_vect) = 1:num_nodes_red;

fprintf("[shimopt_gpu_export] Reduced problem: %d -> %d free nodes.\n", ...
    num_nodes_full, num_nodes_red);

% ---- per-subject target matrices / values ----
num_subjects = length(optimization_data.per_subj_targets);

t_counts = zeros(num_subjects, 1);
for subject_no = 1:num_subjects
    t_counts(subject_no) = numel(optimization_data.per_subj_targets{subject_no});
end
t_max = max(t_counts);

C_all = zeros(num_subjects, t_max, num_nodes_red);
d_all = zeros(num_subjects, t_max);

for subject_no = 1:num_subjects
    fprintf("[shimopt_gpu_export] Slicing objective for subject %d of %d...", subject_no, num_subjects);

    C = horzcat(optimization_data.per_subj_matrices{subject_no, :});
    d = optimization_data.per_subj_targets{subject_no};
    d = full(d(:));

    C_red = full(C(:, non_zero_vect));

    ts = t_counts(subject_no);
    C_all(subject_no, 1:ts, :) = C_red;
    d_all(subject_no, 1:ts)    = d;

    fprintf("done.\n");
end

% ---- mesh info needed for the current-density (L2) regularization term ----
ConnectivityList = double(mesh.triangulation.ConnectivityList); % (num_triangles x 3), 1-based
F                = mesh.F;                                       % (num_triangles x 3 x 3)

fprintf("[shimopt_gpu_export] Writing '%s'...", out_file);
p_val      = [2 4 8 16];
lambda_lap = optimization_data.lambda_lap;      % Laplacian regularization (coil_design.lambda_lap)
jmax_scale = optimization_data.jmax_scale;      % barrier: jmax_scale*jmax (coil_design.jmax_scale)

% NOTE: '-v7.3' (HDF5) is required, not '-v7' -- C_all alone can easily
% exceed the 2GB-per-variable limit of the older MAT-file format once you
% have more than a handful of subjects and/or a large mesh.
save(out_file, ...
    'ineq_A_red', 'eq_A_red', 'Lap_red', ...
    'C_all', 'd_all', 't_counts', ...
    'ConnectivityList', 'F', 'full_to_reduced', ...
    'non_zero_vect', 'num_nodes_full', 'num_nodes_red', ...
    'jmax', 'jmax_scale', 'p_val', 'lambda_lap', '-v7.3', '-nocompression');
fprintf("done.\n");

end
