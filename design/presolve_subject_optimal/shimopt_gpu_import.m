function subj_optimal_coils = shimopt_gpu_import(in_file)
% SHIMOPT_GPU_IMPORT  Load the per-subject stream-function solutions
% produced by python/gpu_presolve.py and reshape them into exactly the
% same `subj_optimal_coils` cell array format that
% shimopt_optimize_per_subject_l2_reg_lap_red_v2.m returns, so the rest
% of the pipeline (e.g. the tail of shimopt_do_sf_svd.m) doesn't need to
% know or care that the presolve happened in Python.
%
% USAGE
%   subj_optimal_coils = shimopt_gpu_import('gpu_presolve_output.mat');
%   shimopt.presolve.subj_optimal_coils = subj_optimal_coils;
%
%   % then continue exactly like the tail of shimopt_do_sf_svd.m:
%   split_subj_opt_coils = shimopt_split_subj_opt_coils(subj_optimal_coils, ...
%       shimopt.optimization.solvector);
%   channel_modes = shimopt_extract_dominant_modes_sf_svd(split_subj_opt_coils, ...
%       shimopt.optimization.design_points_matrices, ...
%       shimopt.field_map.coil_design_target_points, ...
%       shimopt.former_meshes);
%   sf_vals = shimopt_solve_layer_per_mode_l2_reg_lap_red(shimopt.optimization, ...
%       channel_modes, shimopt.former_meshes, shimopt.coil_design.max_current_density);
%   shimopt.presolve.subj_optimal_coils = subj_optimal_coils;
%   shimopt.solution.fm_layer_weights   = [];
%   shimopt.solution.sf_vals            = sf_vals;

fprintf("[shimopt_gpu_import] Loading '%s'...", in_file);
data = load(in_file);
fprintf("done.\n");

% sf_vals_tot_all: (num_subjects x num_nodes_full) full-length stream
% function values (zeros already filled in at boundary nodes -- see
% gpu_presolve.py's scatter-back step)
sf_vals_tot_all = data.sf_vals_tot_all;

num_subjects = size(sf_vals_tot_all, 1);
subj_optimal_coils = cell(num_subjects, 1);
for subject_no = 1:num_subjects
    subj_optimal_coils{subject_no} = sf_vals_tot_all(subject_no, :)';
end

if isfield(data, 'exit_flags')
    bad = find(data.exit_flags(:)' <= 0);
    for subject_no = bad
        warning("SF COMPUTATION FOR MAP %d DID NOT REPORT SUCCESS (see max_constraint_violation in '%s')", ...
            subject_no, in_file);
    end
end

fprintf("[shimopt_gpu_import] Imported %d subject-optimal coils.\n", num_subjects);

end
