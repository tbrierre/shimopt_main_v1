function [shimopt] = shimopt_do_sf_svd(shimopt)

t_start = datetime('now');

delete(gcp('nocreate')); % delete parallel pool for optimization

%design subject-optimal stream function coils for each field map, save all
%the stream function values

if shimopt.coil_design.use_gpu   % GPU (PyTorch, python_gpu/) or CPU (fmincon) subject-optimal SFs
    subj_optimal_coils = shimopt_optimize_per_subject_l2_reg_lap_red_v2_py(shimopt.optimization, ...
        shimopt.former_meshes_combined, ...
        shimopt.coil_design.max_current_density, 'PythonExecutable', shimopt.coil_design.python, shimopt.coil_design.gpu_options{:});
else
    subj_optimal_coils = shimopt_optimize_per_subject_l2_reg_lap_red_v2(shimopt.optimization, ...
        shimopt.former_meshes_combined, ...
        shimopt.coil_design.max_current_density);
end

%split the subject optimal coils channel-by-channel
%first dimension will be the subject number, second will be the
%channel number
split_subj_opt_coils = shimopt_split_subj_opt_coils(subj_optimal_coils, ...
    shimopt.optimization.solvector);

%now that we have the subject-optimal coils split by channel, find
%the dominant field mode produced by each channel across all
%subjects. This will be computed by performing the SVD on the
%field produced by a particular channel across all subjects
channel_modes = shimopt_extract_dominant_modes_sf_svd(split_subj_opt_coils, ...
    shimopt.optimization.design_points_matrices,...
    shimopt.field_map.coil_design_target_points,...
    shimopt.former_meshes);

%now that we have the target field modes for each channel, solve
%each channel to achieve said target field. We can use the same
%optimization function that we defined in the layer-per-mode solve
%strategy
sf_vals = shimopt_solve_layer_per_mode_l2_reg_lap_red(shimopt.optimization, ...
    channel_modes, ...
    shimopt.former_meshes, ...
    shimopt.coil_design.max_current_density); %singular vals in truncated SVD regularization

%save the relevant variables and solutions
shimopt.presolve.subj_optimal_coils = subj_optimal_coils;
shimopt.solution.fm_layer_weights   = [];
shimopt.solution.sf_vals            = sf_vals;

%save the execution time of the sf_svd presolve
shimopt.script_performance.sf_svd_presolve_time = datetime('now') - t_start;

end