function [shimopt] = shimopt_do_seq_svd(shimopt)

t_start = datetime('now');

%to keep the clutter out of the main loop, offload the heavy
%lifting of the sequential SVD pre-solve into a function
sf_vals = shimopt_seq_svd_presolve_v2(shimopt.optimization, ...
    shimopt.coil_design, ...
    shimopt.former_meshes_combined_groups, ...
    shimopt.coil_design.max_current_density,...
    shimopt.field_map.points);

%save the relevant variables and solutions
shimopt.solution.sf_vals = sf_vals;
shimopt.solution.fm_layer_weights = [];

%save the execution time of the layer-per-mode presolve
shimopt.script_performance.seq_svd_presolve_time = datetime('now') - t_start;

end