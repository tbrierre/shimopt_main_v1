function [shimopt] = shimopt_do_joint(shimopt)

t_start = datetime('now');

name_coil = shimopt.coil_design.name_coil;

%start by assembling all the target field matrices into collections of
%large matrices, and vertically concatenating all of our target points
%update the solution vector to include some extra fields that makes
%computation of the objective function a lot faster
[joint_opt_matrices, joint_opt_targets, solvector] = ...
    shimopt_make_joint_matrices(shimopt.optimization.per_subj_matrices, ...
    shimopt.optimization.per_subj_targets, ...
    shimopt.optimization.solvector);

%prepare the joint optimization objective function--overall
%least-squares loss across all subjects
%NEW CHANGE--define linear inequality constraints as a p-norm
%barrier function in the

%     256/1000, ... %how much to grow p-norm every iteration
%     solvector,...
%     input_fun,name_coil);

%then, given the pre-optimized coils, compute the optimal layer weights
%per subjects; use this to compute the initial point
joint_opt_x0 = shimopt_make_joint_x0(   joint_opt_matrices, ...
    joint_opt_targets, ...
    shimopt.solution.sf_vals, ...
    solvector);

% debug for joint_lsqr_ojective_jmax
%     256/1000, ... %how much to grow p-norm every iteration
%     solvector);

%collect all these new important variables in the shimopt_data
%structure
shimopt.optimization.solvector           = solvector;
shimopt.optimization.joint_opt_matrices  = joint_opt_matrices;
shimopt.optimization.joint_opt_targets   = joint_opt_targets;
shimopt.optimization.joint_opt_x0        = joint_opt_x0;

%now actually run the joint optimization to further optimize our coil designs
%SNOPT (TOMLAB) as in the paper if tomlab_dir is set, fmincon otherwise
if ~isempty(shimopt.coil_design.tomlab_dir)
    joint_solution = shimopt_do_joint_optimization_pnorm_TOMLAB(shimopt.optimization, shimopt.former_meshes_combined, shimopt.coil_design.max_current_density, shimopt.coil_design.tomlab_dir);
else
    joint_solution = shimopt_do_joint_optimization_pnorm_fmincon(shimopt.optimization, shimopt.former_meshes_combined, shimopt.coil_design.max_current_density);
end

%from the solution vector, extract the layer-wise stream-function
%values and layer weights
[sf_vals, fm_layer_weights] = shimopt_process_joint_solution(joint_solution, shimopt.optimization.solvector);

shimopt.joint_solution.solution = joint_solution;
shimopt.joint_solution.sf_vals  = sf_vals; 
shimopt.joint_solution.fm_layer_weights = fm_layer_weights;

%save the execution time of the joint optimization
shimopt.script_performance.joint_solve_time = datetime('now') - t_start;

end

%%

% 
% % from the solution vector, extract the layer-wise stream-function
% % values and layer weights
% 
% 
% 

