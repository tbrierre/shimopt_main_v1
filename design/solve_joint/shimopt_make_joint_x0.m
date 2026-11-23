function joint_opt_x0 = shimopt_make_joint_x0(joint_opt_matrices, joint_opt_targets, layer_sf_vals, solvector, verbose)
    %optimally solve all of our layer weights given our previously solved
    %stream function values--use this to optimally solve our layer weights
    %
    %   verbose : optional, default true

    if nargin < 5 || isempty(verbose), verbose = true; end

    if verbose, fprintf("Generating joint optimization initial starting vector...\n"); end
    %start by vertically concatenating our stream function values to
    %represent the entire shim system
    all_sf = vertcat(layer_sf_vals{:});
   
    %then generate a basis using the computed stream function values and
    %the joint optimization matrices; do so via matrix multiply
    %this effectively determines how each layer can shim each field
    subj_layer_basis = cell(length(joint_opt_matrices), 1);
    for submx_no = 1:length(joint_opt_matrices)
        %start with a vector of appropriate size
        %and fill the appropriate parts in using the particular joint
        %optimization matrix
        basis_vec = zeros(size(joint_opt_targets));
        basis_vec(solvector.sub_mx_rows{submx_no}) = joint_opt_matrices{submx_no} * ...
                                                     all_sf(solvector.sub_mx_cols{submx_no});
        subj_layer_basis{submx_no} = basis_vec;
    end

    %lets then generate lower and upper bounds of our bases; we can drive
    %each layer with full forward current or full reverse current (-1 to 1)
    lb = -ones(length(subj_layer_basis), 1);
    ub = ones(length(subj_layer_basis), 1);
    %assemble all the layers of the basis into a matrix
    basis_matrix = horzcat(subj_layer_basis{:});
    %drive each layer to optimally shim each subject
    lsq_options = optimoptions('lsqlin');
    if verbose
        lsq_options.Display = 'iter-detailed';
    else
        lsq_options.Display = 'off';
    end
    lsq_options.Algorithm = 'interior-point'; %smaller, better conditioned problem, can use interior point
    optimal_weights = lsqlin(basis_matrix, joint_opt_targets, ...
                             [], [], [], [], ...  %no linear inequalities or equalitites
                             lb, ub, ...          %use the bounds as described above
                             zeros(size(lb)), ... %starting vector of zeros
                             lsq_options);
    %our starting point for the joint optimization will be the optimal
    %weights combined with the starting stream function values
    joint_opt_x0 = [all_sf; optimal_weights];
    if verbose, fprintf("...done\n"); end
end