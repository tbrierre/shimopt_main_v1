function [lw_Aineq, Aineq] = shimopt_make_linear_ineq(  d_matrices, ...
                                                        f_matrices, ...
                                                        t_matrices, ...
                                                        m_matrices, ...
                                                        solvector_data, ...
                                                        constraints)
    fprintf("Buliding linear inequality matrix...\n");

    %pre-allocate for matrices and bounds
    num_layers = length(solvector_data.layer_indices);
    lw_Aineq   = cell(num_layers, 1);

    %this are useful for when we assemble our aggregated matrices
    padded_lw_Aineq = cell(num_layers, 1);

    %go through every single layer
    for layer_index = 1:num_layers
        fprintf("\tProcessing matrices for layer %d...", layer_index);
        %=============== PROCESSING D MATRIX ==============
        %grab the density matrix at the particular layer
        d_matrix_layer = d_matrices{layer_index};
        d_matrix_layer = sparse(d_matrix_layer);

        %also save a bounds vector that corresponds to the layer of the
        %d-matrix. The bounds here will be limited to our current density
        %value we computed previously
        d_bounds = ones(size(d_matrix_layer, 1), 1) * constraints.max_current_density_apm;
        d_bounds = sparse(d_bounds);
                
        %============= PROCESSING F MATRIX ==============
        %grab the force matrix at the particular layer
        f_matrix_layer = sparse(f_matrices{layer_index});

        %also save a bounds vector that corresponds to the layer of the
        %f-matrix. Our bounds are already specified as a vector, so just
        %need to match shapes.
        f_bounds = sparse(constraints.max_force_npa');

        %============= PROCESSING T MATRIX ==============
        %grab the force matrix at the particular layer
        t_matrix_layer = sparse(t_matrices{layer_index});                

        %also save a bounds vector that corresponds to the layer of the
        %f-matrix. Our bounds are already specified as a vector, so just
        %need to match shapes. 
        t_bounds = sparse(constraints.max_torque_nmpa');

        %============= PROCESSING M MATRIX ==============
        %grab the mutual inductance matrix at the particular layer
        m_matrix_layer = sparse(m_matrices{layer_index});                

        %also save a bounds vector that corresponds to the layer of the
        %m-matrix. Our bounds are already specified as a vector, so just
        %need to match shapes. 
        m_bounds = sparse(constraints.max_mutual_inductance');

        %============ ASSEMBLING LAYER MATRICES ============
        %vertically concatenate all the matrices and bounds
        %both the matrices and bounds should pop out as sparse
        assembled_layer_matrices = [f_matrix_layer; t_matrix_layer ; m_matrix_layer];    %d_matrix_layer];%;    
        assembled_layer_bounds   = [f_bounds; t_bounds ; m_bounds];               % d_bounds];% ;

        %============ NORMALIZING MATRICES ============
        %normalize matrices such that the inequality bounds are between -1
        %and 1; this has a normalization effect but also makes us easier to
        %construct the p-norm barrier function for the joint-optimization
        %step
        %accomplish this by row-wise dividing the assembled matrix by the
        %bounds
        norm_layer_ineq = assembled_layer_matrices ./ assembled_layer_bounds;              

        %============ PAD AND INSERT INTO CELLS =========
        %construct the padded matrix for construction of the overall inequality vector 
        padded_rows = size(norm_layer_ineq, 1);
        padded_cols = solvector_data.num_sf;
        padded_layer_matrix = sparse(padded_rows, padded_cols);                
        padded_layer_matrix(:, solvector_data.layer_indices{layer_index}) = norm_layer_ineq;        

        %save the un-padded and padded layer matrix into our collection
        padded_lw_Aineq{layer_index} = padded_layer_matrix;
        lw_Aineq{layer_index}        = norm_layer_ineq;

        fprintf("done.\n");
    end    
    
    fprintf("\tConcatenating matrices...");
    %build a single large linear inequality vector from the constraint
    %matrices; these should come out as sparse
    Aineq = vertcat(padded_lw_Aineq{:});
    fprintf("done.\n");    

    %done with linear inequality constraints
    fprintf("...done.\n");    
end