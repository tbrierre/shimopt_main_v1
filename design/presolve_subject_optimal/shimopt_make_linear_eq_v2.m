function [lw_Aeq, Aeq] = shimopt_make_linear_eq_v2(internal_bounds_vect, solvector_data)

fprintf("Buliding linear equality matrix...\n");

%pre-allocate for matrices and bounds
num_layers = length(solvector_data.layer_indices);
padded_bounds_matrices = cell(num_layers, 1);
lw_Aeq = cell(num_layers, 1);
lw_beq = cell(num_layers, 1);

%go through every single layer
for layer_index = 1:num_layers
    fprintf("\tProcessing matrices for layer %d...", layer_index);
    %=============== PROCESSING BOUNDS MATRIX ==============
    %grab the density matrix at the particular layer
    internal_bounds_layer = internal_bounds_vect{layer_index};
    bounds_matrix_layer = [];
    for border = 1:size(internal_bounds_layer,2)
        idx = find(internal_bounds_layer(:,border) == 1);
        bounds_matrix_border  = zeros(numel(idx)-1, solvector_data.num_sf);
        for k = 2:numel(idx)
            bounds_matrix_border(k-1, idx(1)) = 1;
            bounds_matrix_border(k-1, idx(k)) = -1;
        end
        bounds_matrix_layer = [bounds_matrix_layer ;bounds_matrix_border];
    end
    
    %the layer-wise matrices will just be the bounds matrix--pass it
    %off; sparsify for memory
    lw_Aeq{layer_index} = sparse(bounds_matrix_layer);

    %size a padded array with the appropriate dimensions
    %will have the same number of rows as the present layer d-matrix,
    %and needs a column for every variable in the solution vector
    padded_bounds_matrix = zeros(size(bounds_matrix_layer, 1), solvector_data.num_sf);

    %insert the d_matrix at the correct spot in the padded matrix
    padded_bounds_matrix(:, solvector_data.layer_indices{layer_index}) = bounds_matrix_layer;

    %save a sparse version of the specified matrix to the collection of
    %matrices
    padded_bounds_matrices{layer_index} = sparse(padded_bounds_matrix);

    fprintf("done.\n");
end

fprintf("\tAssembling padded constraint matrices...");
%assemble the matrices using vertical concatenation
assembled_bounds_matrices = vertcat(padded_bounds_matrices{:});
fprintf("done.\n");    

fprintf("\tConcatenating matrices...");
%build a single large linear equality vector from the constraint
%matrices
%presently, this code doesn't do anything other than reassign
%variables, but leaving this here for the future
Aeq = vertcat(assembled_bounds_matrices);
fprintf("done.\n");    

%done with linear equality constraints
fprintf("...done.\n");    
end