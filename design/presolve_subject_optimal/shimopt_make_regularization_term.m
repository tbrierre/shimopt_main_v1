function [lw_Lap, Lap] = shimopt_make_regularization_term(lap_matrices, solvector_data)

fprintf("Buliding linear inequality matrix...\n");

%pre-allocate for matrices and bounds
num_layers = length(solvector_data.layer_indices);
lw_Lap     = cell(num_layers, 1);

%this are useful for when we assemble our aggregated matrices
padded_lw_Lap = cell(num_layers, 1);

%go through every single layer
for layer_index = 1:num_layers
    fprintf("\tProcessing matrices for layer %d...", layer_index);
    %=============== PROCESSING D MATRIX ==============
    %grab the density matrix at the particular layer
    lap_matrix_layer = lap_matrices{layer_index};
    lap_matrix_layer = sparse(lap_matrix_layer);

    %============ PAD AND INSERT INTO CELLS =========
    %construct the padded matrix for construction of the overall inequality vector 
    padded_rows = size(lap_matrix_layer, 1);
    padded_cols = solvector_data.num_sf;
    padded_layer_matrix = sparse(padded_rows, padded_cols);                
    padded_layer_matrix(:, solvector_data.layer_indices{layer_index}) = lap_matrix_layer;        

    %save the un-padded and padded layer matrix into our collection
    padded_lw_Lap{layer_index} = padded_layer_matrix;
    lw_Lap{layer_index}        = lap_matrix_layer;

    fprintf("done.\n");
end    

fprintf("\tConcatenating matrices...");
%build a single large linear inequality vector from the constraint
%matrices; these should come out as sparse
Lap = vertcat(padded_lw_Lap{:});
fprintf("done.\n");    

%done with linear inequality constraints
fprintf("...done.\n");    
end