function [lw_lb, lw_ub, lb, ub] = shimopt_make_sf_bounds_v2(bounds_vectors, internal_bounds_vectors, ...
    solvector_data)

fprintf("Buliding bounds vectors...\n");

%pre-allocate for matrices and bounds
num_layers = length(solvector_data.layer_indices);
lw_lb = cell(num_layers, 1);
lw_ub = cell(num_layers, 1);

%go through every single layer
for layer_index = 1:num_layers
    fprintf("\tProcessing bounds for layer %d...", layer_index);
    %=============== PROCESSING BOUNDS MATRIX ==============
    %grab the density matrix at the particular layer
    bounds_vector_layer = bounds_vectors{layer_index};
    internal_bounds_vector_layer = internal_bounds_vectors{layer_index};
    internal_bounds_vector_layer = any(internal_bounds_vector_layer, 2);
    %reformat the bounds vector such that non-boundary nodes are
    %unconstrained (set to infinity)
    ub_vector = double(bounds_vector_layer | internal_bounds_vector_layer);
    ub_vector(ub_vector == 1) = Inf;
    lw_ub{layer_index} = sparse(ub_vector);
    lw_lb{layer_index} = sparse(-ub_vector); %lower bounds are negative of upper bounds        

    fprintf("done.\n");
end   

fprintf("\tAssembling bounds vectors...");
%build large single bounds vectors for the large-scale optimizations
lb = vertcat(lw_lb{:});
ub = vertcat(lw_ub{:});
fprintf("done.\n");    

%done with the stream function bounds
fprintf("...done.\n");    
end