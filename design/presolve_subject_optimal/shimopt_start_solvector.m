function solvector = shimopt_start_solvector(matrices)

    %this version of `solvector` will have the overall length of the
    %concatenated matrices and the indices of each layer
    %we'll have one field that contains the overall length of the solution
    %vector
    solvector.num_sf = 0; %we'll build this as we go through the function

    %we'll need the number of former layers to help size the solution
    %vector
    num_layers = length(matrices);

    %let's determine where in our solution vector are the stream function
    %values for each former layer
    for layer_index = 1:num_layers
        %grab the dimensions of the cz matrix at the particular index
        layer_matrix = matrices{layer_index};

        %get the number of nodes at that particular layer; will be the
        %second dimension of the matrix
        num_nodes_layer = size(layer_matrix, 2);

        %in the solution vector, the value of the stream function for all
        %the nodes will be at the specified indices below. We'll build
        %these indices now. 
        start_index = solvector.num_sf + 1;
        solvector.layer_indices(layer_index) = {start_index:start_index+num_nodes_layer-1};

        %increase the length of our solution vector based of the number of
        %nodes in the layer
        solvector.num_sf = solvector.num_sf + num_nodes_layer;
    end
end