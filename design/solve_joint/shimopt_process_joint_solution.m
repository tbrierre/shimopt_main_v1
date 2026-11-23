function [sf_vals, fm_layer_weights] = shimopt_process_joint_solution(joint_solution, solvector, verbose)
    %from the joint solution, extract solutions for each stream function
    %layer (and the layer-subject weights, but those are basically unused)
    %
    %   verbose : optional, default true

    if nargin < 3 || isempty(verbose), verbose = true; end

    if verbose, fprintf("Extracting from joint solution..."); end
    %start by defining variables
    num_layers = length(solvector.layer_indices);
    sf_vals    = cell(num_layers, 1);
    %pull out the stream function solutions to each layer
    for layer_no = 1:num_layers
        sf_vals{layer_no} = joint_solution(solvector.layer_indices{layer_no});
    end
    %and the end of the joint solution are the subject-layer weights
    fm_layer_weights = joint_solution((solvector.num_sf + 1):end);
    if verbose, fprintf("done\n"); end
end