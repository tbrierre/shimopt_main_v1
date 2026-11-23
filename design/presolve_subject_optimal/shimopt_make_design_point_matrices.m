function design_matrices = shimopt_make_design_point_matrices(c_matrices, ...
                                                              compute_target_points, ...
                                                              design_target_points)
    fprintf("Building design field matrices...");

    %build some helper variables
    num_layers = length(c_matrices);

    %size our output cell
    design_matrices = cell(1, num_layers);         

    %find which indices of the big spherical harmonic field matrix we care about
    %by taking the set intersection of the selected target points and
    %the sh target points. The indices of the intersection from the
    %`selected_target_points` list correspond to indices of the
    %`cz_sh_matrix` we need to take out. The indices of
    %intersection from the `map_target_points` list correspond to
    %which target field point the row relates to. This permutation
    %MUST take place otherwise our target field points will get
    %misaligned from our cz-matrix rows!
    [~, c_mx_rows, tarpt_reorder] = intersect(compute_target_points, design_target_points, 'rows');

    %ensure that we aren't missing any target points, i.e. all the
    %map target points are within the selected target points. 
    if(length(design_target_points) ~= length(c_mx_rows))
        error("Some target points for Field Map %d were not computed! Ensure all `map_target_points` are included in `selected_target_points`.", fm_index);
    end

    %go through each layer and pull out the appropriate rows of their
    %target field matrices
    for layer_no = 1:num_layers
        c_matrix_layer = c_matrices{layer_no};
        c_matrix_slice = c_matrix_layer(c_mx_rows, :);
        c_matrix_slice(tarpt_reorder, :) = c_matrix_slice;
        design_matrices{1, layer_no} = c_matrix_slice;
    end

    %shouldn't do any normalizing after this--want our field in Tesla!
    %These are the original units of the matrices
    fprintf("done\n")
end

    