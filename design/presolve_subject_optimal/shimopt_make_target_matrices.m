function [per_map_matrices, per_map_targets] = shimopt_make_target_matrices(...
                                                    c_matrices, ...
                                                    compute_target_points, ...
                                                    per_map_target_points, ...
                                                    per_map_target_point_values)
    fprintf("Building subject-optimal pre-solve matrices...\n");

    %build some helper variables
    num_layers = length(c_matrices);
    num_maps   = length(per_map_target_points); 

    %size our output cells
    per_map_matrices = cell(num_maps, num_layers);
    per_map_targets  = cell(num_maps, 1);   

    %we'll go through each of our field maps
    for fm_index = 1:num_maps
        fprintf("\t- For map %d of %d...", fm_index, num_maps);

        %grab the target points and their values (values needed for
        %positioning within padded matrix)
        map_target_points     = per_map_target_points{fm_index};
        map_target_point_vals = per_map_target_point_values{fm_index};

        %the target point values will just be nicely placed in the output
        %cell
        per_map_targets{fm_index} = map_target_point_vals;

        %find which indices of the big spherical harmonic field matrix we care about
        %by taking the set intersection of the selected target points and
        %the sh target points. The indices of the intersection from the
        %`selected_target_points` list correspond to indices of the
        %`cz_sh_matrix` we need to take out. The indices of
        %intersection from the `map_target_points` list correspond to
        %which target field point the row relates to. This permutation
        %MUST take place otherwise our target field points will get
        %misaligned from our cz-matrix rows!
        [~, c_mx_rows, tarpt_reorder] = intersect(compute_target_points, map_target_points, 'rows');

        %ensure that we aren't missing any target points, i.e. all the
        %map target points are within the selected target points. 
        if(size(map_target_points, 1) ~= length(c_mx_rows))
            error("Some target points for Field Map %d were not computed! Ensure all `map_target_points` are included in `selected_target_points`.", fm_index);
        end

        %go through each layer and pull out the appropriate rows of their
        %target field matrices
        for layer_no = 1:num_layers
            c_matrix_layer = c_matrices{layer_no};
            c_matrix_slice = c_matrix_layer(c_mx_rows, :);
            c_matrix_slice(tarpt_reorder, :) = c_matrix_slice;
            per_map_matrices{fm_index, layer_no} = c_matrix_slice;
        end

        fprintf("done\n");
    end
    fprintf("...done.\n")

    % %normalize the length of the target field vector to 1 for better
    % %numerical stability. Scale the value of the target field matrices
    % %using the same value to ensure equality
    %     %normalize the target field values for each field map
    % 
    %     %prevent a divide by zero (basically a degenerate optimization, can happen)
    %     if(scale_factor{fm_no} ~= 0)
    % 
    %         %and reduce the magnitude of the target field matrices accordingly
    %             per_map_matrices{fm_no, layer_no} = per_map_matrices{fm_no, layer_no} ./ scale_factor{fm_no};
    % fprintf("done.\n")