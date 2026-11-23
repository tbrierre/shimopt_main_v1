function [shimopt] = shimopt_make_post_processing(shimopt, sf_type)

%grab the total number of layers
num_layers = length(shimopt.joint_solution.sf_vals_sym);

%create some new structure fields for our data structure
if(isfield(shimopt, "layer_current_patterns"))
    shimopt = rmfield(shimopt, "layer_current_patterns");
end
shimopt.layer_current_patterns(num_layers).current_density = [];
shimopt.layer_current_patterns(num_layers).wire_loops      = [];

%go through all the layers of the coil
for layer_num = 1:num_layers
    %grab the meshes, their metadata, and the stream function nodal weights
    mesh = shimopt.former_meshes_sym(layer_num);
    
    if isequal(sf_type,'smooth')
        layer_sf_vals  = shimopt.solution.sf_vals_smooth{layer_num};
    else
        layer_sf_vals  = shimopt.joint_solution.sf_vals_sym{layer_num}; %presolve.subj_optimal_coils{layer_num}; %
    end

    %compute the current density in each triangle of the particular layer
    %of the former mesh
    layer_current_density = shimopt_build_current_density_new(mesh, layer_sf_vals);

    %then extract the wire loops from the particular layer based off the
    %stream function values of that particular layer
    if isequal(sf_type, 'sparse')

        [layer_wire_loops, delta_current, iso_contours, potential_loops] = shimopt_extract_wires_ig_v2(mesh, layer_sf_vals, shimopt.coil_design.conductor_gap_m);
        layer_wire_loops = shimopt_make_sparse_loops_v2(mesh, layer_sf_vals, layer_wire_loops, iso_contours, potential_loops);
    else
        [layer_wire_loops, delta_current] = shimopt_extract_wires_ig_v2(mesh, layer_sf_vals, shimopt.coil_design.conductor_gap_m);
    end

    %% debug section

    % 
    %     % if size(layer_wire_loops{ii},1) < 20
    %     %     layer_wire_loops{ii} = {};
    %     % end

    %%

    %save current density and wire loops to our data structure
    if isequal(sf_type, 'sparse')
        shimopt.layer_current_patterns_sp(layer_num).delta_current   = delta_current;
        shimopt.layer_current_patterns_sp(layer_num).current_density = layer_current_density;
        shimopt.layer_current_patterns_sp(layer_num).wire_loops      = layer_wire_loops;
    else
        shimopt.layer_current_patterns(layer_num).delta_current   = delta_current;
        shimopt.layer_current_patterns(layer_num).current_density = layer_current_density;
        shimopt.layer_current_patterns(layer_num).wire_loops      = layer_wire_loops;
    end
    
end

%from the loop data structure, reformat the wire pattern
%similar to what we have for our other coils from literature
if isequal(sf_type, 'sparse')
    shimopt.wire_pattern_sp = shimopt_reprocess_wires({shimopt.layer_current_patterns_sp(:).wire_loops});
else
    shimopt.wire_pattern = shimopt_reprocess_wires({shimopt.layer_current_patterns(:).wire_loops});
end

end