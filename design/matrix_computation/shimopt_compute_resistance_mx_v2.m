function [resistance_matrix] = shimopt_compute_resistance_mx_v2(mesh_total, coil_design, is_symetric)

metadata = mesh_total.metadata;
mesh     = mesh_total.triangulation;
conductor_thickness          = coil_design.conductor_thickness_m;
specific_conductivity_copper = coil_design.conductor_resistivity_ohm_m;
material_factor              = specific_conductivity_copper/conductor_thickness;
num_nodes = numel(metadata);

% build adjacency matrix
node_adjacency_mat = false(num_nodes);
for tri_ind = 1:size(mesh.ConnectivityList,1)
    node_adjacency_mat(mesh.ConnectivityList(tri_ind,1), mesh.ConnectivityList(tri_ind,2)) = true;
    node_adjacency_mat(mesh.ConnectivityList(tri_ind,2), mesh.ConnectivityList(tri_ind,3)) = true;
    node_adjacency_mat(mesh.ConnectivityList(tri_ind,3), mesh.ConnectivityList(tri_ind,1)) = true;
end

[vert1, vert2]        = find(node_adjacency_mat);
mesh_edges            = [vert1 vert2];
mesh_edges_non_unique = [1:num_nodes mesh_edges(:,1)'; 1:num_nodes mesh_edges(:,2)']';
node_adjacency_mat    = node_adjacency_mat | node_adjacency_mat';

% precompute z extremities and symmetry plane info for all nodes
z_coords       = mesh.Points(:, 3);
z_max          = max(z_coords);
z_min          = min(z_coords);
is_on_plane    = abs(mesh.Points(:, 1)) < 1e-6;
is_z_extremity = abs(z_coords - z_max) < 1e-6 | abs(z_coords - z_min) < 1e-6;

% compute resistance matrix
resistance_matrix = zeros(num_nodes, num_nodes);
for edge_ind = 1:size(mesh_edges_non_unique, 1)
    node_ind1 = mesh_edges_non_unique(edge_ind, 1);
    node_ind2 = mesh_edges_non_unique(edge_ind, 2);

    if is_symetric && ismember(node_ind2, mesh_total.boundary_nodes) && ~is_on_plane(node_ind2)
        resistance_matrix(node_ind1, node_ind2) = 0;

    elseif is_symetric && ismember(node_ind2, mesh_total.boundary_nodes) && is_on_plane(node_ind2) %&& is_z_extremity(node_ind2)
        resistance_matrix(node_ind1, node_ind2) = 0;

    elseif ~is_symetric && ismember(node_ind2, mesh_total.boundary_nodes)
        resistance_matrix(node_ind1, node_ind2) = 0;

    else
        overlapping_triangles = intersect(metadata(node_ind1).ordered_triangles, ...
                                          metadata(node_ind2).ordered_triangles)';
        resistance_sum = 0;
        if ~isempty(overlapping_triangles)
            for overlapp_tri_ind = overlapping_triangles
                first_node_triangle_positon  = metadata(node_ind1).ordered_triangles == overlapp_tri_ind;
                second_node_triangle_positon = metadata(node_ind2).ordered_triangles == overlapp_tri_ind;
                triangle_area                = metadata(node_ind1).area(first_node_triangle_positon);
                primary_current              = metadata(node_ind1).basis(first_node_triangle_positon, :);
                secondary_current            = metadata(node_ind2).basis(second_node_triangle_positon, :);
                resistance_sum               = resistance_sum + dot(primary_current, secondary_current) * (triangle_area)^2;
            end
            resistance_matrix(node_ind1, node_ind2) = resistance_sum;
        end
    end
end

resistance_matrix = resistance_matrix + resistance_matrix';
resistance_matrix = resistance_matrix .* 3.6e-6;

end
