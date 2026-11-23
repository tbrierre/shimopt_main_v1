function laplacian_matrix = shimopt_compute_laplacian_mx_v2(mesh, is_symetric)

% precompute z extremities and symmetry plane info for all nodes
z_coords       = mesh.triangulation.Points(:, 3);
z_max          = max(z_coords);
z_min          = min(z_coords);
is_on_plane    = abs(mesh.triangulation.Points(:, 1)) < 1e-6;
is_z_extremity = abs(z_coords - z_max) < 1e-6 | abs(z_coords - z_min) < 1e-6;

mass_type = 'full';
%   'full'          : mass matrix for p.w. linear fem
%   'barycentric'   : diagonal lumped mass matrix obtained by summing 1/3
M1 = full( -cotmatrix( mesh.triangulation.Points, mesh.triangulation.ConnectivityList ) );
M2 = full( massmatrix( mesh.triangulation.Points, mesh.triangulation.ConnectivityList, mass_type ) );
laplacian_matrix = sparse(M2\M1);

for node_ind = 1:size(mesh.triangulation.Points,1)
    if is_symetric && ismember(node_ind, mesh.boundary_nodes) && ~is_on_plane(node_ind)
        laplacian_matrix(:, node_ind) = 0;

    elseif is_symetric && ismember(node_ind, mesh.boundary_nodes) && is_on_plane(node_ind) && is_z_extremity(node_ind)
        laplacian_matrix(:, node_ind) = 0;

    elseif ~is_symetric && ismember(node_ind, mesh.boundary_nodes)
        laplacian_matrix(:, node_ind) = 0;

    end

end