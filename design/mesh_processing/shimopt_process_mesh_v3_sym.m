function [oriented_mesh, sf_curl_basis_intmx_adj_cen, boundary_nodes, internal_boundary_nodes] = shimopt_process_mesh_v3_sym(mesh,mesh_sym)
% wrapper function to process a mesh

%ensure all the surface normals for the mesh are oriented outwards
%important for basis generation and wire patterning
fprintf("\tORIENTING SURFACE NORMALS\n");
oriented_mesh = shimopt_orient_surface_normals(mesh, [0 0 0]);

%debug to check if the normals are oriented 'ext'
figure;
shimopt_plot_mesh(oriented_mesh, "#E3E3E3", 'k', 0.2);
hold on;
shimopt_plot_surface_normals(oriented_mesh, 'red');
title(sprintf("Former Layer %d and its Surface Normals", i));
view([0 90]);
ax = gca;ax.Clipping = 'off';

%get internal boundaries nodes
[internal_boundary_nodes] = shimopt_get_intern_boundaries_sym(oriented_mesh,mesh_sym);

%using Ishaan's functions to generate basis information
fprintf("\tCREATING EDGE ADJACENCY\n");
[edge_adjacency, boundary_nodes] = shimopt_make_edge_adjacencyR2_v2_sym(oriented_mesh,mesh_sym);

%additionally store the centers of all the triangles
%useful for when se compute our torque matrix
fprintf("\tCOMPUTING MESH CENTROIDS\n");
edge_adjacency_cent = shimopt_compute_mesh_centroids(oriented_mesh, edge_adjacency);

%and compute the curl of the stream function bases using that edge
%adjacency
fprintf("\tCOMPUTING CURL OF STREAM FUNCTION BASIS\n");
sf_curl_basis_w_adj_cen = shimopt_compute_sf_basis_curl(oriented_mesh, edge_adjacency_cent);

%and then add some fields that make integration and double integration a
%bit easier
fprintf("\tCOMPUTING NUMERICAL INTEGRATION HELPER MATRICES\n")
sf_curl_basis_intmx_adj_cen = shimopt_compute_integration_transform_matrices(oriented_mesh, sf_curl_basis_w_adj_cen);

end