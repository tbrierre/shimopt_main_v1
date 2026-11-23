function [oriented_mesh, sf_curl_basis_intmx_adj_cen, boundary_nodes, internal_boundary_nodes] = shimopt_process_mesh_v3(mesh)
% wrapper function to process a mesh

%ensure all the surface normals for the mesh are oriented outwards
%important for basis generation and wire patterning
fprintf("\tORIENTING SURFACE NORMALS\n");
% FOR SIEMENS NECK 
    oriented_mesh = shimopt_orient_surface_normals_new(mesh);

%debug to check if the normals are oriented 'ext'

%get internal boundaries nodes
[internal_boundary_nodes] = shimopt_get_intern_boundaries(oriented_mesh);

%using Ishaan's functions to generate basis information
fprintf("\tCREATING EDGE ADJACENCY\n");
[edge_adjacency, boundary_nodes] = shimopt_make_edge_adjacencyR2_v2(oriented_mesh, internal_boundary_nodes);
boundary_nodes = unique(boundary_nodes(:));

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