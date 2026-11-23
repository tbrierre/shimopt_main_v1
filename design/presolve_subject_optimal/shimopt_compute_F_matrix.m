function F = shimopt_compute_F_matrix(mesh)
num_triangles = size(mesh.triangulation.ConnectivityList, 1);

% Initialize F as a 3D array: (num_triangles x 3 x 3)
% F(:,:,ii) contains data for node ii
F = zeros(num_triangles, 3, 3);

for tri = 1:num_triangles
    nodes_tri = mesh.triangulation.ConnectivityList(tri, :);

    for ii = 1:3
        idx_tri = find(mesh.metadata(nodes_tri(ii)).ordered_triangles == tri, 1);

        if ~isempty(idx_tri)
            F(tri, :, ii) = mesh.metadata(nodes_tri(ii)).basis(idx_tri, :)';
        else
            F(tri, :, ii) = [0; 0; 0];
        end
        
    end

end

end