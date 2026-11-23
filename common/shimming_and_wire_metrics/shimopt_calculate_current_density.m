function [current_density] = shimopt_calculate_current_density(mesh, sf_vals)

num_triangles   = size(mesh.triangulation.ConnectivityList,1);
current_density = zeros(num_triangles, 3); % vector of size (number_of_triangles, 3)

for tri = 1:num_triangles
    nodes_idx = mesh.triangulation.ConnectivityList(tri,:);

    for ii = 1:3
        tri_idx = find(mesh.metadata(nodes_idx(ii)).ordered_triangles == tri, 1);
        if ~isempty(mesh.metadata(nodes_idx(ii)).basis)
            fii = mesh.metadata(nodes_idx(ii)).basis(tri_idx,:);
        else
            fii = zeros(1,3);
        end
        current_density(tri,:) = current_density(tri,:) + sf_vals(nodes_idx(ii)) * fii;
    end

end

end
