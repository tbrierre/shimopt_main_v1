function [mesh_sym, off_plane_idx] = shimopt_add_symetry_mesh(mesh)
points    = mesh.Points;
triangles = mesh.ConnectivityList;
% find nodes on the symmetry plane and nodes to duplicate
on_plane_mask  = abs(points(:, 1)) < 1e-6;
off_plane_mask = ~on_plane_mask;
off_plane_idx  = find(off_plane_mask);

if ~any(on_plane_mask)
    % no shared seam nodes: keep original and mirrored mesh separate
    sym_points = points .* [-1, 1, 1];
    mesh_sym = {triangulation(triangles, points), triangulation(triangles, sym_points)};
    return
end

% create symmetric points (negate x) for off-plane nodes only
sym_points = points(off_plane_idx, :) .* [-1, 1, 1];
% build the full point list: original + symmetric
all_points = [points; sym_points];
% build index mapping
sym_index = zeros(size(points, 1), 1);
sym_index(on_plane_mask)  = find(on_plane_mask);
sym_index(off_plane_mask) = size(points, 1) + (1:sum(off_plane_mask))';
% build symmetric triangles 
sym_triangles = sym_index(triangles);
sym_triangles = sym_triangles(:, [1,3,2]);  % flip winding for all
% combine and remove duplicates (seam triangles that map to themselves)
all_triangles = [triangles; sym_triangles];
all_triangles = unique(sort(all_triangles, 2), 'rows');
% build new triangulation
mesh_sym = triangulation(all_triangles, all_points);
end