function [internal_boundary_nodes] = shimopt_get_intern_boundaries_sym(mesh, mesh_sym)

boundary_nodes = freeBoundary(mesh);
boundary_nodes = unique(boundary_nodes(:));
boundary_points = mesh.Points(boundary_nodes,:);

nintern_bounds = numel(mesh_sym.internal_boundary_nodes);

if nintern_bounds == 0
    internal_boundary_nodes = [];
end

for ii = 1:nintern_bounds
    sym_points = mesh_sym.triangulation.Points(mesh_sym.internal_boundary_nodes{ii},:);
    D = pdist2(boundary_points, sym_points);
    match_mask = any(D < 1e-6, 2);
    if ~isempty(boundary_nodes(match_mask))
        internal_boundary_nodes{ii} = boundary_nodes(match_mask);
    end
end

end