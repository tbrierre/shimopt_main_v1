function [internal_boundary_nodes] = shimopt_get_intern_boundaries(mesh)

boundary_edges = freeBoundary(mesh);
G = graph(boundary_edges(:,1), boundary_edges(:,2));
bins = conncomp(G);
unique_nodes = unique(boundary_edges(:));
node_bins = bins(unique_nodes);
for k = 1:max(bins)
    boundary_nodes{k} = unique_nodes(node_bins==k);
end
sizes = cellfun(@numel, boundary_nodes);
[~, outer] = max(sizes);
internal_idx = find(sizes < 0.8*sizes(outer) & sizes>0);
internal_boundary_nodes = boundary_nodes(internal_idx);

end