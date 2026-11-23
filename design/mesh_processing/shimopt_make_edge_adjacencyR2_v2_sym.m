function [tri_ccw_adjacency_list, boundary_nodes] = shimopt_make_edge_adjacencyR2_v2_sym(triangulation,mesh_sym)
%SHIMOPT_MAKE_EDGE_ADJACENCY creates an ordered array of
%triangles corresponding to every node and its neighbors. This aims to be
%part of the algorithm described in Lemdiasov + Ludwig pg. 70 on the left
%column (A stream function method of gradient coil design)
%NOTE: the original version of this function had some robustness issues.
%this version of the function draws inspiration from a suggestion from
%ChatGPT and operates by projecting local vertices onto a plane that is
%tangent to the vertex in question (tangency defined by the vertex normal)
%It then sorts the points (and triangles) in increasing order in polar
%coordinates (theta)
%
% - `triangulation` is a MATLAB triangulation object that represents the
% mesh (of the coil former surface)
% NOTE: this function leverages the orientation of the surface normals to
% order the adjacency list correctly! ensure that all surface normals are
% set correctly in order to make sure this algorithm works correctly!
%
% note:  CCW stands for "counterclockwise"--counterclockwise as looking
% from outside *in* onto the surface (where inside is defined as the face
% closer to the origin)
% - `tri_ccw_adjacency_list` is a structure array size 1xlength(triangulation.Points)
% with two fields:
%   `ordered_nodes` and `ordered_triangles` --> `ordered_nodes` is a list of
%   nodes (arbitrary starting point) that form the vertices of all triangles
%   connected to the node at the particular structure array index.
%   `ordered_triangles` is a list of indices into
%   triangulation.ConnectivityList that correspond to triangleIDs forming
%   the neighboring triangles

%let's create our structure that holds the adjacency points and
%triangle IDs
adjacency_list(length(triangulation.Points)) = struct("ordered_nodes", [], "ordered_triangles", []);

%start by creating a list of all nodes that lie on the mesh boundaries
%we'll have to exclude these from our consideration.
boundary_nodes = freeBoundary(triangulation);
boundary_nodes = unique(boundary_nodes(:));
boundary_points     = triangulation.Points(boundary_nodes,:);
sym_boundary_points = mesh_sym.triangulation.Points(mesh_sym.boundary_nodes,:);

D = pdist2(boundary_points, sym_boundary_points);
match_mask = any(D < 1e-6, 2);
boundary_nodes = boundary_nodes(match_mask);

%we'll also create an ordered list of the vertex IDs that form the
%triangle boundaries. This will result in faster lookup when we want to
%generate our ordered triangle lists
all_ordered_tripoints = sort(triangulation.ConnectivityList, 2);

%go through every node in the mesh
for node_id = 1:length(triangulation.Points)

    %don't need to run the basis algorithm on nodes that are on the
    %boundary--the solution of those nodes are forced to zero and thus
    %won't be considered in the optimization
    if ismember(node_id, boundary_nodes)
        adjacency_list(node_id).ordered_triangles = [];
        adjacency_list(node_id).ordered_nodes = [];
    else

        %start by grabbing the vertex normal of the specified point
        node_normal = vertexNormal(triangulation, node_id);

        %if we treat `node_normal` as a matrix, we can use MATLAB's `null`
        %command to find two orthonormal column vectors that span the plane
        %normal to the node normal vectors. We'll transpose this nullspace
        %to turn them into row vectors. We'll however, redefine the 'v'
        %vector in order to guarantee that `u`x`v` is in the direction
        %of the vertex normal.
        uv_basis = null(node_normal)';
        uv_basis(2, :) = cross(node_normal, uv_basis(1, :));

        %let's then grab the triangle IDs of all the triangles neighboring
        %the particular node, and figure out all the points that border the
        %current node from the triangles
        neighboring_triangle_IDs = cell2mat(vertexAttachments(triangulation, node_id));
        point_IDs_in_triangles   = triangulation.ConnectivityList(neighboring_triangle_IDs, :);
        point_IDs_in_triangles   = unique(point_IDs_in_triangles(:));
        point_IDs_in_triangles(point_IDs_in_triangles == node_id) = []; %remove the current node

        %grab the coordinates of the particular points and subtract their
        %distance from the node in question
        point_coords = triangulation.Points(point_IDs_in_triangles, :);
        point_coords = point_coords - triangulation.Points(node_id, :);

        %find the `uv` coordinates of each of the points, i.e. project them
        %onto the plane tangent to the particular vertex. Can do this with
        %a matrix multiply.
        point_uv_coords = zeros(length(point_IDs_in_triangles), 2);
        point_uv_coords(:, 1) = uv_basis(1, :) * point_coords';
        point_uv_coords(:, 2) = uv_basis(2, :) * point_coords';

        %convert the `uv` coordinates into polar coordinates in the uv
        %plane. Theta and rho will have the same shape as the input
        %coordinate vectors
        [theta, rho] = cart2pol(point_uv_coords(:, 1), point_uv_coords(:, 2));

        %do a sanity check warning to see if we have any small radius
        %values. This could indicate challenges or inaccuracies in
        %determining the order of the points
        if(any(rho < 1e-6))
            warning("SMALL PROJECTION DISTANCE DETECTED WHILE COMPUTING NODE %d", node_id);
        end

        %otherwise sort the coordinates in increasing polar angle. Reorder
        %the point IDs vector to match the reordering of the coordinates.
        %The reordered point IDs become our adjacency list re: ordered
        %nodes
        [~, reordering] = sort(theta);
        ordered_point_IDs = point_IDs_in_triangles(reordering);
        adjacency_list(node_id).ordered_nodes = ordered_point_IDs;

        %to order the triangles, we'll first create a list of point IDs
        %present in each triangle. Since we're choosing interior
        %non-boundary nodes, each triangle will consist of the
        %particular point, the point "ahead" of it, and the node in
        %question. We can assemble this by `circshift`ing the ordered
        %point IDs array by 1 and appending another array. This will
        %give us a nx3 column list of points making up each triangle
        ordered_tripoints = [ordered_point_IDs, ...
            circshift(ordered_point_IDs, -1), ...
            node_id * ones(size(ordered_point_IDs))];

        %let's then sort this list of node IDs for each triangle in the
        %same order we sorted all the triangle nodes above
        ordered_tripoints = sort(ordered_tripoints, 2);

        %compute the intersection of this little list of nodes with the
        %sorted triangle connectivity list to determine order of the
        %triangles
        [~, tri_order, tri_ids] = intersect(ordered_tripoints, all_ordered_tripoints, 'rows');

        %the triangle adjacency list is simply a reordered version of
        %the indices of `all_ordered_tripoints`. We reorder these
        %indices based on how they match up in the intersection
        ordered_tri_ids = zeros(size(tri_ids));
        ordered_tri_ids(tri_order) = tri_ids;
        if any(ordered_tri_ids == 0)
            ordered_tri_ids = nonzeros(ordered_tri_ids); % THEODORE : correction, removes '0' for points on edges (for symetric meshes)
        end
        adjacency_list(node_id).ordered_triangles = ordered_tri_ids;

        % %% DEBUGGING
        % % if node_id == 445
        % %     keyboard;
        % % end
        %
        % % zoom around the node of interest
        %

    end

end

% remove nodes that have been set to zero (for symetrical meshes)
boundary_nodes(boundary_nodes == 0) = [];

%return the adjacency list now that we've gone through all nodes
tri_ccw_adjacency_list = adjacency_list;
end