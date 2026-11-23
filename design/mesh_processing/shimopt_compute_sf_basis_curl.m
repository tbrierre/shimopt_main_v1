function adjacency_list = shimopt_compute_sf_basis_curl(triangulation, adjacency_list)
%SHIMOPT_COMPUTE_SF_BASIS_CURL computes `f_ni` as mentioned in Lemdiasov +
%Ludwig (A Stream Function Method for Gradient Coil Design, pg. 70).

    %f_ni is just a constant across a triangle
    %it's a vector with a magnitude `1/norm(d_ni)` and a unit direction `e_ni`
    %these `d` and `e` values can be found in the publication above

    %at the end of this function, we'll add a list of column vectors to our
    %adjacency list, size 3xn
    % - n corresponds to the number of triangles a node had
    %the index into this list of column vectors corresponds to the `f_ni`
    %value of the particular triangle in the adjacency list

    %let's start by creating a field of our struct in our adjacency list
    %this will contain our list of column vectors
    adjacency_list(length(triangulation.Points)).basis = [];

    %now let's go through our adjacency list row by row
    for adjacency_node = 1:length(adjacency_list)
        %some helper variables
        adjacency_row = adjacency_list(adjacency_node);
        num_nodes_tris = length(adjacency_row.ordered_triangles);

        %create a list of row vectors whose length is the same size as
        %the number of triangles in the adjacency row
        f_n = zeros(num_nodes_tris, 3);

        %then go through each adjacency row one triangle at a time
        for tri_node_index = 1:num_nodes_tris
           %compute the value for for the `e_ni` unit vector (as defined
           %in the Lemdiasov/Ludwig paper
           %start by getting all the node IDs in the triangle at the
           %particular index
           triangle_points = triangulation.ConnectivityList(adjacency_row.ordered_triangles(tri_node_index), :);
           triangle_points(triangle_points == adjacency_node) = [];
           if any(triangle_points == adjacency_row.ordered_nodes(tri_node_index))
               triangle_points(triangle_points == adjacency_row.ordered_nodes(tri_node_index)) = [];
               e_start_coord = triangulation.Points(adjacency_row.ordered_nodes(tri_node_index), :);
               e_end_coord   = triangulation.Points(triangle_points, :);
           else
               triangle_points(triangle_points == adjacency_row.ordered_nodes(tri_node_index+1)) = [];
               e_start_coord = triangulation.Points(adjacency_row.ordered_nodes(tri_node_index+1), :);
               e_end_coord   = triangulation.Points(triangle_points, :);
           end

           %now that we have the start and end points of triangle `ni`,
           %let's get the relevant points for the `e` vector
           e_vector      = e_end_coord - e_start_coord;
           unit_e_vector = e_vector./norm(e_vector);

           %now let's compute the magnitude of the `d` vector
           %this can be done by leveraging the formula for area of the
           %triangle (1/2b*h), or half the magnitude of the cross product
           %between the the vectors forming the edges of the triangle
           node_coordinate = triangulation.Points(adjacency_node, :);
           edge_vec_1 = e_start_coord - node_coordinate;
           edge_vec_2 = e_vector;
           triangle_area_doubled = norm(cross(edge_vec_1, edge_vec_2));
           d_vector_mag = triangle_area_doubled / norm(e_vector);

           %now that we have the unit `e` vector and the magnitude of the
           %`d` vector, we can compute the `f_ni` value as `e^ * 1/|d|`
           f_ni_triangle = unit_e_vector .* 1/d_vector_mag;           

           %and let's stuff that row vector into our matrix
           f_n(tri_node_index, :) = f_ni_triangle;
        end

        %actually add the stream function curl information to the structure
        %we need to duplicate the basis for nodes on x=0 for symetrical meshes 
        adjacency_list(adjacency_node).basis = f_n;

    end
end

function shimopt_debug_plot_sf_basis(triangulation, adjacency_list, node_ids, scale)
% Plot the mesh and the per-triangle basis vectors stored in adjacency_list(n).basis
%
% node_ids: optional list of node indices to plot (default: all nodes)
% scale  : optional arrow scaling factor (default: 1)

    if nargin < 3 || isempty(node_ids)
        node_ids = 1:size(triangulation.Points, 1);
    end
    if nargin < 4 || isempty(scale)
        scale = 1;
    end

    P  = triangulation.Points;
    CL = triangulation.ConnectivityList;

    figure; hold on; axis equal;
    trisurf(CL, P(:,1), P(:,2), P(:,3), ...
        'FaceColor', [0.85 0.85 0.85], 'FaceAlpha', 0.2, ...
        'EdgeColor', [0.6 0.6 0.6]);
    view(3); grid on;
    title('SF basis vectors per node (arrows at adjacent triangle centroids)');

    % Plot nodes (optional light overlay)
    scatter3(P(node_ids,1), P(node_ids,2), P(node_ids,3), 8, 'k', 'filled', ...
        'MarkerFaceAlpha', 0.25, 'MarkerEdgeAlpha', 0.25);

    % Accumulate quiver inputs (more efficient than calling quiver3 in loops)
    X = []; Y = []; Z = [];
    U = []; V = []; W = [];

    for n = node_ids(:)'
        if n > numel(adjacency_list)
            continue;
        end

        tri_ids = adjacency_list(n).ordered_triangles;
        f_n     = adjacency_list(n).basis;  % Kx3

        if isempty(tri_ids) || isempty(f_n)
            continue;
        end

        % Triangle centroids for arrow origins
        tri_verts = CL(tri_ids, :);                  % Kx3 vertex indices
        centroids = (P(tri_verts(:,1),:) + ...
                     P(tri_verts(:,2),:) + ...
                     P(tri_verts(:,3),:)) / 3;      % Kx3

        X = [X; centroids(:,1); -1*centroids(:,1)];
        Y = [Y; centroids(:,2); centroids(:,2)];
        Z = [Z; centroids(:,3); centroids(:,3)];

        U = [U; f_n(:,1)];
        V = [V; f_n(:,2)];
        W = [W; f_n(:,3)];
    end

    % Plot basis vectors
    quiver3(X, Y, Z, U, V, W, scale, ...
        'LineWidth', 1.0, 'MaxHeadSize', 2);

    % Highlight a few points for reference
    xlabel('x'); ylabel('y'); zlabel('z');
    ax = gca;
    ax.Clipping = 'off';
end
