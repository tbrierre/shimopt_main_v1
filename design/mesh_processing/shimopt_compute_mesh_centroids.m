function adjacency_list = shimopt_compute_mesh_centroids(triangulation, adjacency_list)
%SHIMOPT_COMPUTE_MESH_CENTROIDS computes the centroids of the triangles in
%the adjacency list
%at the end of this function, we'll add a list of ordered triples to our
%adjacency list, size nx3
% - n corresponds to the number of triangles a node had
%the index into this list of ordered triples corresponds to the centroid
%of the particular triangle in the adjacency list

    %let's start by creating a field of our struct in our adjacency list
    %this will contain our list of column vectors
    adjacency_list(length(triangulation.Points)).centroids = [];

    %additionally, compute the centroids of all the triangles in the
    %triangulation. This corresponds to the geometric barycenter of the
    %triangulation, i.e. (1, 1, 1) in barycentric coordinates
    num_triangles = size(triangulation.ConnectivityList, 1);
    all_tri_ids   = (1:num_triangles)'; %want a column vector representing all IDs of the triangles
    barycenters   = ones(num_triangles, 3)/3; %want the barycenters of all triangles
    centroids     = barycentricToCartesian(triangulation, all_tri_ids, barycenters);

    %now let's go through our adjacency list row by row
    for adjacency_node = 1:length(adjacency_list)
        %some helper variables
        adjacency_row  = adjacency_list(adjacency_node);
        num_nodes_tris = length(adjacency_row.ordered_triangles);    

        %create a placeholder spot for us to put our triangle centroids
        centroid_list = zeros(num_nodes_tris, 3);

        %then go through each adjacency row one point/triangle at a time
        for tri_node_index = 1:num_nodes_tris
            %get the triangle that we're referencing in the adjacency list
            triangle = adjacency_row.ordered_triangles(tri_node_index);

            if any(triangle <= 0) || any(mod(triangle,1) ~= 0)
                
                node_normal = vertexNormal(triangulation, tri_node_index);
                figure;
                shimopt_plot_mesh(triangulation, '#E3E3E3', 'k', 0.2);
                view(3);
                ax = gca;
                ax.Clipping = 'off';
                hold on;
                p_coord = triangulation.Points(tri_node_index, :);
                plot3(p_coord(1), p_coord(2), p_coord(3), 'ro');
                quiver3(p_coord(1), p_coord(2), p_coord(3), node_normal(1), node_normal(2), node_normal(3), 0.1);

                disp(['adjacency_node = ' num2str(adjacency_node) ' ; tri_node = ' num2str(tri_node_index) ' ; triangle = ' num2str(triangle)]);
                error('Invalid triangle: contains nonpositive or noninteger values');
            end

            %put the centroid of that triangle in the centroid list
            centroid_list(tri_node_index, :) = centroids(triangle, :);
        end

        %and add the list of centroids to our adjacency list
        adjacency_list(adjacency_node).centroids = centroid_list;
    end
end

