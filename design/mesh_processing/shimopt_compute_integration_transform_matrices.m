function adjacency_list = shimopt_compute_integration_transform_matrices(...
                                                      triangulation, adjacency_list)
%SHIMOPT_COMPUTE_INTEGRATION_TRANSFORM_MATRICES compute the transformation
%matrics and scaling to make numerical double integration over each
%triangulation surface easier.
%
% `triangulation` is a MATLAB triangulation object representing the former
% mesh surface
% `adjacency_list` is a structure with the fields
%
% `adjacency_list_with_transform_matrices`

    %add a field to our structure that contains some transformation
    %matrices. Additionally add a field that represents the area scaling from
    %dxdy to ds
    %to be very explicit, here's how we use the following:
    %   integral|S(f(r)*dS) =
    %   integral_x|0_1(integral_y|0_1-x(
    %       f(integration_transform_matrix * [x; y; 1]) *
    %       dxdy_to_ds)
    %   )

    adjacency_list(1).integration_transform_matrix = [];
    adjacency_list(1).dxdy_to_ds = [];

    %now let's go through our adjacency list row by row
    for adjacency_node = 1:length(adjacency_list)
        %some helper variables
        adjacency_row  = adjacency_list(adjacency_node);
        num_nodes_tris = length(adjacency_row.ordered_triangles);
    
        %the transform matrix will be a list of 3x3 matrices
        %and the scaling coefficients will be a list of scalars
        transform_mx   = zeros(num_nodes_tris, 3, 3);
        scaling_coeffs = zeros(num_nodes_tris, 1);
        area           = zeros(num_nodes_tris, 1);
    
        %then go through each adjacency row one triangle at a time
        for tri_node_index = 1:num_nodes_tris
            %the transform matrix will map coordinates A, B, C of the
            %triangle to (0,0), (1,0), and (0,1) respectively
            %where 'A' is the `adjacency_node`
            %where 'B' is the node corresponding to `tri_node_index`
            %and 'C' is the final node in the triangle corresponding to `tri_node_index`
            triangle_points = triangulation.ConnectivityList(adjacency_row.ordered_triangles(tri_node_index), :);
            triangle_points(triangle_points == adjacency_node) = [];

            if any(triangle_points == adjacency_row.ordered_nodes(tri_node_index))
                triangle_points(triangle_points == adjacency_row.ordered_nodes(tri_node_index)) = [];
                coord_B = triangulation.Points(adjacency_row.ordered_nodes(tri_node_index), :);
            else
                triangle_points(triangle_points == adjacency_row.ordered_nodes(tri_node_index+1)) = [];
                coord_B = triangulation.Points(adjacency_row.ordered_nodes(tri_node_index+1), :);
            end

            %have the three coordinates of our triangular surface
            coord_A = triangulation.Points(adjacency_node, :);            
            coord_C = triangulation.Points(triangle_points, :);
         
            %the transformation matrix takes two variables in 2D and maps them to the 3D coordinates of
            %the triangle. In order to make limits of integration friendly, we'll
            %let's integrate over the triangle given by vertices (0,0), (1, 0), and
            %(0, 1). (0,0) will be point "A", (1,0) will be point "B", and (0,1)
            %will be point "C". We'd like to map these three points to points in 3D
            %with a matrix. We can define this transformation as an augmented matrix:
            %    
            %   |x'|   | pxx pyx : tr_x |   | x | 
            %   |y'| = | pxy pyy : tr_y | * | y |
            %   |z'|   | pxz pyz : tr_z |   | 1 |
            %   
            % we have enough information to figure out the coefficients in the
            % matrix and we'll do so in the following way
            tr_column_t = coord_A; %row vector
            px_column_t = coord_B - coord_A; %row vector
            py_column_t = coord_C - coord_A; %row_vector
            tri_transform_mx = [px_column_t' py_column_t' tr_column_t']; %turning them into column vectors, 'cat'ing them           
            
            %and now put the calculated triangle transformation matrix in
            %the correct spot in the list of tranformation matrices
            transform_mx(tri_node_index, :, :) = tri_transform_mx;

            %now to compute the area scaling of the triangle transformation
            %matrix; poole equation 5.37 says this can be computed by
            %taking the magnitude of the cross product of the partial
            %derivatives. partial_r/partial_x represents how much spatial
            %change we get from changing x, likewise for
            %partial_r/partial_y. Therefore, partial_r/partial_x is just `px_column_t`
            %and partial_r/partial_t is just `py_column_t`
            scaling_coeffs(tri_node_index) = norm(cross(px_column_t, py_column_t));
            area(tri_node_index) = 0.5 * norm(cross(coord_B - coord_A, coord_C - coord_A));
        end
    
        %actually add the tranformation matrices and scaling coefficients
        %to our structure
        adjacency_list(adjacency_node).integration_transform_matrix = transform_mx;
        adjacency_list(adjacency_node).dxdy_to_ds = scaling_coeffs;
        adjacency_list(adjacency_node).area = area;
    
    end
end

