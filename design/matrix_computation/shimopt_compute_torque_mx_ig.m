function t_mx = shimopt_compute_torque_mx_ig(mesh_basis, torque_com, b0_strength_t)
%computes the torque matrix for the optimization
% `mesh basis` is some precomputed stream function information useful for this
%computation
% `torque_com` is a 1x3 row vector corresponding to the center of mass of
% the coil
% `b0_strength_t` is a scalar value representing the field strength of the
% scanner
% governed by the equation
    % T = integral|s(r x (J(r) x B0))
    % we'll assume that B0 is in the z-direction    

    t_mx = zeros(3, length(mesh_basis));
    
    %notify user of computation start
    fprintf('\tComputing Torque Matrix... ');

    %go through our basis
    for basis_index = 1:length(mesh_basis) 
        %start a running counter for the torque vector contributed by the
        %particular basis node
        torque_vector = zeros(3, 1);

        %now we have to go through each triangle in the basis and
        %integrate over them
        for triangle_index = 1:size(mesh_basis(basis_index).basis, 1)
            %compute the torque as r x F
            %the force is a relatively simple computation; lifting from
            %force matrix computation

            %since the integrand is just a constant, we can do something
            %super simple here
            %force on the conductor will simply be the current density
            %cross the b0 strength scaled by the area of the triangle node.
            b0_vector = [0 0 b0_strength_t]';
            current_density_vector = mesh_basis(basis_index).basis(triangle_index, :)';

            %get the triangle area from the mesh basis
            %since this is a scaling factor when integrating over the unit
            %triangle, scale by the area of the unit triangle
            triangle_area = mesh_basis(basis_index).dxdy_to_ds(triangle_index) * 1/2;

            %force vector (should be a 3x1 column vector)
            force_vector = cross(current_density_vector, b0_vector) * triangle_area;

            %this triangle creates a torque on the mesh by applying its
            %force on the triangle center of mass (centroid)
            %centroid_coord will be a 3x1 column vector
            centroid_coord = mesh_basis(basis_index).centroids(triangle_index, :)';

            %compute the r vector that goes from the center of mass of the
            %former to the triangle
            r_vector = centroid_coord - torque_com';

            %the torque produced by the triangle is the cross product of
            %the r_vector and the force_vector
            tri_integral = cross(r_vector, force_vector);
         
            %accumulate the result for all the triangles in the basis
            torque_vector = torque_vector + tri_integral;
        end

        %save the contribution from the node to the force matrix
        t_mx(:, basis_index) = torque_vector;
    end

    %done with the computation
    fprintf(" done.\n");
end
