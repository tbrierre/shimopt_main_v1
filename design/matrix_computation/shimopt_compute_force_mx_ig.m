function f_mx = shimopt_compute_force_mx_ig(mesh_basis, b0_strength_t)

% governed by the equation
    % F = integral|s(J(r) x B0)
    % we'll assume that B0 is in the z-direction    

    f_mx = zeros(3, length(mesh_basis));
    
    %notify user of computation start
    fprintf('\tComputing Force Matrix... ');

    %go through our basis
    for basis_index = 1:length(mesh_basis) 
        %start a running counter for the force vector contributed by the
        %particular basis node
        force_vector = zeros(3, 1);

        %now we have to go through each triangle in the basis and
        %integrate over them
        for triangle_index = 1:size(mesh_basis(basis_index).basis, 1)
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

            %do the actual computation here
            tri_integral = cross(current_density_vector, b0_vector) * triangle_area;

            %and accumulate the result
            force_vector = force_vector + tri_integral;
        end

        %save the contribution from the node to the force matrix
        f_mx(:, basis_index) = force_vector;
    end

    %done with the computation
    fprintf(" done.\n");
end

