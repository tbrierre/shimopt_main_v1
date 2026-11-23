function f_mx = shimopt_compute_force_mx_ig_sym(mesh_basis, b0_strength_t)

% governed by the equation
    % F = integral|s(J(r) x B0)
    % we'll assume that B0 is in the z-direction
    %
    % `mesh_basis` only covers HALF of a mirror-symmetric mesh (mirrored
    % about the x = 0 plane -- see shimopt_add_symetry_mesh.m). Every
    % triangle in a basis function's support therefore has a mirror-image
    % triangle on the other side of the symmetry plane which is assumed,
    % by construction of the symmetric coil design, to carry the exact
    % same stream-function coefficient. We add in the force contribution
    % from that mirror-image triangle here, using the same reflection
    % convention as shimopt_compute_target_field_mx_sym.m: reflecting
    % across the x = 0 plane leaves the component of the (axial)
    % current-density vector along the plane normal (x) unchanged, and
    % flips the sign of the in-plane (y, z) components. The B0 field
    % itself is uniform and does not depend on position, so it is not
    % mirrored.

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
            current_density_vector1 = mesh_basis(basis_index).basis(triangle_index, :)';

            %mirror-image current density vector for the corresponding
            %triangle on the other side of the symmetry plane (x = 0);
            %this is an axial vector, so the normal (x) component is
            %preserved and the in-plane (y, z) components flip sign
            current_density_vector2 = current_density_vector1;
            current_density_vector2(2) = -1*current_density_vector1(2);
            current_density_vector2(3) = -1*current_density_vector1(3);

            %get the triangle area from the mesh basis
            %since this is a scaling factor when integrating over the unit
            %triangle, scale by the area of the unit triangle
            %reflection across the symmetry plane preserves area, so the
            %mirror-image triangle shares the same value
            triangle_area = mesh_basis(basis_index).dxdy_to_ds(triangle_index) * 1/2;

            %do the actual computation here, for the real triangle and
            %its mirror image
            tri_integral1 = cross(current_density_vector1, b0_vector) * triangle_area;
            tri_integral2 = cross(current_density_vector2, b0_vector) * triangle_area;

            %and accumulate the result
            force_vector = force_vector + tri_integral1 + tri_integral2;
        end

        %save the contribution from the node to the force matrix
        f_mx(:, basis_index) = force_vector;
    end

    %done with the computation
    fprintf(" done.\n");
end
