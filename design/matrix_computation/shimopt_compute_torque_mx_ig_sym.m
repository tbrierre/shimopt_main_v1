function t_mx = shimopt_compute_torque_mx_ig_sym(mesh_basis, torque_com, b0_strength_t)
%computes the torque matrix for the optimization, for a mesh that only
%represents HALF of a mirror-symmetric coil (mirrored about the x = 0
%plane -- see shimopt_add_symetry_mesh.m)
% `mesh basis` is some precomputed stream function information useful for this
%computation, restricted to one half of the symmetric mesh
% `torque_com` is a 1x3 row vector corresponding to the center of mass of
% the (full, whole) coil -- it is a property of the whole coil, so it is
% not mirrored
% `b0_strength_t` is a scalar value representing the field strength of the
% scanner
% governed by the equation
    % T = integral|s(r x (J(r) x B0))
    % we'll assume that B0 is in the z-direction
    %
    % since `mesh_basis` only covers half of the symmetric mesh, each
    % triangle also has a mirror-image triangle (reflected across the
    % x = 0 plane) that is assumed, by construction of the symmetric coil
    % design, to carry the exact same stream-function coefficient. Its
    % contribution is added here using the same reflection convention as
    % shimopt_compute_target_field_mx_sym.m: the current-density vector is
    % an axial vector (x unchanged, y and z flipped), and the physical
    % location of the mirror-image triangle's centroid has its x
    % coordinate negated.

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
            current_density_vector1 = mesh_basis(basis_index).basis(triangle_index, :)';

            %mirror-image current density vector for the corresponding
            %triangle on the other side of the symmetry plane (x = 0);
            %axial vector reflection: normal (x) component preserved,
            %in-plane (y, z) components flip sign
            current_density_vector2 = current_density_vector1;
            current_density_vector2(2) = -1*current_density_vector1(2);
            current_density_vector2(3) = -1*current_density_vector1(3);

            %get the triangle area from the mesh basis
            %since this is a scaling factor when integrating over the unit
            %triangle, scale by the area of the unit triangle
            %reflection across the symmetry plane preserves area, so the
            %mirror-image triangle shares the same value
            triangle_area = mesh_basis(basis_index).dxdy_to_ds(triangle_index) * 1/2;

            %force vectors (should be 3x1 column vectors), for the real
            %triangle and its mirror image
            force_vector1 = cross(current_density_vector1, b0_vector) * triangle_area;
            force_vector2 = cross(current_density_vector2, b0_vector) * triangle_area;

            %this triangle creates a torque on the mesh by applying its
            %force on the triangle center of mass (centroid)
            %centroid_coord will be a 3x1 column vector
            centroid_coord1 = mesh_basis(basis_index).centroids(triangle_index, :)';

            %the mirror-image triangle's centroid is reflected across the
            %symmetry plane (x = 0), so only its x coordinate flips sign
            centroid_coord2 = centroid_coord1;
            centroid_coord2(1) = -1*centroid_coord1(1);

            %compute the r vector that goes from the center of mass of the
            %former to the triangle, for both the real triangle and its
            %mirror image (torque_com is a property of the whole coil, so
            %it stays the same for both)
            r_vector1 = centroid_coord1 - torque_com';
            r_vector2 = centroid_coord2 - torque_com';

            %the torque produced by each triangle is the cross product of
            %its r_vector and force_vector
            tri_integral1 = cross(r_vector1, force_vector1);
            tri_integral2 = cross(r_vector2, force_vector2);

            %accumulate the result for all the triangles in the basis
            torque_vector = torque_vector + tri_integral1 + tri_integral2;
        end

        %save the contribution from the node to the force matrix
        t_mx(:, basis_index) = torque_vector;
    end

    %done with the computation
    fprintf(" done.\n");
end
