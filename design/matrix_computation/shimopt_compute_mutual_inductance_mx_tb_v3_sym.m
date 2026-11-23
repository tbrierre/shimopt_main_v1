function [mutual_inductance_matrix] = shimopt_compute_mutual_inductance_mx_tb_v3_sym(mesh, coupled_coils)
% `mesh` only represents HALF of a mirror-symmetric coil (mirrored about
% the x = 0 plane -- see shimopt_add_symetry_mesh.m). Each triangle in the
% half-mesh has a mirror-image triangle, reflected across x = 0, that is
% assumed, by construction of the symmetric coil design, to carry the
% exact same stream-function coefficient.
%
% Unlike the uniform B0 field used by the force/torque matrices, the
% `coupled_coils` are an arbitrary, externally supplied wire pattern that
% is NOT itself assumed to be symmetric about the mesh's symmetry plane.
% The vector potential it produces is therefore position dependent and
% has to be evaluated separately at the real triangle centroids AND at
% their mirror-image locations (unlike a uniform field, it does not just
% repeat at the mirrored point). The current-density vector at the
% mirror-image triangle follows the same axial-vector reflection
% convention used in shimopt_compute_target_field_mx_sym.m: the component
% along the plane normal (x) is unchanged, and the in-plane (y, z)
% components flip sign.

ncc = numel(coupled_coils);
mutual_inductance_matrix = zeros(ncc, length(mesh.metadata));

P  = mesh.triangulation.Points;
CL = mesh.triangulation.ConnectivityList;
tarpts        = (P(CL(:,1),:) + P(CL(:,2),:) + P(CL(:,3),:)) / 3;  % (N_tri, 3)
tarpts_mirror = tarpts .* [-1, 1, 1]; % mirror-image centroids (reflect x)

for cc = 1:ncc
    coupled_coil = coupled_coils{cc};

    % calculate vector potential in all triangle centroids for coupled coil cc
    [A_x, A_y, A_z] = shimopt_target_points_wire_paths_A(tarpts, coupled_coil.coil_channels, 3);
    A_wire = [A_x, A_y, A_z];  % (n_tri, 3) — vector potential at each centroid

    % and again at the mirror-image centroids, since the coupled coil is
    % not assumed to be symmetric about the mesh's symmetry plane
    [A_x_mirror, A_y_mirror, A_z_mirror] = shimopt_target_points_wire_paths_A(tarpts_mirror, coupled_coil.coil_channels, 3);
    A_wire_mirror = [A_x_mirror, A_y_mirror, A_z_mirror];  % (n_tri, 3) — vector potential at each mirror-image centroid

    for ii = 1:length(mesh.metadata)

        if isempty(mesh.metadata(ii).ordered_triangles)
            mutual_inductance_matrix(cc,ii) = 0;
            continue;
        end

        for t = 1:length(mesh.metadata(ii).ordered_triangles)

            % basis vector of node ii in triangle t — already encodes FEM weighting
            f_n  = mesh.metadata(ii).basis(t,:);   % (1,3)
            area = mesh.metadata(ii).area(t);       % scalar

            % mirror-image basis vector for the corresponding triangle on
            % the other side of the symmetry plane (x = 0); axial vector
            % reflection: x unchanged, y and z flipped
            f_n_mirror    = f_n;
            f_n_mirror(2) = -1*f_n(2);
            f_n_mirror(3) = -1*f_n(3);

            tri_idx = mesh.metadata(ii).ordered_triangles(t);

            % A formulation: dot(A_wire, f_n) * area, accounting for both
            % the real triangle and its mirror image
            mutual_inductance_matrix(cc,ii) = mutual_inductance_matrix(cc,ii) + ...
                dot(A_wire(tri_idx,:), f_n) * area + ...
                dot(A_wire_mirror(tri_idx,:), f_n_mirror) * area;
        end
    end

end

end
