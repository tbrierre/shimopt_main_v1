function [mutual_inductance_matrix] = shimopt_compute_mutual_inductance_mx_tb_v3(mesh, coupled_coils)

ncc = numel(coupled_coils);
mutual_inductance_matrix = zeros(ncc, length(mesh.metadata));

P  = mesh.triangulation.Points;
CL = mesh.triangulation.ConnectivityList;
tarpts = (P(CL(:,1),:) + P(CL(:,2),:) + P(CL(:,3),:)) / 3;  % (N_tri, 3)

for cc = 1:ncc
    coupled_coil = coupled_coils{cc};

    % calculate vector potential in all triangle centroid for coupled coil cc
    [A_x, A_y, A_z] = shimopt_target_points_wire_paths_A(tarpts, coupled_coil.coil_channels, 3);
    A_wire = [A_x, A_y, A_z];  % (n_tri, 3) — vector potential at each centroid

    for ii = 1:length(mesh.metadata)

        if isempty(mesh.metadata(ii).ordered_triangles)
            mutual_inductance_matrix(cc,ii) = 0;
            continue;
        end

        for t = 1:length(mesh.metadata(ii).ordered_triangles)

            % basis vector of node ii in triangle t — already encodes FEM weighting
            f_n  = mesh.metadata(ii).basis(t,:);   % (1,3)
            area = mesh.metadata(ii).area(t);       % scalar

            % A formulation: dot(A_wire, f_n) * area
            mutual_inductance_matrix(cc,ii) = mutual_inductance_matrix(cc,ii) + ...
                dot(A_wire(mesh.metadata(ii).ordered_triangles(t),:), f_n) * area;
        end
    end

end

end