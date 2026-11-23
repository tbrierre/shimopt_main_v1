function current_density = shimopt_build_current_density_new(mesh, sf_vals)
    %use this function to compute the current density vectors for a given
    %triangle in the triangulation
    %
    % `triangulation` is the former mesh
    % `mesh_metadata` 
    % `sf_vals` are the values of the stream function corresponding to each
    % node of the triangulation; value of the stream function at index `i`
    % corresponds to node `i` in the triangulation.Points field

    triangulation = mesh.triangulation;
    mesh_metadata = mesh.metadata;

    fprintf("Computing current density around former from SF solution... ");

    %start building the current density output matrix
    %will be size nx3 where `n` corresponds to the number of triangles in
    %the mesh
    current_density = zeros(size(triangulation.ConnectivityList, 1), 3);

    %go through every row of our basis
    for basis_index = 1:length(mesh_metadata)
        %iterate through all the triangles that consist of that basis
        for tri_index = 1:length(mesh_metadata(basis_index).ordered_triangles)
            %grab the paticular triangle and basis vector
            tri_id = mesh_metadata(basis_index).ordered_triangles(tri_index);
            basis_vec = mesh_metadata(basis_index).basis(tri_index, :);

            %scale the basis by the particular stream function value to get
            %current density
            current_density_contribution = sf_vals(basis_index) * basis_vec;

            %add that current density contribution from that basis to our
            %overall current density
            current_density(tri_id, :) = current_density(tri_id, :) + current_density_contribution;
        end
    end
    
    %print to the user that we're finished
    fprintf(" done.\n");
end

