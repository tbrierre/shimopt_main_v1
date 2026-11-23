function d_mx = shimopt_compute_current_density_mx_ig(mesh_basis, triangulation)
%SHIMOPT_COMPUTE_CURRENT_DENSITY_MX_IG Summary of this function goes here
%   Detailed explanation goes here

%current density matrix computes the scalar magnitude of the current
%density given node weights
%constraining the current density will allow us to constrain how dense the
%wire pattern is for a given target coil current
%according to Lemdiasov and Ludwig, the current density J(r) can be
%computed as follows:
%   J(r) ~= sum|n(In*fn(r)) (equation 8)
% this equation above says that the current density can be approximated by
% the weighting of the hat functions, fn(r).
% this seems a bit difficult to constrain because we'd need to constrain
% every single possible value of `r` right? Theoretically yes, but one
% important detail:
% The value of fn(r) is CONSTANT FOR A GIVEN FACE OF THE MESH. As such
% J^(r) (the approximation of J(r)) should be uniquely determined by the
% weights of the nodes of each triangle on the mesh, and the value of the 
% basis vector corresponding to those nodes. 

% AN IMPORTANT NOTE: computing the actual magnitude (read: L2 norm) of the
% current density given the hat function weights is a really gnarly
% problem. A faithful implementation would be a bunch of quadratic
% constraint matrices (they would be very sparse but there would be an
% equal number of these matrices as number of faces). Consolidating all of
% these into a single constraint could really slow down the optimizer, and
% analytical gradient computation would get kinda hairy too

%INSTEAD: I'm going to constrain the ##L1 NORM## of the current density
%given the hat function weights. This will mean current density will be
%more constrained than it needs to be, BUT the optimizer constraint can
%stay linear. To give a slightly visual picture, the L1 norm constraint
%looks like an octahedron in 3d space, and the L2 norm constraint looks
%like an ovoid circumscribing said octahedron.

    %for this function, we'll actually implement the constraints with two
    %matrices, then multiply them together to get our final `d` matrix
    %our first matrix will be a matrix that takes the node weights and
    %converts them into the current density vector for a particular
    %triangle. The output of the matrix will be stacked column vectors,
    %i.e. [x1 y1 z1 x2 y2 z2]' where the numbers represent the triangle
    %number
    %this matrix will have the size (3xnum_tris) x num_nodes

    fprintf("\tComputing current density matrix... ");

    %only need the triangulation to size the arrays correctly
    num_triangles = size(triangulation.ConnectivityList, 1);
    num_nodes     = size(triangulation.Points, 1);

    %make the matrix of vectors sized according to the number of triangles
    %and nodes
    current_denstity_vector_mx = zeros(3*num_triangles, num_nodes);

    %to populate the current density vector matrix, iterate through the
    %basis function
    for node_index = 1:num_nodes
        for triangle_index = 1:size(mesh_basis(node_index).basis, 1)
            %get the triangle that the particular node "contributes" 
            % current density to
            contrib_tri = mesh_basis(node_index).ordered_triangles(triangle_index);

            %and get the basis value that it contributes with
            %this is stored as a list of row vectors; transpose to column
            %vector too
            contrib_basis = mesh_basis(node_index).basis(triangle_index, :)';

            %now pop it in our current density vector matrix at the
            %appropriate spot
            %these are the indices that the vector will take up
            contrib_tri_indices = [3*contrib_tri-2, ...
                                   3*contrib_tri-1, ... 
                                   3*contrib_tri];

            %place the basis vector into the vector matrix
            current_denstity_vector_mx(contrib_tri_indices, node_index) = contrib_basis;
        end     
    end

    %make the current density vector matrix sparse
    %most of these are zero and saves a LOTTA memory for the subsequent
    %steps
    current_denstity_vector_mx = sparse(current_denstity_vector_mx);

    %a constraint on the L1 norm is actually several constraints on the sum
    %of the values of the matrices. Since the L1 norm is the sum of the
    %absolute value of each coordinate, each coordinate can either be added
    %or subtracted to yield a line in the constraint. We'll express this as
    %a matrix that looks like this:
    l1_vector_constraint = [1   1   1; ...
                           -1   1   1; ...
                            1  -1   1; ...
                           -1  -1   1;];
    %our current density constrait is expressed as a bounds constraint,
    %i.e. -max_density <= density <= max_density
    %thus we only need to handle the "positive" case 

    %we'll repeat that constraint for every triangle of the mesh
    %code lifted from;
    %https://www.mathworks.com/matlabcentral/answers/324971-forming-a-block-diagonal-matrix-of-one-certain-matrix#answer_316020    
    %NOTE: this step takes a lotta memory--good to run it on a server
    l1_vector_constraints = kron(eye(num_triangles),sparse(l1_vector_constraint));

    %and the final L1 current density matrix will look like a
    %multiplication of these two matrices
    d_mx = l1_vector_constraints * current_denstity_vector_mx;

    %update display
    fprintf(" done.\n");
end

