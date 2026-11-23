function [squared_norm_with_ineq, gradient] = joint_lsqr_objective_grad_jmax_pfix_lap_v2(...
    x, ...
    joint_opt_matrices, ...
    joint_opt_targets, ...
    Lap, ...
    input, ...
    pnorm_order, ...
    solvector)

%return from the function if we're just resetting our p-norm counter
if(isempty(x)), return; end
    
%% ========================  SQUARED NORM COMPUTATION =========================
% Create the full 'x' vector with 'zero' nodes
% x_tot(input.non_zero_vect == 1) = x;
%grab all of our stream function values and submatrix weights
sf_values        = x(1:solvector.num_sf);
layer_fm_weights = x(solvector.num_sf+1:end);

%% ========================  SQUARED NORM COMPUTATION (no big matrix) =========================
residual_field = -joint_opt_targets;
an_x = cell(length(layer_fm_weights),1);  % store per-block A*x for reuse in gradient

for i = 1:length(layer_fm_weights)
    rows = solvector.sub_mx_rows{i};
    cols = solvector.sub_mx_cols{i};
    an_x{i} = joint_opt_matrices{i} * sf_values(cols);
    residual_field(rows) = residual_field(rows) + layer_fm_weights(i) * an_x{i};
end

squared_norm = dot(residual_field, residual_field);
%% ========================  NEW P-NORM BARRIER COMPUTATION WITH L2-NORM JMAX =========================
%we are given an inequality matrix that must strictly lie between -1
%and 1. Construct a p-norm barrier function whose value skyrockets
%outside of -1 and 1 and is near zero on the interval.

% build regularization term
jmax   = input.jmax;
mesh   = input.mesh;

% F(:,:,ii) is size (num_triangles,3) and gives for each triangle the basis of the 3 nodes (ii=1:3) associated to this triangle
F = input.mesh.F;
% Extract all node indices at once and take their value (sf_values)
x_tri = sf_values(mesh.triangulation.ConnectivityList); % (num_triangles, 3)
% Build current density vector per triangle and take the norm
j_vec  = F(:,:,1).*x_tri(:,1) + F(:,:,2).*x_tri(:,2) + F(:,:,3).*x_tri(:,3);
j_norm = vecnorm(j_vec,2,2);

c  = j_norm / jmax;
ineq_total_cost = mean(c.^(pnorm_order));

%% ========================  LAPLACIAN =========================

lambda_lap = input.lambda_lap;
Lx = Lap * sf_values;
laplacian = lambda_lap * (Lx' * Lx);

%% ========================= COMBINING P-NORM BARRIER AND OBJECTIVE =======================
squared_norm_with_ineq = ineq_total_cost + squared_norm + laplacian;

%compute the gradient only if necessary
if(nargout > 1)
    %% ========================= GRADIENT COMPUTATION OF STREAM FUNCTION LSQR NORM =======================
    %compute the gradient for the stream function values
    %avoiding transposing the huge cz matrix, and instead transposing
    %the `residual_field` and `grad_sf` vectors
    grad_sf = zeros(solvector.num_sf, 1);
    grad_fm_layer_weights = zeros(length(layer_fm_weights), 1);

    for i = 1:length(layer_fm_weights)
        rows = solvector.sub_mx_rows{i};
        cols = solvector.sub_mx_cols{i};
        grad_sf(cols) = grad_sf(cols) + 2*layer_fm_weights(i) * (joint_opt_matrices{i}' * residual_field(rows));
        grad_fm_layer_weights(i) = 2 * an_x{i}' * residual_field(rows);
    end

    %% ========================= GRADIENT COMPUTATION OF STREAM FUNCTION P-NORM BARRIER =======================
    num_nodes        = numel(sf_values);
    num_triangles    = size(mesh.triangulation.ConnectivityList,1);
    ConnectivityList = mesh.triangulation.ConnectivityList;

    % gradient f2
    grad_barrier = zeros(num_nodes,1);
    % weights per triangle: r^(p-2) where r = ||j||
    w = (j_norm.^(pnorm_order - 2));                 % (T,1)

    % dot products j · f_k per triangle (k=1..3)
    dot1 = sum(j_vec .* F(:,:,1), 2);        % (T,1)
    dot2 = sum(j_vec .* F(:,:,2), 2);        % (T,1)
    dot3 = sum(j_vec .* F(:,:,3), 2);        % (T,1)

    % constant factor: mean + (1/jmax)^(p)
    A = (pnorm_order) / (num_triangles * (jmax^(pnorm_order)));

    % local corner contributions (T,1)
    g1 = A * (w .* dot1);
    g2 = A * (w .* dot2);
    g3 = A * (w .* dot3);

    % assemble to global nodes (N,1)
    grad_barrier = grad_barrier + accumarray(ConnectivityList(:,1), g1, [num_nodes 1], @sum, 0);
    grad_barrier = grad_barrier + accumarray(ConnectivityList(:,2), g2, [num_nodes 1], @sum, 0);
    grad_barrier = grad_barrier + accumarray(ConnectivityList(:,3), g3, [num_nodes 1], @sum, 0);

    %% ========================= GRADIENT COMPUTATION OF LAYER WEIGHTS =======================
    %and compute the gradient for the layer and map weights
    %start by building a matrix that's a collection of column vectors
    %and filling as quickly as possible
    an_times_x_matrix = zeros(length(residual_field), length(layer_fm_weights));

    for layer_fm_weight_index = 1:length(layer_fm_weights)
        %we can use the sub_mx_rows and sub_mx_cols to only operate on
        %parts of our matrices. This will hopefully avoid computation
        %and indexing huge matrices
        row_position = solvector.sub_mx_rows{layer_fm_weight_index};
        sf_indices   = solvector.sub_mx_cols{layer_fm_weight_index};

        %multiply each submatrix by the current stream function weights and
        %store it in the appropriate column of the matrix
        an_times_x_matrix(row_position, layer_fm_weight_index) = ...
            joint_opt_matrices{layer_fm_weight_index} * sf_values(sf_indices);
    end

    %and the gradients of all the layer weights can be computed with the
    %matrix multiply below
    grad_fm_layer_weights = 2 .* an_times_x_matrix' * residual_field;

    %% ========================= GRADIENT OF LAPLACIAN =======================
    grad_lap = 2 * lambda_lap * (Lap' * Lx);

    %% ========================= ASSEMBLING TOTAL GRADIENT =======================
    gradient = vertcat(grad_sf + grad_barrier + grad_lap, grad_fm_layer_weights);

end
end