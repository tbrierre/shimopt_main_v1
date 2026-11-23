function field_vectors = shimopt_biot_savart_wire_A(target_points, wire_start, wire_end, current, gl_numpoints)
    wire_displacement     = wire_end - wire_start;
    wire_length           = norm(wire_displacement);
    wire_displacement_hat = wire_displacement / wire_length;

    if (~exist('gl_numpoints','var') || isempty(gl_numpoints)), gl_numpoints = 5; end
    [int_points, weights] = gauss(gl_numpoints);
    int_points = (wire_length/2) .* (int_points + 1);
    weights    = (wire_length/2) .* weights;

    field_vectors = A_wire_integrand(target_points, wire_start, wire_displacement_hat, current, int_points, weights);
end

function A_vectors = A_wire_integrand(target_points, wire_start, wire_displacement_hat, current, int_points, int_weights)

    num_integration_coords = size(int_points, 1);
    num_test_points        = size(target_points, 1);

    % integration coordinates along wire (3 x n)
    integration_coordinates_3D = wire_start' + wire_displacement_hat' * int_points';

    % tessellate to (3 x n x m)
    integration_coordinates_3D_tess = repmat(integration_coordinates_3D, 1, 1, num_test_points);

    test_points_3D_tess(:, 1, :) = target_points';
    test_points_3D_tess = repmat(test_points_3D_tess, 1, num_integration_coords, 1);

    % r - r' (3 x n x m)
    r_minus_r_tick      = test_points_3D_tess - integration_coordinates_3D_tess;
    norm_r_minus_r_tick = vecnorm(r_minus_r_tick, 2, 1);  % (1 x n x m)

    % A integrand: dl / |r - r'|  (no cross product!)
    % dl direction is wire_displacement_hat, replicated to (3 x n x m)
    dl_tess = repmat(wire_displacement_hat', 1, num_integration_coords, num_test_points);

    mu_0_over_fourpi  = 1e-7;
    biot_savart_const = mu_0_over_fourpi * current;

    % divide by |r-r'| instead of |r-r'|^3
    norm_tess = repmat(norm_r_minus_r_tick, 3, 1, 1);  % (3 x n x m)
    A_vectors = dl_tess ./ norm_tess .* biot_savart_const;

    % apply quadrature weights and sum over integration points
    weights_matrix = repmat(int_weights', 3, 1, num_test_points);
    A_vectors = A_vectors .* weights_matrix;
    A_vectors = sum(A_vectors, 2);
    A_vectors = squeeze(A_vectors)';  % (m x 3)
end