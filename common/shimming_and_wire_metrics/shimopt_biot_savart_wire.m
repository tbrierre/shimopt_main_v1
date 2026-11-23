function field_vectors = shimopt_biot_savart_wire(target_points, wire_start, wire_end, current, gl_numpoints)
%SHIMOPT_BIOT_SAVART_WIRE Compute the magnitude and direction of the
%magnetic field created by a current carrying wire at the given target
%points
% - `target_points` - nx3 matrix whose rows correspond to points where we'd
% like to compute the magnetic field (in meters)
% - `wire_start` - 1x3 row vector corresponding to the start coordinate of
% the wire (in meters)
% - `wire_end` - 1x3 row vector corresponding to the end coordinate of the
% wire (in meters)
% - `current` - scalar corresponding to the current the particular wire is
% carrying (in amps)
% - `gl_numpoints` represents the number of points to use for gaussian
% quadrature integration
%
% - `field_vectors` - nx3 matrix whose rows correspond to indices in the
% `target_points` vector and whose columns represent the field strength (T)
% in X, Y, and Z respectively

    %compute the length and displacement vector of the current carrying wire segment
    wire_displacement = wire_end - wire_start;
    wire_length = norm(wire_displacement);
    wire_displacement_hat = wire_displacement/wire_length; %also compute the unit vector for displacement

    %use gaussian integration to heavily speed up the process
    if(~exist('gl_numpoints','var') || isempty(gl_numpoints)), gl_numpoints = 5; end
    [int_points, weights] = gauss(gl_numpoints); %using 5 gaussian integration points   
    int_points = (wire_length/2).*(int_points+1); %we'll evenly sample across the length of the wire
    weights = (wire_length/2).* weights; %scale the weights according to the length of the wire

    %perform gaussian quadrature over the wire segment
    field_vectors = biot_savart_integrand(  target_points, wire_start, wire_displacement_hat, ...
                                            current, int_points, weights);
end

%will compute the magnetic field at the target points given by an
%infinitesimally short wire segment at `distance` along a pathi
%`wire_displacement_hat` from start point `wire_start`
%return value will be a list of 1x3 vectors corresponding to the field
%strength at the target points. 
%DOES NOT SCALE BY BIOT MU_0/(4PI) * I FOR NUMERICAL PRECISION REASONS
%`target_points` is an nx3 matrix of target field points we'd like to
% integrate at
%`wire_start` is the starting coordinate of the wire in 3-space
% (1x3 row vector)
%`wire_displacement_hat` is a unit vector direction of the wire segment
% (1x3 row vector)
%`int_points` is a mx1 list of points we integrate at
%`int_weights` is a mx1 list of weights corresponding to those integration
%points
function field_vectors = biot_savart_integrand(target_points, wire_start, wire_displacement_hat, ...
                                               current, int_points, int_weights)
    
    %creating a couple helper variables for when we size our arrays
    num_integration_coords = size(int_points, 1);
    num_test_points = size(target_points, 1);  

    %compute where we are in 3-space
    %position will be a 3xm list of column vectors corresponding to
    %positions on the wire
    integration_coordinates_3D = wire_start' + wire_displacement_hat' * int_points';

    %we want to compute the field at all the target points at once, so
    %we'll replicate these integration coordinates into a third dimensions.
    %after this we'll have a matrix that's size 3xnxm, where
    % - `n` is the number of integration coordinates
    % - `m` is the number of field target points
    integration_coordinates_3D_tess = repmat(integration_coordinates_3D, ...
                                                     1, 1, num_test_points);

    %we also want a test point matrix that's the same size as our
    %integration coordinates, so we can calculate the vector difference
    %between each of those three points
    test_points_3D_tess(:, 1, :) = target_points';
    test_points_3D_tess = repmat(test_points_3D_tess, ...
                                        1, num_integration_coords, 1);

    %find the vector difference between the integraton coordinates and the
    %all of the test points
    %after this step we'll still have a 3xnxm matrix, the vector distance between
    %the nth integration coordinate and the mth target point is found at 
    % :,n,m
    r_minus_r_tick = test_points_3D_tess - integration_coordinates_3D_tess;

    %find the magnitude of the distance vector bewteen each integration
    %point and the basis function
    %after this we should have a 1xnxm matrix
    %where the scalar distance between the nth integration point and the
    %mth target point is found at 1,n,m
    norm_r_minus_r_tick = vecnorm(r_minus_r_tick, 2, 1);    

    %the vector cross product is divided by the cube of the vector norm
    %perform that operation here
    %will have a 1xnxm matrix here
    norm_r_minus_r_tick_cubed = norm_r_minus_r_tick .^ 3;

    %bring this back up to a 3xnxm matrix so we can element-wise divide the
    %distance vector to create some scaled vectors
    norm_r_minus_r_tick_cubed_tess = repmat(norm_r_minus_r_tick_cubed, ...
                                            3, 1, 1);

    %assembling the first_term of the cross product
    %after this point we'll have an 3xnxm matrix forming the first term of
    %the biot_savart cross-product
    cross_second_term = r_minus_r_tick./norm_r_minus_r_tick_cubed_tess;

    %now we'll replicate the unit vector direction of the current
    %this is just a constant vector which needs to be replicated to match
    %this comes in as a 3x1 column vector.
    %it needs to be scaled to a 3xnxm matrix because it'll be the same for
    %all integration coordinates
    cross_first_term(:, 1, 1) = wire_displacement_hat';
    cross_first_term = repmat( cross_first_term, ...
                                1, num_integration_coords, num_test_points);

    %take the cross product of the dl^ vector and the scaled distance vector
    %to get the vector value of the field; scale this by mu_0/4*pi and the
    %current
    %after this we'll still be left with a 3xnxm matrix
    mu_0_over_fourpi = 1E-7;
    biot_savart_constant = mu_0_over_fourpi * current;
    field_vectors = cross(cross_first_term, cross_second_term, 1) .* biot_savart_constant;

    %at this point we'll have an nxm matrix of column vectors corresponding
    %to the evaluation of the integral at the target points. We'll need to scale
    %the integral result by the quadrature coefficients and add them all
    %together. 
    weights_matrix = repmat(int_weights', 3, 1, num_test_points); %will be 3xnxm    
    field_vectors = field_vectors .* weights_matrix; %scale each field vector according to corresponding ck

    %we have to collapse one dimension of 3D matrix in order to return
    %something meaningful. The last step is to sum the vectors
    %corresponding to the different integration points to end up from a
    %3xnxm matrix to a 3xm matrix
    %squeeze to get rid of the extra dimension
    field_vectors = sum(field_vectors, 2);
    field_vectors = squeeze(field_vectors)';
end

