function [basis_x, basis_y, basis_z] = shimopt_target_points_wire_paths_A(field_target_points, coil_channels, gl_numpoints)
%SHIMOPT_TARGET_POINTS_WIRE_PATHS_A calculates the z-directed potential vector field by each
%channel of the specified coil design at the masked points specified in the
%field map
%   `field_target_points` - nx3 matrix whose rows correspond to points where we'd
%       like to compute the magnetic field (in meters)
%   `coil_channels` is a 1xn structure where `n` corresponds to the number of
%    channels. `wire_path` has fields;
%       - `wire_segment_start` an mx3 list of coordinates representing the
%          starting point of a wire segment in the coil design
%       - `wire_segment_end` an mx3 list of coordinates represengint the
%         ending point of a wire segment in the coil design
%   `gl_numpoints` is a scalar that represents the number of points used
%   for gauss-legendre quadrature
%   `nokill_keepalive` doesn't kill and restart the parallel pool after
%   every iteration. Useful when calling this function often and in
%   succession
%
%   `sh_target_point_matrix` is a pxn matrix where
%       `p` represents the number of target points
%       `n` represents the number of channels 
%       and represents the "basis" for the coils   
   
    %try to run this code in parallel, and fall back to serial execution if
    %that's not possible
    num_cores = create_parallel_pool_new(32);
    if(num_cores > 1)
        fprintf("Field From Wire Path - USING PARALLEL COMPUTATION\n")
        [basis_x, basis_y, basis_z] = do_shimopt_target_points_wire_paths_par(...
                                        field_target_points, ...
                                        coil_channels, ...
                                        gl_numpoints, ...
                                        num_cores);
    else
        fprintf("Field From Wire Path - USING SERIAL COMPUTATION\n")
        [basis_x, basis_y, basis_z] = do_shimopt_target_points_wire_paths_A(...
                                        field_target_points, ...
                                        coil_channels, ...
                                        gl_numpoints, ...
                                        true);
    end 
end

%parllel process the field target points
function [basis_x, basis_y, basis_z] = do_shimopt_target_points_wire_paths_par(field_target_points, coil_channels, gl_numpoints, num_cores)
    %we'll distribute the computation by splitting the field target points
    % among all cores
    % Calculate the number of rows per chunk
    total_rows = size(field_target_points, 1);
    rows_per_chunk = ceil(total_rows / num_cores);

    fprintf("Dividing Target Points...");
    %pre-chunk out the field target points
    sub_field_target_points{num_cores} = [];
    for chunk_index = 1:num_cores
        % Determine the row indices for this chunk
        start_row = (chunk_index - 1) * rows_per_chunk + 1;
        end_row = min(chunk_index * rows_per_chunk, total_rows);  % Ensure we don't go beyond the matrix size
    
        % extract the chunk of the field target points
        sub_field_target_points{chunk_index} = field_target_points(start_row:end_row, :);
    end
    fprintf(" done.\n");

    fprintf("Starting Multithreaded Task...\n");
    % Use parfor to process each chunk in parallel
    parfor chunk_index = 1:num_cores      
        % Call the processing function on the matrix chunk
        % only print to the display if we're the first core        
        [x, y, z] = do_shimopt_target_points_wire_paths_A(sub_field_target_points{chunk_index}, ...
                                                        coil_channels, ...
                                                        gl_numpoints, ...
                                                        chunk_index == 1);

        %save the components of the field vectors in their own cells
        sub_basis_x{chunk_index} = x;
        sub_basis_y{chunk_index} = y;
        sub_basis_z{chunk_index} = z;
    end
    fprintf(" ...done.\n");
    
    % Combine the results from all chunks (concatenate vertically)
    fprintf("Assembling Target Point Matrix...");
    basis_x = vertcat(sub_basis_x{:});
    basis_y = vertcat(sub_basis_y{:});
    basis_z = vertcat(sub_basis_z{:});
    fprintf(" done.\n");
end

%single-core version
function [basis_x, basis_y, basis_z] = do_shimopt_target_points_wire_paths_A(field_target_points, coil_channels, gl_numpoints, do_print)
    %pre-allocate our target point matrix, since it will have known size
    basis_x = zeros(size(field_target_points, 1), length(coil_channels));
    basis_y = zeros(size(field_target_points, 1), length(coil_channels));
    basis_z = zeros(size(field_target_points, 1), length(coil_channels));

    %extract value used for gaussian quadrature number of points
    if(~exist('gl_numpoints','var') || isempty(gl_numpoints)), gl_numpoints = []; end

    %go through each channel
    for channel_index = 1:length(coil_channels)
        %user feedback if we'd like it
        if(do_print), fprintf("-- Computing Channel %d of %d... \n", channel_index, length(coil_channels)); end

        %get the matrices for start and end coordinates
        start_coords = coil_channels(channel_index).wire_segment_start;
        end_coords = coil_channels(channel_index).wire_segment_end;
        num_segments = size(start_coords, 1); %number of wire segments in the channel
       
        %create a column vector that represents the channel basis--the
        %field contribution at all target points from the corresponding
        %channel
        channel_basis_x = zeros(size(field_target_points, 1), 1);
        channel_basis_y = zeros(size(field_target_points, 1), 1);
        channel_basis_z = zeros(size(field_target_points, 1), 1);

        %go over each wire segment in the coil channel
        %have to use `disp(sprintf())` because of buffer flushing issues in parallel pool
        if(do_print), fprintf("0.00%%\n"); end
        for seg_index = 1:num_segments
            %perform the biot-savart integral with just 1A of current
            field_vectors = ...
                shimopt_biot_savart_wire_A(   field_target_points, ...
                                            start_coords(seg_index, :), ...
                                            end_coords(seg_index, :), ...
                                            1, ...
                                            gl_numpoints);

            %just grab all the components of the field vectors, but in a
            %different direction
            %add the contribution of that wire segment from the channel
            %basis
            channel_basis_x = channel_basis_x + field_vectors(:, 1);
            channel_basis_y = channel_basis_y + field_vectors(:, 2);
            channel_basis_z = channel_basis_z + field_vectors(:, 3);
            if(do_print), fprintf("\b\b\b\b\b\b\b\b%6.2f%%\n",seg_index/num_segments * 100); end            
        end

        %sum all the channel indices at the end
        channel_basis_x = sum(channel_basis_x, 3);
        channel_basis_y = sum(channel_basis_y, 3);
        channel_basis_z = sum(channel_basis_z, 3);
        channel_basis_x = squeeze(channel_basis_x);
        channel_basis_y = squeeze(channel_basis_y);
        channel_basis_z = squeeze(channel_basis_z);

        %add the basis function to the target point matrix in the
        %corresponding channel row
        basis_x(:, channel_index) = channel_basis_x;
        basis_y(:, channel_index) = channel_basis_y;
        basis_z(:, channel_index) = channel_basis_z;

        if(do_print), fprintf("\b\b\b\b\b\b\b\b100.00%%\n"); end        
    end
end

