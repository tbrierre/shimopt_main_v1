function force_vectors = shimopt_force_wire(coil_channels, b0_field_strength_t)
%given a wire pattern, compute the x, y, and z directed force per unit
%current in each of the channels
%no need for parallel computation in this one since it should be relatively
%quick.
%Force acting on a finite length wire is
% F = I*L x B; 
%   'L' is the vector length of the wire in meters
%   'I' is the current of the wire (normalized in our case, so 1)
%   'B' is the magnetic field vector, in tesla

    fprintf("Computing Per-Channel Force (N/A)...")

    %pre-allocate our force vector, a collection of row vectors
    force_vectors = cell(length(coil_channels), 1); 

    %go through each channel
    for channel_index = 1:length(coil_channels) 
        %get the matrices for start and end coordinates. From this, build
        % the 'L' vectors
        start_coords = coil_channels(channel_index).wire_segment_start;
        end_coords = coil_channels(channel_index).wire_segment_end;
        L_vector = end_coords - start_coords;

        %create the B-vector, which is just a z-directed magnetic field of
        %the specified strength; expand this B-vector to the same size as
        %the L-vector
        B_vector = [0 0 b0_field_strength_t];
        B_vector = repmat(B_vector, size(L_vector, 1), 1);

        %perform the cross product
        segment_force = cross(L_vector, B_vector);

        %and sum along the respective axes
        channel_force = sum(segment_force, 1);

        %save our force vector to our cell
        force_vectors{channel_index} = channel_force;             
    end
    fprintf("done.\n");
end

