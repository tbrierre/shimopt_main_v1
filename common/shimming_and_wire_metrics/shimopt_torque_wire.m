function torque_vectors = shimopt_torque_wire(coil_channels, b0_field_strength_t, torque_com)
%given a wire pattern, compute the x, y, and z directed force per unit
%current in each of the channels
%no need for parallel computation in this one since it should be relatively
%quick.
%Force acting on a finite length wire is
% F = I*L x B; 
%   'L' is the vector length of the wire in meters
%   'I' is the current of the wire (normalized in our case, so 1)
%   'B' is the magnetic field vector, in tesla
% This force vector is distributed evenly along the wire length. 
% For the torque calculation, we can simplify this computation to have the
% force be acting at a single point halfway between the start and the end
% of the wire. Torque is equal to
% T = r x F; 
%   'r' is the vector distance of the midpoint from the coil center of mass
%   'F' is the vector force computed from the previous formula

    fprintf("Computing Per-Channel Torque (Nm/A)...")

    %pre-allocate our force vector, a collection of row vectors
    torque_vectors = cell(length(coil_channels), 1); 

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
        F_vector = cross(L_vector, B_vector);

        %compute the location which this force acts on each wire segment
        %this is simply the middle of the wire segments
        seg_midpoints = (end_coords + start_coords) ./ 2;

        %compute the vector difference between each of the midpoints and
        %the center of mass of the coil
        r_vector = seg_midpoints - torque_com;

        %compute the torque via cross product
        T_vector = cross(r_vector, F_vector);

        %sum the torques in each axis
        channel_torque = sum(T_vector, 1);

        %save our force vector to our cell
        torque_vectors{channel_index} = channel_torque;  

    end
    fprintf("done.\n");
end

