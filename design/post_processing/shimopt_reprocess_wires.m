function new_wires = shimopt_reprocess_wires(wire_loops)
%SHIMOPT_REPROCESS_WIRES Convert a wire in the format that Matthias gives
%us to a format compatible with the rest of our software (struct with
%fields `wire_segment_start` and `wire_segment_end`
%
% wire_loops will be in the format of a nx1 cell array where n `n`
% corresponds to a loop of wires
    fprintf("Reformatting wire pattern data structure...");
    %defining the minimum points for considering a new wires
    min_length = 10e-2;
    %treating each layer of wire loops as separate channels
    num_channels = length(wire_loops);

    %allocating space
    new_wires(num_channels).wire_segment_start = [];
    new_wires(num_channels).wire_segment_end = [];
    
    for channel_idx = 1:num_channels
        %get the wire loops that make the particular layer of the former
        channel_loops = wire_loops{channel_idx};

        %create or clear our accumulator variables
        all_wire_starts = [];
        all_wire_ends = [];

        for contour_idx = 1:length(channel_loops)
            %grab the contour at the particular index
            wire_contour = channel_loops{contour_idx};
            length_wire_contour = sum(sqrt(sum(diff(wire_contour).^2, 2)));
            
            %remove small contours
            if length_wire_contour > min_length
                num_contours = size(wire_contour,1);
                %convert the loop into wire segments
                wire_start = wire_contour(1:num_contours-1, :);
                wire_end = wire_contour(2:num_contours, :);

                %grow our list of wire segments for the particular channel
                all_wire_starts = [all_wire_starts; wire_start];
                all_wire_ends = [all_wire_ends; wire_end];
            end
        end

        %save wire start and end points to our structure in the appropriate
        %channel
        new_wires(channel_idx).wire_segment_start = all_wire_starts;
        new_wires(channel_idx).wire_segment_end = all_wire_ends;
    end
    
    fprintf("done.\n");
end

