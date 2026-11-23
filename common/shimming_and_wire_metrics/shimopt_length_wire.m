function [wire_length] = shimopt_length_wire(wire)

if isfield(wire,'endgame_pattern')
    num_patterns = length(wire.endgame_pattern);
    wire_length = zeros(num_patterns ,1);
    for ii=1:num_patterns
        p0 = wire.endgame_pattern(ii).wire_segment_start;  % [N x 3]
        p1 = wire.endgame_pattern(ii).wire_segment_end;    % [N x 3]

        segment_lengths = sqrt(sum((p1 - p0).^2, 2));  % [N x 1]
        wire_length(ii)    = sum(segment_lengths);
    end
else
    num_patterns = length(wire);
    wire_length = zeros(num_patterns ,1);
    for ii=1:num_patterns
        p0 = wire(ii).wire_segment_start;  % [N x 3]
        p1 = wire(ii).wire_segment_end;    % [N x 3]

        segment_lengths = sqrt(sum((p1 - p0).^2, 2));  % [N x 1]
        wire_length(ii)    = sum(segment_lengths);
    end
end

end