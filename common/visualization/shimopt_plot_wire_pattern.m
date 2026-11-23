function shimopt_plot_wire_pattern(wire_pattern, color, thickness)

    if(~exist('thickness','var') || isempty(thickness)), thickness = 1; end
    
    %go through all the channels of the coil
    for channel_index = 1:length(wire_pattern)
            color_plot=color;
        channel_pattern = wire_pattern(channel_index);

        quiver3(channel_pattern.wire_segment_start(:, 1), ...
                channel_pattern.wire_segment_start(:, 2), ...
                channel_pattern.wire_segment_start(:, 3), ...
                channel_pattern.wire_segment_end(:, 1) - channel_pattern.wire_segment_start(:, 1), ...
                channel_pattern.wire_segment_end(:, 2) - channel_pattern.wire_segment_start(:, 2), ...
                channel_pattern.wire_segment_end(:, 3) - channel_pattern.wire_segment_start(:, 3), ...
                'off', 'LineWidth', thickness, 'Color', color_plot);
   
        hold on;
        set(gca, 'Clipping', 'off');
    end

    %turn off hold as just in case if it was off before
    hold off;axis equal %image
end

