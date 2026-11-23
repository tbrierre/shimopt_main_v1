function shimopt_plot_target_points(target_points, color)
    scatter3(target_points(:, 1), target_points(:, 2), target_points(:, 3), ...
        'Marker','o','MarkerFaceColor',color,'MarkerEdgeColor',color);%,'SizeData',50
end

