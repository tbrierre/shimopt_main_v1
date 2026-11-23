function shimopt_plot_mesh(tri, color, edge_color, transparency)
    unit = 'm';   % 'm' or 'mm' - plotting scale

    if isequal(unit,'mm')
        scale = 1e3;
    else
        scale = 1;
    end

    patch('Faces', tri.ConnectivityList, 'Vertices', scale*tri.Points, ...
          'facecolor', color, ...
          'edgecolor', edge_color, ...
          'facelighting', 'flat', ...
          'ambientstrength',0.7);hold on;
    alpha(transparency);
    axis equal;
    xlabel(['X (' unit ')']);
    ylabel(['Y (' unit ')']);
    zlabel(['Z (' unit ')']);
    view(3);axis image;
    ax=gca;ax.Clipping='off';
    grid on;box on;
end