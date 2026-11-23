function shimopt_plot_mesh_boundary(mesh, color, edge_color, transparency)
    
triangulation = mesh.triangulation;
boundary_nodes = mesh.boundary_nodes;
internal_boundary_nodes = cell2mat(mesh.internal_boundary_nodes(:));

patch('Faces', triangulation.ConnectivityList, 'Vertices', triangulation.Points, ...
          'facecolor', color, ...
          'edgecolor', edge_color, ...
          'facelighting', 'flat', ...
          'ambientstrength',0.7);hold on;
    alpha(transparency);
    axis equal;
    xlabel("X(m)");
    ylabel("Y(m)");
    zlabel("Z(m)");
    view(3);axis image

    node_idx = boundary_nodes;
    plot3(triangulation.Points(node_idx, 1), ...
              triangulation.Points(node_idx, 2), ...
              triangulation.Points(node_idx, 3), ...
              'ro', 'MarkerSize', 8, 'LineWidth', 2);hold on;

    node_idx = internal_boundary_nodes;
    plot3(triangulation.Points(node_idx, 1), ...
        triangulation.Points(node_idx, 2), ...
        triangulation.Points(node_idx, 3), ...
        'bo', 'MarkerSize', 8, 'LineWidth', 2);hold on;
    
    ax=gca;ax.Clipping='off';

end

