function shimopt_plot_stream_function(tri, sf_vals, node_id)
    % Plot the stream function on the mesh, where large positive values are
    % deep red and large negative values are blue
    unit = 'm';   % 'm' or 'mm' - plotting scale

    if isequal(unit,'mm')
        scale = 1e3;
    else
        scale = 1;
    end

    if nargin < 3
        node_id = [];
    end

    % rebuild the mesh in the chosen unit
    tri_plot = triangulation(tri.ConnectivityList, scale*tri.Points);

    % Plot the triangulation with stream function values as color data
    trisurf(tri_plot, 'FaceColor', 'interp', 'FaceVertexCData', sf_vals, 'EdgeColor', 'none');hold on;
    % Custom colormap: deep red for positive values, blue for negative
    colorcet 'D9';
    if ~isempty(node_id)
        pt_idx = node_id;
        plot3(scale*tri.Points(pt_idx,1), scale*tri.Points(pt_idx,2), scale*tri.Points(pt_idx,3), 'or');
    end
    hold off;

    % Add a colorbar for reference
    colorbar;
    clim([-10 10]);

    % Set plot details
    title('Stream Function on Former Mesh');
    subtitle('Colorbar in Amps')
    xlabel(['X (' unit ')']);
    ylabel(['Y (' unit ')']);
    zlabel(['Z (' unit ')']);
    view(3); % 3D view for the mesh
    axis equal;
    grid on;
    ax=gca;
    ax.Clipping='off';
end