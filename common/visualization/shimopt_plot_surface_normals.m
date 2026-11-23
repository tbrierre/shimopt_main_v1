function shimopt_plot_surface_normals(triangulation, color)
    P = incenter(triangulation);
    F = faceNormal(triangulation);

    quiver3(P(:,1),P(:,2),P(:,3), ...
            F(:,1),F(:,2),F(:,3),0.5,'color', color);

    xlabel("X(m)");
    ylabel("Y(m)");
    zlabel("Z(m)");
end

