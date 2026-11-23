function [max_grad, tri_edges] = shimopt_get_max_grad_stream_function(triangulation, sf_vals)

    tri_edges = edges(triangulation);
    nEdges    = size(tri_edges, 1);
    grad_edge = zeros(nEdges, 1);            % store |Δψ| / |Δx| for each edge
    verts     = triangulation.Points;        % N x 3 vertex coordinates

    for e = 1:nEdges
        v1 = tri_edges(e, 1);
        v2 = tri_edges(e, 2);

        % Coordinates of edge endpoints
        p1 = verts(v1, :);
        p2 = verts(v2, :);

        % Stream function at edge endpoints
        sf1 = sf_vals(v1);
        sf2 = sf_vals(v2);

        % Δψ and edge length
        dpsi = sf2 - sf1;
        dpos = p2 - p1;
        dist = norm(dpos);

        if dist > 0
            grad_edge(e) = abs(dpsi) / dist;
        else
            grad_edge(e) = 0;
        end
    end

    max_grad = max(grad_edge);
    if max_grad <= 0
        error('Stream function appears constant; cannot build meaningful contours.');
    end

end