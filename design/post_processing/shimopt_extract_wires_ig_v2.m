function [wire_loops, delta_current, iso_contours, potential_loops_idx] = shimopt_extract_wires_ig_v2(mesh, sf_vals, min_distance_wires)
% SHIMOPT_EXTRACT_WIRES_MINSEP
% Build wire loops from a stream function with a minimum geometric wire spacing.
%
% Inputs:
%   triangulation     - MATLAB triangulation object for coil surface
%   sf_vals           - (n x 1) stream function values at mesh vertices
%   coil_current      - coil current (not used for spacing here, kept for API compatibility)
%   min_distance_wires- desired minimum wire spacing (in same units as triangulation coordinates)
%
% Outputs:
%   wire_loops   - cell array of loops; each loop is [m x 3] vertex coordinates
%   delta_current- stream function spacing between adjacent wires (Δψ)

triangulation = mesh.triangulation;

fprintf("Building wire loops from SF isocontours with min spacing %.3f...\n", min_distance_wires);

[~, tri_edges] = shimopt_get_max_grad_stream_function(triangulation, sf_vals);
j              = shimopt_calculate_current_density(mesh, sf_vals);
j_norm         = vecnorm(j,2,2);
max_grad       = max(j_norm(:));
delta_current  = min_distance_wires * max_grad;   % Δψ = min_dist * |∇ψ|_max

fprintf("  Max |grad sf| ≈ %.4g, delta_current (Δψ) = %.4g\n", max_grad, delta_current);

% Use symmetric iso levels around zero, like your original design,
% but spaced by delta_current instead of coil_current.
max_sf = max(sf_vals);
min_sf = min(sf_vals);

% Positive side: Δψ/2, 3Δψ/2, ...
pos_contours = delta_current/2 : delta_current : max_sf;
% Negative side: -Δψ/2, -3Δψ/2, ...
neg_contours = -delta_current/2 : -delta_current : min_sf;
neg_contours = fliplr(neg_contours);  % from more negative toward zero

iso_contours = [neg_contours pos_contours];   % [1 x nLevels]

if isempty(iso_contours)
    warning('No valid iso-contour levels found within SF range.');
    wire_loops = {};
    return;
end

contour_intersections = NaN(size(tri_edges, 1), length(iso_contours));  % [E x nLevels]

for edge_index = 1:size(tri_edges, 1)
    % SF at edge vertices
    sf_edge_start = sf_vals(tri_edges(edge_index, 1));
    sf_edge_end   = sf_vals(tri_edges(edge_index, 2));

    sf_min_edge = min(sf_edge_start, sf_edge_end);
    sf_max_edge = max(sf_edge_start, sf_edge_end);

    for contour_index = 1:length(iso_contours)
        contour_val = iso_contours(contour_index);

        % Skip if contour level not within edge SF range
        if contour_val < sf_min_edge || contour_val > sf_max_edge
            continue;
        end

        % Handle flat edge in SF
        if sf_edge_end == sf_edge_start
            % no unique location; use midpoint
            dist_along_edge = 0.5;
        else
            dist_along_edge = (contour_val - sf_edge_end) / (sf_edge_start - sf_edge_end);
        end

        contour_intersections(edge_index, contour_index) = dist_along_edge;
    end
end

% Sanity check: intersections must be within [0,1] or NaN
contour_valid = (contour_intersections <= 1 & contour_intersections >= 0) | isnan(contour_intersections);
if ~all(contour_valid(:))
    error("ERROR BUILDING WIRE PATTERN--error building contour intersections with mesh");
end

wire_loops = {};
potential_loops_idx = [];
for contour_index = 1:length(iso_contours)
    fprintf("      Building contour level at Δψ = %.4f, value = %.4f...\n", ...
        delta_current, iso_contours(contour_index));

    %debug

    contour_intersection_slice = contour_intersections(:, contour_index);
    edge_visited = isnan(contour_intersection_slice);  % NaN edges are "already visited"

    while ~all(edge_visited)
        % Start from first unvisited edge
        contour_start_edge = find(edge_visited == false, 1, 'first');

        [path, success, edge_visited] = build_contour(triangulation, tri_edges, sf_vals, ...
            [], [], ...  % prev_tri, prev_contour_vertex (none at start)
            contour_start_edge, contour_start_edge, edge_visited, ...
            contour_intersection_slice);

        if ~success
            error("ERROR BUILDING CONTOUR--unable to find a complete contour path");
        end

        wire_loops = horzcat(wire_loops, {path});
        potential_loops_idx = [potential_loops_idx ; contour_index];
        % wire_loops{contour_index}{end+1} = path;
    end

    fprintf("      ...done.\n");
end

fprintf("Finished building wire loops.\n");
end

%% Recursive function to build an isocontour
%NOTE: WHEN WE'RE STARTING TO BUILD A CONTOUR, `prev_tri` and
%`prev_contour_verterx` WILL BE EMPTY. SKIP TERMINATION CHECKING AS
%NECESSARY
function [path, success, visited_matrix] = build_contour(triangulation, edge_matrix, sf_vals, ...
            prev_tri, prev_contour_vertex, start_edge_id, finish_edge_id, visited_matrix, ...
            contour_intersection_slice)
%BASE CASE 1 --> OBVIOUS FAILURE
%check if we've already visited this node, and if it's not our ending
%node. This means that this node is the wrong way to go.
if(visited_matrix(start_edge_id) && (start_edge_id ~= finish_edge_id))
    path = [];
    success = false;
    return;
end

%for the rest of the code, we'll need the coordinate of the particular
%vertex of the contour. Let's calculate it now.
edge_distance = contour_intersection_slice(start_edge_id);
edge_start = triangulation.Points(edge_matrix(start_edge_id, 1), :);
edge_end = triangulation.Points(edge_matrix(start_edge_id, 2), :);
contour_vertex = (edge_start * edge_distance) + (edge_end * (1-edge_distance));

%BASE CASE 2 --> SUBTLE FAILURE
%check if traversing to this edge is going the wrong way
%i.e. the stream function is on the wrong side of the contour
%this is done by making sure the higher stream function value is always
%on the LEFT of the contour, where LEFT is determined with respect to
%the mesh surface normal.
%NOTE: only do this computation if we're continuing a contour, not
%starting it off.
%we'll start doing this by calculating the displacement vector from
% the previous contour vertex. This will be a row vector
if(~isempty(prev_tri))
    contour_displacement = contour_vertex - prev_contour_vertex;

    %we'll then calculate a vector that points in the direction of
    %increasing stream function values. This will be a row vector
    sf_edge_start = sf_vals(edge_matrix(start_edge_id, 1));
    sf_edge_end = sf_vals(edge_matrix(start_edge_id, 2));
    coord_edge_start = triangulation.Points(edge_matrix(start_edge_id, 1), :);
    coord_edge_end = triangulation.Points(edge_matrix(start_edge_id, 2), :);
    sf_increasing_vector = (sf_edge_end - sf_edge_start) * (coord_edge_end - coord_edge_start);

    %additionally, grab the face normal of the triangle that both edges are
    %a part of
    tri_normal = faceNormal(triangulation, prev_tri);

    %NOW, the way we can compute if we're heading in the correct direction
    %is to take the cross product of our `sf_increasing_vector` and the
    %surface normal. Then compute the dot product of that with the contour
    %displacement. The dot product should be >0. If not, the contour is
    %heading in the wrong direction
    correct_contour_direction = cross(sf_increasing_vector, tri_normal);
    if(dot(contour_displacement, correct_contour_direction) < 0)
        path = [];
        success = false;
        return;
    end
end

%BASE CASE 3 --> SUCCESS
%check if our start edge is the same as our finishing edge
%if so, the path is complete, and we can return success
%we've additionally checked that our path is traversing the correct way
%also check that we aren't starting to build the loop (in which case
%we'd be starting at the place where we'd be finishing)
if(start_edge_id == finish_edge_id && ~isempty(prev_tri))
    path = [contour_vertex];
    success = true;
    return;
end

% debug

%#### AT THIS POINT #####
%we're at a valid point in the contour, but not at the
%end of the contour. Let's try to continue building everything
%if it isn't, try to continue building the path
%start by marking the present edge as visited
visited_matrix(start_edge_id) = true;

%grab all the possible next edges by getting all the triangles
%connected to the current edge
test_tris = edgeAttachments(triangulation, edge_matrix(start_edge_id, :));
test_tris = test_tris{:}; %grab the IDs of the possibilities

%from each of those triangles, get all the edges that compose those
%triangles
possible_next_edges = [];
corresponding_tris = []; %also maintain a list of corresponding triangles to the particular edge
for tri = test_tris
    tri_edges = get_adjacent_edge_indices_from_triangle(triangulation, edge_matrix, tri);
    possible_next_edges = vertcat(possible_next_edges, tri_edges);
    corresponding_tris = vertcat(corresponding_tris, ones(size(tri_edges)) * tri); %save the triangle corresponding to the edge
end
%remove the current edge and its corresponding triangles
corresponding_tris(possible_next_edges == start_edge_id) = [];
possible_next_edges(possible_next_edges == start_edge_id) = [];

%#### NOW TEST ALL THE POSSIBILITIES ######
%go through all the possible edges and their corresponding triangles,
%and see if we can build a valid contour from them
possible_paths = 0; %there should be 0 or 1 unique paths at the end of this!
save_visited_matrix = []; %save the edges we visited for any successful paths
for test_index = 1:length(possible_next_edges)
    %grab the edges and their corresponding triangles
    test_edge = possible_next_edges(test_index);
    test_tri = corresponding_tris(test_index);

    %check to see if it's a valid path
    [cont_path, cont_success, cont_v_matrix] = ...
        build_contour(  triangulation, edge_matrix, sf_vals, ...
        test_tri, contour_vertex, ...
        test_edge, finish_edge_id, visited_matrix, ...
        contour_intersection_slice);

    %if we could build a contour successfully, save stuff as necessary
    if(cont_success)
        path = vertcat(contour_vertex, cont_path);
        possible_paths = possible_paths + 1; %we found a successful path
        save_visited_matrix = cont_v_matrix;
    end
end

% if(possible_paths  > 1) %error out if we didn't find a unique path
% else %if everything went right and we found a successful path
%we already saved path when we found a successful one
success = true;
visited_matrix = save_visited_matrix; %make sure to pass up all the edges we visited
end

%% Helper function to find edges of a triangle in the mesh
function edge_indices = get_adjacent_edge_indices_from_triangle(triangulation, edge_matrix, tri_id)
%
% `triangulation` is the mesh
% `edge_matrix` is the list of edges that form our mesh
% `tri_id` is the ID of the triangle that we're presently at
% `edge_id` is the ID of the edge we're presently at
%
% `edge_indices` is a row vector of indices into the edge matrix that
% are the edges that form the triangle that we're presently at. It
% removes the present `edge_id`

%grab the node IDs that form the present triangle from the connectivity
%list
tri_nodes = triangulation.ConnectivityList(tri_id, :);

%then find all the ways we can describe the edges of the triangle
edge_possibilities = perms(tri_nodes);
edge_possibilities = edge_possibilities(:, 1:2); %just grab the first two nodes of the permutation

%now find where those edge possibilities lie in the edge matrix
[~, edge_indices, ~] = intersect(edge_matrix, edge_possibilities, 'rows');
end

%% Debug plotting
%uncomment lines that have `debug` in the comments above them
function plot_contour_intersections(triangulation, tri_edges, contour_intersections, contour_index)
% Plot the triangulation as the base mesh
figure;
trisurf(triangulation, 'FaceColor', 'interp', 'EdgeColor', 'k', 'FaceAlpha', 0.3);
hold on;

% Extract the specific contour column we want to plot
intersection_distances = contour_intersections(:, contour_index);

% Loop through each edge to plot the intersection points
for edge_index = 1:size(tri_edges, 1)
    % Get the two points that form the current edge
    edge_start = triangulation.Points(tri_edges(edge_index, 1), :);
    edge_end = triangulation.Points(tri_edges(edge_index, 2), :);

    % Get the intersection distance along the edge (if it exists)
    dist_along_edge = intersection_distances(edge_index);

    % If there's a valid intersection (not NaN)
    if ~isnan(dist_along_edge)
        % Compute the actual 3D coordinates of the intersection point
        intersection_point = edge_start * dist_along_edge + edge_end * (1 - dist_along_edge);

        % Plot the intersection point as a red dot
        plot3(intersection_point(1), intersection_point(2), intersection_point(3), 'r.', 'MarkerSize', 8, 'LineWidth', 2);
    end
end

% Final plot settings
title(sprintf('Contour Intersections for Contour Index %d', contour_index));
xlabel('X');
ylabel('Y');
zlabel('Z');
view(3); % 3D view for better visualization
axis equal;
grid on;
ax = gca;
ax.Clipping = "off";
end
