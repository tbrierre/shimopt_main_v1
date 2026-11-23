function uv_basis = shimopt_get_uv_basis_wire_loops(mesh, wire_loops, inner_radius, outer_radius)
% Project 3D wire loops on a cylindrical mesh onto a 2D "donut" (annulus) plane.
% Uses the same technique as parameterize_mesh.m's cylinder branch:
% rotate the cylinder axis (found from a boundary opening) onto z, then
% angle around the cylinder axis -> polar angle theta (atan2(y,x) post-rotation)
% position along the cylinder axis -> radial position, mapped into
% [inner_radius, outer_radius] so the donut has an explicit hole in the middle.
%
% inner_radius, outer_radius: optional, default to 0.3 and 1 (relative units)

if nargin < 3 || isempty(inner_radius)
    inner_radius = 0.3;
end
if nargin < 4 || isempty(outer_radius)
    outer_radius = 1;
end

points = mesh.triangulation.Points;            % N x 3
faces  = mesh.triangulation.ConnectivityList;  % M x 3

% ---- Step 1: find cylinder axis orientation from a boundary opening ----
% (identical logic to parameterize_mesh.m's cylinder branch)
boundary_edges = freeBoundary(triangulation(faces, points));
is_new_node = [boundary_edges(:,1)' 0] == [0 boundary_edges(:,2)'];
is_new_node(1) = 1;
is_new_node(end) = 1;
is_new_node = ~is_new_node;
num_boundaries = numel(find(is_new_node)) + 1;
boundary_start = [1 find(is_new_node)];
boundary_end   = [find(is_new_node)-1 size(boundary_edges,1)];
boundary_loop_nodes = cell(1, num_boundaries);
for boundary_ind = 1:num_boundaries
    boundary_loop_nodes{boundary_ind} = [boundary_edges(boundary_start(boundary_ind):boundary_end(boundary_ind),1); ...
                                          boundary_edges(boundary_start(boundary_ind),1)];
end

opening_mean = mean(points(boundary_loop_nodes{1}, :), 1)';
overall_mean = mean(points, 1)';
old_orientation_vector = (opening_mean - overall_mean) / norm(opening_mean - overall_mean);

% ---- Step 2: rotation matrix aligning old_orientation_vector -> z-axis ----
z_vec = [0 0 1]';
sina  = norm(cross(old_orientation_vector, z_vec)) / (norm(old_orientation_vector) * norm(z_vec));
cosa  = dot(old_orientation_vector, z_vec) / (norm(old_orientation_vector) * norm(z_vec));
angle = atan2(sina, cosa);
rotation_vector = cross(old_orientation_vector, z_vec) / norm(cross(old_orientation_vector, z_vec));
rot_mat = calc_3d_rotation_matrix_by_vector(rotation_vector, angle);

% ---- Step 3: axial (z) range over the whole rotated mesh, to normalize t into [0,1] ----
rotated_mesh_points = (rot_mat * points')';
t_min   = min(rotated_mesh_points(:,3));
t_max   = max(rotated_mesh_points(:,3));
t_range = t_max - t_min;

% ---- Step 4: project every wire loop into the annulus ----
uv_basis = cell(size(wire_loops));
for k = 1:numel(wire_loops)
    pts          = wire_loops{k};             % N x 3
    rotated_pts  = (rot_mat * pts')';          % N x 3, cylinder axis now aligned with z

    phi_coord = atan2(rotated_pts(:,2), rotated_pts(:,1));
    t_norm    = (rotated_pts(:,3) - t_min) / t_range;                  % 0..1 along axis
    Rpolar    = inner_radius + t_norm * (outer_radius - inner_radius); % inner..outer

    uv_basis{k} = [Rpolar .* sin(phi_coord), Rpolar .* cos(phi_coord)]';  % 2 x N
end

end