function tri_out = shimopt_orient_surface_normals(tri_in, origin)
%SHIMOPT_ORIENT_SURFACE_NORMALS orients all surface normals of the
%triangulation such that they point away from the origin
%
% `tri_in` is a MATLAB triangulation data structure. 
% `origin` is a 1x3 vector corresponding to the origin of the surface. A
% vector will be drawn from the origin to the centroid of each triangle.
% This vector will be used to determine whether the surface normal is
% correct or needs to be flipped
%
% `tri_out` is a MATLAB triangulation data structure whose surface 
% normals will be pointing outward from the origin

    %orient the surface normals
    tri_out = do_orient_surface_normals(tri_in, origin);

    %sanity check the output triangulation
    test_tri_out = do_orient_surface_normals(tri_out, origin);

    %ensure the triangulations are the same
    points_equal = test_tri_out.Points == tri_out.Points;
    conn_equal = test_tri_out.ConnectivityList == tri_out.ConnectivityList;
    if~(all(points_equal, 'all') && all(conn_equal, 'all'))
        error("Issue orienting surface normals!")
    end

end

function tri_out = do_orient_surface_normals(tri_in, origin)
%Worker function that actually does the surface normal flipping
%used twice in the top level function for sanity checking, so that why
%we're offloading to a helper function

    %start by computing the centroids of all the triangles in the
    %triangulation. This corresponds to the geometric barycenter of the
    %triangulation, i.e. (1, 1, 1) in barycentric coordinates
    num_triangles = size(tri_in.ConnectivityList, 1);
    all_tri_ids = (1:num_triangles)'; %want a column vector representing all IDs of the triangles
    barycenters = ones(num_triangles, 3); %want the barycenters of all triangles
    centroids = barycentricToCartesian(tri_in, all_tri_ids, barycenters);

    %then let's compute the vector that goes between the origin and each of
    %the centroids
    repeated_origin = repmat(origin, num_triangles, 1);
    origin_to_centroid_vec = centroids - repeated_origin;

    %now, get all the surface normals for each triangle in the
    %triangulation
    surface_normals = faceNormal(tri_in);

    %compute the dot product bewteen the surface normals and the origin to
    %centroid vector --> determine if they're generally pointing in the
    %same direction
    dot_prods = dot(origin_to_centroid_vec, surface_normals,2);

    %if the dot products for the corresponding triangle are greater than or
    %equal to zero, the triangle surface normal is oriented correctly. If
    %the dot product is less than zero, we need to flip the surface normal.
    flip_surface_normals = dot_prods < 0;

    %for every triangle whose surface normal needs to be flipped, just
    %swap two elements in the connectivity matrix
    tri_out_points = tri_in.Points;
    tri_out_conn = tri_in.ConnectivityList;
    for i = 1:num_triangles
        if(flip_surface_normals(i))
            %swap the first and last elements effectively
            tri_out_conn(i, :) = fliplr(tri_in.ConnectivityList(i, :));
        end
    end
    
    tri_out = triangulation(tri_out_conn, tri_out_points);
end

