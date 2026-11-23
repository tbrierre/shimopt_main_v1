function former_meshes = shimopt_load_meshes(mesh_directory)
%SHIMOPT_LOAD_MESHES loads STL files from the mesh directory
%returns a cell array of triangulations representing the mesh layers

    fprintf("LOADING FORMER MESHES...\n");
    %find all the files in the specified directory with the *STL extension
    files_struct = dir(fullfile(mesh_directory, '*.stl'));
    files = string({files_struct.name});

    %warn the user if we didn't find any files
    if(isempty(files)), warning("Found no *.stl files in %s", mesh_directory); end
    
    %load all the STL files, and thrown them into the output cell
    former_meshes = cell(length(files), 1);
    for i = 1:length(files)
        fprintf("\tLoading former layer %d of %d...", i, length(files));
        
        %grab the file and load it via stlread
        load_file = files(i);
        load_file = fullfile(mesh_directory, load_file);
        in_tri = stlread(load_file);
        former_meshes{i} = in_tri; %clean_triangulation(in_tri, 1e-6);

        fprintf(" done.\n");
    end
    fprintf("...done\n");
end

%helper function that cleans up triangulations
function clean_tri = clean_triangulation(in_tri, nearby_tolerance)
    %grab faces and vertices of the mesh
    vertices = in_tri.Points;
    faces = in_tri.ConnectivityList;

    %check if there are any "free" triangles, i.e. triangles hooked up to
    %an edge that's already on the "main" surface. This can be checked by
    %ensuring all edges only have one or two triangles connected to them. 
    edge_attachments = edgeAttachments(in_tri, edges(in_tri));
    for i = 1:length(edge_attachments)
        num_tris = length(edge_attachments{i});
        if(num_tris ~= 1 && num_tris ~= 2)
            error("Found %d triangles connected to edge %d!", num_tris, i);
        end
    end

    %then, duplicate vertices (within the specified tolerance)
    %connect all triangles that connect to the redundant vertex to the
    %vertex nearby. `vertex_remap_indices` should be the same length as
    %`vertices` and map the particular value from `vertices` into a value
    %in `cleaned_vertices` 
    [cleaned_vertices, ~, vertex_remap_indices] = uniquetol(vertices, nearby_tolerance, 'ByRows', true);
    cleaned_faces = faces;
    for i = 1:length(vertex_remap_indices)
        old_point_id = i;
        new_point_id = vertex_remap_indices(i);
        cleaned_faces(faces == old_point_id) = new_point_id;
    end

    %then remove collapsed triangles (those with repeated vertices); simply
    %remove them from the connectivity list. We'll do this by sorting the
    %rows of the connectivity list in a particular order, then check for
    %unique elements in each row
    cleaned_faces = sortrows(cleaned_faces);
    keep_rows = true(size(cleaned_faces, 1), 1);
    for face_index = 1:length(keep_rows)
        c = unique(cleaned_faces(face_index, :)); %see if we have three unique vertices
        if(length(c) < 3), keep_rows(face_index) = false; end %if not, mark the row for deletion
    end
    cleaned_faces = cleaned_faces(keep_rows, :);
       
    %removing triangles with very small areas may be a good idea, but it
    %gets kinda difficult to implement and there may be a lot of edge cases
    %to handle. Let's see how far we get without needing to implement them

    %then remove redundant triangles (triangles that mention the same rows
    %in the points list). Do this by sorting the connectivity list and
    %removing rows that are the same. 
    cleaned_faces = sortrows(cleaned_faces);
    cleaned_faces = unique(cleaned_faces, 'rows');

    %finally, remove any rows of the vertices that aren't mentioned in
    %the faces. Performing the operation below will move only the vertices
    %used in the mesh to the output
    vertex_rows = unique(faces(:), 'sorted');
    cleaned_vertices = cleaned_vertices(vertex_rows, :);
    %we still need to reassociate the old row IDs to the new row IDs in the
    %faces array. This can by replacing all the old indices with new
    %indices in a copy of the face array
    intermediate_faces = cleaned_faces;
    for i = 1:length(vertex_rows)
        old_point_id = vertex_rows(i);
        new_point_id = i;
        cleaned_faces(intermediate_faces == old_point_id) = new_point_id;
    end

    %and finally create a triangulation for this output
    clean_tri = triangulation(cleaned_faces, cleaned_vertices);
end
