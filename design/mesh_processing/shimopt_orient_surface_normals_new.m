function [oriented_mesh] = shimopt_orient_surface_normals_new(mesh)

meshFV.faces    = mesh.ConnectivityList;
meshFV.vertices = mesh.Points;
meshFV_new       = meshFV;
meshFV_new.faces = shimopt_unify_mesh_normals(meshFV.faces, meshFV.vertices, 'out');
oriented_mesh   = triangulation(meshFV_new.faces, meshFV_new.vertices);

end