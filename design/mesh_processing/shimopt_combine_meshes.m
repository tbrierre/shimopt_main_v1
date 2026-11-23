function [combined_meshes] = shimopt_combine_meshes(processed_meshes)

num_meshes = length(processed_meshes);

Points_comb      = zeros(0, 3);   
Conn_comb        = zeros(0, 3); 
metadata_comb    = [];                 
F_comb           = zeros(0,3,3);
offset           = 0;      
tri_offset       = 0;    

for mesh_no = 1:num_meshes

    Tk = processed_meshes(mesh_no).triangulation;
    Pk = Tk.Points;              
    Ck = Tk.ConnectivityList;  
    Mk = processed_meshes(mesh_no).metadata;
    Fk = processed_meshes(mesh_no).F;
    
    Ck = Ck + offset;

    Points_comb = [Points_comb; Pk];
    Conn_comb   = [Conn_comb; Ck];
    F_comb      = [F_comb ; Fk];

    for kk = 1:numel(Mk)
        Mk(kk).ordered_nodes     = Mk(kk).ordered_nodes + offset;
        Mk(kk).ordered_triangles = Mk(kk).ordered_triangles + tri_offset;
    end
    
    metadata_comb = [metadata_comb, Mk];

    tri_offset = tri_offset + size(Tk.ConnectivityList, 1);
    offset     = offset + size(Pk, 1);

end

T_combined = triangulation(Conn_comb, Points_comb);

combined_meshes.triangulation = T_combined;
combined_meshes.F             = F_comb;
combined_meshes.metadata      = metadata_comb;

end
