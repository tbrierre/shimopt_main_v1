function [sf_vals_sym] = shimopt_add_symetry(sf_vals, meshes, is_symetric)

k=1;
for ii = 1:numel(sf_vals)

    if is_symetric(ii)
        % duplicate sf_vals: symmetric nodes get the same sf value
        % on-plane nodes are not duplicated
        sf_vals_mesh    = sf_vals{ii};
        if isequal(length(sf_vals_mesh),length(meshes(ii).off_plane_idx))
            sf_vals_sym{ii} = sf_vals_mesh;
            sf_vals_sym{numel(sf_vals)+k} = sf_vals_mesh;
            k=k+1;
        else
            sf_vals_sym{ii} = [sf_vals_mesh; sf_vals_mesh(meshes(ii).off_plane_idx)];
        end
    else
        sf_vals_sym{ii} = sf_vals{ii};
    end

end

end