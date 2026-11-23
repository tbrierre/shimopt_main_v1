function slabbed_maps = shimopt_slice_fm_dsu(map_to_dice, orientation_vector)
    %start by reshaping the orientation vector such that it's a column
    %vector
    orientation_vector = reshape(orientation_vector, [], 1);
    
    % Extract relevant data
    mask = map_to_dice.mask;
    x_pos = map_to_dice.x_pos_mm / 1000; % Convert mm to meters
    y_pos = map_to_dice.y_pos_mm / 1000;
    z_pos = map_to_dice.z_pos_mm / 1000;
    
    % Compute slab normal and thickness
    unit_orientation = orientation_vector / norm(orientation_vector); % Normalize the input vector
    slab_thickness = norm(orientation_vector); % Thickness in meters
    
    % compute the distance each voxel falls from the desired slicing plane
    dist_along_normal = x_pos .* unit_orientation(1) + ...
                        y_pos .* unit_orientation(2) + ...
                        z_pos .* unit_orientation(3);

    % Determine unique slab indices
    % a "slab index" is a signed integer number; the larger the slab index,
    % the further away it is away from the origin
    slab_indices = floor(dist_along_normal / slab_thickness);
    unique_slabs = unique(slab_indices(mask >= 1)); % Only consider voxels inside the mask

    % Initialize output struct array from the map input
    slabbed_maps = map_to_dice;
 
    % Split the field map into slabs
    for i = 1:length(unique_slabs)
        %we're going to be unmasking only the voxels that correspond to
        %the slab we're currently processing
        active_slab_index = unique_slabs(i);

        % Create a mask for the current slab
        slab_mask = (slab_indices == active_slab_index) & (mask >= 1);

        % Populate the field map for the current slab
        % just copy over basically everything, except for the updated mask
        slabbed_maps(i) = map_to_dice;
        slabbed_maps(i).mask = slab_mask;
    end

end
