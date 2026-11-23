function sh_target_point_matrix = shimopt_target_points_spherical_harmonics(fm_data, sh_order)
%SHIMOPT_TARGET_POINTS_SPHERICAL_HARMONICS computes a spherical harmonic
%basis of the specified order for target field points. It uses the same
%mask threshold as the target_field_points_from_fm function. This ensures a
%matrix with the same number of rows as target points.
%
% 'fm_data' is a field map structure with the ".pfm" format
% 'sh_order' corresponds to the highest order spherical harmonics we'd like
% to compute
%
% 'sh_target_point_matrix' is an nxm matrix whose rows correspond to the
% shimming target points, and whose columns correspond to a field
% contribution from that particular order of spherical harmonic
%
% ### DISREGARD NOTE BELOW - will uncomment that line if necessary ###
% NOTE --> spherical harmonics are computed using meter distances of the
% field maps, and scaled to the order of 1E-10. This scaling ensures better
% numerical percision for the optimization

%CALCULATE AND APPLY UP TO nTH ORDER SPHERICAL HARMOINCS
if sh_order > 8

    harmonics = generate_spherical_harmonics_to_nth_order_par(  0:sh_order, ...
        fm_data.x_pos_mm/1000, ...
        fm_data.y_pos_mm/1000, ...
        fm_data.z_pos_mm/1000 ...
        );

    %harmonics correspond to the z-value of the magnetic field at the
    %corresonding points. The 4th index corresponds to the order of the
    %spherical harmonic

    %now that we have our field at the specified coordinates, compute our
    %output matrix
    mask = fm_data.mask;
    parfor harmonic_order = 1:size(harmonics, 4)
        %grab the field value at the particular target points of the given
        %harmonic order
        sh_at_target_points = harmonics(:, :, :, harmonic_order);

        %grab only the coordinates where we have anatomy
        sh_target_point_matrix(:, harmonic_order) = sh_at_target_points(mask > 0);
    end

else

    harmonics = generate_spherical_harmonics_to_nth_order(  0:sh_order, ...
        fm_data.x_pos_mm/1000, ...
        fm_data.y_pos_mm/1000, ...
        fm_data.z_pos_mm/1000 ...
        );

    %harmonics correspond to the z-value of the magnetic field at the
    %corresonding points. The 4th index corresponds to the order of the
    %spherical harmonic

    %now that we have our field at the specified coordinates, compute our
    %output matrix
    mask = fm_data.mask;
    for harmonic_order = 1:size(harmonics, 4)
        %grab the field value at the particular target points of the given
        %harmonic order
        sh_at_target_points = harmonics(:, :, :, harmonic_order);

        %grab only the coordinates where we have anatomy
        sh_target_point_matrix(:, harmonic_order) = sh_at_target_points(mask > 0);
    end

end

%scale the target point matrix to the order of mu_0 over 4pi
end

