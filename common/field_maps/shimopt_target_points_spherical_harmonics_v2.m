function [sh_target_point_matrix, sh_norms] = shimopt_target_points_spherical_harmonics_v2(fm_data, sh_order,norm_mode)
%SHIMOPT_TARGET_POINTS_SPHERICAL_HARMONICS_V2 computes a spherical harmonic
%basis of the specified order for target field points. It uses the same
%mask threshold as the target_field_points_from_fm function. This ensures a
%matrix with the same number of rows as target points.
%
% 'fm_data'  is a field map structure with the ".pfm" format
% 'sh_order' is the highest order spherical harmonic to compute
%
% 'sh_target_point_matrix' is an n x m matrix whose rows correspond to the
% shimming target points, and whose columns to the field contribution from
% that particular order of spherical harmonic. Columns are unit 2-norm.
% 'sh_norms' holds the norm each column was divided by.
%
% Column for (n,m) sits at index n^2 + n + m + 1, i.e. n outer with
% m = -n:n, matching the original implementation's ordering.

% if isfield(fm_data,'shim_mask')
%     mask = fm_data.shim_mask > 0;
% else
    mask = fm_data.mask > 0;

[sh_target_point_matrix, sh_norms] = generate_spherical_harmonics_recursive( ...
    sh_order, ...
    fm_data.x_pos_mm(mask)/1000, ...
    fm_data.y_pos_mm(mask)/1000, ...
    fm_data.z_pos_mm(mask)/1000,...
    norm_mode);

end