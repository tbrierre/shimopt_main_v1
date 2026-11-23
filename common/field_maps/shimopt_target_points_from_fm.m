function [target_points, field_target_point_values] = shimopt_target_points_from_fm(fm_data, B0_strength)
    %given a formatted field map file, extract target points (in meters) based on the
    %mask and also return a list of the target point values (in Tesla)

    %get the X, Y, and Z coordinates in mm of the field maps
    %these will pop out as a column vector
    points_x = fm_data.x_pos_mm(fm_data.mask >= 1);
    points_y = fm_data.y_pos_mm(fm_data.mask >= 1);
    points_z = fm_data.z_pos_mm(fm_data.mask >= 1);

    %convert these into ordered triples by just 'cat'ing them into a matrix
    target_points = [points_x points_y points_z];
    target_points = target_points ./ 1000; %rescale to meters

    %now grab the field map values at those points too
    field_target_point_values = fm_data.field_map_ppm(fm_data.mask >= 1);

    %scale the target point values from ppm to Tesla given B0 field
    field_target_point_values = field_target_point_values .* B0_strength/1E6; 
end
