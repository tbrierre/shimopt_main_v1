function channel_field_dominant_modes = shimopt_extract_dominant_modes_sf_svd(split_subj_opt_coils, ...
                                                                              design_points_matrices,...
                                                                              target_points, mesh)
    
    fprintf("Extracting dominant field modes of subject-optimal coils... \n")
    
    %start by preparing some variables
    nsubj = size(split_subj_opt_coils, 1);
    num_channels = size(split_subj_opt_coils, 2);
    channel_field_dominant_modes = cell(num_channels, 1);

    for channel_no = 1:num_channels
        fprintf("\t...for channel %d...", channel_no);

        %grab the stream function values for all subject-optimal coils
        %from the particular channel; horizontally concatenate these to
        %form a matrix of coils
        subj_opt_coil_channel    = split_subj_opt_coils(:, channel_no);
        subj_opt_coil_channel_mx = horzcat(subj_opt_coil_channel{:});

        %grab the target field matrix that converts the stream function
        %values into a field at the specified design points
        channel_design_field_mx = design_points_matrices{channel_no};

        %the magnetic fields created by this layer across all subjects
        %is given by the matrix-matrix product
        design_points_fields = channel_design_field_mx * subj_opt_coil_channel_mx;

        %extract the dominant magnetic field mode from this matrix
        [field_dominant, sing_val, per_subj_demand, conv_flag] = svds(design_points_fields, 1, "largest");
        if(conv_flag), error("SVD COMPUTATION FAILED"); end %TODO gracefully handle--revert to standard `svd`        
        
        %multiply the dominant field mode by singular value and the largest
        %value in the right singular vector (subject with the largest
        %demand) to get the dominant field mode
        field_dominant = field_dominant * sing_val * max(abs(per_subj_demand(:)));
        channel_field_dominant_modes{channel_no} = field_dominant;

        fprintf("done\n");
    end
end