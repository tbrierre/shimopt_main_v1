function [dominant_field_modes, subj_wise_demand, plot_sing_vals] = ...
    shimopt_extract_dominant_modes(subj_optimal_coils, design_points_matrices, map_modes)

    %create some helper variables and initialize the outputs 
    num_subjects = length(subj_optimal_coils);
    dominant_field_modes = cell(map_modes, 1);
    subj_wise_demand = cell(num_subjects, 1);
    design_points_field = cell(num_subjects, 1);
    coil_to_field_mx = horzcat(design_points_matrices{:}); %pull all our layers together

    fprintf("Computing fields of subject optimal coils at design points...\n");
    %go through each of our subjects and compute the field at our points
    for subject_no = 1:num_subjects
        fprintf("\t- for subject %d of %d...", subject_no, num_subjects);
        %field at the target points is simply a matrix multiply
        design_points_field{subject_no} = coil_to_field_mx * subj_optimal_coils{subject_no};  
        fprintf("done\n");
    end    

    %now collect the field at our target points into a big matrix
    design_points_fields = horzcat(design_points_field{:});

    %compute the dominant modes of the field maps
    fprintf("Computing dominant modes for field maps...");
    plot_sing_vals = svds(design_points_fields, ceil(num_subjects/2), "largest");
    [field_dominant, sing_vals, v_matrix, conv_flag] = svds(design_points_fields, map_modes, "largest");
    if(conv_flag), error("SVD COMPUTATION FAILED"); end %TODO gracefully handle--revert to standard `svd`        
    
    %the dominant field modes will just be the left singular vectors
    %extract these modes and put them in cells as column vectors
    %we'll also rescale these by multiplying by the largest singular value.
    rescale_coeff = max(sing_vals(:));
    for mode_no = 1:size(field_dominant, 2)
        dominant_field_modes{mode_no} = field_dominant(:, mode_no) * rescale_coeff;
    end

    %and the per-subject demand for these modes are the right singular
    %vectors multiplied by the singular values; each row of the singular
    %values correspond to a subject
    %for later numerical stability, we'll normalize the singular values,
    %i.e. rescale them such that the largest singular value is `1`
    demand_mx = v_matrix * sing_vals ./ rescale_coeff;

    %and for more convenience, we'll slice the demand matrix into cells;
    %each cell will correspond to the subject-wise demands of the dominant
    %modes
    for subj_no = 1:size(demand_mx, 1)
        subj_wise_demand{subj_no} = demand_mx(subj_no, :);
    end

    fprintf("done.\n") 
end
