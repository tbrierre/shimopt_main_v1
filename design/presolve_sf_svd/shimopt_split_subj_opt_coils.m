function split_subj_opt_coils = shimopt_split_subj_opt_coils(   subj_optimal_coils, ...
                                                                solvector)
    fprintf("Splitting subject optimal coils into channels...");

    %initialize the output
    %first dimension will be subject number, second will be coil number
    num_subjects = length(subj_optimal_coils);
    num_channels = length(solvector.layer_indices);

    %pre-allocate the ouptut
    split_subj_opt_coils = cell(num_subjects, num_channels);

    %simply iterate through the subject optimal coils and split them
    %accordingly
    for subject_no = 1:num_subjects
        %grab the coil solution for the particular subject
        subj_solution = subj_optimal_coils{subject_no};

        for channel_no = 1:num_channels
            %split the subject solution along coil boundaries
            subj_coil_solution = subj_solution(solvector.layer_indices{channel_no});
            split_subj_opt_coils{subject_no, channel_no} = subj_coil_solution;
        end
    end

    fprintf("done\n");

end
