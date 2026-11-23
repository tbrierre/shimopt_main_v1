function [joint_opt_matrices, joint_opt_targets, solvector] = ...
                        shimopt_make_joint_matrices(per_subj_matrices, per_subj_targets, solvector)
    %prepares submatrices and the target vector for the joint optimization
    fprintf("Preparing joint-optimizatioin submatrices...\n");
   
    %preparing the target vector is relatively straightforward; just
    %vertically concatenate all of them; norm of this vector will be
    %sqrt(num_subjects) * per_vector_norm; 
    %let's divide this matrix by sqrt(num_subjects) to keep the norm the
    %same (will do this in the loop below)
    num_subjects = size(per_subj_matrices, 1);
    num_layers   = size(per_subj_matrices, 2);

    %seems a little dumb, but it's a safe way to achieve what we want
    joint_opt_targets  = zeros(size(vertcat(per_subj_targets{:})));
    joint_opt_matrices = cell(num_subjects * num_layers, 1); %will contain no padding-speeds up objective function computation

    %add some new fields to the solvector - useful for our objective
    %function
    solvector.sub_mx_rows = cell(num_subjects * num_layers, 1);
    solvector.sub_mx_cols = cell(num_subjects * num_layers, 1);

    subject_accum = 0;
    matrix_accum  = 1; %use this to index into our cell of joint optimization matrices
    for subj_no = 1:num_subjects
        fprintf("\t- For subject %d", subj_no);

        %compute which slices of the huge target field vector we need to
        %put our subject-specific target points into 
        subj_tarpts     = per_subj_targets{subj_no};
        numpts          = length(subj_tarpts);
        tarvect_indices = (1:numpts) + subject_accum;
        subject_accum   = subject_accum + numpts; %update this for next iteration

        %fill in our target field vector accordingly
        %dividing by sqrt(num_subjects) to keep overall norm the same
        joint_opt_targets(tarvect_indices) = subj_tarpts ./ sqrt(num_subjects);

        %now make a huge sparse matrix that corresponds to a subject and a
        %layer
        for layer_no = 1:num_layers
            fprintf(".");            
            
            %save the full version of the per-subject matrices
            %no need to padding because of the way we're constructing
            %matrice in the objective function
            %saving them as full to speed up dense matrix reads and writes
            joint_opt_matrices{matrix_accum} = full(per_subj_matrices{subj_no, layer_no} ./ sqrt(num_subjects));

            %we'll also save the `fillrows` and `fillcols` field to the
            %solvector --  helps us with the objective function
            solvector.sub_mx_rows{matrix_accum} = tarvect_indices;
            solvector.sub_mx_cols{matrix_accum} = solvector.layer_indices{layer_no};

            %finally increment our matrix index accumulator
            matrix_accum = matrix_accum + 1;
        end
        fprintf("done\n");
    end 

    %normalize by ||joint_opt_targets||_2
    fprintf("\tNormalizing...");
    scale_factor = vecnorm(joint_opt_targets);
    if(scale_factor ~= 0)
        joint_opt_targets  = joint_opt_targets / scale_factor;
        for ii = 1:numel(joint_opt_matrices)
        joint_opt_matrices{ii} = joint_opt_matrices{ii} / scale_factor;
        end
    end
    fprintf("done.\n");

end