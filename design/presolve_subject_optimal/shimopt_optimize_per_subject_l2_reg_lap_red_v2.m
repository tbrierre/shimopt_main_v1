function subj_optimal_coils = shimopt_optimize_per_subject_l2_reg_lap_red_v2(optimization_data, mesh, jmax)
%create this helper variable and initialize our output variable
num_subjects = length(optimization_data.per_subj_targets);
subj_optimal_coils = cell(num_subjects, 1);

for subject_no = 1:num_subjects
    fprintf("Designing coil for subject %d of %d...\n", subject_no, num_subjects);
    %simply design the optimal coil for the provided subject
    subj_optimal_coils{subject_no} = compute_sf_vals(optimization_data, subject_no, mesh, jmax);

    fprintf("...done\n");
end

end

%% STREAM FUNCTION COMPUTATION ONE MAP, ALL LAYERS
function sf_vals_tot = compute_sf_vals(optimization_data, subject_no, mesh, jmax)

%pull out linear constraints (Force, Torque, Mutual indutance)
fprintf("\tExtracting Constraints...");
ineq_A = optimization_data.all_Aineq;

if isempty(optimization_data.all_Aeq) || ~isfield(optimization_data, 'all_Aeq')
    eq_A = [];eq_b = [];
else
    eq_A   = optimization_data.all_Aeq;
    eq_b   = zeros(size(eq_A, 1), 1);
end

%need to reformat `ineq_A` to be compatible with `fmincon` -- `ineq_A`
%is expressed as -1 <= ineq_A <= 1; need to express in the form of
% `Ax <= b`. Accomplish this by stacking the inequality vector
ineq_A = vertcat(ineq_A, -ineq_A);
ineq_b = ones(size(ineq_A, 1), 1); %column vector of ones
fprintf("done.\n");

% +/- Inf for all nodes except boundary
lb = optimization_data.all_lb;
ub = optimization_data.all_ub;

%extract the C-matrix and d-vector
fprintf("\tSlicing Objective...");
C = horzcat(optimization_data.per_subj_matrices{subject_no, :});
d = optimization_data.per_subj_targets{subject_no};
fprintf("done.\n");

%normalize by ||d||_2
fprintf("\tNormalizing...");
scale_factor = vecnorm(d);
if(scale_factor ~= 0)
    d = d/scale_factor;
    C = C/scale_factor;
end
fprintf("done.\n");

%extract the Laplacian matrix
fprintf("\tGet Laplacian...");
Lap = optimization_data.Lap;
Lap = full(Lap ./ normest(Lap));
fprintf("done.\n");

% Reduce problem by removing nodes on the boundary
[non_zero_vect,ineq_A_red, eq_A_red, C_red, Lap_red] = remove_zero_nodes(lb, ineq_A, eq_A, C, Lap);

% Set objective function input
input_fun.jmax          = optimization_data.jmax_scale*jmax;   % coil_design.jmax_scale
input_fun.mesh          = mesh;
input_fun.lambda_lap    = optimization_data.lambda_lap;           % coil_design.lambda_lap
input_fun.non_zero_vect = non_zero_vect;

% Set fmincon options

% for nicu 
fmincon_options = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'SpecifyObjectiveGradient',true, ...
    'HessianApproximation',{'lbfgs',15}, ...   % NOT the default 'bfgs'
    'SubproblemAlgorithm','cg', ...
    'OptimalityTolerance',1e-8,...
    'MaxIterations',1e10,...
    'MaxFunctionEvaluations',1e4,...
    'Display','iter');

p_val  = [2 4 8 16];
x_init = zeros(size(C_red,2),1);

sf_plot       = zeros(size(C,2),length(p_val));
fval_plot     = zeros(size(p_val));
opt_time_plot = zeros(size(p_val));

 for p = 1:length(p_val)
    opt_function = @(x) objective_l2_reg_v2_lap_red(x, C_red, d, Lap_red, p_val(p), input_fun);
    
    t_start = datetime('now');
    [sf_vals, fval, exit_flag] = fmincon(...
        opt_function, x_init,...          % fun, x0
        ineq_A_red, ineq_b, ...           % Aineq, bineq
        eq_A_red, eq_b, ...                       % Aeq, beq
        [], [], ...                       % lb, ub
        [], ...                           % nonlcon
        fmincon_options);                 % options
    opt_time         = datetime('now') - t_start;
    opt_time_plot(p) = round(seconds(opt_time));

    x_init = sf_vals;

    % debug plots
    sf_vals_tot = zeros(size(non_zero_vect));
    sf_vals_tot(non_zero_vect) = sf_vals;

    sf_plot(:,p) = sf_vals_tot;
    fval_plot(p) = fval;

 end

 %error out if we couldn't find a solution to the optimization
 if(exit_flag <= 0)
     warning(  "SF COMPUTATION FOR MAP %d, FAILED WITH EXIT FLAG %d", ...
         subject_no, exit_flag);
 end

end

function [nonzero_vect, ineq_A_red, eq_A_red, C_red, Lap_red] = remove_zero_nodes(bounds_vect, ineq_A, eq_A, C, Lap)
%find the locations where the stream function values are non-zero--only
%optimize these values
nonzero_vect = (bounds_vect ~= 0);

%only keep the nonzero terms of the inequality matrix and C matrices
if isempty(ineq_A)
    ineq_A_red = [];
else
    ineq_A_red = ineq_A(:, nonzero_vect);
end

if isempty(eq_A)
    eq_A_red = [];
else
    eq_A_red = eq_A(:, nonzero_vect);
end

if isempty(C)
    C_red = [];
else
    C_red = C(:, nonzero_vect);
end

if isempty(Lap)
    Lap_red = [];
else
    Lap_red = Lap(nonzero_vect, nonzero_vect);
end

end

