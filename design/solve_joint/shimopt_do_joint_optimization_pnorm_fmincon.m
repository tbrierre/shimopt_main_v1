function [joint_solution] = shimopt_do_joint_optimization_pnorm_fmincon(optimization_data, mesh, jmax)
%SHIMOPT_DO_JOINT_OPTIMIZATION_FMINCON  Joint stream-function / layer-weight
%optimization using fmincon instead of TOMLAB/SNOPT.
%
%Same problem and continuation scheme as the TOMLAB version (used when
%TOMLAB/SNOPT is not available, see shimopt_do_joint.m): the p-norm
%current-density barrier is tightened over the sequence p = 2, 4, 8, 16,
%each stage warm started from the previous solution.

fprintf("STARTING JOINT OPTIMIZATION (fmincon)...\n");

fprintf("\t- Extracting parameters...");
solvector = optimization_data.solvector;
x0        = optimization_data.joint_opt_x0;
fprintf("done\n")

%pull out linear constraints (Force / Torque / Mutual inductance)
fprintf("\tExtracting Constraints...");
num_weights = length(x0) - solvector.num_sf;
ineq_A      = [optimization_data.all_Aineq, zeros(size(optimization_data.all_Aineq,1),num_weights)];

%need to reformat `ineq_A` to be compatible with `fmincon` -- `ineq_A`
%is expressed as -1 <= ineq_A <= 1; need to express in the form of
%`Ax <= b`. Accomplish this by stacking the inequality vector
ineq_A = vertcat(ineq_A, -ineq_A);
ineq_b = ones(size(ineq_A, 1), 1); %column vector of ones
fprintf("done.\n");

fprintf("\t- Building bounds constraints...");
%generate the bounds for the solution vector; use the previously
%computed stream function bounds; bound weights to +/-1
ub = [optimization_data.all_ub; ones(num_weights, 1)];
lb = [optimization_data.all_lb; -ones(num_weights, 1)];
fprintf("done\n");

%extract the Laplacian matrix
fprintf("\tGet Laplacian...");
Lap = optimization_data.Lap;
Lap = full(Lap ./ normest(Lap));
fprintf("done.\n");

% input for Jmax p-norm constraint
input_fun.jmax       = optimization_data.jmax_scale*jmax;   % coil_design.jmax_scale
input_fun.mesh       = mesh;
input_fun.lambda_lap = optimization_data.lambda_lap;   % coil_design.lambda_lap

%fmincon options: interior point with a limited-memory BFGS Hessian (scales to
%the many-channel coils, e.g. '1-1-16'); SNOPT is an SQP method, so results
%can differ slightly from the TOMLAB/SNOPT version
fmincon_options = optimoptions('fmincon', ...
    'Display',                  'iter', ...
    'Algorithm',                'interior-point', ...
    'HessianApproximation',     {'lbfgs', 30}, ...
    'SpecifyObjectiveGradient',  true, ...
    'OptimalityTolerance',       1e-8, ...
    'StepTolerance',             1e-12, ...
    'ConstraintTolerance',       1e-8, ...
    'MaxFunctionEvaluations',    2e4, ...
    'MaxIterations',             5000);

fprintf("\t- STARTING SOLVER...\n");
t = tic;

for pnorm_order = [2 4 8 16]

    fprintf("\t  p-norm order = %d\n", pnorm_order);

    objective_func = @(x) joint_lsqr_objective_grad_jmax_pfix_lap_v2( x, ...
        optimization_data.joint_opt_matrices, ...
        optimization_data.joint_opt_targets, ...
        Lap, input_fun, pnorm_order, solvector);

    T1 = datetime;
    [x, fval, exit_flag, output] = fmincon( ...
        objective_func, x0, ...       % fun, x0
        ineq_A, ineq_b, ...           % Aineq, bineq: force / torque constraints (as in the SNOPT version)
        [], [], ...                   % Aeq, beq
        lb, ub, ...                   % lb, ub
        [], ...                       % nonlcon
        fmincon_options);             % options
    T2 = datetime;
    compTime = seconds(T2-T1);

    fprintf("\t  p = %d: fval = %.6e, exit flag = %d, %.1f s\n", ...
            pnorm_order, fval, exit_flag, compTime);

    %warm start the next continuation stage from this solution
    x0 = x;

    figure;
    shimopt_plot_stream_function(input_fun.mesh.triangulation, ...
                                 x(1:solvector.num_sf), []);
    title(sprintf('p = %d, obj = %s', pnorm_order, num2str(fval)));

    sf  = x(1:solvector.num_sf);
    lam = x(solvector.num_sf+1:end);

end

joint_solution = x;

elapsed = toc(t);
h    = floor(elapsed / 3600);
min  = floor(elapsed / 60);
min1 = floor(mod(elapsed, 3600) / 60);
s    = mod(elapsed, 60);
fprintf('Total sim time = %0.1fs = %0.1fmin = %dh %dmin\n', elapsed, min, h, min1);

end