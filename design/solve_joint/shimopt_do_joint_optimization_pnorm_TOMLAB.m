function [joint_solution] = shimopt_do_joint_optimization_pnorm_TOMLAB(optimization_data, mesh, jmax, tomlab_dir)

fprintf("STARTING JOINT OPTIMIZATION...\n");

opt_file_name='SNOPT_summary.txt';

fprintf("\t- Extracting parameters...");
%pull out our solvector, starting vector, and objective function
solvector      = optimization_data.solvector;
x0             = optimization_data.joint_opt_x0;
fprintf("done\n")

%pull out linear constraints (Force / Torque / Mutual inductance)
fprintf("\tExtracting Constraints...");
num_weights = length(x0) - solvector.num_sf;
ineq_A      = [optimization_data.all_Aineq, zeros(size(optimization_data.all_Aineq,1),num_weights)];

%need to reformat `ineq_A` to be compatible with `fmincon` -- `ineq_A`
%is expressed as -1 <= ineq_A <= 1; need to express in the form of
%`Ax <= b`. Accomplish this by stacking the inequality vector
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
input_fun.jmax          = optimization_data.jmax_scale*jmax;   % coil_design.jmax_scale
input_fun.mesh          = mesh;
input_fun.lambda_lap    = optimization_data.lambda_lap;   % coil_design.lambda_lap

fprintf("\t- STARTING SOLVER...\n");
t = tic;
for pnorm_order = [2 4 8 16]

    % profile on
    [f, g] = joint_lsqr_objective_grad_jmax_pfix_lap_v2(x0 , optimization_data.joint_opt_matrices, ...
        optimization_data.joint_opt_targets, Lap, input_fun, pnorm_order, solvector);
    % profile viewer

    % Test accuracy of gradient
    %     disp(ii)
    
    objective_func = @(x) joint_lsqr_objective_grad_jmax_pfix_lap_v2( x, optimization_data.joint_opt_matrices, ...
        optimization_data.joint_opt_targets, Lap, input_fun, pnorm_order, solvector);

    curDir = pwd;
    cd(tomlab_dir);
    startup;
    cd( curDir );

    TL_f = @( x , Prob )tomlab_interface_F( x, Prob , objective_func );
    TL_g = @( x , Prob )tomlab_interface_G( x, Prob , objective_func );

    TL_h = [];  % we don't compute the Hessian
    h_pattern = [];  % no known sparse pattern for the Hessian
    name = 'B0shimming';
    pSepFunc = [];  % only for separable functions
    fLowBnd = [];   % lower bound of the obj function at the optimum
    c = [];   dc = [];
    c_L = [];    c_U = [];
    d2c = [];          % non-linear constraint function 2nd derivative
    ConsPattern = [];  % sparse pattern for the non-linear constraint function

    % RUN SNPOPT WITHOUT LINEAR CONSTRAINTS

    % RUN SNOPT WITH LINEAR CONSTRAINTS
    PROB = conAssign( TL_f , TL_g , TL_h , h_pattern , lb , ub , name, x0 , ...
            pSepFunc, fLowBnd, ...
            ineq_A , -ineq_b , ineq_b , d2c, ConsPattern, c_L, c_U );

    PROB.QP.useQPobj      = 0;   % TOMLAB bug fix (advised by TOMLAB support)
    PROB.PriLevOpt        = 3;
    PROB.SOL.optPar(30)   = 1e9;   % max total number of minor iterations
    PROB.SOL.optPar(35)   = 10000; % max major iterations
    PROB.SOL.optPar(36)   = 500;   % max minor iterations
    PROB.SOL.PrintFile    = '';
    PROB.SOL.SummFile     = opt_file_name;
    PROB.SOL.callback     = '';  % this is a callback function from SNOPT to track the major iteration number

    delete( opt_file_name );
    T1 = datetime;
    % RUN SNPOPT
    RES = tomRun( 'snopt' , PROB , 1 );
    T2 = datetime;
    compTime = seconds(T2-T1);

    x = RES.x_k;
    x0 = x;

    figure;shimopt_plot_stream_function(input_fun.mesh.triangulation,x(1:optimization_data.solvector.num_sf),[]);
    
    [~, base_name] = fileparts(opt_file_name);
    plot_conv(base_name, 1);

    sf  = x(1:solvector.num_sf);
    lam = x(solvector.num_sf+1:end);

    objective_func(x)

end

joint_solution = x;

elapsed = toc(t);
h   = floor(elapsed / 3600);
min = floor(elapsed / 60);
min1 = floor(mod(elapsed, 3600) / 60);
s   = mod(elapsed, 60);
fprintf('Total sim time = %0.1fs = %0.1fmin = %dh %dmin\n', elapsed, min, h, min1);

end

function [nonzero_vect, x0_red, ineq_A_red, eq_A_red] = remove_zero_nodes(bounds_vect, x0, ineq_A, eq_A)
%find the locations where the stream function values are non-zero--only
%optimize these values
nonzero_vect = (bounds_vect ~= 0);

%only keep the nonzero terms of the inequality matrix and C matrices
if isempty(x0)
    x0_red = [];
else
    x0_red = x0(nonzero_vect);
end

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

end
