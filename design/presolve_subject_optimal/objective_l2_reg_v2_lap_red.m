function [f, grad] = objective_l2_reg_v2_lap_red(x, C, d, Lap, p, input)
% we build f = ||C*x - d||^2  + mean[ ( || J ||_2 / J_max)^2p ]
% we regularize the problem with L2 norm constrain on current density (instead of Tikhonov)

% build first term
r     = (C*x - d);
f1    = r' * r;  %mean(r.^2);  % norm(C*x - d,2)^2

% build regularization (2nd) term
jmax = input.jmax;
mesh = input.mesh;
F    = input.mesh.F;
non_zero_vect = input.non_zero_vect; % Zero nodes are missing in x, 
                                     % we need to add them manually      
% Create the full 'x' vector with 'zero' nodes
x_tot = zeros(size(non_zero_vect));
x_tot(non_zero_vect == 1) = x;
% Extract all node indices at once and take their value (x)
x_tri = x_tot(mesh.triangulation.ConnectivityList); % (num_triangles, 3)
% Build current density vector per triangle and take the norm
j_vec  = F(:,:,1).*x_tri(:,1) + F(:,:,2).*x_tri(:,2) + F(:,:,3).*x_tri(:,3);
j_norm = vecnorm(j_vec,2,2);

c  = j_norm / jmax;
f2 = mean(c.^(2*p));

% Laplacian term for smoothing
lambda_lap = input.lambda_lap;
Lx = Lap * x;
f3 = lambda_lap * (Lx' * Lx);

% FINAL OBJECTIVE
f = f1 + f2 + f3;

if nargout > 1 % gradients are size (numel(x), 1)

    num_nodes        = numel(x);
    num_triangles    = size(mesh.triangulation.ConnectivityList,1);
    ConnectivityList = mesh.triangulation.ConnectivityList;

    % gradient f1
    grad1 = 2*C'*r; % r = (C*x - d)

    % gradient f2
    grad2 = zeros(num_nodes,1);
    % weights per triangle: r^(2p-2) where r = ||j||
    w = (j_norm.^(2*p - 2));                 % (T,1)

    % dot products j · f_k per triangle (k=1..3)
    dot1 = sum(j_vec .* F(:,:,1), 2);        % (T,1)
    dot2 = sum(j_vec .* F(:,:,2), 2);        % (T,1)
    dot3 = sum(j_vec .* F(:,:,3), 2);        % (T,1)

    % constant factor: mean + (1/jmax)^(2p)
    A = (2*p) / (num_triangles * (jmax^(2*p))); 

    % local corner contributions (T,1)
    g1 = A * (w .* dot1);
    g2 = A * (w .* dot2);
    g3 = A * (w .* dot3);

    % assemble to global nodes (N,1)

    % Build mapping: full node index -> reduced index (0 if node is fixed/removed)
    full_to_reduced = zeros(size(non_zero_vect));
    full_to_reduced(non_zero_vect == 1) = 1:numel(x);

    % Remap connectivity list (still num_triangles x 3, but now values are reduced indices or 0)
    ConnectivityList_reduced = full_to_reduced(ConnectivityList);

    mask1 = ConnectivityList_reduced(:,1) > 0;
    mask2 = ConnectivityList_reduced(:,2) > 0;
    mask3 = ConnectivityList_reduced(:,3) > 0;

    grad2 = grad2 + accumarray(ConnectivityList_reduced(mask1,1), g1(mask1), [num_nodes 1], @sum, 0);
    grad2 = grad2 + accumarray(ConnectivityList_reduced(mask2,2), g2(mask2), [num_nodes 1], @sum, 0);
    grad2 = grad2 + accumarray(ConnectivityList_reduced(mask3,3), g3(mask3), [num_nodes 1], @sum, 0);

    % Laplacian gradient
    grad3 = 2 * lambda_lap * Lap' * Lx;

    grad = grad1 + grad2 + grad3;

%% test grad1 by calculating finite element
% 
% 
% 
% 
% % compare all components
% 

%% test grad2 by calculating finite element
% 
% 
%     x_eps2_tot(non_zero_vect == 1) = x_eps2;
%     % Build current density vector per triangle and take the norm
% 
% 
% % compare all components
% 

%% test grad3 by calculating finite element
% 
% 
%     % Build current density vector per triangle and take the norm
% 
% 
% % compare all components
% 

end