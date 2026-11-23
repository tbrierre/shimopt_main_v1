% sh_global.m  (calc_ultimate_SH.m)
% Theodore Brierre
% 12-9-2025
%
% GLOBAL SPHERICAL HARMONIC SHIMMING of order sh_order_global (unbounded SH
% currents) on the test subjects. Used for the SH ratings (SH2 ... SH8).
% Results: results/<date>_<n>sh_global_test.mat

clc;clear;close all;
addpath(genpath(pwd));   % run from the shimopt_main_v1 folder

fm_dir   = '../HN_database/HN_database_matlab';
save_dir = 'results';
if ~isfolder(save_dir), mkdir(save_dir); end

%load all the field maps in the directory
mask_type  = 'brain';
test_subjects = {'b0db_017','b0db_018','b0db_019','b0db_020','b0db_021','b0db_022', ...
                  'b0db_023','b0db_024','b0db_025','b0db_026','b0db_027'};   % test subjects
field_maps = shimopt_load_field_maps(fm_dir, test_subjects);

b0_strength     = 7.0;
sh_order_global = 2;   % SH order (2 ... 8 for the SH ratings of the paper)
save_name = [num2str(sh_order_global) 'sh_global_test'];

%% run ultimate shimming 

all_std = zeros(1,length(field_maps));

for fm_idx = 1:length(field_maps)
    fm = field_maps{fm_idx};
    % get mask
    has_body_mask = isfield(fm, 'body_mask');
    if isequal(mask_type, 'brain')
        fm.shim_mask = fm.brain_mask & fm.mask;
        fm.mask=fm.shim_mask;%!!!!!!!!!!!!!!!!!!!!!!!USED TO COMPUTE HIGH ORDER SH BASIS !!!!!!!!!!!!!!!!!!!!!!!!!!
        if has_body_mask
            fm.mask = fm.body_mask;
        end
    elseif isequal(mask_type, 'head')
        fm.shim_mask = fm.head_mask & fm.mask;
        if has_body_mask
            fm.mask = fm.body_mask;
        end
    elseif isequal(mask_type, 'spine')
        fm.shim_mask = fm.spine_mask;
        if has_body_mask
            fm.mask = fm.body_mask;
        end
    elseif isequal(mask_type, 'hn')
        fm.shim_mask = fm.head_mask | fm.neck_mask;
        if has_body_mask
            fm.mask = fm.body_mask;
        end
    elseif isequal(mask_type, 'neck')
        fm.shim_mask = fm.neck_mask;
        if has_body_mask
            fm.mask = fm.body_mask;
        end
    else
        fm.shim_mask = fm.mask;
        if has_body_mask
            fm.mask = fm.body_mask;
        end
    end
    % get nSH basis
    fprintf("Get %dSH basis for fm %d...", sh_order_global, fm_idx);
    sh_basis = shimopt_target_points_spherical_harmonics_v2(fm,sh_order_global,'none');
    fprintf(" done\n");

    % get target points and SH limits
    [tarpts, ~] = shimopt_target_points_from_fm(fm, b0_strength);
    sh_limits   = Inf(size(sh_basis, 2), 1);

    [shimmed_fm_sh,~,sh_weights] = shimopt_apply_shims_custom(fm, b0_strength, sh_basis, sh_limits);

    shimmed_fm_sh.mag = [];
    shimmed_fm_sh.field_map_ppm = sparse(shimmed_fm_sh.field_map_ppm(:));
    if isfield(shimmed_fm_sh, 'brain_mask')
        shimmed_fm_sh.shim_mask = shimmed_fm_sh.brain_mask & shimmed_fm_sh.mask;
    end
    
    sigma_sh = shimopt_compute_fm_std(shimmed_fm_sh, b0_strength)
    all_std(fm_idx) = sigma_sh;

    %save the performance of the 2SH ffield map to the struct as well
    test_data(fm_idx).name            = sprintf('Spherical Harmonic Shimming Only (%dSH)', sh_order_global);
    test_data(fm_idx).coil            = [];
    test_data(fm_idx).limits          = sh_limits;
    test_data(fm_idx).shimmed_fm_ppm  = sparse(shimmed_fm_sh.field_map_ppm(:));
    test_data(fm_idx).brain_mask      = uint8(shimmed_fm_sh.brain_mask);
    test_data(fm_idx).coil_sh_weights = sh_weights;
    test_data(fm_idx).st_dev          = sigma_sh;

end

% save
all_test_results = test_data;
save(fullfile(save_dir, [give_date '_' save_name '.mat']), 'all_test_results', '-v7.3');

