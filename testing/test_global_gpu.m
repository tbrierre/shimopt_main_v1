% test_global_gpu.m
% GPU (PyTorch)-backed version of test_global.m -- test_global.m
% itself is left untouched; this is a separate script.
%
% The only thing this changes vs. test_global.m is how the coil's
% per-channel field basis is computed: instead of
% shimopt_target_points_wire_paths.m (a per-channel, per-wire-segment
% MATLAB loop -- this is what makes the code "very long" for coils with a
% lot of channels, e.g. 1-1-32), it calls
% shimopt_target_points_wire_paths_py.m, which batches ALL channels'
% wire segments into one GPU computation (see python_gpu/README.md).
% Everything else (field map loading, masks, spherical-harmonic basis,
% the lsqlin shim solve, std computation, saving) is identical to
% test_global.m.
%
% See python_gpu/README.md for how this was validated against
% test_global.m's own output (matching to numerical noise) and the
% real-world timing measured on this repo's own test data.

clc;clear;close all;
addpath(genpath(pwd));   % run from the shimopt_main_v1 folder

fm_dir   = '../HN_database/HN_database_matlab';
python_exe = 'python3';   % python with PyTorch (python_gpu/)
save_dir = 'results';
if ~isfolder(save_dir), mkdir(save_dir); end

%load all the field maps in the directory
mask_type = 'brain';
test_subjects = {'b0db_017','b0db_018','b0db_019','b0db_020','b0db_021','b0db_022', ...
                  'b0db_023','b0db_024','b0db_025','b0db_026','b0db_027'};   % test subjects
field_maps = shimopt_load_field_maps(fm_dir, test_subjects);

%% EXAMPLE FUNCTION CALL

b0_strength        = 7.0;
shim_order_global  = 2;%this will do 0, 1st, 2nd order spherical harmonic shimming

%coils to test (single-turn wire patterns in data/wire_patterns) and their
%current limit per channel in A.turn:
%   SF coils (paper)    : 30 A.t = 5 turns x 6 A   ('_nopt' files = modal SF, without the joint solve)
%   MCAs (paper)        : 60 A.t = 20 turns x 3 A
test_coils = {}; all_total_currents = [];
sf_dir  = 'data/wire_patterns/sf_coils';
mca_dir = 'data/wire_patterns';
test_coils{end+1} = load_coil(fullfile(sf_dir, 'global_berkeley_1_J6000Apm_30A_lpm_wp.mat'),          '1_J6000Apm_30A_wp');      all_total_currents(end+1) = 30;
test_coils{end+1} = load_coil(fullfile(sf_dir, 'global_berkeley_1-1-1-1_J6000Apm_30A_lpm_wp.mat'),    '1-1-1-1_J6000Apm_30A_wp'); all_total_currents(end+1) = 30;
test_coils{end+1} = load_coil(fullfile(sf_dir, 'global_berkeley_1-1-8_J6000Apm_30A_sf_svd_wp.mat'),   '1-1-8_J6000Apm_30A_wp');   all_total_currents(end+1) = 30;
test_coils{end+1} = load_coil(fullfile(sf_dir, 'global_berkeley_1-1-16_J6000Apm_30A_sf_svd_wp.mat'),  '1-1-16_J6000Apm_30A_wp');  all_total_currents(end+1) = 30;
% test_coils{end+1} = load_coil(fullfile(mca_dir, 'mca_conventional', 'berkeley_gen_32ch_4row_z10cm_r4.7cm_wp.mat'),               'L32_60At');    all_total_currents(end+1) = 60;
% test_coils{end+1} = load_coil(fullfile(mca_dir, 'mca_optimized', 'berkeley_jopt_fmincon_32ch_4row_R17.4cm_z10cm_I60At_wp.mat'), 'Lopt32_60At'); all_total_currents(end+1) = 60;

% go over different coils
for coil_idx = 1:length(test_coils)
    coil_data = test_coils{coil_idx};
    total_currents = all_total_currents(coil_idx);
    all_test_results = compare_all_coils_py(coil_idx, field_maps, mask_type, coil_data, shim_order_global, b0_strength, total_currents, python_exe);

    all_test_results{1}(1).coil = coil_data.coil; % save the coil structure
    % '_py' suffix so this never clobbers test_global.m's output
    save(fullfile(save_dir, [give_date('month') '_' coil_data.name '_global_py.mat']), 'all_test_results', '-v7.3');
end

% -----------------------------------------------------------------------------------------------------------------
%% --- FUNCTIONS
% -----------------------------------------------------------------------------------------------------------------

function all_test_data = compare_all_coils_py(coil_idx, field_maps, mask_type, coil_data, sh_order_global, b0_strength, total_currents, python_exe)

%initialize the output structure
all_test_data = cell(length(field_maps), 1);

%go over all field maps and save the performance data for each coil
for fm_idx = 1:length(field_maps)
    fm = field_maps{fm_idx};
    % get mask
    if isequal(mask_type, 'brain')
        fm.shim_mask = fm.brain_mask & fm.mask;
    elseif isequal(mask_type, 'spine')
        fm.shim_mask = fm.spine_mask & fm.mask;
    elseif isequal(mask_type, 'neck')
        fm.shim_mask = fm.neck_mask & fm.mask;
    else
        fm.shim_mask = fm.mask;
    end
    if isfield(fm,'body_mask')
        fm.mask = fm.body_mask;
    end
    % get 2SH basis
    fprintf("Coil %d : Get %dSH basis for fm %d...", coil_idx, sh_order_global, fm_idx);
    sh_basis = shimopt_target_points_spherical_harmonics(fm, sh_order_global);
    fprintf(" done\n");
    % get target points
    [tarpts, ~] = shimopt_target_points_from_fm(fm, b0_strength);
    % get coil_basis -- GPU-batched replacement for shimopt_target_points_wire_paths
    [~, ~, coil_basis] = shimopt_target_points_wire_paths_py(tarpts, coil_data.coil, 3, 'PythonExecutable', python_exe);

    all_test_data{fm_idx} = compare_coils(fm, coil_data, sh_basis, coil_basis, total_currents, sh_order_global, b0_strength);
end

end

%% Quick function that loads coils and supplies limits
function coil_info = load_coil(dir, name)
%save the provided name of the coil into the structure
coil_info.name = name;

%now load the wire pattern (variable `endgame_pattern` of the file)
load_data = load(dir, 'endgame_pattern');
coil_info.coil = load_data.endgame_pattern;

end

