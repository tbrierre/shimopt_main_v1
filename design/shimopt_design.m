% shimopt_design.m
% Theodore Brierre
% 12-2-2025
%
% Stream-function (SF) coil design: set the paths and parameters below and run.
% The wire pattern is saved in results/.

clc;clear;close all;

%% PATHS
code_dir     = pwd;
database_dir = 'my_path_to_HN_database/HN_database_matlab';
python_exe   = 'python3';   % python with PyTorch (GPU code)
tomlab_dir   = '';          % TOMLAB folder for SNOPT ('' = fmincon)
cd(code_dir); addpath(genpath(code_dir));

%% PARAMETERS

% former: a folder with one STL mesh per channel (e.g. data/meshes/1, or your own meshes)
global_design.mesh_directory        = fullfile(code_dir, 'data', 'meshes', '1');
global_design.mesh_units            = 'mm';
global_design.mesh_is_symetric      = 1;          % one value per mesh: 1 = full cylinder designed symmetric, 0 = otherwise
global_design.presolve_strategy     = 'lpm';      % 'lpm' (full layers) or 'sf_svd' (layers + sectors)
global_design.solve_strategy        = 'joint';    % 'joint' or 'none' (modal SF only)

% field maps
global_design.map_directory         = database_dir;
global_design.map_subjects          = {'b0db_006','b0db_007','b0db_008','b0db_009','b0db_010','b0db_011', ...
                                       'b0db_012','b0db_013','b0db_014','b0db_015','b0db_016'};   % design subjects
global_design.fm_mask_type          = {'brain'};
global_design.sh_order_global       = 2;          % scanner shims: SH2

% wire and constraints
global_design.conductor_current_a   = 30;         % (A) 5 turns x 6 A
global_design.conductor_width_m     = 1e-3;       % (m) wire diameter
global_design.conductor_spacing_m   = 4e-3;       % (m) dmin = 5 mm --> Jmax = 6000 A/m
global_design.max_force_n           = [100 100 100];
global_design.max_torque_nm         = [10 10 10];

% optimization
global_design.lambda_lap            = 1e-4;       % Laplacian regularization
global_design.jmax_scale            = 1.05;       % current density barrier at 1.05*Jmax
global_design.num_map_points_sh     = 4000;       % target points per map (subject-optimal SFs)
global_design.num_map_points_design = 4000;       % target points in total (modal SFs)

% software
global_design.use_gpu               = true;       % subject-optimal SFs on the GPU (python_gpu/) or the CPU
global_design.python                = python_exe;
global_design.tomlab_dir            = tomlab_dir;

%% RUN
global_coils = PREP_OPTIMIZER(global_design);   % field maps and mesh preparation
shimopt = global_coils;
global_coils = RUN_OPTIMIZER(global_coils);     % SF design, wire extraction, save
endgame_pattern = global_coils.wire_pattern; center_of_mass = global_coils.coil_design.coil_center_of_mass;

% -------------------------------------------------------------------------
%% FUNCTIONS
% -------------------------------------------------------------------------

function shimopt = PREP_OPTIMIZER(input_parameters)
%% DEFAULT PARAMETERS (overwritten by the parameters set at the top of the script)

% scanner and coil
coil_design.b0_field_strength_t         = 7;            % (T)
coil_design.coil_center_of_mass         = [0 0 0];      % (m) center for the torque
coil_design.conductor_current_a         = 3;            % (A)
coil_design.conductor_width_m           = 1e-3;         % (m)
coil_design.conductor_spacing_m         = 14e-3;        % (m)
coil_design.conductor_thickness_m       = 70e-6;        % (m) not used
coil_design.conductor_resistivity_ohm_m = 1.724e-8;     % (Ohm.m) copper, not used

% constraints
coil_design.max_force_n             = [300 300 300];    % (N)
coil_design.max_torque_nm           = [0.03 0.03 0.03]; % (N.m)
coil_design.max_inductance_h        = 100e-6;           % (H) not used
coil_design.max_mutual_inductance_h = [];               % (H) [] = no constraint
coil_design.max_amp_two_nodes       = 0.5;

% meshes and field maps
coil_design.mesh_directory        = "";
coil_design.mesh_units            = 'mm';
coil_design.map_directory         = "";
coil_design.num_map_points_sh     = 1500;               % target points per map (subject-optimal SFs)
coil_design.num_map_points_design = 8000;               % target points in total (modal SFs)
coil_design.step_map_points       = 10;
coil_design.fm_mask_type          = '';

% scanner shims (global), optional extra shim coils (wire patterns)
coil_design.sh_order_global             = 2;
coil_design.user_global_shimming_sys    = {};
coil_design.user_global_shimming_limits = {};

% dynamic shimming (off): slab normal vectors, slab thickness = vector norm (m)
coil_design.dynamic_shim_vectors         = {};
coil_design.user_dynamic_shimming_sys    = {};
coil_design.user_dynamic_shimming_limits = {};
coil_design.sh_order_dynamic             = 0;

% solver
coil_design.former_modes_presolve = 100;  % SVD modes kept for the presolve
coil_design.former_modes_solve    = 200;  % SVD modes kept for the joint solve
coil_design.presolve_strategy     = 'seq_svd';  % 'lpm' (layer per mode), 'sf_svd' (dominant SF of each channel) or 'seq_svd'
coil_design.solve_strategy        = 'none';     % 'joint' or 'none'
coil_design.use_gpu               = true;       % subject-optimal SFs on the GPU (python_gpu/)
coil_design.python                = 'python3';
coil_design.gpu_options           = {};
coil_design.tomlab_dir            = '';
coil_design.save_full_design      = false;      % true = also save the whole design (several GB)

% parameters set at the top of the script
if(~exist('input_parameters','var')), input_parameters = []; end
if(isa(input_parameters, 'struct'))
    input_fields = fieldnames(input_parameters);
    for fmi = 1:length(input_fields)
        coil_design.(input_fields{fmi}) = input_parameters.(input_fields{fmi});
    end
end

% derived parameters
coil_design.conductor_gap_m     = coil_design.conductor_width_m + coil_design.conductor_spacing_m;
coil_design.max_current_density = coil_design.conductor_current_a / coil_design.conductor_gap_m;
[~, name_coil] = fileparts(coil_design.mesh_directory);
coil_design.name_coil = name_coil;

shimopt.coil_design = coil_design;

%additionally start timing the program execution
shimopt.script_performance.start_time = datetime('now');

clear coil_design; %declutter workspace

%% GENERATE THE MESH AND ITS METADATA
%now we can get along to loading our former meshes
%this will be a standard triangulation-style data representation
t_start = datetime('now');

meshes = shimopt_load_meshes(shimopt.coil_design.mesh_directory);
k = 1;
for mesh_index = 1:length(meshes)
    fprintf("Processing Mesh %d of %d...\n", mesh_index, length(meshes));

    %extract the mesh at the particular index
    mesh = meshes{mesh_index};
    is_symetric = shimopt.coil_design.mesh_is_symetric(mesh_index);

    fprintf("\tADAPTING MESH UNITS\n");
    if isequal(shimopt.coil_design.mesh_units,'mm')
        mesh = triangulation(mesh.ConnectivityList, 1e-3 * mesh.Points);
    end

    if is_symetric

        [mesh_sym, off_plane_idx_sym] = shimopt_add_symetry_mesh(mesh);
        if isequal(numel(mesh_sym),1)
            [oriented_mesh_sym, metadata_sym, boundary_nodes_sym, internal_boundary_nodes_sym] = shimopt_process_mesh_v3(mesh_sym);

            %save the mesh and its associated metadata in a structure
            processed_meshes_sym(mesh_index).triangulation  = oriented_mesh_sym;
            processed_meshes_sym(mesh_index).metadata       = metadata_sym;
            processed_meshes_sym(mesh_index).boundary_nodes = boundary_nodes_sym;
            processed_meshes_sym(mesh_index).off_plane_idx  = off_plane_idx_sym;
            processed_meshes_sym(mesh_index).internal_boundary_nodes = internal_boundary_nodes_sym;
            %process F matrix for current density L2 norm calculation
            processed_meshes_sym(mesh_index).F = shimopt_compute_F_matrix(processed_meshes_sym(mesh_index));

            [oriented_mesh, metadata, boundary_nodes, internal_boundary_nodes] = shimopt_process_mesh_v3_sym(mesh,processed_meshes_sym(mesh_index));
            %save the mesh and its associated metadata in a structure
            processed_meshes(mesh_index).triangulation  = oriented_mesh;
            processed_meshes(mesh_index).metadata       = metadata;
            processed_meshes(mesh_index).boundary_nodes = boundary_nodes;
            processed_meshes(mesh_index).internal_boundary_nodes = internal_boundary_nodes;
            %process F matrix for current density L2 norm calculation
            processed_meshes(mesh_index).F = shimopt_compute_F_matrix(processed_meshes(mesh_index));
        else
            extra_index = length(meshes) + k;

            [oriented_mesh_sym, metadata_sym, boundary_nodes_sym, internal_boundary_nodes_sym] = shimopt_process_mesh_v3(mesh_sym{1});
            processed_meshes_sym(mesh_index).triangulation  = oriented_mesh_sym;
            processed_meshes_sym(mesh_index).metadata       = metadata_sym;
            processed_meshes_sym(mesh_index).boundary_nodes = boundary_nodes_sym;
            processed_meshes_sym(mesh_index).off_plane_idx  = off_plane_idx_sym;
            processed_meshes_sym(mesh_index).internal_boundary_nodes = internal_boundary_nodes_sym;
            processed_meshes_sym(mesh_index).F = shimopt_compute_F_matrix(processed_meshes_sym(mesh_index));

            [oriented_mesh, metadata, boundary_nodes, internal_boundary_nodes] = shimopt_process_mesh_v3_sym(mesh,processed_meshes_sym(mesh_index));
            processed_meshes(mesh_index).triangulation  = oriented_mesh;
            processed_meshes(mesh_index).metadata       = metadata;
            processed_meshes(mesh_index).boundary_nodes = boundary_nodes;
            processed_meshes(mesh_index).internal_boundary_nodes = internal_boundary_nodes;
            processed_meshes(mesh_index).F = shimopt_compute_F_matrix(processed_meshes(mesh_index));

            [oriented_mesh_sym2, metadata_sym2, boundary_nodes_sym2, internal_boundary_nodes_sym2] = shimopt_process_mesh_v3(mesh_sym{2});
            processed_meshes_sym(extra_index).triangulation  = oriented_mesh_sym2;
            processed_meshes_sym(extra_index).metadata       = metadata_sym2;
            processed_meshes_sym(extra_index).boundary_nodes = boundary_nodes_sym2;
            processed_meshes_sym(extra_index).off_plane_idx  = off_plane_idx_sym;
            processed_meshes_sym(extra_index).internal_boundary_nodes = internal_boundary_nodes_sym2;
            processed_meshes_sym(extra_index).F = shimopt_compute_F_matrix(processed_meshes_sym(extra_index));

            k = k + 1;

        end

    else

        [oriented_mesh, metadata, boundary_nodes, internal_boundary_nodes] = shimopt_process_mesh_v3(mesh);
        %save the mesh and its associated metadata in a structure
        processed_meshes(mesh_index).triangulation  = oriented_mesh;
        processed_meshes(mesh_index).metadata       = metadata;
        processed_meshes(mesh_index).boundary_nodes = boundary_nodes;
        processed_meshes(mesh_index).internal_boundary_nodes = internal_boundary_nodes;
        processed_meshes(mesh_index).off_plane_idx = [];
        %process F matrix for current density L2 norm calculation
        processed_meshes(mesh_index).F = shimopt_compute_F_matrix(processed_meshes(mesh_index));
        processed_meshes_sym(mesh_index) = processed_meshes(mesh_index);

    end

end
fprintf("...done\n");

%save the meshes into the shimopt structure
shimopt.former_meshes     = processed_meshes;
shimopt.former_meshes_sym = processed_meshes_sym;

% combine meshes for subject optimal optimization stream function visualization
combined_meshes = shimopt_combine_meshes(processed_meshes);
shimopt.former_meshes_combined = combined_meshes;
if isfield(shimopt.coil_design,'channel_groups')
    for ii = 1:length(shimopt.coil_design.channel_groups)
        shimopt.former_meshes_combined_groups{ii} = shimopt_combine_meshes(processed_meshes(shimopt.coil_design.channel_groups{ii}));
    end
end

%visualize all the meshes together
figure;
for fmi = 1:length(shimopt.former_meshes)
    shimopt_plot_mesh(shimopt.former_meshes(fmi).triangulation, "#E3E3E3", 'k', 0.2);
    hold on;
    title("All Former Meshes")
    view(3);
end

%and plot the surface normals of each mesh independently
for fmi = 1:length(shimopt.former_meshes)
    figure;
    shimopt_plot_mesh(shimopt.former_meshes(fmi).triangulation, "#E3E3E3", 'k', 0.2);
    hold on;
    shimopt_plot_surface_normals(shimopt.former_meshes(fmi).triangulation, 'red');
    title(sprintf("Former Layer %d and its Surface Normals", fmi));
    view(3);
end

%visualize meshes boundaries
figure;
for fmi = 1:length(shimopt.former_meshes)
    shimopt_plot_mesh_boundary(shimopt.former_meshes(fmi), "#E3E3E3", 'k', 0.2);
    hold on;
    title("All Former Meshes")
    view(3);
end

%visualize symetrical meshes boundaries
figure;
for fmi = 1:length(shimopt.former_meshes_sym)
    shimopt_plot_mesh_boundary(shimopt.former_meshes_sym(fmi), "#E3E3E3", 'k', 0.2);
    hold on;
    title("All Former Meshes")
    view(3);
end

%measure execution time of the mesh+metadata generation
shimopt.script_performance.mesh_proc_time = datetime('now') - t_start;

%do some housekeeping
clearvars -except shimopt

%% LOAD FIELD MAPS
%next, we'll load all of our fieldmaps for our optimization program.
%the optimizer will try to design the coil to these field maps. with equal
%weighting toward each.
t_start = datetime('now'); %script performance timing

%make sure we don't carry over old field maps
if(isfield(shimopt, 'field_map')), shimopt = rmfield(shimopt, 'field_map'); end

%apply nSH shims and save the field map into the shimopt structure
fprintf('Applying spherical harmonic and user shims...\n');

if ~isfield(shimopt.coil_design, 'map_subjects'), shimopt.coil_design.map_subjects = {}; end % {} = all files
field_maps = shimopt_load_field_maps(shimopt.coil_design.map_directory, shimopt.coil_design.map_subjects);

nfm   = length(field_maps);
nmask = length(shimopt.coil_design.fm_mask_type);
for midx = 1:nmask
    mask_type = shimopt.coil_design.fm_mask_type{midx};

    for fmi = 1:nfm
        fprintf("\t...for mask %d, field map %d of %d...", midx, fmi, nfm);
        %apply 2nd order spherical harmonic correction to the field maps
        %doing this now because it simplifies the optimization, and likely
        %shouldn't affect optimality toooooo much (chatted with Bastien about
        %this)
        fm        = field_maps{fmi};
        fm        = shimopt_select_mask(fm, mask_type);
        sh_basis  = shimopt_target_points_spherical_harmonics(fm, shimopt.coil_design.sh_order_global);
        sh_limits = Inf(size(sh_basis, 2), 1);

        %generate the shimming basis for the specified field map using the
        %user-supplied global shimming system
        [tarpts, ~]               = shimopt_target_points_from_fm(fm, shimopt.coil_design.b0_field_strength_t);
        [~, ~, user_glshim_basis] = shimopt_target_points_wire_paths(tarpts, horzcat(shimopt.coil_design.user_global_shimming_sys{:}), 2);
        user_glshim_limits        = vertcat(shimopt.coil_design.user_global_shimming_limits{:});

        %optimally shim the input field map with the spherical harmonic
        %shims and the user supplied shims
        gl_shim_basis       = [sh_basis, user_glshim_basis];
        gl_shim_limits      = [sh_limits; user_glshim_limits];
        [shimmed_fm_2sh, ~] = shimopt_apply_shims(fm, shimopt.coil_design.b0_field_strength_t, gl_shim_basis, gl_shim_limits);

        %save the shimmed field map
        shimopt.field_map.imported_fm(fmi+(midx-1)*nfm) = shimmed_fm_2sh;
        fprintf("done.\n");
    end
end
fprintf("...done.\n");

%save a timestamp of when we're done loading field maps
shimopt.script_performance.load_fm_time = datetime('now') - t_start;

%housekeeping
clearvars -except shimopt

%% SLICE FIELD MAPS FOR DYNAMIC SHIMMING SIMULATION
%in addition to designing our coil to shim the field maps globally,
%we'll dice each field map into slabs to simulate a dynamic shimming
%objective. Our slab thickness and orientation will be given in our
%configuration/problem set-up
%NOTE: THESE SLABS WILL BE DERIVED FROM THE GLOBALLY SHIMMED FIELD
%MAPS. ADDITIONAL SCANNER SPHERICAL HARMONIC SHIMMING IS ALSO SPECIFIED
%IN THE CONFIGURATION. OFTEN, SECOND ORDER SHIMS CANNOT SHIM FAST
%ENOUGH FOR DYNAMIC SHIM UPDATING. IN THIS CASE, ONLY FIRST ORDER
%DYNAMIC SHIMS CAN BE USED
t_start = datetime('now'); %script performance timing

%go thorugh all field maps and dynamic shimming slab vectors
norientations = length(shimopt.coil_design.dynamic_shim_vectors);
nfm           = length(shimopt.field_map.imported_fm);
for map_no = 1:nfm
    %grab the particular field map that we want to slice and dice
    map_to_dice = shimopt.field_map.imported_fm(map_no);

    for orientation_no = 1:norientations
        fprintf("Slicing map %d for dynamic shimming: Orientation %d...", map_no, orientation_no);

        %grab the orientation vector and slice the field map in that
        %direction
        orientation_vector = shimopt.coil_design.dynamic_shim_vectors{orientation_no};
        fm_slabs = shimopt_slice_fm_dsu(map_to_dice, orientation_vector);

        %shim each of the field map slabs using the specified dynamic
        %scanner shims and user dynamic shims
        for slab_no = 1:length(fm_slabs)
            fm_slab = fm_slabs(slab_no);
            sh_basis = shimopt_target_points_spherical_harmonics(fm_slab, shimopt.coil_design.sh_order_dynamic);
            sh_limits = Inf(size(sh_basis, 2), 1);

            %generate the shimming basis for the specified field map using the
            %user-supplied dynamic shimming system
            [tarpts, ~] = shimopt_target_points_from_fm(fm_slab, shimopt.coil_design.b0_field_strength_t);
            [~, ~, user_dynshim_basis] = shimopt_target_points_wire_paths(tarpts, horzcat(shimopt.coil_design.user_dynamic_shimming_sys{:}), 2);
            user_dynshim_limits = vertcat(shimopt.coil_design.user_dynamic_shimming_limits{:});

            %optimally shim the input field map with the spherical harmonic
            %shims and the user supplied shims
            dyn_shim_basis = [sh_basis, user_dynshim_basis];
            dyn_shim_limits = [sh_limits; user_dynshim_limits];
            [dyn_sh_fm_slab, ~] = shimopt_apply_shims(fm_slab, shimopt.coil_design.b0_field_strength_t, dyn_shim_basis, dyn_shim_limits);
            fm_slabs(slab_no) = dyn_sh_fm_slab;
        end

        %add the shimmed field maps to the list of field design maps
        %do this by just growing the list
        shimopt.field_map.imported_fm = [shimopt.field_map.imported_fm fm_slabs];

        fprintf("done\n");
    end
end

%save a timestamp of when we're done loading field maps
shimopt.script_performance.dsu_slicing_time = datetime('now') - t_start;

%housekeeping
clearvars -except shimopt
%% GENERATE FIELD TARGET POINTS
%each field map defines a location in 3-space and the local z-directed
%magnetic field at that point. First, we'll collect all of these target
%points for each field map independently. Then, we'll subsample the points
%in a strategic way to ease computation while also encouraging our
%optimizer to behave in the way we want.
t_start = datetime('now'); %script performance timing

%we'll start by going through all our field maps and grabbing all the
%target points and their respective values. Additionally, start creating a
%complete list of target points across ALL field maps
cz_tarpts     = [];
design_tarpts = [];

for map_index = 1:length(shimopt.field_map.imported_fm)
    fprintf("Processing Map %d of %d...", map_index, length(shimopt.field_map.imported_fm));

    %we'll grab all target points and their respective values
    %we'll select a certain number of these at the end of this process to
    %use as target points for our target field optimization
    [design_map_tarpts, design_map_tarvals] = shimopt_target_points_from_fm_uniform_ds(shimopt.field_map.imported_fm(map_index), ...
        shimopt.coil_design.b0_field_strength_t, ...
        shimopt.coil_design.num_map_points_design);

    %we'll also grab a random subset of these target points and their
    %values to use to transform these maps into the frequency domain

    [sel_map_tarpts, sel_map_tarvals] = shimopt_target_points_from_fm_uniform_ds(shimopt.field_map.imported_fm(map_index), ...
        shimopt.coil_design.b0_field_strength_t, ...
        shimopt.coil_design.num_map_points_sh);

    %put all the unique target points into our array
    %each target point will be a row vector, so compute the union row-wise
    design_tarpts = [design_tarpts; design_map_tarpts];
    design_tarpts = unique(design_tarpts,'rows');

    %and put all the randomly selected target points into the spherical
    %harmonic target points array
    cz_tarpts = [cz_tarpts; sel_map_tarpts];

    %and save the target values for the specific field map too
    shimopt.field_map.points(map_index).sh_target_points       = sel_map_tarpts;
    shimopt.field_map.points(map_index).sh_target_point_values = sel_map_tarvals;
    fprintf("done.\n");
end

%we'll then randomly select a certain number of ALL the target points to
%design our coil once we have picked out dominant spherical harmonic modes
shimopt.field_map.coil_design_target_points = design_tarpts;

%we'll also save the list of target points where we need to compute our
%spherical harmonic values at; this will include our coil design target
%points (so we can have these computed in one fell swoop with the same
%normalization)
cz_tarpts = union(cz_tarpts, design_tarpts, "rows");
shimopt.field_map.cz_compute_target_points = cz_tarpts;

%visualize the design target points with all the former layers
figure;
colors = lines(100);
for fmi = 1:length(shimopt.former_meshes)
    shimopt_plot_mesh(shimopt.former_meshes(fmi).triangulation,"#E3E3E3",colors(fmi,:),0.2);hold on;
end
shimopt_plot_target_points(shimopt.field_map.coil_design_target_points, 'blue');

% load coil for mutual inductance calculation
if ~isempty(shimopt.coil_design.max_mutual_inductance_h)
    for cc = 1:numel(shimopt.coil_design.coupled_coils_directory)
        coupled_coil = load(shimopt.coil_design.coupled_coils_directory{cc});
        shimopt.coupled_coils{cc} = coupled_coil;
        shimopt_plot_wire_pattern(shimopt.coupled_coils{cc}.coil_channels,colors(cc,:),2);hold on;
    end
end

title('All former meshes with design target points and coupled coils')
view(3);

%save an elapsed time of target point selection
shimopt.script_performance.tarpt_time = datetime('now') - t_start;

%housekeeping
clearvars -except shimopt

end

function [shimopt] = RUN_OPTIMIZER(shimopt)
%% COMPUTING MATRICES
%for our stream function optimization, we need to compute some matrices
%these include target field, current density, force, and torque matrices
t_start = datetime('now');

for mesh_index = 1:length(shimopt.former_meshes)
    fprintf("Processing Mesh %d of %d...\n", mesh_index, length(shimopt.former_meshes));

    %grab the mesh structure at the particular index
    mesh_with_metadata = shimopt.former_meshes(mesh_index);
    is_symetric = shimopt.coil_design.mesh_is_symetric(mesh_index);

    %compute the target field matrix of the given mesh
    %only use the target points for our coil design
    %these match Matthias's matrix on the order of numerical precision
    if ~is_symetric
        [~, ~, c_matrix] = shimopt_compute_target_field_mx_ig( mesh_with_metadata.metadata, ...
            shimopt.field_map.cz_compute_target_points);
    else
        [~, ~, c_matrix] = shimopt_compute_target_field_mx_sym( mesh_with_metadata.metadata, ...
            shimopt.field_map.cz_compute_target_points);
    end

    %then compute the current density matrix
    %NOTE: this is intentionally very different from Matthias's current
    %density matrix
    d_matrix = shimopt_compute_current_density_mx_ig( mesh_with_metadata.metadata, ...
        mesh_with_metadata.triangulation );

    %then compute the force matrix
    %NOTE: this works out to be pretty different from Matthias's matrices,
    %but they're different on the order of 1E-16; might be numerical
    %precision
    if ~is_symetric
        f_matrix = shimopt_compute_force_mx_ig( mesh_with_metadata.metadata, ...
            shimopt.coil_design.b0_field_strength_t);
    else
        f_matrix = shimopt_compute_force_mx_ig_sym( mesh_with_metadata.metadata, ...
            shimopt.coil_design.b0_field_strength_t);
    end

    %and the torque matrix
    %NOTE: my torque matrices work out to be 3x the value of Matthias's
    %matrices--not sure where this is coming from
    %EDIT--found out that this is because of improper centroid calcuation.
    %Should be fixed now!
    if ~is_symetric
        t_matrix = shimopt_compute_torque_mx_ig( mesh_with_metadata.metadata, ...
            shimopt.coil_design.coil_center_of_mass, ...
            shimopt.coil_design.b0_field_strength_t);
    else
        t_matrix = shimopt_compute_torque_mx_ig_sym( mesh_with_metadata.metadata, ...
            shimopt.coil_design.coil_center_of_mass, ...
            shimopt.coil_design.b0_field_strength_t);
    end

    %and the inductance matrix

    %and the laplacian matrix for stream function smoothening
    laplacian_matrix  = shimopt_compute_laplacian_mx_v2(mesh_with_metadata, is_symetric);
    resistance_matrix = shimopt_compute_resistance_mx_v2(mesh_with_metadata, shimopt.coil_design, is_symetric);

    % and the mutual inductance matrix
    if isfield(shimopt,'coupled_coils')
        if ~is_symetric
            m_matrix = shimopt_compute_mutual_inductance_mx_tb_v3( mesh_with_metadata, shimopt.coupled_coils);
        else
            m_matrix = shimopt_compute_mutual_inductance_mx_tb_v3_sym( mesh_with_metadata, shimopt.coupled_coils);
        end
    else
        m_matrix = [];
    end

    %lastly, do the boundary vector; has zero values for nodes
    %corresponding to nodes on the boundary
    bounds_vector = ones(size(c_matrix,2),1);
    bounds_vector(mesh_with_metadata.boundary_nodes) = 0;

    nintbounds = numel(mesh_with_metadata.internal_boundary_nodes);
    intern_bounds_vector = zeros(size(c_matrix,2),nintbounds);
    for ii = 1:nintbounds
        intern_bounds_vector(mesh_with_metadata.internal_boundary_nodes{ii},ii) = 1;
    end

    %gather all this information in a part of the shimopt structure
    shimopt.matrices_former(mesh_index).c_matrix          = c_matrix;
    shimopt.matrices_former(mesh_index).d_matrix          = d_matrix;
    shimopt.matrices_former(mesh_index).f_matrix          = f_matrix;
    shimopt.matrices_former(mesh_index).t_matrix          = t_matrix;
    shimopt.matrices_former(mesh_index).m_martrix         = m_matrix;
    shimopt.matrices_former(mesh_index).laplacian_matrix  = laplacian_matrix;
    shimopt.matrices_former(mesh_index).resistance_matrix = resistance_matrix;
    shimopt.matrices_former(mesh_index).bounds_vect       = bounds_vector;
    shimopt.matrices_former(mesh_index).intern_bounds_vect= intern_bounds_vector;
end
fprintf("...done\n");

%save the execution time of the matrix computation
shimopt.script_performance.matrix_gen_time = datetime('now') - t_start;

%housekeeping
clearvars -except shimopt

%% PREPARE PER-MAP OPTIMIZATION
t_start = datetime('now');

%start by making a basic "solvector"--this doesn't need to be nearly as
%complicated as other versions of the code. We just need to figure out
%where the indices of each layer live when matrices are concatenated
%horizontally
%this function can take any matrix--we'll pass in the c-matrix
solvector = shimopt_start_solvector({shimopt.matrices_former.c_matrix});

%next, make target field matrices for each map and each layer.
[per_map_matrices, per_map_targets] = shimopt_make_target_matrices(...
    {shimopt.matrices_former.c_matrix}, ...
    shimopt.field_map.cz_compute_target_points, ...
    {shimopt.field_map.points.sh_target_points}, ...
    {shimopt.field_map.points.sh_target_point_values});

%then, using a very similar function, produce the matrices that map the
%stream function values to the z-directed field at the coil design points
%NOTE: in the per-map optimization step, we just aim to calculate the field
%generated by each subject-optimized coil at these points. We'll then
%analyze the modes of these fields and design our coil layers to achieve
%these modes.
design_point_matrices = shimopt_make_design_point_matrices(...
    {shimopt.matrices_former.c_matrix}, ...
    shimopt.field_map.cz_compute_target_points, ...
    shimopt.field_map.coil_design_target_points);

%build the constraints for the optimization given the engineering targets
%of the coil
constraints = shimopt_make_constraints(shimopt.coil_design);

%then we make the stream function constraint matrices and bounds matrices
%like normal. We'll return layer-wise constraints and assembled
%constraints.
%NOTE: the way these matrices are constructed, inequality constraints
%are expressed as -1 <= Aineq*x <= 1
[lw_Aineq, Aineq] = shimopt_make_linear_ineq({shimopt.matrices_former.d_matrix}, ...
    {shimopt.matrices_former.f_matrix}, ...
    {shimopt.matrices_former.t_matrix}, ...
    {shimopt.matrices_former.m_martrix},...
    solvector, ...
    constraints); %specifications useful for assembling our b-vector

%for symetric meshes we can ensure symetry of the stream function
[lw_Aeq, Aeq] = shimopt_make_linear_eq_v2({shimopt.matrices_former.intern_bounds_vect}, solvector);

%We'll then process the stream function bounds; all stream function
%values are unbounded except for boundary nodes--those will be forced
%to zero
[lw_lb, lw_ub, lb, ub] = shimopt_make_sf_bounds_v2({shimopt.matrices_former.bounds_vect}, {shimopt.matrices_former.intern_bounds_vect}, solvector);

%Then combine all laplacian/resistance matrix in one big regularization
%term
[lw_Lap, Lap] = shimopt_make_regularization_term({shimopt.matrices_former.laplacian_matrix}, solvector);

%save relevant optimization information
shimopt.optimization.solvector              = solvector;
shimopt.optimization.per_subj_matrices      = per_map_matrices;
shimopt.optimization.per_subj_targets       = per_map_targets;
shimopt.optimization.design_points_matrices = design_point_matrices;
shimopt.optimization.lw_Aeq                 = lw_Aeq;
shimopt.optimization.all_Aeq                = Aeq;
shimopt.optimization.lw_Aineq               = lw_Aineq;
shimopt.optimization.all_Aineq              = Aineq;
shimopt.optimization.lw_lb                  = lw_lb;
shimopt.optimization.lw_ub                  = lw_ub;
shimopt.optimization.all_lb                 = lb;
shimopt.optimization.all_ub                 = ub;
shimopt.optimization.constraints            = constraints;
shimopt.optimization.lw_Lap                 = lw_Lap;
shimopt.optimization.Lap                    = Lap;
shimopt.optimization.resistance_matrix      = shimopt.matrices_former.resistance_matrix;
shimopt.optimization.lambda_lap             = shimopt.coil_design.lambda_lap;   % regularization and current density barrier
shimopt.optimization.jmax_scale             = shimopt.coil_design.jmax_scale;   % (set at the top of the script)

%save the execution time of the solve preparation
shimopt.script_performance.solve_prep_time = datetime('now') - t_start;

%housekeeping
clearvars -except shimopt

%% NOW OPTIMIZE THE COILS TO ACHIEVE THE TARGET MODES - LAYER PER MODE APPROACH
if(strcmpi(shimopt.coil_design.presolve_strategy, "lpm"))
    shimopt = shimopt_do_lpm(shimopt);
end

%% OPTIMIZE THE COILS TO ACHIEVE THE TARGET MODES - STREAM FUNCTION SVD
if(strcmpi(shimopt.coil_design.presolve_strategy, "sf_svd"))
    shimopt = shimopt_do_sf_svd(shimopt);
end

%% OPTIMIZE THE COILS TO ACHIEVE THE TARGET MODES - SEQUENTIAL SVD
if(strcmpi(shimopt.coil_design.presolve_strategy, "seq_svd"))
    shimopt = shimopt_do_seq_svd(shimopt);
end

%% NOW OPTIMIZE THE COILS TO ACHIEVE THE TARGET MODES - SNOPT OPTIMIZATION
if(strcmpi(shimopt.coil_design.solve_strategy, 'joint'))
    shimopt = shimopt_do_joint(shimopt);
end

%% POST-PROCESS SOLUTION
%### USE THIS SECTION FOR VISUALIZATION OF ANY *MAT FILE OPTIMIZATION SAVE FILE ###
%this is where we turn our stream function nodal solutions into actual
%current densities on the coil and wire patterns
t_start = datetime('now');

%grab the total number of layers
num_layers = length(shimopt.former_meshes_sym);

%final stream function: joint solution if it was run, modal (presolve) SF otherwise
if strcmpi(shimopt.coil_design.solve_strategy, 'joint')
    sf_vals_final = shimopt.joint_solution.sf_vals;
else
    sf_vals_final = shimopt.solution.sf_vals;
end

%add symetry stream function values
shimopt.joint_solution.sf_vals_sym = shimopt_add_symetry(sf_vals_final, ...
                                                        shimopt.former_meshes_sym, ...
                                                        shimopt.coil_design.mesh_is_symetric);

% smooth stream function results

shimopt = shimopt_make_post_processing(shimopt,'');

figure;
min_sf=0;max_sf=0;
%now plot the formers and their wire patterns
for layer_num = 1:1%num_layers
    layer_mesh         = shimopt.former_meshes_sym(layer_num).triangulation;
    layer_sf_vals      = shimopt.joint_solution.sf_vals_sym{layer_num};
    layer_wire_pattern = shimopt.wire_pattern(layer_num);

    min_sf=min(min_sf,min(layer_sf_vals));max_sf=max(max_sf,max(layer_sf_vals));
    shimopt_plot_stream_function(layer_mesh, 1*layer_sf_vals);hold on;
    shimopt_plot_wire_pattern(layer_wire_pattern, 'black', 1.5);hold on;
    title(sprintf("Wire Pattern and Stream Function: Layer %d of %d", layer_num, num_layers));
    axis equal;clim([-10, 10]);

end
% shimopt_plot_wire_pattern(shimopt.coupled_coils{1}.coil_channels,'b', 1.5)

endgame_pattern = [shimopt.coil_design.user_global_shimming_sys{:} shimopt.wire_pattern];
center_of_mass = shimopt.coil_design.coil_center_of_mass;
if ~isfolder('results'), mkdir('results'); end
if strcmpi(shimopt.coil_design.solve_strategy, 'joint'), sol_tag = ''; else, sol_tag = '_nopt'; end % nopt = modal SF (no joint solve)
shimopt.coil_design.save_name = ['global_berkeley_' shimopt.coil_design.name_coil '_J' num2str(shimopt.coil_design.max_current_density) 'Apm_' ...
    num2str(shimopt.coil_design.conductor_current_a) 'A_' shimopt.coil_design.presolve_strategy sol_tag];
save(fullfile('results', [shimopt.coil_design.save_name '_wp.mat']), 'endgame_pattern', 'center_of_mass', '-v7.3');

%save the execution time of the wire contour generation
shimopt.script_performance.post_proc_time = datetime('now') - t_start;

%and since we're at the end of the important part of the optimization,
%save the overall execution time
shimopt.script_performance.overall_time = datetime('now') - shimopt.script_performance.start_time;

%housekeeping
% clearvars -except shimopt

%% PLOT AND PRINT METRICS
%compute the force and torque generated by each coil channel, in
%Newtons (or Newton-meters) per Amp
shimopt.metrics.channel_force_NpA = shimopt_force_wire(shimopt.wire_pattern, shimopt.coil_design.b0_field_strength_t);
    
shimopt.metrics.channel_torque_NmpA = shimopt_torque_wire( shimopt.wire_pattern, ...
                                                           shimopt.coil_design.b0_field_strength_t, ...
                                                           shimopt.coil_design.coil_center_of_mass);

%start by plotting the unshimmed field map in the sagittal, coronal and
%axial planes
close all;
subj_idx = 1;
fm = shimopt.field_map.imported_fm(subj_idx);

%apply nth order spherical harmonic shimming
sh_basis                     = shimopt_target_points_spherical_harmonics(fm, shimopt.coil_design.sh_order_global);
[shimmed_fm_2sh, sh_weights] = shimopt_apply_shims(fm, shimopt.coil_design.b0_field_strength_t, sh_basis);
[crange, sigma_2sh]          = shimopt_plot_fm_csa(shimmed_fm_2sh, shimopt.coil_design.b0_field_strength_t, "2SH Shimmed Field Map(Hz)", [-200 200]);

%add existing coil

%create the coil limits
sh_limits   = Inf(size(sh_basis, 2), 1);
sf_limits   = shimopt.coil_design.conductor_current_a*ones(length(shimopt.wire_pattern), 1);
user_limits = vertcat(shimopt.coil_design.user_global_shimming_limits{:});

% COMPUTE FIELD BASIS (~ BIOT_SAVART)
[tarpts, ~]           = shimopt_target_points_from_fm(fm, shimopt.coil_design.b0_field_strength_t);
[~, ~, wp_coil_basis] = shimopt_target_points_wire_paths(tarpts,shimopt.wire_pattern(), 3);
% fm_wp.field_map_ppm(fm_wp.mask>0) = 6*wp_coil_basis/shimopt.coil_design.b0_field_strength_t*1e6;

% % [sf_coil_basis] = shimopt_target_points_stream_function_new(tarpts,shimopt.former_meshes_sym(mesh_idx), {split_subj_opt_coils{subj_idx,mesh_idx}});
% 

[~, ~, user_basis] = shimopt_target_points_wire_paths(tarpts, horzcat(shimopt.coil_design.user_global_shimming_sys{:}), 2);

%%APPLY SHIMS 
% -- STREAM FUNCTION SHIM (NO WIRE PATTERN)

% -- USER COIL ONLY
% -- SF WP ONLY
% -- SF WP ONLY SPARSE
% -- SF WP + USER COIL
[shimmed_fm_wp, achieved_fm_wp, coil_sh_weights] = shimopt_apply_shims_new(fm, shimopt.coil_design.b0_field_strength_t, ...
    [wp_coil_basis user_basis sh_basis], [sf_limits; user_limits; sh_limits]);

% PLOT SHIMS
[~, sigma_wp] = shimopt_plot_fm_csa(shimmed_fm_wp, shimopt.coil_design.b0_field_strength_t, 'SF coil ONLY Residual field (Hz)', crange);
shimopt_plot_fm_csa(achieved_fm_wp, shimopt.coil_design.b0_field_strength_t, 'SF coil ONLY Achieved field (Hz)', crange);

% fm_error.field_map_ppm(fm_error.mask>0) = (coil_sf_weights(1)*sf_coil_basis - coil_sh_weights(1)*wp_coil_basis)/shimopt.coil_design.b0_field_strength_t*1e6;
% 
% 

threshold = 100; % [Hz]
shimopt_plot_fm_csa_threshold(shimmed_fm_2sh, threshold, shimopt.coil_design.b0_field_strength_t, '2SH 100Hz map(Hz)', crange);
shimopt_plot_fm_csa_threshold(shimmed_fm_wp, threshold, shimopt.coil_design.b0_field_strength_t, 'SF Coil 100Hz map(Hz)', crange);

% 

%save this shimming performance information
tesla_per_ppm = shimopt.coil_design.b0_field_strength_t * 1e-6;
hz_per_tesla  = 42.576e6; %gyromagnetic ratio of proton in water
hz_per_ppm    = hz_per_tesla * tesla_per_ppm;

shimopt.metrics.high_bval_count_2sh = nnz(shimmed_fm_2sh.field_map_ppm(shimmed_fm_wp.mask > 0) * hz_per_ppm > threshold);
shimopt.metrics.high_bval_count_wp = nnz(shimmed_fm_wp.field_map_ppm(shimmed_fm_wp.mask > 0) * hz_per_ppm > threshold);
shimopt.metrics.fm_shim_sh2  = sigma_2sh;
shimopt.metrics.fm_shim_coil = sigma_wp;

I_coil = coil_sh_weights(1:length(shimopt.former_meshes));
for c = 1:numel(I_coil)
    L_coil = shimopt_length_wire(shimopt.wire_pattern(c));
    fprintf('Coil %d: I = %.3f A, L = %.3f m\n', c, I_coil(c), L_coil);
end

%%-- SAVE STRUCTURE
endgame_pattern = shimopt.wire_pattern;center_of_mass = shimopt.coil_design.coil_center_of_mass;
if shimopt.coil_design.save_full_design
    save(fullfile('results', [give_date '_' shimopt.coil_design.save_name '_design.mat']), 'shimopt', '-v7.3');
else % light version: modal (presolve) and final SF values + metrics
    design.coil_design   = shimopt.coil_design;
    design.sf_vals_modal = shimopt.solution.sf_vals;
    design.subj_optimal_coils = shimopt.presolve.subj_optimal_coils;
    for k = 1:numel(shimopt.former_meshes)   % channel meshes (as solved) and max current density (A/m)
        design.mesh_connectivity{k} = shimopt.former_meshes(k).triangulation.ConnectivityList;
        design.mesh_F{k}            = shimopt.former_meshes(k).F;
        design.max_j_modal(k)       = max_current_density(shimopt.former_meshes(k), shimopt.solution.sf_vals{k});
        design.max_j_final(k)       = max_current_density(shimopt.former_meshes(k), sf_vals_final{k});
    end
    if isfield(shimopt, 'joint_solution') && isfield(shimopt.joint_solution, 'fm_layer_weights')
        design.sf_vals_joint    = shimopt.joint_solution.sf_vals;
        design.fm_layer_weights = shimopt.joint_solution.fm_layer_weights;
    end
    design.sf_vals       = shimopt.joint_solution.sf_vals_sym;
    design.metrics       = shimopt.metrics;
    save(fullfile('results', [give_date '_' shimopt.coil_design.save_name '_design_light.mat']), 'design', '-v7.3');
end

% save with mutual inductance opt

%%
disp('end of simulation');
end

function jmax_tri = max_current_density(mesh, sf)
%max over the triangles of the norm of the current density (A/m) of the SF sf on mesh
F  = mesh.F;  sf = sf(:);
xt = sf(mesh.triangulation.ConnectivityList);
j  = F(:,:,1).*xt(:,1) + F(:,:,2).*xt(:,2) + F(:,:,3).*xt(:,3);
jmax_tri = max(vecnorm(j, 2, 2));
end
