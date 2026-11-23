function test_data = compare_coils(fm, coil_data, sh_basis, coil_basis, total_currents, sh_order_global, b0_strength)
close all;

ncurrent = length(total_currents);

%shim with the coil
for curi  = 1:ncurrent
    fprintf("Shimming with Coil: %s for Current %d A\n", coil_data.name, total_currents(curi));
    test_data(curi).name = [ coil_data.name ', ' num2str(total_currents(curi)) ' A'] ;
    sh_limits          = Inf(size(sh_basis, 2), 1);
    coil_limits        = total_currents(curi)*ones(size(coil_basis,2),1);

    %generate basis for the channels
    %then shim with the basis and spherical harmonics
    [fm_coil, ~, coil_weights] = shimopt_apply_shims_custom(fm, b0_strength, [coil_basis sh_basis], [coil_limits; sh_limits]);

    fields_to_clear = {'mag', 'water', 'fat', 'mprage'};
    for ii = 1:numel(fields_to_clear)
        if isfield(fm_coil, fields_to_clear{ii})
            fm_coil.(fields_to_clear{ii}) = [];
        end
    end

    all_fields = fieldnames(fm_coil);
    mask_fields = all_fields(contains(all_fields, 'mask'));
    for ii = 1:numel(mask_fields)
        fm_coil.(mask_fields{ii}) = uint8(fm_coil.(mask_fields{ii}));
    end

    fm_coil.field_map_ppm = sparse(fm_coil.field_map_ppm(:));
    
    sigma_coil = shimopt_compute_fm_std(fm_coil,b0_strength);

    %save the performance to the struct
    test_data(curi).coil            = [];
    test_data(curi).limits          = coil_limits;
    test_data(curi).shimmed_fm_ppm  = fm_coil;
    test_data(curi).coil_sh_weights = coil_weights;
    test_data(curi).st_dev          = sigma_coil;
    fprintf("     ...done\n");
end

%% SAVE 2SH PERFORMANCE
[shimmed_fm_sh, ~, sh_weights] = ...
    shimopt_apply_shims_custom(fm, b0_strength, sh_basis, sh_limits);

fields_to_clear = {'mag', 'water', 'fat', 'mprage'};
for ii = 1:numel(fields_to_clear)
    if isfield(shimmed_fm_sh, fields_to_clear{ii})
        shimmed_fm_sh.(fields_to_clear{ii}) = [];
    end
end

all_fields = fieldnames(shimmed_fm_sh);
mask_fields = all_fields(contains(all_fields, 'mask'));
for ii = 1:numel(mask_fields)
    shimmed_fm_sh.(mask_fields{ii}) = uint8(shimmed_fm_sh.(mask_fields{ii}));
end

shimmed_fm_sh.field_map_ppm = sparse(shimmed_fm_sh.field_map_ppm(:));
shimmed_fm_sh.mask = shimmed_fm_sh.shim_mask;

sigma_sh = shimopt_compute_fm_std(shimmed_fm_sh, b0_strength);

%save the performance of the 2SH field map to the struct as well
next_idx = length(test_data) + 1;
test_data(next_idx).name            = sprintf('Spherical Harmonic Shimming Only (%dSH)', sh_order_global);
test_data(next_idx).coil            = [];
test_data(next_idx).limits          = sh_limits;
test_data(next_idx).shimmed_fm_ppm  = sparse(shimmed_fm_sh.field_map_ppm(:));
test_data(next_idx).coil_sh_weights = sh_weights;
test_data(next_idx).st_dev          = sigma_sh;

end