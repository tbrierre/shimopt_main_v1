function fm_stdev = shimopt_compute_fm_std(fm, b0_strength_t)
%SHIMOPT_PLOT_FM_CSA This function plots the coronal, sagittal, and axial
%view of the provided field map, visualized with a colorbar in Hz. It also
%computes the standard deviation of the field map 

    %pull out the map and mask matrices
    map  = fm.field_map_ppm;
    if isfield(fm,'shim_mask')
        mask = fm.shim_mask;
    else
        mask = fm.mask;
    end

    %force the field map to be zero outside of the mask
    map(mask < 1) = 0;
    
    %scale the field map to the unit of Hz;
    tesla_per_ppm = b0_strength_t * 1e-6;
    hz_per_tesla  = 42.576e6; %gyromagnetic ratio of proton in water
    hz_per_ppm    = hz_per_tesla * tesla_per_ppm;
    map = map * hz_per_ppm;

    %calculate the standard deviation of the field maps
    fm_voxels = map(mask >= 1);
    fm_stdev = std(fm_voxels(:));
end