function [shimmed_fm, achieved_fm, shim_weights] = shimopt_apply_shims_new(fm, b0_strength_t, basis, channel_limits)
%SHIMOPT_APPLY_SHIMS calculates weights on each shim channel in order to
%minimize the least-squared error of the field map

    %start by grabbing our target points that we'd like to shim
    target_points_ppm = fm.field_map_ppm(fm.mask >= 1);

    %assuming our basis is in tesla -- scale it down to PPM given that our
    %field map is acquired `b0_strength_t`
    basis = basis ./ b0_strength_t * 1e6;

    %use the pseudoinverse if we don't have limits
    if(~exist('channel_limits','var') || isempty(channel_limits))
        shim_weights = pinv(basis) * target_points_ppm;
    
    %otherwise use lsqlin
    else
        shim_weights = lsqlin( basis, target_points_ppm, [], [], [], [], ...
                              -abs(channel_limits), abs(channel_limits));
    end       

    %given the shim weights, forward compute the achieved field map
    achieved_field = basis*shim_weights;

    %our output field map is whatever we couldn't shim
    achieved_fm = fm; 
    achieved_fm.field_map_ppm(:) = 0;
    achieved_fm.field_map_ppm(achieved_fm.mask >= 1) = achieved_field;    
    shimmed_fm = fm;    
    shimmed_fm.field_map_ppm(:) = 0;
    shimmed_fm.field_map_ppm(shimmed_fm.mask >= 1) = target_points_ppm - achieved_field;    

end

