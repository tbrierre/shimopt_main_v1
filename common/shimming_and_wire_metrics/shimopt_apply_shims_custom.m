function [shimmed_fm, achieved_fm, shim_weights] = shimopt_apply_shims_custom(fm, b0_strength_t, basis, channel_limits)
%SHIMOPT_APPLY_SHIMS calculates weights on each shim channel in order to
%minimize the least-squared error of the field map

    %start by grabbing our target points that we'd like to shim
    target_points_ppm_all = fm.field_map_ppm(fm.mask > 0);

    % restrict fitting to brain_mask ∩ mask
    fit_idx = (fm.shim_mask(fm.mask > 0) > 0);

    % define fitting subset
    target_points_ppm = target_points_ppm_all(fit_idx);
    % ---------------------------------------------------------

    %assuming our basis is in tesla -- scale it down to PPM given that our
    %field map is acquired `b0_strength_t`
    basis = basis ./ b0_strength_t * 1e6;

    % restrict basis rows to fitting region (brain only)
    basis_fit = basis(fit_idx, :);
    % --------------------------------------------------------------

    %use the pseudoinverse if we don't have limits
    if(~exist('channel_limits','var') || isempty(channel_limits))

        % use basis_fit instead of basis
        shim_weights = pinv(basis_fit) * target_points_ppm;

    %otherwise use lsqlin
    else

        % use basis_fit instead of basis
        shim_weights = lsqlin( basis_fit, target_points_ppm, [], [], [], [], ...
                               -abs(channel_limits), abs(channel_limits));

    end       

    %given the shim weights, forward compute the achieved field map
    % compute achieved field on *all mask points*
    achieved_field = basis * shim_weights;

    %our output field map is whatever we couldn't shim
    shimmed_fm  = fm;
    achieved_fm = fm;

    % assign residuals on entire mask, not only fitting subset
    shimmed_fm.field_map_ppm(shimmed_fm.mask > 0) = ...
        target_points_ppm_all - achieved_field;

    achieved_fm.field_map_ppm(shimmed_fm.mask > 0) = achieved_field;

end
