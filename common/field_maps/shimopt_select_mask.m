function fm_new = shimopt_select_mask(fm, mask_type)
%SHIMOPT_SELECT_MASK Select and apply a mask to a field-map struct.
%
% mask_type:
%   'brain'        -> use fm.brain_mask
%   'spine'        -> use fm.spine_mask
%   'brain_spine'  -> logical OR of brain and spine masks

fm_new = fm;

if strcmpi(mask_type, 'brain')
    fm_new.mask = fm.brain_mask & fm.mask;

elseif strcmpi(mask_type, 'head')
    fm_new.mask = fm.head_mask & fm.mask;

elseif strcmpi(mask_type, 'spine')
    fm_new.mask = fm.spine_mask & fm.mask;

elseif strcmpi(mask_type, 'neck')
    fm_new.mask = fm.neck_mask & fm.mask;

elseif strcmpi(mask_type, 'body')
    fm_new.mask = fm.body_mask & fm.mask;

end

end
