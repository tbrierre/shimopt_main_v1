function [target_points, field_target_point_values, lin] = shimopt_target_points_from_fm_uniform_ds(fm_data, B0_strength, numpoints)
%SHIMOPT_TARGET_POINTS_FROM_FM_UNIFORM_DS
% Extract target points (meters) and field values (Tesla) from a formatted field map.
% Downsample to EXACTLY numpoints with a "mostly uniform but not perfect" spacing:
%   1) coarse grid decimation to get near the target count (deterministic)
%   2) if too many: thin using farthest-point sampling (space-filling, deterministic)
%   3) if too few: add points from remaining mask using farthest-from-selected (space-filling, deterministic)
%
% fm_data fields used:
%   x_pos_mm, y_pos_mm, z_pos_mm, field_map_ppm, mask

    % --- basic inputs ---
    mask = fm_data.mask >= 1;
    sz   = size(mask);

    nAvail = nnz(mask);
    if nAvail == 0
        target_points = zeros(0,3);
        field_target_point_values = zeros(0,1);
        lin = zeros(0,1);
        return;
    end

    if nargin < 3 || isempty(numpoints) || numpoints >= nAvail
        lin = find(mask);
        points_x = fm_data.x_pos_mm(lin);
        points_y = fm_data.y_pos_mm(lin);
        points_z = fm_data.z_pos_mm(lin);
        target_points = [points_x points_y points_z] ./ 1000; % m

        field_target_point_values = fm_data.field_map_ppm(lin);
        field_target_point_values = field_target_point_values .* (B0_strength/1e6); % Tesla
        return;
    end

    % --- Step 1: deterministic coarse grid decimation to get close ---
    stride = max(1, round((nAvail / numpoints)^(1/3)));

    maxIter = 12;
    lin = [];
    for it = 1:maxIter
        ix = 1:stride:sz(1);
        iy = 1:stride:sz(2);
        iz = 1:stride:sz(3);

        [I,J,K] = ndgrid(ix, iy, iz);
        lin_try = sub2ind(sz, I(:), J(:), K(:));
        lin_try = lin_try(mask(lin_try));
        nSel = numel(lin_try);

        if nSel == 0
            stride = max(1, floor(stride/2));
            continue;
        end

        lin = lin_try;

        % If too few, decrease stride; if too many, increase stride
        if nSel < numpoints
            stride = max(1, floor(stride/2));
        elseif nSel > 1.5*numpoints
            stride = stride + 1;
        else
            break;
        end
    end

    % Candidates for "fill" operations
    all_lin = find(mask);

    % --- Convert linear indices to point coordinates in meters (for distance ops) ---
    % Using physical coordinates makes spacing meaningful even if voxel sizes differ.
    getPts = @(idx) [fm_data.x_pos_mm(idx), fm_data.y_pos_mm(idx), fm_data.z_pos_mm(idx)] ./ 1000;

    % If lin ended empty for any reason, start from a deterministic seed: first masked voxel
    if isempty(lin)
        lin = all_lin(1);
    end

    % --- Step 2/3: enforce EXACTLY numpoints with deterministic space-filling ---
    nSel = numel(lin);

    if nSel > numpoints
        % Too many -> pick a subset that is well spread (farthest-point sampling)
        P = getPts(lin);
        keepLocal = farthest_point_subset(P, numpoints);
        lin = lin(keepLocal);

    elseif nSel < numpoints
        % Too few -> add points from remaining mask that are far from current set
        remaining = setdiff(all_lin, lin, 'stable');
        if isempty(remaining)
            % Should not happen because numpoints < nAvail, but guard anyway
            lin = lin(:);
        else
            lin = add_points_farthest_from_set(lin, remaining, numpoints, getPts);
        end
    end

    % --- Build outputs from selected voxel linear indices ---
    points_x = fm_data.x_pos_mm(lin);
    points_y = fm_data.y_pos_mm(lin);
    points_z = fm_data.z_pos_mm(lin);
    target_points = [points_x points_y points_z] ./ 1000; % meters

    field_target_point_values = fm_data.field_map_ppm(lin);
    field_target_point_values = field_target_point_values .* (B0_strength/1e6); % Tesla
end

% ======================================================================
% Helper: farthest-point subset selection (deterministic)
% Returns indices into P (size Mx3) of length K.
function keepIdx = farthest_point_subset(P, K)
    M = size(P,1);
    if K >= M
        keepIdx = (1:M).';
        return;
    end

    % Deterministic seed: point farthest from centroid (robust, no randomness)
    c = mean(P, 1);
    d2 = sum((P - c).^2, 2);
    [~, seed] = max(d2);

    keepIdx = zeros(K,1);
    keepIdx(1) = seed;

    % Maintain min distance to selected set
    minD2 = sum((P - P(seed,:)).^2, 2);

    for t = 2:K
        % pick the point maximizing distance to current selected set
        [~, next] = max(minD2);
        keepIdx(t) = next;

        % update min distances
        d2new = sum((P - P(next,:)).^2, 2);
        minD2 = min(minD2, d2new);
    end
end

% Helper: add points until reaching Ntarget by picking the remaining point
% that is farthest from the current selected set (deterministic, space-filling).
function linOut = add_points_farthest_from_set(linSel, remaining, Ntarget, getPts)
    linSel = linSel(:);
    remaining = remaining(:);

    Psel = getPts(linSel);
    Prem = getPts(remaining);

    % Compute min distance from each remaining point to the selected set
    % (done iteratively to avoid huge memory usage).
    minD2 = inf(size(Prem,1),1);
    for i = 1:size(Psel,1)
        d2 = sum((Prem - Psel(i,:)).^2, 2);
        minD2 = min(minD2, d2);
    end

    while numel(linSel) < Ntarget && ~isempty(remaining)
        [~, imax] = max(minD2);
        linSel(end+1,1) = remaining(imax);

        % Remove chosen from remaining
        remaining(imax) = [];
        Prem(imax,:) = [];
        minD2(imax) = [];

        if isempty(remaining)
            break;
        end

        % Update minD2 using only the newly added point
        newP = getPts(linSel(end));
        d2new = sum((Prem - newP).^2, 2);
        minD2 = min(minD2, d2new);
    end

    linOut = linSel;
end
