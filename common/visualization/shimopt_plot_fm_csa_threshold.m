function [colorbar_range, sigma, f1, f2, f3] = shimopt_plot_fm_csa_threshold(fm, threshold, b0_strength_t, plot_title, colorbar_range)
%SHIMOPT_PLOT_FM_CSA This function plots the coronal, sagittal, and axial
%view of the provided field map, visualized with a colorbar in Hz. It also
%computes the standard deviation of the field map 

    %pull out the map and mask matrices
    map  = fm.field_map_ppm;
    mask = fm.mask;
    xpos = fm.x_pos_mm;
    ypos = fm.y_pos_mm;
    zpos = fm.z_pos_mm;    
    
    %force the field map to be zero outside of the mask
    map(mask < 1) = 0;
    
    %scale the field map to the unit of Hz;
    tesla_per_ppm = b0_strength_t * 1e-6;
    hz_per_tesla  = 42.576e6; %gyromagnetic ratio of proton in water
    hz_per_ppm    = hz_per_tesla * tesla_per_ppm;
    map = map * hz_per_ppm;

    map(abs(map) < threshold)=0;

    %if we don't have anything provided for caxis, then generate color bar
    %limits
    if(~exist('colorbar_range','var') || isempty(colorbar_range))
        max_fm = max(abs(map(:)));
        colorbar_range = [-max_fm, max_fm];
    end

    %calculate the standard deviation of the field maps as a subtitle
    fm_voxels = map(mask >= 1);
    fm_stdev  = std(fm_voxels(:));

    %find the coordinates closest to zero in all three axes
    x_iso_val = min(abs(xpos(:)));
    y_iso_val = min(abs(ypos(:)));
    z_iso_val = min(abs(zpos(:)));

    %find the indices into the array that are closest to their respective
    %isocenters
    [x_iso_coord, ~, ~] = ind2sub(size(xpos), find(xpos==x_iso_val));
    if(isempty(x_iso_coord)), [x_iso_coord, ~, ~] = ind2sub(size(xpos), find(xpos==-x_iso_val)); end
    [~, y_iso_coord, ~] = ind2sub(size(ypos), find(ypos==y_iso_val));
    if(isempty(y_iso_coord)), [~, y_iso_coord, ~] = ind2sub(size(ypos), find(ypos==-y_iso_val)); end
    [~, ~, z_iso_coord] = ind2sub(size(zpos), find(zpos==z_iso_val));
    if(isempty(z_iso_coord)), [~, ~, z_iso_coord] = ind2sub(size(zpos), find(zpos==-z_iso_val)); end
    x_iso_coord = x_iso_coord(1);
    y_iso_coord = y_iso_coord(1);
    z_iso_coord = z_iso_coord(1);

    slice_ind = [x_iso_coord y_iso_coord z_iso_coord];
    axis_val  = {-1*squeeze(xpos(1:end,1,1)); squeeze(ypos(1,1:end,1))'; squeeze(zpos(1,1,1:end))};

    f1 = do_plot_csa(map, axis_val, slice_ind, ...
    colorbar_range, plot_title, threshold);

    %or find the maximum value of the field map and display planes of that
    max_fm = max(map(:));
    min_fm = min(map(:));
    if(-min_fm > max_fm), max_fm = min_fm; end
    [x_iso_coord, y_iso_coord, z_iso_coord] = ind2sub(size(map), find(map==max_fm));
    x_iso_coord = x_iso_coord(1);
    y_iso_coord = y_iso_coord(1);
    z_iso_coord = z_iso_coord(1);
    
    f2 = [];
    
    %now plot the histogram of the fieldmap
    [N,edges] = histcounts(map(mask >= 1), 'Normalization','pdf');
    edges = edges(2:end) - (edges(2)-edges(1))/2;
    f3 = [];

    %return the standard deviation from this functions
    sigma = fm_stdev;
end

%do the actual plotting at slices specified by the coordinates
function f = do_plot_csa(fm, axis_val, slice_ind, cb_range, fm_title, threshold)
%plot the three different views of the field map
f = figure;
tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

x_axis = axis_val{1};
y_axis = axis_val{2};
z_axis = axis_val{3};

% Sagittal view
nexttile;
slice1 = fliplr(squeeze(fm(slice_ind(1), :, :)))';
h1 = imagesc(y_axis, z_axis, flip(flipud(slice1),2));
set(h1, 'AlphaData', ~isnan(flipud(slice1)));
set(gca, 'Color', 'none');  % Background color for NaN (black, white, or any color)
set(gca, 'YDir', 'normal');
xlabel('y [ mm ]'); ylabel('z [ mm ]'); set(gca, 'FontSize', 12);
xlim([min(y_axis(:)) max(y_axis(:))]);ylim([min(z_axis(:)) max(z_axis(:))]);
colorcet 'D9'; clim(cb_range);
axis image off;

% Coronal view
nexttile;
slice2 = fliplr(squeeze(fm(:, slice_ind(2), :)))';
h2 = imagesc(x_axis, z_axis, flipud(slice2));
set(h2, 'AlphaData', ~isnan(flipud(slice2)));
set(gca, 'Color', 'none');
colorcet 'D9';
clim(cb_range);
set(gca, 'YDir', 'normal');
xlabel('x [ mm ]');set(gca, 'FontSize', 12);
xlim([min(x_axis(:)) max(x_axis(:))]);%ylim([min(z_axis(:)) max(z_axis(:))]);
axis image off;

% Axial view
nexttile;
slice3 = fliplr(squeeze(fm(:, :, slice_ind(3))))';
h3 = imagesc(x_axis, y_axis, flipud(slice3));
set(h3, 'AlphaData', ~isnan(flipud(slice3)));
set(gca, 'Color', 'none');
colorcet 'D9';clim(cb_range);
set(gca, 'YDir', 'normal');
xlabel('x [ mm ]');ylabel('y [ mm ]');set(gca, 'FontSize', 12);
xlim([min(x_axis(:)) max(x_axis(:))]);ylim([min(y_axis(:)) max(y_axis(:))]);
axis image off;

% Display the colorbar and make a title too
colorbar;
sgtitle([fm_title sprintf("\nthreshold: %.2f Hz", threshold)]);

ax = findall(gcf,'Type','axes');

% get current limits
xlims = cell2mat(get(ax,'XLim'));
ylims = cell2mat(get(ax,'YLim'));

% choose a common span (use max to avoid cropping)
xspan = max(xlims(:,2) - xlims(:,1));
yspan = max(ylims(:,2) - ylims(:,1));

for k = 1:numel(ax)
    xc = mean(xlims(k,:));
    yc = mean(ylims(k,:));

    set(ax(k), ...
        'XLim', xc + 0.5*xspan*[-1 1], ...
        'YLim', yc + 0.5*yspan*[-1 1]);

    axis(ax(k),'equal');   % critical: same scale
end

end