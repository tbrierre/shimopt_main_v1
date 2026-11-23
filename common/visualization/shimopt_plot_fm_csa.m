function [colorbar_range, sigma, f1, f2, f3] = shimopt_plot_fm_csa(fm, b0_strength_t, plot_title, colorbar_range)
%SHIMOPT_PLOT_FM_CSA This function plots the coronal, sagittal, and axial
%view of the provided field map, visualized with a colorbar in Hz. It also
%computes the standard deviation of the field map

%pull out the map and mask matrices
map      = fm.field_map_ppm;

std_mask = fm.mask; if isfield(fm,'shim_mask') && ~isempty(fm.shim_mask), std_mask = fm.shim_mask; end
mask     = fm.mask; 
if isfield(fm,'body_mask') && ~isempty(fm.body_mask), mask = fm.body_mask; end
if isfield(fm,'tissue_mask') && ~isempty(fm.tissue_mask), mask = fm.tissue_mask; end

%scale the field map to the unit of Hz;
tesla_per_ppm = b0_strength_t * 1e-6;
hz_per_tesla  = 42.576e6; %gyromagnetic ratio of proton in water
hz_per_ppm    = hz_per_tesla * tesla_per_ppm;
map           = map * hz_per_ppm;

%force the field map to be zero outside of the mask
map(mask < 1) = NaN;

%if we don't have anything provided for caxis, then generate color bar
%limits
if(~exist('colorbar_range','var') || isempty(colorbar_range))
    max_fm = max(abs(map(:)));
    colorbar_range = [-max_fm, max_fm];
end

%calculate the standard deviation of the field maps as a subtitle
fm_voxels = map(std_mask > 0);
fm_stdev  = std(fm_voxels(:));

%get coordinates
xpos = fm.x_pos_mm;
ypos = fm.y_pos_mm;
zpos = fm.z_pos_mm;

%find the coordinates closest to zero in all three axes
x_iso_val = min(abs(xpos(:)));
y_iso_val = min(abs(ypos(:)));
z_iso_val = min(abs(zpos(:)));

%find the indices into the array that are closest to their respective isocenters
[x_iso_coord, ~, ~] = ind2sub(size(xpos), find(xpos == x_iso_val));
if(isempty(x_iso_coord)), [x_iso_coord, ~, ~] = ind2sub(size(xpos), find(xpos==-x_iso_val)); end
[~, y_iso_coord, ~] = ind2sub(size(ypos), find(ypos==y_iso_val));
if(isempty(y_iso_coord)), [~, y_iso_coord, ~] = ind2sub(size(ypos), find(ypos==-y_iso_val)); end
[~, ~, z_iso_coord] = ind2sub(size(zpos), find(zpos==z_iso_val));
if(isempty(z_iso_coord)), [~, ~, z_iso_coord] = ind2sub(size(zpos), find(zpos==-z_iso_val)); end

x_iso_coord = x_iso_coord(1);
y_iso_coord = y_iso_coord(1);
z_iso_coord = z_iso_coord(1);

slice_ind = [x_iso_coord y_iso_coord z_iso_coord];
axis_val  = {squeeze(xpos(:,slice_ind(2),slice_ind(3))); squeeze(ypos(slice_ind(1),:,slice_ind(3)))'; squeeze(zpos(slice_ind(1),slice_ind(2),:))};

f1 = do_plot_csa(map, axis_val, slice_ind, colorbar_range, plot_title, fm_stdev);

%or find the maximum value of the field map and display planes of that
max_fm = max(map(:));
min_fm = min(map(:));
if(-min_fm > max_fm), max_fm = min_fm; end
[x_iso_coord, y_iso_coord, z_iso_coord] = ind2sub(size(map), find(map==max_fm));
x_iso_coord = x_iso_coord(1);
y_iso_coord = y_iso_coord(1);
z_iso_coord = z_iso_coord(1);

slice_ind = [x_iso_coord y_iso_coord z_iso_coord];
axis_val  = {-1*squeeze(xpos(1:end,1,1)); squeeze(ypos(1,1:end,1))'; squeeze(zpos(1,1,1:end))};

f2 = [];%do_plot_csa(map, axis_val, slice_ind, ...
    % colorbar_range, plot_title, fm_stdev);

%now plot the histogram of the fieldmap
[N,edges] = histcounts(map(mask >= 1), 'Normalization','pdf');
edges = edges(2:end) - (edges(2)-edges(1))/2;
f3 = [];

%return the standard deviation from this functions
sigma = fm_stdev;
end

%do the actual plotting at slices specified by the coordinates
function f = do_plot_csa(fm, axis_val, slice_ind, cb_range, fm_title, fm_stdev)
% Plot the three different views of the field map with transparent NaN
f = figure;

background_color = 'k';
font_sz          = 12;

x_axis = axis_val{1};
y_axis = axis_val{2};
z_axis = axis_val{3};

% Sagittal view
subplot_tight(1,3,1);
slice1 = flip(rot90(squeeze(fm(slice_ind(1), :, :)),-1),2);
h1     = imagesc(y_axis, z_axis, slice1);
set(h1, 'AlphaData', ~isnan(slice1));set(gca, 'Color', background_color);  % Background color for NaN ('none','k','w', or any color)
colorcet 'D9';clim(cb_range);
set(gca, 'YDir', 'normal');set(gca, 'XDir', 'reverse');
xlabel('y (mm)');ylabel('z (mm)');set(gca, 'FontSize', font_sz);
axis image;% off;

% Coronal view
subplot_tight(1,3,2);
slice2 = flip(rot90(squeeze(fm(:, slice_ind(2), :)),-1),2);
h2     = imagesc(x_axis, z_axis, slice2);
set(h2, 'AlphaData', ~isnan(slice2));set(gca, 'Color', background_color);
colorcet 'D9';clim(cb_range); 
set(gca, 'YDir', 'normal'); set(gca, 'XDir', 'reverse');
xlabel('x (mm)');ylabel('z (mm)');set(gca, 'FontSize', font_sz);
axis image;%off;

% Axial view
subplot_tight(1,3,3);
slice3 = flip(rot90(squeeze(fm(:, :, slice_ind(3))),-1),2);
h3     = imagesc(x_axis, y_axis, slice3);
set(h3, 'AlphaData', ~isnan(slice3));set(gca, 'Color', background_color);
colorcet 'D9';clim(cb_range);
set(gca, 'YDir', 'normal');set(gca, 'XDir', 'reverse');
xlabel('x (mm)');ylabel('y (mm)');set(gca, 'FontSize', font_sz);
axis image ;%off;

% Display the colorbar and make a title too
colorbar;
sgtitle([fm_title sprintf("\nField Map Standard Deviation: %.2f Hz", fm_stdev)]);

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

    set(ax(k),'XLim', xc + 0.5*xspan*[-1 1], 'YLim', yc + 0.5*yspan*[-1 1]);

    axis(ax(k),'equal');   % critical: same scale
end

end