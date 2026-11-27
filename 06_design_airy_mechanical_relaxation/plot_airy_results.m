% Plot the five figure groups of Fig. S6 from the saved Airy results.
clearvars;

%% Environment and input
project_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(project_dir);
addpath(genpath(fullfile(repo_root,'common')));
para_model = jsondecode(fileread(fullfile(project_dir,'case.json')));
save_path = fullfile(project_dir,'result',para_model.case_id);
figure_dir = fullfile(save_path,'figures');
if ~isfolder(figure_dir); mkdir(figure_dir); end
data = load(fullfile(save_path,'airy_results.mat'));
labels = {'Analytic','FEM','MD'};
para_plot = struct('dpi',1000,'marker_size',2.5,'map_position',[3,3,28,7], ...
    'profile_position',[3,3,10,8],'colors',[.17,.17,.17;.76,.28,.15;0,.35,.62]);

%% Maximum principal strain on the reference plane (Fig. S6a-c)
fig = plot_strain(data.strain_grids,data.principal_strain,labels,para_plot);
save_figure(fig,figure_dir,'principal_strain',para_plot.dpi);

%% Valley mass and the zero contours on the deformed plane (Fig. S6d-f)
xyz = vertcat(data.positions{:});
limits_xy = [min(xyz(:,1:2),[],1);max(xyz(:,1:2),[],1)];
fig = plot_mass(data.mass_results,limits_xy,labels,para_plot);
save_figure(fig,figure_dir,'mass_distribution',para_plot.dpi);

%% Left-injected current for the representative energy (Fig. S6g-i)
energy = data.para_model.energy.representative_E_over_t1;
[difference,energy_index] = min(abs(data.transport.spatial_energies-energy));
assert(difference<1e-12,'Representative energy is absent from the transport data.');
fig = plot_current(data.positions,data.transport.currents,energy_index,limits_xy,labels,para_plot);
save_figure(fig,figure_dir,'current_left',para_plot.dpi);

%% Left-injected current centroid and RMS width (Fig. S6j-k)
cuts = data.transport.cuts(:,1,energy_index);
fig = plot_profile(cuts,'y_centroid','Deformed current centroid (Å)',[],labels,para_plot);
save_figure(fig,figure_dir,'current_left_center',para_plot.dpi);
fig = plot_profile(cuts,'sigma_y','RMS current width (Å)',[0,50],labels,para_plot);
save_figure(fig,figure_dir,'current_left_width',para_plot.dpi);

%% Local functions
function fig = plot_strain(grids,maps,labels,opts)
[fig,tiles] = map_layout(opts);
values = vertcat(maps{:});
limits = [min(values,[],'all','omitnan'),max(values,[],'all','omitnan')];
for k = 1:3
    ax = nexttile(tiles);
    im = imagesc(ax,grids{k}.x_A,grids{k}.y_A,maps{k});
    im.AlphaData = isfinite(maps{k});
    axis(ax,'image');
    ax.YDir = 'normal';
    caxis(ax,limits);
    xlabel(ax,'Reference x (Å)');
    if k==1; ylabel(ax,'Reference y (Å)'); end
    style_map(ax,labels{k});
end
colormap(fig,flipud(slanCM('RdYlBu')));
shared_colorbar(ax,'Maximum principal strain (%)');
end

function fig = plot_mass(results,limits_xy,labels,opts)
[fig,tiles] = map_layout(opts);
amplitude = max(cellfun(@(r) max(abs(r.mass(:,1))),results));
for k = 1:3
    ax = nexttile(tiles);
    data = results{k};
    scatter(ax,data.deformed(:,1),data.deformed(:,2),opts.marker_size,data.mass(:,1), ...
        'filled','MarkerEdgeColor','none');
    hold(ax,'on');
    plot(ax,data.line.x_def_A,data.line.y_def_A,'k-','LineWidth',0.8);
    caxis(ax,[-amplitude,amplitude]);
    style_deformed_map(ax,limits_xy,labels{k},k==1);
end
cmap = interp1([0,0.5,1],[20,75,170;248,247,243;220,38,38]/255,linspace(0,1,256).');
colormap(fig,cmap);
cb = shared_colorbar(ax,'Valley mass / t_1');
cb.Ticks = [-amplitude,0,amplitude];
end

function fig = plot_current(positions,currents,q,limits_xy,labels,opts)
[fig,tiles] = map_layout(opts);
left = cellfun(@(j) vecnorm(j,2,2),currents(:,1,:),'UniformOutput',false);
amplitude = max(vertcat(left{:}));
for k = 1:3
    ax = nexttile(tiles);
    xyz = positions{k};
    scatter(ax,xyz(:,1),xyz(:,2),opts.marker_size,left{k,1,q}/amplitude, ...
        'filled','MarkerEdgeColor','none');
    caxis(ax,[0,1]);
    style_deformed_map(ax,limits_xy,labels{k},k==1);
end
colormap(fig,slanCM('inferno'));
cb = shared_colorbar(ax,'J / J_{max}');
cb.Ticks = [0,1];
end

function fig = plot_profile(cuts,key,label,limits,labels,opts)
fig = figure('Visible','off','Units','centimeters','Position',opts.profile_position);
ax = axes(fig);
hold(ax,'on');
styles = {'-','--','--'};
for k = 1:3
    data = cuts{k};
    plot(ax,data.X_ref_A,data.(key),styles{k},'Color',opts.colors(k,:), ...
        'LineWidth',2,'DisplayName',labels{k});
end
if ~isempty(limits); ylim(ax,limits); end
ax.FontSize = 14;
box(ax,'on');
xlabel(ax,'Reference x (Å)');
ylabel(ax,label);
legend(ax,'Location','best');
end

function [fig,tiles] = map_layout(opts)
fig = figure('Visible','off','Units','centimeters','Position',opts.map_position);
tiles = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
end

function style_deformed_map(ax,limits_xy,label,show_y)
axis(ax,'equal');
xlim(ax,limits_xy(:,1).');
ylim(ax,limits_xy(:,2).');
xlabel(ax,'Deformed x (Å)');
if show_y; ylabel(ax,'Deformed y (Å)'); end
style_map(ax,label);
end

function style_map(ax,label)
ax.FontSize = 14;
box(ax,'on');
title(ax,label);
end

function cb = shared_colorbar(ax,label)
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.FontSize = 12;
cb.Label.String = label;
end

function save_figure(fig,directory,name,dpi)
savefig(fig,fullfile(directory,[name '.fig']));
exportgraphics(fig,fullfile(directory,[name '.png']),'Resolution',dpi);
close(fig);
end
