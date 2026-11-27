% Use two-terminal NEGF to compute transmission and local current for four
% combinations of strain and edge Anderson disorder. Plot the ribbon-wide
% current magnitude and atom-resolved current vectors in selected regions.

clear all;
%% Environment and input

diary('ribbon_transport.log');
disp(datetime('now'));
fprintf('MATLAB version: %s\n', version);

basedir_fem = fileparts(mfilename('fullpath'));
repo_root = fileparts(basedir_fem);
addpath(genpath(fullfile(repo_root,'common')));
model_dir = fullfile(repo_root,'model','nanoribbon');

% Number of atoms across the ribbon and unit cells along it.
ribbon_type='zigzag';
ny_Atom=40;
nL=50;
model_title=sprintf('Haldane_nanoribbon_%s_nyAtom_%d_nxL_%d',ribbon_type,ny_Atom,nL);
input_file_name=fullfile(model_dir,sprintf('%s.dat',model_title));
[Natom,coord_ideal,coord_type]=read_lmp_data(input_file_name);
model_title=sprintf('%s_%dx%d',ribbon_type,ny_Atom,nL);
fprintf('Input file: %s\n',input_file_name);

%% Transverse strain and deformed geometry
ysmin=0;
ysmax=0.4;
% Relative transverse positions of the ends of the linear strain ramp.
ysmin_pos=0;
ysmax_pos=1;
strain_mode='linear'; % Use 'square' for a quadratic strain profile.

% Use the reference coordinates to assemble and plot the strained site-current vectors.
map_strained_to_ideal=true;
coord_y=coord_ideal(2,:);

if strcmp(strain_mode,'linear')
    y_min=min(coord_y);
    y_max=max(coord_y);
    L=y_max-y_min;
    y1=y_min+ysmin_pos*L;
    y2=y_min+ysmax_pos*L;
    p=polyfit([y1,y2],[ysmin,ysmax],1);
    a=p(1);
    b=p(2);

    % Choose integration constants that make the displacement continuous.
    C1=0;
    C2=1/2*a*y1^2;
    C3=1/2*a*(y1^2-y2^2);
    y_disp=zeros(size(coord_y));

    idx1=coord_y<=y1;
    idx2=coord_y>y1 & coord_y<=y2;
    idx3=coord_y>y2;
    y_disp(idx1)=ysmin.*coord_y(idx1)+C1;
    y_disp(idx2)=1/2*a.*coord_y(idx2).^2+b.*coord_y(idx2)+C2;
    y_disp(idx3)=ysmax.*coord_y(idx3)+C3;
    output_title=sprintf('linear_ysmin_%s_ysmax_%s_pos1_%s_pos2_%s', ...
        num2str(ysmin),num2str(ysmax),num2str(ysmin_pos),num2str(ysmax_pos));
elseif strcmp(strain_mode,'square')
    % Fit the strain at the two edges and at the center.
    fit_x=[min(coord_y),(min(coord_y)+max(coord_y))/2,max(coord_y)];
    fit_y=[ysmin,ysmax,ysmin];
    p=polyfit(fit_x,fit_y,2);
    p_disp=[1/3*p(1),1/2*p(2),p(3),0];
    y_disp=polyval(p_disp,coord_y);
    output_title=sprintf('square_ysmin_%s_ysmax_%s',num2str(ysmax),num2str(ysmin));
else
    error('Unsupported strain profile: %s',strain_mode);
end

coord_deform=coord_ideal;
coord_deform(2,:)=coord_y+y_disp;
coord_deform_unstrained=coord_ideal;
coord_deform_strained=coord_deform;

%% Model parameters and reference neighbor lists
fprintf('data preprocessing...\n');
tic;
l=1.42;

distance_1N=l;
distance_2N=l*sqrt(3);
distance_3N=l*2;
nearest_distance=[distance_1N,distance_2N,distance_3N];

% The finite device uses open boundaries in both in-plane directions.
A=[3*l,0, 0;...
    0, 1, 0;...
    0, 0, 1];

para_model.coord_ideal=coord_ideal;
para_model.Natom=Natom;
para_model.A=A;
para_model.coord_type=coord_type;

para_compute.periodicity_dims=[0,0];

% Sublattice potential and hopping parameters.
t1=1;
t0=1*t1;
t2=1/3*t1;
t3=0*t1;
phi_0=-pi/3;
t=[t0,t1,t2,t3];

para_model.t=t; para_model.phi_0=phi_0;

%% Scattering region and edge disorder

[neighbor_list_1N,neighbor_list_2N,neighbor_list_3N]=...
    get_all_neighbor_list(para_model,para_compute,nearest_distance);

para_model.neighbor_list_1N=neighbor_list_1N;
para_model.neighbor_list_2N=neighbor_list_2N;
para_model.neighbor_list_3N=neighbor_list_3N;

para_compute.enable_NNN=true;
% The device Hamiltonian is evaluated in real space.
para_compute.kpoint=[0;0;0];

para_model.A_strain=A;
para_compute.beta=3.37;
% Build the clean Hamiltonian for each geometry.
para_model.coord_deform=coord_deform_unstrained;
H_center_clean_unstrained=get_Hamiltonian(para_model,para_compute);

para_model.coord_deform=coord_deform_strained;
H_center_clean_strained=get_Hamiltonian(para_model,para_compute);

% Select atoms near the two physical edges using the reference geometry.
y_boundary_up=max(coord_ideal(2,:));
y_boundary_dw=min(coord_ideal(2,:));

index_edge_down=find(coord_ideal(2,:)-(y_boundary_dw+3*l/2)<0);
index_edge_up=find(coord_ideal(2,:)-(y_boundary_up-3*l/2.1)>0);
index_edge=[index_edge_down,index_edge_up];

% Draw one Anderson on-site disorder sample for both geometries.
W=10*t1;
u_disorder=W*(rand(size(index_edge))-0.5);
u0=zeros(1,size(H_center_clean_unstrained,1));
u0(index_edge)=u_disorder;
U=diag(u0);

H_center_disorder_unstrained=H_center_clean_unstrained+U;
H_center_disorder_strained=H_center_clean_strained+U;

%% Left lead
x_min=min(coord_ideal(1,:));
x_max=max(coord_ideal(1,:));

% The half-infinite lead extends in the negative x direction.
transport_vector=[-1;0;0];

A_lead_left=(sqrt(3)*l)*transport_vector;

index_lead_left=[];
for i = 1:size(coord_ideal,2)
   x=coord_ideal(1,i);
   if x-(x_min+(sqrt(3)*l-0.01))<0
       index_lead_left=[index_lead_left,i];
   end
end

coord_lead_left00=coord_ideal(:,index_lead_left);
coord_lead_left00_deform=coord_deform(:,index_lead_left);

% Evaluate the principal layer and interlayer coupling for each geometry.
[H_left_00_unstrained,H_left_01_unstrained]=get_lead_H(para_model,para_compute,...
    coord_lead_left00,coord_lead_left00,A_lead_left,nearest_distance);
[H_left_00_strained,H_left_01_strained]=get_lead_H(para_model,para_compute,...
    coord_lead_left00,coord_lead_left00_deform,A_lead_left,nearest_distance);

%% Right lead
% The half-infinite lead extends in the positive x direction.
transport_vector=[1;0;0];

A_lead_right=(sqrt(3)*l)*transport_vector;

index_lead_right=[];
for i = 1:size(coord_ideal,2)
   x=coord_ideal(1,i);

   if x-(x_max-(sqrt(3)*l-0.01))>0
       index_lead_right=[index_lead_right,i];
   end

end

coord_lead_right00=coord_ideal(:,index_lead_right);
coord_lead_right00_deform=coord_deform(:,index_lead_right);

% Evaluate the principal layer and interlayer coupling for each geometry.
[H_right_00_unstrained,H_right_01_unstrained]=get_lead_H(para_model,para_compute,...
    coord_lead_right00,coord_lead_right00,A_lead_right,nearest_distance);
[H_right_00_strained,H_right_01_strained]=get_lead_H(para_model,para_compute,...
    coord_lead_right00,coord_lead_right00_deform,A_lead_right,nearest_distance);

%% lead self-energies

% Energy at which the two-terminal transmission and current are evaluated.
E_e=-0.36;
eta=10^-8;
Ez=E_e+1i*eta;

% Compute the lead surface Green functions by Sancho-Rubio decimation.
gs_left_unstrained=get_surface_g(E_e,H_left_00_unstrained,H_left_01_unstrained);
gs_left_strained=get_surface_g(E_e,H_left_00_strained,H_left_01_strained);
gs_right_unstrained=get_surface_g(E_e,H_right_00_unstrained,H_right_01_unstrained);
gs_right_strained=get_surface_g(E_e,H_right_00_strained,H_right_01_strained);

% Embed each lead self-energy in the corresponding sites of the device.
tau_left_unstrained=H_left_01_unstrained';
Sigma_left_unstrained=tau_left_unstrained'*gs_left_unstrained*tau_left_unstrained;

Sigma_total_left_unstrained=zeros(size(H_center_clean_unstrained));
Sigma_total_left_unstrained(index_lead_left,index_lead_left)=Sigma_left_unstrained;

tau_left_strained=H_left_01_strained';
Sigma_left_strained=tau_left_strained'*gs_left_strained*tau_left_strained;
Sigma_total_left_strained=zeros(size(H_center_clean_strained));
Sigma_total_left_strained(index_lead_left,index_lead_left)=Sigma_left_strained;

tau_right_unstrained=H_right_01_unstrained';
Sigma_right_unstrained=tau_right_unstrained'*gs_right_unstrained*tau_right_unstrained;

Sigma_total_right_unstrained=zeros(size(H_center_clean_unstrained));
Sigma_total_right_unstrained(index_lead_right,index_lead_right)=Sigma_right_unstrained;

tau_right_strained=H_right_01_strained';
Sigma_right_strained=tau_right_strained'*gs_right_strained*tau_right_strained;
Sigma_total_right_strained=zeros(size(H_center_clean_strained));
Sigma_total_right_strained(index_lead_right,index_lead_right)=Sigma_right_strained;

%% Calculate current for the four strain and disorder cases

neighbor_1N=neighbor_list_1N{1};
neighbor_1N=vertcat(neighbor_1N{:});
neighbor_2N=neighbor_list_2N{1};
neighbor_2N=vertcat(neighbor_2N{:});
neighbor_3N=neighbor_list_3N{1};
neighbor_3N=vertcat(neighbor_3N{:});
neighbor_all=[neighbor_1N;neighbor_2N(:,1:4);neighbor_3N];

if map_strained_to_ideal
    coord_plot_strained=coord_ideal;
else
    coord_plot_strained=coord_deform_strained;
end

case_info(1).title='clean unstrained';
case_info(1).folder='01';
case_info(1).H_center=H_center_clean_unstrained;
case_info(1).Sigma_left=Sigma_left_unstrained;
case_info(1).Sigma_right=Sigma_right_unstrained;
case_info(1).Sigma_total_left=Sigma_total_left_unstrained;
case_info(1).Sigma_total_right=Sigma_total_right_unstrained;
case_info(1).coord_plot=coord_ideal;
case_info(1).detail_name='detail_edge';

case_info(2).title='clean strained';
case_info(2).folder='02';
case_info(2).H_center=H_center_clean_strained;
case_info(2).Sigma_left=Sigma_left_strained;
case_info(2).Sigma_right=Sigma_right_strained;
case_info(2).Sigma_total_left=Sigma_total_left_strained;
case_info(2).Sigma_total_right=Sigma_total_right_strained;
case_info(2).coord_plot=coord_plot_strained;
case_info(2).detail_name='detail_in';

case_info(3).title='disorder unstrained';
case_info(3).folder='03';
case_info(3).H_center=H_center_disorder_unstrained;
case_info(3).Sigma_left=Sigma_left_unstrained;
case_info(3).Sigma_right=Sigma_right_unstrained;
case_info(3).Sigma_total_left=Sigma_total_left_unstrained;
case_info(3).Sigma_total_right=Sigma_total_right_unstrained;
case_info(3).coord_plot=coord_ideal;
case_info(3).detail_name='detail_edge';

case_info(4).title='disorder strained';
case_info(4).folder='04';
case_info(4).H_center=H_center_disorder_strained;
case_info(4).Sigma_left=Sigma_left_strained;
case_info(4).Sigma_right=Sigma_right_strained;
case_info(4).Sigma_total_left=Sigma_total_left_strained;
case_info(4).Sigma_total_right=Sigma_total_right_strained;
case_info(4).coord_plot=coord_plot_strained;
case_info(4).detail_name='detail_in';

current_results=cell(1,length(case_info));
current_plots=cell(1,length(case_info));

for i_case=1:length(case_info)
    current_results{i_case}=calculate_current_case(...
        case_info(i_case).title,case_info(i_case).H_center,Ez,...
        case_info(i_case).Sigma_total_left,case_info(i_case).Sigma_total_right,...
        case_info(i_case).Sigma_left,case_info(i_case).Sigma_right,...
        index_lead_left,index_lead_right,neighbor_all,case_info(i_case).coord_plot,Natom);

    current_plots{i_case}=prepare_current_plot_data(...
        case_info(i_case).coord_plot,current_results{i_case}.j_current);
end

% Use one color range for all maps and one raw-current scale for all zooms.
all_J_mag=[];
all_J_raw=[];
for i_case=1:length(current_plots)
    all_J_mag=[all_J_mag;current_plots{i_case}.J_mag_grid(:)]; %#ok<AGROW>
    all_J_raw=[all_J_raw;current_plots{i_case}.J_mag_raw(:)]; %#ok<AGROW>
end

all_J_mag=all_J_mag(~isnan(all_J_mag));
if isempty(all_J_mag) || max(all_J_mag)==0
    common_clim=[0,1];
else
    common_clim=[0,max(all_J_mag)];
end

all_J_raw=all_J_raw(~isnan(all_J_raw));
if isempty(all_J_raw)
    common_max_J=1;
else
    common_max_J=max(all_J_raw);
end
if common_max_J==0
    common_max_J=1;
end

%% Export current maps and atom-resolved zooms

zoom_edge_size=[6,6];
zoom_bulk_size=[6,6];
zoom_arrow_scale=2/common_max_J;

% Choose the x position and a transverse center for each zoom window.
x_section_clean=19;
x_section_disorder=19;
y_edge_reference=37.5;
y_bulk_reference=0.5*(min(coord_ideal(2,:))+max(coord_ideal(2,:)));
[~,index_edge_reference]=min(abs(coord_ideal(2,:)-y_edge_reference));
[~,index_bulk_reference]=min(abs(coord_ideal(2,:)-y_bulk_reference));

map_titles={'Unstrained ribbon without disorder', ...
    'Strained ribbon without disorder', ...
    'Unstrained ribbon with edge disorder', ...
    'Strained ribbon with edge disorder'};
zoom_titles={'Edge channel without disorder', ...
    'Interior channel without disorder', ...
    'Edge channel with disorder', ...
    'Interior channel with disorder'};

for i_case=1:length(case_info)
    save_path = fullfile(basedir_fem,'results','transport',model_title,...
        sprintf('t0_%s_t1_%s_t2_%s_t3_%s_phi_%spi',num2str(t0),num2str(t1),num2str(t2),num2str(t3),num2str(phi_0/pi)),...
        sprintf('%s',output_title),case_info(i_case).folder);

    if i_case<=2
        x_section=x_section_clean;
    else
        x_section=x_section_disorder;
    end

    if i_case==1 || i_case==3
        zoom_size=zoom_edge_size;
        zoom_center=[x_section,case_info(i_case).coord_plot(2,index_edge_reference)];
        if i_case==1
            atom_arrow_scale=zoom_arrow_scale*2;
        else
            atom_arrow_scale=zoom_arrow_scale*0.8;
        end
    else
        zoom_size=zoom_bulk_size;
        zoom_center=[x_section,case_info(i_case).coord_plot(2,index_bulk_reference)];
        atom_arrow_scale=zoom_arrow_scale*6;
    end

    coordinate_frame='Reference';
    if ~map_strained_to_ideal && (i_case==2 || i_case==4)
        coordinate_frame='Deformed';
    end
    plot_current_map_case(current_plots{i_case},common_clim(2),save_path,...
        map_titles{i_case},coordinate_frame);
    plot_current_zoom_atoms_rect(current_plots{i_case},zoom_center,zoom_size,...
        atom_arrow_scale,save_path,zoom_titles{i_case},coordinate_frame,...
        sprintf('%s_atoms.png',case_info(i_case).detail_name),...
        sprintf('%s_atoms.fig',case_info(i_case).detail_name));
end

diary off

%% Local functions
function result=calculate_current_case(case_title,H_center_case,Ez,...
    Sigma_total_left,Sigma_total_right,Sigma_left,Sigma_right,...
    index_lead_left,index_lead_right,neighbor_all,coord_current,Natom)

fprintf('calculating current: %s\n',case_title);

% Physical constants and the current prefactor used in the model.
e_charge = 1.60217663e-19; % C
h_const  = 4.135667696*10^-15; % eV*s
pref_vec = 4 * e_charge / h_const;

% Retarded and advanced device Green functions.
I=eye(size(H_center_case));

fprintf('calculating retarded green function...\n');
tic;
green_r=(Ez*I-H_center_case-Sigma_total_left-Sigma_total_right)\I;
green_a=green_r';
toc;
fprintf('completed\n');

% Two-terminal transmission for left and right injection.
Gamma_L=1i*(Sigma_left-Sigma_left');
Gamma_R=1i*(Sigma_right-Sigma_right');

G_Lr=green_r(index_lead_left,index_lead_right);
G_Rl=green_r(index_lead_right,index_lead_left);

Transmission_l2r=real(trace(Gamma_R*G_Rl*Gamma_L*G_Rl'));
fprintf('%s Transmission_l2r=%s\n',case_title,num2str(Transmission_l2r));

Transmission_r2l=real(trace(Gamma_L*G_Lr*Gamma_R*G_Lr'));
fprintf('%s Transmission_r2l=%s\n',case_title,num2str(Transmission_r2l));

% The current maps use left injection only.
f_left=1;
f_right=0;

Gamma_left_total=1i*(Sigma_total_left-Sigma_total_left');
Gamma_right_total=1i*(Sigma_total_right-Sigma_total_right');

Sigma_lesser=(f_left*Gamma_left_total+f_right*Gamma_right_total);
green_lesser=green_r*Sigma_lesser*green_a;
% Weight each directed bond current by its bond vector in the selected geometry.
j_bond=pref_vec*imag( (H_center_case.').*green_lesser );

j_current = zeros(3, Natom); % current vector on each lattice site [Jx, Jy]

for m=1:size(neighbor_all,1)
    i_atom = neighbor_all(m, 1);
    j_atom = neighbor_all(m, 2);

    current_val = j_bond(i_atom, j_atom);
    vec_ij = coord_current(:,j_atom) - coord_current(:,i_atom);
    j_current(:,i_atom) = j_current(:,i_atom) + current_val * vec_ij;
end
fprintf('%s current calculate completed\n',case_title);

result.case_title=case_title;
result.Transmission_l2r=Transmission_l2r;
result.Transmission_r2l=Transmission_r2l;
result.j_current=j_current;

end

function plot_data=prepare_current_plot_data(coord_ideal,j_current)

Jx_raw = j_current(1, :);
Jy_raw = j_current(2, :);

x = coord_ideal(1, :);
y = coord_ideal(2, :);

% Smooth the two in-plane current components before computing their magnitude.
grid_res=300;
sigma=1.42*1.2;
index_bound=boundary(x',y',0);
x_grid=linspace(min(x),max(x),grid_res);
y_grid=linspace(min(y),max(y),grid_res);
[X_grid,Y_grid]=meshgrid(x_grid,y_grid);
in_mask=inpolygon(X_grid,Y_grid,x(index_bound),y(index_bound));

Jx_grid=zeros(grid_res,grid_res);
Jy_grid=zeros(grid_res,grid_res);
for k=1:length(x)
    dist2_grid=(X_grid-x(k)).^2+(Y_grid-y(k)).^2;
    weight=exp(-dist2_grid/(2*sigma^2));
    Jx_grid=Jx_grid+Jx_raw(k)*weight;
    Jy_grid=Jy_grid+Jy_raw(k)*weight;
end

J_mag_grid=sqrt(Jx_grid.^2+Jy_grid.^2);
J_mag_grid(~in_mask)=NaN;
J_mag_raw = sqrt(Jx_raw.^2 + Jy_raw.^2);

plot_data.x=x;
plot_data.y=y;
plot_data.Jx_raw=Jx_raw;
plot_data.Jy_raw=Jy_raw;
plot_data.J_mag_raw=J_mag_raw;
plot_data.X_grid=X_grid;
plot_data.Y_grid=Y_grid;
plot_data.J_mag_grid=J_mag_grid;
plot_data.max_J=max(J_mag_raw);
plot_data.sublattice_A=assign_sublattice_from_bottom(x,y);

end

function plot_current_map_case(plot_data,shared_current_max,save_path,plot_title,coordinate_frame)
fig=figure('unit','centimeters','Position',[3,5,14,7]);
hold on;

% Scale the displayed magnitude by the maximum shared across all four cases.
h=pcolor(plot_data.X_grid,plot_data.Y_grid,plot_data.J_mag_grid/shared_current_max);
shading interp;
set(h,'EdgeColor','none');
colormap(slanCM('inferno'));
caxis([0,1]);
axis equal;

ax=gca;
set(ax,'FontSize',14,'LabelFontSizeMultiplier',1,'TitleFontSizeMultiplier',1);
cb=colorbar(ax);
cb.Ticks=[0,0.5,1];
cb.FontSize=12;
cb.Label.Interpreter='latex';
cb.Label.String='$J/J_{\max}$';
cb.Label.FontSize=12;

% Use the original view with four unit cells cropped at each lead end.
cell_size=1.42;
num_neglect_cell=4;
xlim([min(plot_data.x)+cell_size*sqrt(3)*num_neglect_cell, ...
    max(plot_data.x)-cell_size*sqrt(3)*num_neglect_cell]);
ylim([min(plot_data.y),max(plot_data.y)]);
xlabel(ax,[coordinate_frame,' x (',char(197),')'],'Interpreter','none');
ylabel(ax,[coordinate_frame,' y (',char(197),')'],'Interpreter','none');
title(ax,plot_title,'Interpreter','none');
ax.Position=[0.13,0.16,0.72,0.73];
cb.Position=[0.88,0.19,0.025,0.64];
box on;

if ~isfolder(save_path)
    mkdir(save_path);
end
exportgraphics(fig,fullfile(save_path,'current.png'),'Resolution',1000);
savefig(fig,fullfile(save_path,'current.fig'));
close(fig)
end

function plot_current_zoom_atoms_rect(plot_data,zoom_center,zoom_size,...
    arrow_scale,save_path,plot_title,coordinate_frame,PNGfile_name,FIGfile_name)

xlim_zoom=[zoom_center(1)-zoom_size(1)/2,zoom_center(1)+zoom_size(1)/2];
ylim_zoom=[zoom_center(2)-zoom_size(2)/2,zoom_center(2)+zoom_size(2)/2];

fig = figure('unit','centimeters','Position',[13, 5, 13, 13]);
hold on;

idx_zoom = (plot_data.x >= xlim_zoom(1) & plot_data.x <= xlim_zoom(2)) & ...
           (plot_data.y >= ylim_zoom(1) & plot_data.y <= ylim_zoom(2));

idx_A = idx_zoom & plot_data.sublattice_A;
idx_B = idx_zoom & ~plot_data.sublattice_A;

% Use the same red marker style for both sublattices.
scatter(plot_data.x(idx_A),plot_data.y(idx_A),30,'r','filled');
scatter(plot_data.x(idx_B),plot_data.y(idx_B),30,'r','filled');

idx_arrow = idx_zoom & (plot_data.J_mag_raw > plot_data.max_J * 0.001);

arrow_start=[plot_data.x(idx_arrow).',plot_data.y(idx_arrow).'];
arrow_stop=[(plot_data.x(idx_arrow)+plot_data.Jx_raw(idx_arrow)*arrow_scale).',...
            (plot_data.y(idx_arrow)+plot_data.Jy_raw(idx_arrow)*arrow_scale).'];
vectors=arrow_stop-arrow_start;
lengths_physical=sqrt(sum(vectors.^2,2));
scale_factor=15;
dynamic_lengths=lengths_physical*scale_factor;
dynamic_widths=lengths_physical/max(lengths_physical)*1.5;

axis equal;
box on;

xlim(xlim_zoom);
ylim(ylim_zoom);
axis manual;
ax_zoom=gca;
ax_zoom.Position=[0.16,0.14,0.78,0.77];

if ~isempty(arrow_start)
    % Use the shared arrow function to control shaft and head geometry.
    arrow_handles=arrow(arrow_start,arrow_stop,...
        'Length',dynamic_lengths,...
        'BaseAngle',90,'TipAngle',20,'Width',dynamic_widths,...
        'EdgeColor','k','FaceColor','k','LineWidth',1.2);
    set(arrow_handles,'Clipping','on');
end

xlim(xlim_zoom);
ylim(ylim_zoom);

ax_zoom.LineWidth=1.5;
ax_zoom.FontSize=14;
xlabel(ax_zoom,[coordinate_frame,' x (',char(197),')'],'Interpreter','none');
ylabel(ax_zoom,[coordinate_frame,' y (',char(197),')'],'Interpreter','none');
title(ax_zoom,plot_title,'Interpreter','none');
set(ax_zoom, 'Color', 'w');
set(gcf, 'Color', 'w');
set(gcf, 'InvertHardcopy', 'off');

if ~isfolder(save_path)
    mkdir(save_path);
end

exportgraphics(fig, fullfile(save_path, PNGfile_name), 'Resolution', 1000);
savefig(fig, fullfile(save_path, FIGfile_name));
close(fig)
end

function sublattice_A=assign_sublattice_from_bottom(x,y)

CC_bond=1.42;
neighbor_tol=0.2*CC_bond;
bottom_tol=0.25*CC_bond;
Natom=length(x);

% Seed sublattice A from the bottom atomic row.
sublattice_type=nan(1,Natom);
bottom_idx=find(abs(y-min(y))<bottom_tol);
sublattice_type(bottom_idx)=1;
frontier=bottom_idx(:).';

while ~isempty(frontier)
    i_atom=frontier(1);
    frontier(1)=[];

    dx=x-x(i_atom);
    dy=y-y(i_atom);
    dist=sqrt(dx.^2+dy.^2);
    neighbor_idx=find(abs(dist-CC_bond)<neighbor_tol);

    for j_atom=neighbor_idx
        if isnan(sublattice_type(j_atom))
            sublattice_type(j_atom)=1-sublattice_type(i_atom);
            frontier=[frontier,j_atom];
        end
    end
end

% Assign any unvisited sites by row parity for plotting.
if any(isnan(sublattice_type))
    y_row=round((y-min(y))/(sqrt(3)/2*CC_bond));
    sublattice_type(isnan(sublattice_type))=mod(y_row(isnan(sublattice_type)),2)==0;
end

sublattice_A=(sublattice_type==1);

end

function gs=get_surface_g(E_e,H00,H01)

% Initialize the complex energy and principal-layer identity matrix.
eta=10^-8;
Ez=E_e+1i*eta;
I=eye(size(H00));

% Start with the intra-layer and interlayer Hamiltonian blocks.
h=H01;
h_tilde=H01';
Es=Ez*I-H00;
Eb=Ez*I-H00;

% Iterate until the renormalized coupling falls below the tolerance.
max_iter=100;
tol=10^-12;

for lambda=1:max_iter

    g=Eb\I;

    h_curr=h;
    h_tilde_curr=h_tilde;

    h=h_curr*g*h_curr;
    h_tilde=h_tilde_curr*g*h_tilde_curr;

    % Renormalize the surface block in the direction of the semi-infinite lead.
    Es=Es-h_curr*g*h_tilde_curr;

    % The bulk block receives contributions from both adjacent layers.
    Eb=Eb-h_curr*g*h_tilde_curr-h_tilde_curr*g*h_curr;
    if norm(h)<tol
        break
    end

end

gs=Es\I;

end

function H=get_Hamiltonian(para_model,para_compute)

% Reference and deformed geometry and strain-dependent hopping.
hopping_energy = para_model.t;
A = para_model.A;
A_strain = para_model.A_strain;
coord_ideal = para_model.coord_ideal;
coord_deform = para_model.coord_deform;
Natom = para_model.Natom;
coord_type = para_model.coord_type;
neighbor_list_1N=para_model.neighbor_list_1N;
neighbor_list_2N=para_model.neighbor_list_2N;
neighbor_list_3N=para_model.neighbor_list_3N;
phi_0=para_model.phi_0;

beta = para_compute.beta;
% The next-nearest-neighbor contribution is optional.
if isfield(para_compute, 'enable_NNN')
    enable_NNN = para_compute.enable_NNN;
else
    enable_NNN = false;
end

kpoint=para_compute.kpoint;

    H=zeros(Natom,Natom);
    k=[kpoint(1);kpoint(2);kpoint(3)];

    % Opposite on-site potentials on the two sublattices.
    t0=hopping_energy(1);
    for n=1:Natom

        if coord_type(n)==1
            H(n,n)=H(n,n)+t0;
        else
            H(n,n)=H(n,n)-t0;
        end

    end

    % Nearest-neighbor hopping.
    t1=hopping_energy(2);
    for n_1N=1:size(neighbor_list_1N,2)
        neighbor_1N=neighbor_list_1N{n_1N};
        neighbor_1N=vertcat(neighbor_1N{:});
        for n=1:size(neighbor_1N,1)

            i_atom=neighbor_1N(n,1);
            j_atom=neighbor_1N(n,2);

            index_offset_x=neighbor_1N(n,3);
            index_offset_y=neighbor_1N(n,4);

            % Reference bond with the periodic image offset.
            Rcoord_offset=coord_ideal(:,j_atom)-coord_ideal(:,i_atom)+...
                index_offset_x*A(:,1)+index_offset_y*A(:,2);
            % Deformed bond with the periodic image offset.
            Rcoord_deform_offset=coord_deform(:,j_atom)-coord_deform(:,i_atom)+...
                index_offset_x*A_strain(:,1)+index_offset_y*A_strain(:,2);

            phase= k.'*Rcoord_deform_offset;

            strain_d=norm(Rcoord_deform_offset);
            aCC=norm(Rcoord_offset);
            modified_t1=t1*exp( -beta*( strain_d/aCC - 1 ) );

            H(i_atom,j_atom)=H(i_atom,j_atom) + exp( 1i*phase )*modified_t1;
        end
    end

    % Next-nearest-neighbor hopping and the Haldane phase.
    if enable_NNN
        if isempty(neighbor_list_2N) && size(neighbor_list_2N, 2) ~= 5
        else
            t2=hopping_energy(3);

            for n_2N=1:size(neighbor_list_2N,2)
                neighbor_2N=neighbor_list_2N{n_2N};
                neighbor_2N=vertcat(neighbor_2N{:});

                for n=1:size(neighbor_2N,1)

                    i_atom=neighbor_2N(n,1);
                    j_atom=neighbor_2N(n,2);
                    index_offset_x=neighbor_2N(n,3);
                    index_offset_y=neighbor_2N(n,4);
                    nu=neighbor_2N(n,5);

                    % Reference bond vector.
                    Rcoord_offset=coord_ideal(:,j_atom)-coord_ideal(:,i_atom)+...
                        index_offset_x*A(:,1)+index_offset_y*A(:,2);
                    % Deformed bond vector.
                    Rcoord_deform_offset=coord_deform(:,j_atom)-coord_deform(:,i_atom)+...
                        index_offset_x*A(:,1)+index_offset_y*A(:,2);

                    phase= k.'*Rcoord_deform_offset;
                    phi=nu*phi_0;

                    strain_d=norm(Rcoord_deform_offset);
                    aCC=norm(Rcoord_offset);
                    modified_t2=t2*exp( -beta*( strain_d/aCC - 1 ) );
                    H(i_atom,j_atom)=H(i_atom,j_atom) + exp( 1i*phase )*exp( 1i*phi )*modified_t2;
                end
            end
        end
    end

    % Third-nearest-neighbor hopping.
    t3=hopping_energy(4);
    for n_3N=1:size(neighbor_list_3N,2)
        neighbor_3N=neighbor_list_3N{n_3N};
        neighbor_3N=vertcat(neighbor_3N{:});
        for n=1:size(neighbor_3N,1)

            i_atom=neighbor_3N(n,1);
            j_atom=neighbor_3N(n,2);

            index_offset_x=neighbor_3N(n,3);
            index_offset_y=neighbor_3N(n,4);

            % Reference bond vector.
            Rcoord_offset=coord_ideal(:,j_atom)-coord_ideal(:,i_atom)+...
                index_offset_x*A(:,1)+index_offset_y*A(:,2);
            % Deformed bond vector.
            Rcoord_deform_offset=coord_deform(:,j_atom)-coord_deform(:,i_atom)+...
                index_offset_x*A_strain(:,1)+index_offset_y*A_strain(:,2);

            phase= k.'*Rcoord_deform_offset;

            strain_d=norm(Rcoord_deform_offset);
            aCC=norm(Rcoord_offset);
            modified_t3=t3*exp( -beta*( strain_d/aCC - 1 ) );

            H(i_atom,j_atom)=H(i_atom,j_atom) + exp( 1i*phase )*modified_t3;
        end
    end

    % Remove roundoff asymmetry in the assembled Hamiltonian.
    H=1/2*(H+H');

end

function [Natom,coord_data,coord_type]=read_lmp_data(filename)
% Read atomic coordinates and types from a LAMMPS atomic data file.
fid=fopen(filename,'r');
if fid<0
    error('Cannot open the nanoribbon data file: %s',filename);
end
file_cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>

Natom=[];
line=fgetl(fid);
while ischar(line) && ~contains(line,'Atoms')
    if contains(line,'atoms')
        matches=regexp(line,'[-+]?[0-9]*\.?[0-9]+','match');
        temp_vector=str2double(matches);
        Natom=temp_vector(1);
    end
    line=fgetl(fid);
end
if isempty(Natom) || ~ischar(line)
    error('Missing the atom count or Atoms section in %s.',filename);
end

% Skip blank lines before the first atom record.
line=fgetl(fid);
while ischar(line) && isempty(strtrim(line))
    line=fgetl(fid);
end

coord_info=zeros(5,Natom);
for i=1:Natom
    if ~ischar(line)
        error('Unexpected end of the Atoms section in %s.',filename);
    end
    coord_info(:,i)=str2num(line); %#ok<ST2NM>
    line=fgetl(fid);
end
coord_type=coord_info(2,:);
coord_data=coord_info(3:5,:);
end

function Neighbors_1N=buildNeighborListPeriodic_1N(para_model,para_compute)

% Find nearest neighbors with a cell list. Each bond row is [i, j, dx, dy].

coord_ideal=para_model.coord_ideal;
A=para_model.A;
periodicity_dims=para_compute.periodicity_dims;
Natom = size(coord_ideal,2);
cutoff_radius_1N=para_compute.cutoff_radius_1N;

tolerance=1e-3;

% Set up the cell list in the reference geometry.

x_min=min(coord_ideal(1,:));x_max=max(coord_ideal(1,:));
y_min=min(coord_ideal(2,:));y_max=max(coord_ideal(2,:));

vertex=[0*A(:,1)+0*A(:,2),...
        1*A(:,1)+0*A(:,2),...
        1*A(:,1)+1*A(:,2),...
        0*A(:,1)+1*A(:,2)];

cell_x_min=min(x_min,min(vertex(1,:)))-cutoff_radius_1N*1.1;
cell_x_max=max(x_max,max(vertex(1,:)))+cutoff_radius_1N*1.1;
cell_y_min=min(y_min,min(vertex(2,:)))-cutoff_radius_1N*1.1;
cell_y_max=max(y_max,max(vertex(2,:)))+cutoff_radius_1N*1.1;

Lx=cell_x_max-cell_x_min;
Ly=cell_y_max-cell_y_min;

L_cell=cutoff_radius_1N;
Nx_cell=floor(Lx/L_cell)+1;
Ny_cell=floor(Ly/L_cell)+1;
Cells=cell(Nx_cell,Ny_cell);

% Include periodic images only along enabled directions.
offset_x_range=0;
if periodicity_dims(1)==1
    offset_x_range=[-1,0,1];
end

offset_y_range=0;
if periodicity_dims(2)==1
    offset_y_range=[-1,0,1];
end

% Add each site and its periodic images to the cell list.
for i=1:Natom

    for index_offset_x=offset_x_range
        for index_offset_y=offset_y_range
           coord_offset=coord_ideal(:,i)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

           ix_cell=floor((coord_offset(1)-cell_x_min)/L_cell)+1;
           iy_cell=floor((coord_offset(2)-cell_y_min)/L_cell)+1;

           if ix_cell>0 && ix_cell<=Nx_cell && iy_cell>0 && iy_cell<=Ny_cell
               Cells{ix_cell,iy_cell}=[Cells{ix_cell,iy_cell};i,index_offset_x,index_offset_y];
           end

        end
    end

end

% Search each site's cell and adjacent cells.
Neighbors_1N=cell(Natom,1);

for i_atom=1:Natom
    coord_i=coord_ideal(:,i_atom);

    ix_cell=floor((coord_ideal(1,i_atom)-cell_x_min)/L_cell)+1;
    iy_cell=floor((coord_ideal(2,i_atom)-cell_y_min)/L_cell)+1;

    neighbor_ix_cell=max(1,ix_cell-1):min(Nx_cell,ix_cell+1);
    neighbor_iy_cell=max(1,iy_cell-1):min(Ny_cell,iy_cell+1);

    candidate_cells=Cells(neighbor_ix_cell,neighbor_iy_cell);

    candidate_info=vertcat(candidate_cells{:});

    for j=1:size(candidate_info,1)
        j_atom=candidate_info(j,1);
        if i_atom>=j_atom
            continue;
        end
        index_offset_x=candidate_info(j,2);
        index_offset_y=candidate_info(j,3);
        coord_j=coord_ideal(:,j_atom)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

        dist_1N=norm(coord_j-coord_i);

        if abs(dist_1N - cutoff_radius_1N) < tolerance
            Neighbors_1N{i_atom}=[Neighbors_1N{i_atom};i_atom, j_atom, index_offset_x, index_offset_y];
            Neighbors_1N{j_atom}=[Neighbors_1N{j_atom};j_atom, i_atom,-index_offset_x,-index_offset_y];
        end
    end
end

end

function Neighbors_2N=buildNeighborListPeriodic_2N(para_model,para_compute)

% Find next-nearest neighbors and include the Haldane phase sign in each bond row.

coord_ideal=para_model.coord_ideal;
Natom = para_model.Natom;
A=para_model.A;
% Use the nearest-neighbor shell to identify the hopping direction.
Neighbors_1N=para_model.neighbor_list_1N{1};
periodicity_dims=para_compute.periodicity_dims;

cutoff_radius_1N=para_compute.cutoff_radius_1N;

cutoff_radius_2N=para_compute.cutoff_radius_2N;

tolerance=1e-3;

% Set up the cell list in the reference geometry.

x_min=min(coord_ideal(1,:));x_max=max(coord_ideal(1,:));
y_min=min(coord_ideal(2,:));y_max=max(coord_ideal(2,:));

vertex=[0*A(:,1)+0*A(:,2),...
        1*A(:,1)+0*A(:,2),...
        1*A(:,1)+1*A(:,2),...
        0*A(:,1)+1*A(:,2)];

cell_x_min=min(x_min,min(vertex(1,:)))-cutoff_radius_2N*1.1;
cell_x_max=max(x_max,max(vertex(1,:)))+cutoff_radius_2N*1.1;
cell_y_min=min(y_min,min(vertex(2,:)))-cutoff_radius_2N*1.1;
cell_y_max=max(y_max,max(vertex(2,:)))+cutoff_radius_2N*1.1;

Lx=cell_x_max-cell_x_min;
Ly=cell_y_max-cell_y_min;

L_cell=cutoff_radius_2N;
Nx_cell=floor(Lx/L_cell)+1;
Ny_cell=floor(Ly/L_cell)+1;
Cells=cell(Nx_cell,Ny_cell);

% Include periodic images only along enabled directions.
offset_x_range=0;
if periodicity_dims(1)==1
    offset_x_range=[-1,0,1];
end

offset_y_range=0;
if periodicity_dims(2)==1
    offset_y_range=[-1,0,1];
end

% Add each site and its periodic images to the cell list.
for i=1:Natom

    for index_offset_x=offset_x_range
        for index_offset_y=offset_y_range
           coord_offset=coord_ideal(:,i)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

           ix_cell=floor((coord_offset(1)-cell_x_min)/L_cell)+1;
           iy_cell=floor((coord_offset(2)-cell_y_min)/L_cell)+1;

           if ix_cell>0 && ix_cell<=Nx_cell && iy_cell>0 && iy_cell<=Ny_cell
               Cells{ix_cell,iy_cell}=[Cells{ix_cell,iy_cell};i,index_offset_x,index_offset_y];
           end

        end
    end

end

% Search each site's cell and adjacent cells.
Neighbors_2N=cell(Natom,1);

for i_atom=1:Natom
    coord_i=coord_ideal(:,i_atom);

    ix_cell=floor((coord_ideal(1,i_atom)-cell_x_min)/L_cell)+1;
    iy_cell=floor((coord_ideal(2,i_atom)-cell_y_min)/L_cell)+1;

    neighbor_ix_cell=max(1,ix_cell-1):min(Nx_cell,ix_cell+1);
    neighbor_iy_cell=max(1,iy_cell-1):min(Ny_cell,iy_cell+1);

    candidate_cells=Cells(neighbor_ix_cell,neighbor_iy_cell);

    candidate_info=vertcat(candidate_cells{:});

    for j=1:size(candidate_info,1)
        j_atom=candidate_info(j,1);

        index_offset_x=candidate_info(j,2);
        index_offset_y=candidate_info(j,3);
        coord_j=coord_ideal(:,j_atom)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

        dist_2N=norm(coord_j-coord_i);
        if abs(dist_2N - cutoff_radius_2N) < tolerance
            % Find a common nearest neighbor along the two-step path.
            neighbor_i=Neighbors_1N{i_atom};
            for n_neighbor_i=1:size(neighbor_i,1)
                k_atom=neighbor_i(n_neighbor_i,2);
                offset_k_x=neighbor_i(n_neighbor_i,3);
                offset_k_y=neighbor_i(n_neighbor_i,4);
                offset_vector=offset_k_x*A(:,1)+offset_k_y*A(:,2);
                coord_k=coord_ideal(:,k_atom)+offset_vector;
                dist_1N=norm(coord_k-coord_j);

                if abs(dist_1N-cutoff_radius_1N) < tolerance
                    vec1=coord_k-coord_i;
                    vec2=coord_j-coord_k;

                    cross_z=cross(vec1,vec2);
                    % Clockwise paths have nu=+1 and counterclockwise paths have nu=-1.
                    nu=-sign(cross_z(3));
                    Neighbors_2N{i_atom}=[Neighbors_2N{i_atom};i_atom, j_atom, index_offset_x, index_offset_y, nu];
                    break;
                end
            end

        end

    end
end

end

function Neighbors_3N=buildNeighborListPeriodic_3N(para_model,para_compute)

% Find third-nearest neighbors with a cell list in the reference geometry.

coord_ideal=para_model.coord_ideal;
A=para_model.A;
periodicity_dims=para_compute.periodicity_dims;
Natom = size(coord_ideal,2);
cutoff_radius_3N=para_compute.cutoff_radius_3N;

tolerance=1e-3;

% Set up the cell list in the reference geometry.

x_min=min(coord_ideal(1,:));x_max=max(coord_ideal(1,:));
y_min=min(coord_ideal(2,:));y_max=max(coord_ideal(2,:));

vertex=[0*A(:,1)+0*A(:,2),...
        1*A(:,1)+0*A(:,2),...
        1*A(:,1)+1*A(:,2),...
        0*A(:,1)+1*A(:,2)];

cell_x_min=min(x_min,min(vertex(1,:)))-cutoff_radius_3N*1.1;
cell_x_max=max(x_max,max(vertex(1,:)))+cutoff_radius_3N*1.1;
cell_y_min=min(y_min,min(vertex(2,:)))-cutoff_radius_3N*1.1;
cell_y_max=max(y_max,max(vertex(2,:)))+cutoff_radius_3N*1.1;

Lx=cell_x_max-cell_x_min;
Ly=cell_y_max-cell_y_min;

L_cell=cutoff_radius_3N;
Nx_cell=floor(Lx/L_cell)+1;
Ny_cell=floor(Ly/L_cell)+1;
Cells=cell(Nx_cell,Ny_cell);

% Include periodic images only along enabled directions.
offset_x_range=0;
if periodicity_dims(1)==1
    offset_x_range=[-1,0,1];
end

offset_y_range=0;
if periodicity_dims(2)==1
    offset_y_range=[-1,0,1];
end

% Add each site and its periodic images to the cell list.
for i=1:Natom

    for index_offset_x=offset_x_range
        for index_offset_y=offset_y_range
           coord_offset=coord_ideal(:,i)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

           ix_cell=floor((coord_offset(1)-cell_x_min)/L_cell)+1;
           iy_cell=floor((coord_offset(2)-cell_y_min)/L_cell)+1;

           if ix_cell>0 && ix_cell<=Nx_cell && iy_cell>0 && iy_cell<=Ny_cell
               Cells{ix_cell,iy_cell}=[Cells{ix_cell,iy_cell};i,index_offset_x,index_offset_y];
           end

        end
    end

end

% Search each site's cell and adjacent cells.
Neighbors_3N=cell(Natom,1);

for i_atom=1:Natom
    coord_i=coord_ideal(:,i_atom);

    ix_cell=floor((coord_ideal(1,i_atom)-cell_x_min)/L_cell)+1;
    iy_cell=floor((coord_ideal(2,i_atom)-cell_y_min)/L_cell)+1;

    neighbor_ix_cell=max(1,ix_cell-1):min(Nx_cell,ix_cell+1);
    neighbor_iy_cell=max(1,iy_cell-1):min(Ny_cell,iy_cell+1);

    candidate_cells=Cells(neighbor_ix_cell,neighbor_iy_cell);

    candidate_info=vertcat(candidate_cells{:});

    for j=1:size(candidate_info,1)
        j_atom=candidate_info(j,1);
        if i_atom>=j_atom
            continue;
        end
        index_offset_x=candidate_info(j,2);
        index_offset_y=candidate_info(j,3);
        coord_j=coord_ideal(:,j_atom)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

        dist_3N=norm(coord_j-coord_i);

        if abs(dist_3N - cutoff_radius_3N) < tolerance
            Neighbors_3N{i_atom}=[Neighbors_3N{i_atom};i_atom, j_atom, index_offset_x, index_offset_y];
            Neighbors_3N{j_atom}=[Neighbors_3N{j_atom};j_atom, i_atom,-index_offset_x,-index_offset_y];
        end
    end
end

end

function [neighbor_list_1N,neighbor_list_2N,neighbor_list_3N]=get_all_neighbor_list(para_model,para_compute,nearest_distance)

distance_1N=nearest_distance(1);
distance_2N=nearest_distance(2);
distance_3N=nearest_distance(3);

neighbor_list_1N={};
for i=1:size(distance_1N)
    para_compute.cutoff_radius_1N=distance_1N(i);
    neighbor_list_1N{i}=buildNeighborListPeriodic_1N(para_model,para_compute);
end
    para_model.neighbor_list_1N=neighbor_list_1N;

neighbor_list_2N={};
for i=1:size(distance_2N)
    para_compute.cutoff_radius_2N=distance_2N(i);
    neighbor_list_2N{i}=buildNeighborListPeriodic_2N(para_model,para_compute);
end
    para_model.neighbor_list_2N=neighbor_list_2N;

neighbor_list_3N={};
for i=1:size(distance_3N)
    para_compute.cutoff_radius_3N=distance_3N(i);
    neighbor_list_3N{i}=buildNeighborListPeriodic_3N(para_model,para_compute);
end

end

function [H_00,H_01]=get_lead_H(para_model,para_compute,coord_lead00,coord_lead00_deform,A_lead,nearest_distance)

Natom_lead = size(coord_lead00, 2);

% Build three layers to retain the full neighbor environment of the middle layer.

% Reference coordinates for layers -1, 0, and 1.
coord_lead_m1 = coord_lead00 - A_lead(:,1);
coord_lead_11 = coord_lead00 + A_lead(:,1);
coord_lead_all = [coord_lead_m1, coord_lead00, coord_lead_11];

% Deformed coordinates for the same layers.
coord_lead_m1_deform = coord_lead00_deform - A_lead(:,1);
coord_lead_11_deform = coord_lead00_deform + A_lead(:,1);
coord_lead_all_deform = [coord_lead_m1_deform, coord_lead00_deform, coord_lead_11_deform];
coord_type=[para_model.coord_type, para_model.coord_type, para_model.coord_type];

para_model.coord_ideal = coord_lead_all;
para_model.coord_deform = coord_lead_all_deform;
para_model.coord_type = coord_type;
para_model.Natom = Natom_lead * 3;
para_compute.periodicity_dims = [0, 0];

[neighbor_list_1N, neighbor_list_2N, neighbor_list_3N] = ...
    get_all_neighbor_list(para_model, para_compute, nearest_distance);

para_model.neighbor_list_1N = neighbor_list_1N;
para_model.neighbor_list_2N = neighbor_list_2N;
para_model.neighbor_list_3N = neighbor_list_3N;

H_all = get_Hamiltonian(para_model, para_compute);

% Extract the middle-layer Hamiltonian and its coupling to layer 1.

idx_0 = (Natom_lead + 1) : (2 * Natom_lead);
idx_1 = (2 * Natom_lead + 1) : (3 * Natom_lead);

H_00 = H_all(idx_0, idx_0);

H_01 = H_all(idx_0, idx_1);

end
