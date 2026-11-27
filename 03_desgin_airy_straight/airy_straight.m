% Calculate an Airy-designed channel and its left-injected NEGF spectral weight.
% Export the strain and spectral-weight maps for Fig. 4(c) and Fig. 4(d).
clear all;

%% Environment and input
basedir_fem=fileparts(mfilename('fullpath'));
repo_root=fileparts(basedir_fem);
addpath(genpath(fullfile(repo_root,'common')));
model_dir=fullfile(repo_root,'model','nanoribbon');

ny_Atom=200;
nL=40;
input_file_name=fullfile(model_dir,sprintf(...
    'Haldane_nanoribbon_zigzag_nyAtom_%d_nxL_%d.dat',ny_Atom,nL));
[Natom,coord_ideal,coord_type]=read_lmp_data(input_file_name);

%% Model and calculation parameters
para_model.Natom=Natom;
para_model.coord_ideal=coord_ideal;
para_model.coord_type=coord_type;
para_model.l=1.42;
para_model.t=[1.12,1,0.28,0];
para_model.phi_0=-0.35*pi;
para_model.beta=3.37;

para_compute.solver_residual_tol=1e-6;
para_compute.gradient_step=1e-4;
para_compute.mass_nx=61;
para_compute.mass_ny=61;
para_compute.n_xslice=21;
para_compute.eta_negf=1e-8;
para_compute.energy_count=41;
para_compute.lead_probe_count=41;
para_compute.energy_margin_fraction=0.05;
para_compute.gamma_stability_ratio=0.5;
para_compute.min_lead_window=1e-3;

%% Calibrate the critical strain and construct the Airy displacement
psi=pi/6; % Channel angle measured from the positive x axis.
nu=0.17;
l=para_model.l;
coord_x=coord_ideal(1,:);
coord_y=coord_ideal(2,:);
x_min=min(coord_x); x_max=max(coord_x);
y_min=min(coord_y); y_max=max(coord_y);
x_center=x_min+(x_max-x_min)/2;
y_center=y_min+(y_max-y_min)/2;

ratio_xx=cos(psi)^2-nu*sin(psi)^2;
ratio_yy=sin(psi)^2-nu*cos(psi)^2;
ratio_xy=(1+nu)*sin(psi)*cos(psi);
strain_ratio=[ratio_xx,ratio_yy,ratio_xy];
critical_strain_input=0.05;
[strain_c,para_model.target_valley]=find_critical_general_strain(...
    critical_strain_input,strain_ratio,para_model,para_compute.solver_residual_tol);

eta_strain=0.001*l;
g_strain=eta_strain/l; % Normal strain gradient in inverse angstroms.
X_fun=@(x,y) (x-x_center).*cos(psi)+(y-y_center).*sin(psi);
Y_fun=@(x,y) -(x-x_center).*sin(psi)+(y-y_center).*cos(psi);

% X and Y are the tangential and normal coordinates of the design line Y=0.
ut_fun=@(x,y) strain_c.*X_fun(x,y)+g_strain.*X_fun(x,y).*Y_fun(x,y);
un_fun=@(x,y) -nu.*strain_c.*Y_fun(x,y)...
    -g_strain/2.*X_fun(x,y).^2-nu.*g_strain/2.*Y_fun(x,y).^2;
displacement_mode.ux=@(x,y) cos(psi).*ut_fun(x,y)-sin(psi).*un_fun(x,y);
displacement_mode.uy=@(x,y) sin(psi).*ut_fun(x,y)+cos(psi).*un_fun(x,y);
displacement_mode.channel_level=Y_fun;
displacement_mode.gradient_step=para_compute.gradient_step;

[ux,uy]=evaluate_displacement(coord_x,coord_y,displacement_mode);
coord_deform=coord_ideal;
coord_deform(1,:)=coord_x+ux;
coord_deform(2,:)=coord_y+uy;
para_model.coord_deform=coord_deform;

%% Calculate the local mass and common bulk gap
fprintf('Calculating the local mass on a %d-by-%d grid.\n',...
    para_compute.mass_nx,para_compute.mass_ny);
x_grid=linspace(x_min,x_max,para_compute.mass_nx);
y_grid=linspace(y_min,y_max,para_compute.mass_ny);
[X_grid,Y_grid]=meshgrid(x_grid,y_grid);
[mass_all,d0_all]=get_local_mass_map(X_grid,Y_grid,x_center,y_center,...
    para_model,para_compute.solver_residual_tol,displacement_mode);
mass_target=mass_all(:,:,para_model.target_valley);
mass_line=extract_mass_line(x_grid,y_grid,mass_target,...
    displacement_mode.channel_level(X_grid,Y_grid),y_center,displacement_mode);

x_margin=5*sqrt(3)*l;
x_slice=linspace(x_min+x_margin,x_max-x_margin,para_compute.n_xslice);
mass_side_offset=4*l;
[energy_min,energy_max]=get_common_bulk_gap(mass_all,d0_all,mass_line,...
    x_grid,y_grid,x_slice,mass_side_offset);

%% Plot the strain relative to the critical value (Fig. 4c)
save_path=fullfile(basedir_fem,'results',...
    sprintf('ny%d_nL%d_psi%.3gpi',ny_Atom,nL,psi/pi));
if ~isfolder(save_path)
    mkdir(save_path);
end
[ux_grid,uy_grid]=evaluate_displacement(X_grid,Y_grid,displacement_mode);
F_def=get_candidate_gradient(X_grid,Y_grid,displacement_mode);
grid_size=size(X_grid);
F11=reshape(F_def(1,1,:),grid_size);
F12=reshape(F_def(1,2,:),grid_size);
F21=reshape(F_def(2,1,:),grid_size);
F22=reshape(F_def(2,2,:),grid_size);
epsilon_xx=F11-1;
epsilon_yy=F22-1;
epsilon_xy=0.5*(F12+F21);
ratio_norm_sq=ratio_xx^2+ratio_yy^2+2*ratio_xy^2;
strain_scalar=(ratio_xx.*epsilon_xx+ratio_yy.*epsilon_yy+...
    2*ratio_xy.*epsilon_xy)./ratio_norm_sq;
strain_difference=strain_scalar-strain_c;

fig=figure('Visible','on','Units','centimeters','Position',[3,3,5,6]);
hold on;
surf(X_grid+ux_grid,Y_grid+uy_grid,strain_difference,'EdgeColor','none');
% Both panels overlay the numerical mass-zero line in deformed coordinates.
z_line=(max(mass_target(:))+1)*ones(size(mass_line.x_deform));
plot3(mass_line.x_deform,mass_line.y_deform,z_line,'k-','LineWidth',2);
view(2); axis equal tight; box on;
colormap(redblue_colormap(256));
cb=colorbar;
cb.TickLabels={};
ax=gca;
ax.FontSize=14;
ax.LineWidth=1;
ax.Position(1)=0.27;
print(fig,'-dpng','-r1000',fullfile(save_path,'strain_difference_map.png'));
savefig(fig,fullfile(save_path,'strain_difference_map.fig'));

%% Build the device and lead Hamiltonians
if ~(energy_max>energy_min)
    error('The device has no positive common bulk gap for the NEGF calculation.');
end
fprintf('Building the device and lead Hamiltonians.\n');
[para_model.neighbor_list_1N,para_model.neighbor_list_2N,...
    para_model.neighbor_list_3N]=build_neighbor_list(coord_ideal,l);
H_center=get_realspace_Hamiltonian(para_model);
[index_left,index_right,A_left,A_right]=get_lead_index(coord_ideal,l);
[H_left_00,H_left_01]=get_lead_H_displacement(para_model,...
    index_left,A_left,displacement_mode);
[H_right_00,H_right_01]=get_lead_H_displacement(para_model,...
    index_right,A_right,displacement_mode);

%% Select a propagating energy and calculate the left-injected spectral weight
fprintf('Finding the common propagating lead window.\n');
common_intervals=get_lead_propagation_window(energy_min,energy_max,...
    H_left_00,H_left_01,H_right_00,H_right_01,para_model,para_compute);
energy_list=build_energy_list_from_intervals(common_intervals,...
    para_compute.energy_count,para_compute.energy_margin_fraction);
Transmission=zeros(size(energy_list));
fprintf('Calculating transmission at %d energies.\n',numel(energy_list));
for i_energy=1:numel(energy_list)
    negf_temp=get_injectivity_NEGF(energy_list(i_energy),para_compute.eta_negf,...
        H_center,H_left_00,H_left_01,H_right_00,H_right_01,index_left,index_right);
    Transmission(i_energy)=negf_temp.Transmission;
end
[~,i_selected]=max(Transmission);
energy_selected=energy_list(i_selected);
negf_selected=get_injectivity_NEGF(energy_selected,para_compute.eta_negf,...
    H_center,H_left_00,H_left_01,H_right_00,H_right_01,index_left,index_right);
fprintf('Selected E/t1=%.12g, T=%.12g.\n',...
    energy_selected,full(negf_selected.Transmission));

%% Plot the normalized left-injected spectral weight (Fig. 4d)
weight=real(negf_selected.injectivity(:));
weight(~isfinite(weight) | weight<0)=0;
weight=weight/max(max(weight),eps);
fig=figure('Visible','on','Units','centimeters','Position',[3,3,5,6]);
point_size=0.1+2*weight;
scatter(coord_deform(1,:),coord_deform(2,:),...
    point_size,weight,'filled','MarkerEdgeColor','none');
hold on;
axis equal tight;
box on;
cb=colorbar;
colormap(slanCM('inferno'));
cb.TickLabels={};
plot(mass_line.x_deform,mass_line.y_deform,'k-','LineWidth',1.5);
ax=gca;
ax.FontSize=14;
ax.LineWidth=1;
ax.Position(1)=0.27;
print(fig,'-dpng','-r600',fullfile(save_path,'injectivity_overlay.png'));
savefig(fig,fullfile(save_path,'injectivity_overlay.fig'));
close(fig);
fprintf('Saved the two maps in %s.\n',save_path);

%% Local functions

function [ux,uy]=evaluate_displacement(x,y,displacement_mode)
ux=displacement_mode.ux(x,y);
uy=displacement_mode.uy(x,y);
end

function [duxdx,duxdy,duydx,duydy]=get_displacement_gradient(...
    x,y,displacement_mode)
% Central differences with a step in angstroms.
h=displacement_mode.gradient_step;
[uxp,uyxp]=evaluate_displacement(x+h,y,displacement_mode);
[uxm,uyxm]=evaluate_displacement(x-h,y,displacement_mode);
[uypx,uyyp]=evaluate_displacement(x,y+h,displacement_mode);
[uymx,uyym]=evaluate_displacement(x,y-h,displacement_mode);
duxdx=(uxp-uxm)/(2*h);
duydx=(uyxp-uyxm)/(2*h);
duxdy=(uypx-uymx)/(2*h);
duydy=(uyyp-uyym)/(2*h);
end

function F_def=get_candidate_gradient(x,y,displacement_mode)
[duxdx,duxdy,duydx,duydy]=get_displacement_gradient(x,y,displacement_mode);
F_def=zeros(2,2,numel(x));
F_def(1,1,:)=reshape(1+duxdx,1,1,[]);
F_def(1,2,:)=reshape(duxdy,1,1,[]);
F_def(2,1,:)=reshape(duydx,1,1,[]);
F_def(2,2,:)=reshape(1+duydy,1,1,[]);
end

function [strain_c,target_valley]=...
    find_critical_general_strain(...
    strain_c_input,strain_ratio,para_model,residual_tol)
strain_tensor=[strain_ratio(1),strain_ratio(3);...
    strain_ratio(3),strain_ratio(2)];

F_input=eye(2)+strain_c_input.*strain_tensor;
mass_input=get_two_valley_mass(F_input,para_model,residual_tol);
[~,target_valley]=min(abs(mass_input));

scan_max=max(0.25,2*strain_c_input);
cross_index=[];
for i_expand=1:4
    strain_scan=linspace(0,scan_max,201);
    mass_scan=zeros(size(strain_scan));
    for i=1:numel(strain_scan)
        F_def=eye(2)+strain_scan(i).*strain_tensor;
        mass_temp=get_two_valley_mass(F_def,para_model,residual_tol);
        mass_scan(i)=mass_temp(target_valley);
    end
    cross_index=find(mass_scan(1:end-1).*mass_scan(2:end)<=0);
    if ~isempty(cross_index); break; end
    scan_max=min(1,2*scan_max);
end
if isempty(cross_index)
    error(['No tensile critical strain was found for ratio ',...
        '[%s,%s,%s] up to scalar amplitude %s.'],...
        num2str(strain_ratio(1)),num2str(strain_ratio(2)),...
        num2str(strain_ratio(3)),num2str(scan_max));
end
[~,i_near]=min(abs(strain_scan(cross_index)-strain_c_input));
i_cross=cross_index(i_near);
strain_c=fzero(@get_target_general_strain_mass,...
    strain_scan(i_cross:i_cross+1));

    function mass=get_target_general_strain_mass(strain)
        F_def=eye(2)+strain.*strain_tensor;
        mass_all=get_two_valley_mass(F_def,para_model,residual_tol);
        mass=mass_all(target_valley);
    end
end

function [mass_valley,k_valley,d0_valley]=...
    get_two_valley_mass(F_def,para_model,residual_tol,k_previous,F_previous)
[B0,k_base]=get_pristine_valley(para_model.l);
mass_valley=zeros(1,2);
k_valley=zeros(2,2);
d0_valley=zeros(1,2);
use_continuation=nargin>=5 && ~isempty(k_previous) && ~isempty(F_previous);
if use_continuation
    B_previous=F_previous.'\B0;
    B_current=F_def.'\B0;
end
for i=1:2
    if use_continuation
        xi_previous=B_previous\k_previous(:,i);
        k_continuation=B_current*xi_previous;
    else
        k_continuation=[];
    end
    [mass_valley(i),k_valley(:,i),d0_valley(i)]=...
        get_local_mass(F_def,k_base(:,i),para_model,residual_tol,k_continuation);
end
end

function [b,k_valley]=get_pristine_valley(l)
A0=sqrt(3)*l;
A=[A0,0;A0/2,sqrt(3)*A0/2].';
b=2*pi*inv(A).';
k_valley=[b*[2/3;1/3],b*[1/3;2/3]];
end

function [mass,k_valley,d0]=...
    get_local_mass(F_def,k_initial,para_model,residual_tol,k_continuation)
k_affine=F_def.'\k_initial;
option=optimset('Display','off','TolX',1e-9,'TolFun',1e-14,...
    'MaxIter',100,'MaxFunEvals',300);

if ~isempty(k_continuation)
    seed=[k_continuation(:),k_affine(:)];
else
    seed=k_affine(:);
end
n_candidate=size(seed,2);
k_candidate=nan(2,n_candidate);
residual_candidate=nan(1,n_candidate);
for i_candidate=1:n_candidate
    [k_temp,fval_temp]=fminsearch(...
        @(k)get_offdiag_norm(k,F_def,para_model),...
        seed(:,i_candidate),option);
    k_candidate(:,i_candidate)=k_temp(:);
    residual_candidate(i_candidate)=sqrt(max(real(fval_temp),0));
end

if n_candidate==1
    selected=1;
else
    % Express both candidates in the current local reciprocal basis and
    % shift reciprocal-lattice-equivalent solutions nearest to the
    % transported previous solution before comparing continuity.
    [B0,~]=get_pristine_valley(para_model.l);
    B_current=F_def.'\B0;
    xi_reference=B_current\k_continuation(:);
    distance=nan(1,n_candidate);
    for i_candidate=1:n_candidate
        xi_candidate=B_current\k_candidate(:,i_candidate);
        xi_candidate=xi_candidate-round(xi_candidate-xi_reference);
        k_candidate(:,i_candidate)=B_current*xi_candidate;
        distance(i_candidate)=norm(xi_candidate-xi_reference);
    end
    reliable=isfinite(residual_candidate) &...
        residual_candidate<residual_tol;
    reliable_index=find(reliable);
    if isempty(reliable_index)
        finite_index=find(isfinite(residual_candidate));
        if isempty(finite_index)
            selected=1;
        else
            [~,i_best]=min(residual_candidate(finite_index));
            selected=finite_index(i_best);
        end
    elseif isscalar(reliable_index)
        selected=reliable_index;
    else
        reliable_distance=distance(reliable_index);
        min_distance=min(reliable_distance);
        near_index=reliable_index(abs(reliable_distance-min_distance)<=1e-10);
        [~,i_best]=min(residual_candidate(near_index));
        selected=near_index(i_best);
    end
end

k_valley=k_candidate(:,selected);
H=get_bulk_Hamiltonian(k_valley,F_def,para_model);
mass=real((H(1,1)-H(2,2))/2);
d0=real((H(1,1)+H(2,2))/2);
end

function value=get_offdiag_norm(k,F_def,para_model)
H=get_bulk_Hamiltonian(k,F_def,para_model);
value=abs(H(1,2))^2;
end

function H=get_bulk_Hamiltonian(kpoint,F_def,para_model)
l=para_model.l;
t=para_model.t;
phi_0=para_model.phi_0;
beta=para_model.beta;
M=t(1); t1=t(2); t2=t(3); t3=t(4);
k=kpoint(:).';

d1(:,1)=l/2*[sqrt(3);1];
d1(:,2)=l/2*[-sqrt(3);1];
d1(:,3)=l*[0;-1];
H12=0;
for i=1:3
    d_deform=F_def*d1(:,i);
    hopping=t1*exp(-beta*(norm(d_deform)/norm(d1(:,i))-1));
    H12=H12+hopping*exp(1i*k*d_deform);
end

d2=[d1(:,1)-d1(:,2),d1(:,1)-d1(:,3),d1(:,2)-d1(:,3)];
d2=[d2,-d2];
S=[1,-1,1,-1,1,-1];
H11=0; H22=0;
for i=1:6
    d_deform=F_def*d2(:,i);
    hopping=t2*exp(-beta*(norm(d_deform)/norm(d2(:,i))-1));
    phase=exp(1i*k*d_deform);
    H11=H11+hopping*exp(1i*S(i)*phi_0)*phase;
    H22=H22+hopping*exp(-1i*S(i)*phi_0)*phase;
end

d3=[d1(:,1)+d1(:,2)-d1(:,3),...
    -d1(:,1)+d1(:,2)+d1(:,3),...
    d1(:,1)-d1(:,2)+d1(:,3)];
for i=1:3
    d_deform=F_def*d3(:,i);
    hopping=t3*exp(-beta*(norm(d_deform)/norm(d3(:,i))-1));
    H12=H12+hopping*exp(1i*k*d_deform);
end
H=[M+real(H11),H12;conj(H12),-M+real(H22)];
end

function [mass_all,d0_all]=get_local_mass_map(X_grid,Y_grid,x_center,y_center,...
    para_model,residual_tol,displacement_mode)
[ny,nx]=size(X_grid);
mass_all=nan(ny,nx,2);
d0_all=nan(ny,nx,2);
k_all=nan(2,ny,nx,2);
F_grid=nan(2,2,ny,nx);
for ix=1:nx
    for iy=1:ny
        F_grid(:,:,iy,ix)=get_candidate_gradient(...
            X_grid(iy,ix),Y_grid(iy,ix),displacement_mode);
    end
end

% Track both valleys from the center along the middle row, then up and down each column.
[~,ix_center]=min(abs(X_grid(1,:)-x_center));
[~,iy_center]=min(abs(Y_grid(:,1)-y_center));
solve_point(iy_center,ix_center,[],[]);
for ix=ix_center+1:nx
    solve_point(iy_center,ix,iy_center,ix-1);
end
for ix=ix_center-1:-1:1
    solve_point(iy_center,ix,iy_center,ix+1);
end
for ix=1:nx
    for iy=iy_center+1:ny
        solve_point(iy,ix,iy-1,ix);
    end
    for iy=iy_center-1:-1:1
        solve_point(iy,ix,iy+1,ix);
    end
end

    function solve_point(iy,ix,previous_iy,previous_ix)
        F_current=F_grid(:,:,iy,ix);
        if isempty(previous_iy)
            [mass_valley,k_valley,d0_valley]=get_two_valley_mass(...
                F_current,para_model,residual_tol);
        else
            k_previous=reshape(k_all(:,previous_iy,previous_ix,:),2,2);
            F_previous=F_grid(:,:,previous_iy,previous_ix);
            [mass_valley,k_valley,d0_valley]=get_two_valley_mass(...
                F_current,para_model,residual_tol,k_previous,F_previous);
        end
        mass_all(iy,ix,:)=reshape(mass_valley,1,1,2);
        d0_all(iy,ix,:)=reshape(d0_valley,1,1,2);
        k_all(:,iy,ix,:)=reshape(k_valley,2,1,1,2);
    end
end

function mass_line=extract_mass_line(...
    x_grid,y_grid,mass_map,channel_level_map,y_center,displacement_mode)
nx=numel(x_grid);
y_mass=nan(1,nx);
y_design=nan(1,nx);
for ix=1:nx
    design_cross=find(channel_level_map(1:end-1,ix).*...
        channel_level_map(2:end,ix)<=0);
    if ~isempty(design_cross)
        [~,i_near]=min(abs(y_grid(design_cross)-y_center));
        i_cross=design_cross(i_near);
        y_design(ix)=interp1(channel_level_map(i_cross:i_cross+1,ix),...
            y_grid(i_cross:i_cross+1),0,'linear');
    end

    mass_cross=find(mass_map(1:end-1,ix).*mass_map(2:end,ix)<=0);
    if ~isempty(mass_cross)
        if isfinite(y_design(ix))
            [~,i_near]=min(abs(y_grid(mass_cross)-y_design(ix)));
        else
            [~,i_near]=min(abs(y_grid(mass_cross)-y_center));
        end
        i_cross=mass_cross(i_near);
        y_mass(ix)=interp1(mass_map(i_cross:i_cross+1,ix),...
            y_grid(i_cross:i_cross+1),0,'linear');
    end
end

[ux_mass,uy_mass]=evaluate_displacement(...
    x_grid,y_mass,displacement_mode);
mass_line.y_reference=y_mass;
mass_line.x_deform=x_grid+ux_mass;
mass_line.y_deform=y_mass+uy_mass;
end

function [energy_min,energy_max]=get_common_bulk_gap(mass_all,d0_all,...
    mass_line,x_grid,y_grid,x_slice,side_offset)
valence=[];
conduction=[];
for ix_slice=1:numel(x_slice)
    [~,ix]=min(abs(x_grid-x_slice(ix_slice)));
    y0=mass_line.y_reference(ix);
    if ~isfinite(y0)
        continue;
    end
    for sign_side=[-1,1]
        y_side=y0+sign_side*side_offset;
        if y_side<min(y_grid) || y_side>max(y_grid)
            continue;
        end
        mass_valley=zeros(1,2);
        d0_valley=zeros(1,2);
        for i_valley=1:2
            mass_valley(i_valley)=interp1(y_grid,...
                mass_all(:,ix,i_valley),y_side,'linear');
            d0_valley(i_valley)=interp1(y_grid,...
                d0_all(:,ix,i_valley),y_side,'linear');
        end
        valence(end+1)=max(d0_valley-abs(mass_valley));
        conduction(end+1)=min(d0_valley+abs(mass_valley));
    end
end
if isempty(valence)
    energy_min=nan;
    energy_max=nan;
else
    energy_min=max(valence);
    energy_max=min(conduction);
end
end

function common_intervals=get_lead_propagation_window(energy_min,energy_max,...
    H_left_00,H_left_01,H_right_00,H_right_01,para_model,para_compute)
energy_probe=linspace(energy_min,energy_max,para_compute.lead_probe_count);
eta_negf=para_compute.eta_negf;
gamma_energy_scale=max([1,abs(para_model.t)]);
gamma_tol=max(100*eta_negf,1e-10*gamma_energy_scale);
gamma_max_left=zeros(size(energy_probe));
gamma_max_right=zeros(size(energy_probe));
gamma_stability_left=zeros(size(energy_probe));
gamma_stability_right=zeros(size(energy_probe));

% Propagating modes have a finite broadening that persists as eta is reduced.
for i_energy=1:numel(energy_probe)
    energy=energy_probe(i_energy);
    [~,Gamma_left]=get_lead_self_energy(energy,eta_negf,H_left_00,H_left_01);
    [~,Gamma_right]=get_lead_self_energy(energy,eta_negf,H_right_00,H_right_01);
    [~,Gamma_left_low_eta]=get_lead_self_energy(...
        energy,eta_negf/10,H_left_00,H_left_01);
    [~,Gamma_right_low_eta]=get_lead_self_energy(...
        energy,eta_negf/10,H_right_00,H_right_01);
    gamma_max_left(i_energy)=max([0;real(eig(full(Gamma_left)))]);
    gamma_max_right(i_energy)=max([0;real(eig(full(Gamma_right)))]);
    gamma_max_left_low_eta=max([0;real(eig(full(Gamma_left_low_eta)))]);
    gamma_max_right_low_eta=max([0;real(eig(full(Gamma_right_low_eta)))]);
    gamma_stability_left(i_energy)=gamma_max_left_low_eta/...
        max(gamma_max_left(i_energy),realmin);
    gamma_stability_right(i_energy)=gamma_max_right_low_eta/...
        max(gamma_max_right(i_energy),realmin);
end

score_left=min(gamma_max_left/gamma_tol-1,...
    gamma_stability_left/para_compute.gamma_stability_ratio-1);
score_right=min(gamma_max_right/gamma_tol-1,...
    gamma_stability_right/para_compute.gamma_stability_ratio-1);
common_intervals=extract_positive_intervals(energy_probe,min(score_left,score_right));
common_width=common_intervals(:,2)-common_intervals(:,1);
common_intervals=common_intervals(common_width>=para_compute.min_lead_window,:);
end

function intervals=extract_positive_intervals(energy,score)
energy=energy(:).';
score=score(:).';
is_positive=isfinite(score) & score>0;
edges=diff([false,is_positive,false]);
i_start=find(edges==1);
i_end=find(edges==-1)-1;
intervals=zeros(numel(i_start),2);
for i_interval=1:numel(i_start)
    i1=i_start(i_interval);
    i2=i_end(i_interval);
    energy_start=energy(i1);
    energy_end=energy(i2);
    if i1>1 && isfinite(score(i1-1)) && score(i1)~=score(i1-1)
        energy_start=energy(i1-1)-score(i1-1)*...
            (energy(i1)-energy(i1-1))/(score(i1)-score(i1-1));
    end
    if i2<numel(energy) && isfinite(score(i2+1)) &&...
            score(i2+1)~=score(i2)
        energy_end=energy(i2)-score(i2)*...
            (energy(i2+1)-energy(i2))/(score(i2+1)-score(i2));
    end
    intervals(i_interval,:)=[energy_start,energy_end];
end
end

function energy_list=build_energy_list_from_intervals(...
    intervals,energy_count,margin_fraction)
if isempty(intervals)
    error('Cannot build an NEGF energy list without a common lead window.');
end
width=intervals(:,2)-intervals(:,1);
margin=margin_fraction*width;
usable=[intervals(:,1)+margin,intervals(:,2)-margin];
usable_width=usable(:,2)-usable(:,1);
n_interval=size(usable,1);
if energy_count<n_interval
    error('energy_count must be at least the number of lead windows.');
end
count=ones(n_interval,1);
remaining=energy_count-n_interval;
if remaining>0
    raw_count=remaining*usable_width/sum(usable_width);
    extra=floor(raw_count);
    count=count+extra;
    remainder=remaining-sum(extra);
    [~,order]=sort(raw_count-extra,'descend');
    count(order(1:remainder))=count(order(1:remainder))+1;
end
energy_list=[];
for i_interval=1:n_interval
    if count(i_interval)==1
        energy_part=mean(usable(i_interval,:));
    else
        energy_part=linspace(usable(i_interval,1),...
            usable(i_interval,2),count(i_interval));
    end
    energy_list=[energy_list,energy_part]; %#ok<AGROW>
end
end

function [Sigma,Gamma]=get_lead_self_energy(E_e,eta_negf,H00,H01)
gs=get_surface_g(E_e,eta_negf,H00,H01);
tau=H01';
Sigma=tau'*gs*tau;
Gamma=1i*(Sigma-Sigma');
Gamma=(Gamma+Gamma')/2;
end

function negf_result=get_injectivity_NEGF(E_e,eta_negf,H_center,...
    H_left_00,H_left_01,H_right_00,H_right_01,index_left,index_right)
[Sigma_left,Gamma_left]=get_lead_self_energy(...
    E_e,eta_negf,H_left_00,H_left_01);
[Sigma_right,Gamma_right]=get_lead_self_energy(...
    E_e,eta_negf,H_right_00,H_right_01);

[U,D]=eig(full(Gamma_left),'vector');
gamma_scale=max(real(D));
index_gamma=find(real(D)>max(gamma_scale*1e-12,0));
if isempty(index_gamma)
    B_contact=zeros(size(Gamma_left,1),0);
else
    B_contact=U(:,index_gamma)*diag(sqrt(real(D(index_gamma))));
end

N=size(H_center,1);
B=sparse(N,size(B_contact,2));
B(index_left,:)=B_contact;
Sigma_total_left=sparse(N,N);
Sigma_total_right=sparse(N,N);
Sigma_total_left(index_left,index_left)=Sigma_left;
Sigma_total_right(index_right,index_right)=Sigma_right;
M=(E_e+1i*eta_negf)*speye(N)-H_center-...
    Sigma_total_left-Sigma_total_right;
X=M\B;

injectivity=real(sum(abs(X).^2,2));
X_right=X(index_right,:);
Transmission=real(sum(sum(conj(X_right).*(Gamma_right*X_right))));
negf_result.injectivity=injectivity;
negf_result.Transmission=Transmission;
end

function gs=get_surface_g(E_e,eta_negf,H00,H01)
Ez=E_e+1i*eta_negf;
I=eye(size(H00));
h=H01;
h_tilde=H01';
Es=Ez*I-H00;
Eb=Ez*I-H00;
max_iter=200;
tol=1e-12;
for lambda_iter=1:max_iter
    g=Eb\I;
    h_curr=h;
    h_tilde_curr=h_tilde;
    h=h_curr*g*h_curr;
    h_tilde=h_tilde_curr*g*h_tilde_curr;
    Es=Es-h_curr*g*h_tilde_curr;
    Eb=Eb-h_curr*g*h_tilde_curr-h_tilde_curr*g*h_curr;
    if max(norm(h,'fro'),norm(h_tilde,'fro'))<tol
        break
    end
end
if lambda_iter==max_iter
    warning('Surface Green function did not converge at E=%s.',...
        num2str(E_e));
end
gs=Es\I;
end

function H=get_realspace_Hamiltonian(para_model)
Natom=para_model.Natom;
coord_ideal=para_model.coord_ideal;
coord_deform=para_model.coord_deform;
coord_type=para_model.coord_type;
t=para_model.t;
phi_0=para_model.phi_0;
beta=para_model.beta;
onsite=t(1)*(2*(coord_type(:)==1)-1);
H=sparse(1:Natom,1:Natom,onsite,Natom,Natom);

list_1N=para_model.neighbor_list_1N;
if ~isempty(list_1N)
    i=list_1N(:,1); j=list_1N(:,2);
    d0=coord_ideal(:,j)-coord_ideal(:,i);
    d1=coord_deform(:,j)-coord_deform(:,i);
    hopping=t(2)*exp(-beta*(vecnorm(d1)./vecnorm(d0)-1));
    H=H+sparse(i,j,hopping,Natom,Natom);
end
list_2N=para_model.neighbor_list_2N;
if ~isempty(list_2N)
    i=list_2N(:,1); j=list_2N(:,2); nu=list_2N(:,3).';
    d0=coord_ideal(:,j)-coord_ideal(:,i);
    d1=coord_deform(:,j)-coord_deform(:,i);
    hopping=t(3)*exp(-beta*(vecnorm(d1)./vecnorm(d0)-1));
    hopping=hopping.*exp(1i*nu*phi_0);
    H=H+sparse(i,j,hopping,Natom,Natom);
end
list_3N=para_model.neighbor_list_3N;
if t(4)~=0 && ~isempty(list_3N)
    i=list_3N(:,1); j=list_3N(:,2);
    d0=coord_ideal(:,j)-coord_ideal(:,i);
    d1=coord_deform(:,j)-coord_deform(:,i);
    hopping=t(4)*exp(-beta*(vecnorm(d1)./vecnorm(d0)-1));
    H=H+sparse(i,j,hopping,Natom,Natom);
end
H=(H+H')/2;
end

function [H_00,H_01]=get_lead_H_displacement(...
    para_model,index_lead,A_lead,displacement_mode)
% Use the local displacement on neighboring cells to freeze the periodic lead coupling.
coord_lead00=para_model.coord_ideal(:,index_lead);
coord_type=para_model.coord_type(index_lead);
coord_ideal_all=[coord_lead00-A_lead,coord_lead00,coord_lead00+A_lead];
[ux,uy]=evaluate_displacement(...
    coord_ideal_all(1,:),coord_ideal_all(2,:),displacement_mode);
coord_deform_all=coord_ideal_all;
coord_deform_all(1,:)=coord_deform_all(1,:)+ux;
coord_deform_all(2,:)=coord_deform_all(2,:)+uy;
[H_00,H_01]=get_lead_blocks(para_model,coord_ideal_all,...
    coord_deform_all,[coord_type,coord_type,coord_type]);
end

function [H_00,H_01]=get_lead_blocks(para_model,coord_ideal_all,...
    coord_deform_all,coord_type_all)
Natom_lead=size(coord_ideal_all,2)/3;
lead_model=para_model;
lead_model.Natom=3*Natom_lead;
lead_model.coord_ideal=coord_ideal_all;
lead_model.coord_deform=coord_deform_all;
lead_model.coord_type=coord_type_all;
[lead_model.neighbor_list_1N,lead_model.neighbor_list_2N,...
    lead_model.neighbor_list_3N]=build_neighbor_list(...
    coord_ideal_all,para_model.l);
H_all=get_realspace_Hamiltonian(lead_model);
index_0=Natom_lead+1:2*Natom_lead;
index_1=2*Natom_lead+1:3*Natom_lead;
H_00=full(H_all(index_0,index_0));
H_01=full(H_all(index_0,index_1));
end

function [index_left,index_right,A_left,A_right]=get_lead_index(coord_ideal,l)
x_min=min(coord_ideal(1,:));
x_max=max(coord_ideal(1,:));
lead_length=sqrt(3)*l;
index_left=find(coord_ideal(1,:)<x_min+lead_length-0.01);
index_right=find(coord_ideal(1,:)>x_max-lead_length+0.01);
A_left=[-lead_length;0;0];
A_right=[lead_length;0;0];
end

function [list_1N,list_2N,list_3N]=build_neighbor_list(coord,l)
Natom=size(coord,2);
tolerance=1e-3;
dx=coord(1,:).'-coord(1,:);
dy=coord(2,:).'-coord(2,:);
distance=sqrt(dx.^2+dy.^2);
[i_1N,j_1N]=find(abs(distance-l)<tolerance);
list_1N=[i_1N,j_1N];
adjacency=sparse(i_1N,j_1N,true,Natom,Natom);
[i_2N,j_2N]=find(abs(distance-sqrt(3)*l)<tolerance);
nu=zeros(size(i_2N));
valid=true(size(i_2N));
for i=1:numel(i_2N)
    common=find(adjacency(i_2N(i),:) & adjacency(j_2N(i),:),1);
    if isempty(common)
        valid(i)=false;
        continue;
    end
    vec1=coord(:,common)-coord(:,i_2N(i));
    vec2=coord(:,j_2N(i))-coord(:,common);
    nu(i)=-sign(vec1(1)*vec2(2)-vec1(2)*vec2(1));
end
list_2N=[i_2N(valid),j_2N(valid),nu(valid)];
[i_3N,j_3N]=find(abs(distance-2*l)<tolerance);
list_3N=[i_3N,j_3N];
end

function cmap = redblue_colormap(n)
% Saturated blue–off-white–vermilion diverging colormap

if nargin < 1
    n = 256;
end

anchors = [
     20,  75, 170;   % #144BAA
    248, 247, 243;   % #F8F7F3
    220,  38,  38    % #DC2626
] / 255;

x = linspace(0, 1, n).';
cmap = interp1([0; 0.5; 1], anchors, x, 'linear');

end

function [Natom,coord_data,coord_type]=read_lmp_data(filename)
fid=fopen(filename,'r');
if fid<0
    error('Cannot open input file: %s',filename);
end
Natom=[];
while true
    line=fgetl(fid);
    if ~ischar(line); break; end
    if contains(line,'atoms') && ~contains(line,'types')
        matches=regexp(line,'[-+]?[0-9]*\.?[0-9]+','match');
        Natom=str2double(matches{1});
    end
    if contains(line,'Atoms')
        coord_info=zeros(5,Natom);
        line=fgetl(fid);
        while isempty(strtrim(line)); line=fgetl(fid); end
        coord_info(:,1)=sscanf(line,'%f');
        for i=2:Natom
            coord_info(:,i)=sscanf(fgetl(fid),'%f');
        end
        break;
    end
end
fclose(fid);
if isempty(Natom) || ~exist('coord_info','var')
    error('Invalid LAMMPS data file: %s',filename);
end
coord_type=coord_info(2,:);
coord_data=coord_info(3:5,:);
end
