% Calculate the Haldane mass and NEGF current for a sinusoidal channel.
% Export the mass and current maps used in Fig. 4(e) and Fig. 4(f).
clear all;

%% Environment and input
basedir_fem=fileparts(mfilename('fullpath'));
repo_root=fileparts(basedir_fem);
addpath(genpath(fullfile(repo_root,'common')));
model_dir=fullfile(repo_root,'model','nanoribbon');

ny_Atom=200;
nL=200;
model_title=sprintf('zigzag_N%d_L%d',ny_Atom,nL);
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

para_compute.mass_nx=41;
para_compute.mass_ny=41;
para_compute.gradient_step=1e-4*para_model.l;
para_compute.n_xslice=21;
para_compute.eta_negf=1e-8;
para_compute.energy_count=41;
para_compute.lead_probe_count=41;
para_compute.energy_margin_fraction=0.05;
para_compute.gamma_stability_ratio=0.5;
para_compute.min_lead_window=1e-3;

%% Critical strain and sinusoidal displacement
strain_ratio_input=[0,1]; % Proportional normal strains along x and y.
[strain_c,para_model.target_valley,para_model.strain_ratio]=...
    find_critical_normal_strain(0.12,strain_ratio_input,para_model);
strain_c_x=para_model.strain_ratio(1)*strain_c;
strain_c_y=para_model.strain_ratio(2)*strain_c;

l=para_model.l;
coord_x=coord_ideal(1,:);
coord_y=coord_ideal(2,:);
x_min=min(coord_x); x_max=max(coord_x);
y_min=min(coord_y); y_max=max(coord_y);
y_center=(y_min+y_max)/2;
Lx=sqrt(3)*l*nL;

amplitude_reference=20; % Sinusoidal amplitude in angstroms.
k_dimensionless=2*pi/Lx;
eta_strain=0.02;
L_gradient=10;
x_c=x_min+(x_max-x_min)*1/2;
y_c=y_min+(y_max-y_min)*3/5;

ref_function=@(x) y_c+amplitude_reference*sin(k_dimensionless.*(x-x_c));
ref_f_prime=@(x) amplitude_reference.*k_dimensionless.*cos(k_dimensionless.*(x-x_c));
q_x_y=@(x,y) (y-ref_function(x))./L_gradient;
% Evaluate log(cosh(q)) without overflow at large |q|.
log_cosh=@(q) abs(q)+log1p(exp(-2.*abs(q)))-log(2);
displacement_mode.ux=@(x,y) strain_c_x.*x+eta_strain.*L_gradient.*...
    ref_f_prime(x).*log_cosh(q_x_y(x,y));
displacement_mode.uy=@(x,y) strain_c_y.*y+eta_strain.*L_gradient.*...
    log_cosh(q_x_y(x,y));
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
local_result=get_local_mass_map(x_grid,y_grid,displacement_mode,para_model);
theory_mass_line=extract_theory_mass_line(x_grid,y_grid,...
    local_result.normal_strain_amplitude,strain_c,para_model.strain_ratio,...
    displacement_mode,y_center);
actual_mass_line=extract_actual_mass_line(x_grid,y_grid,...
    local_result.mass_target,theory_mass_line,displacement_mode,y_center);
reference_channel_line=map_reference_line(x_grid,ref_function(x_grid),displacement_mode);
x_margin=5*sqrt(3)*l;
x_slice=linspace(x_min+x_margin,x_max-x_margin,para_compute.n_xslice);
[energy_min,energy_max]=get_common_bulk_gap(local_result,actual_mass_line,...
    x_grid,y_grid,x_slice,10*l);

%% Plot the signed mass and design curve (Fig. 4e)
save_path=fullfile(basedir_fem,'results','disp_mass',...
    sprintf('ny%d_nL%d_A%.8g',ny_Atom,nL,amplitude_reference),'article_figure');
if ~isfolder(save_path)
    mkdir(save_path);
end
plot_manuscript_mass(local_result,reference_channel_line,model_title,save_path);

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

%% Calculate transmission and the left-injected current
fprintf('Finding the common propagating lead window.\n');
common_intervals=get_lead_propagation_window(energy_min,energy_max,...
    H_left_00,H_left_01,H_right_00,H_right_01,para_model,para_compute);
energy_list=build_energy_list_from_intervals(common_intervals,...
    para_compute.energy_count,para_compute.energy_margin_fraction);
Transmission=zeros(size(energy_list));
fprintf('Calculating transmission at %d energies.\n',numel(energy_list));
for i_energy=1:numel(energy_list)
    Transmission(i_energy)=get_transmission_NEGF(energy_list(i_energy),...
        para_compute.eta_negf,H_center,H_left_00,H_left_01,...
        H_right_00,H_right_01,index_left,index_right);
end
[~,i_selected]=max(Transmission);
energy_selected=energy_list(i_selected);
[transmission_selected,X_left]=get_transmission_NEGF(energy_selected,...
    para_compute.eta_negf,H_center,H_left_00,H_left_01,...
    H_right_00,H_right_01,index_left,index_right);
j_current=get_current_NEGF(H_center,X_left,coord_ideal,...
    para_model.neighbor_list_1N,para_model.neighbor_list_2N,para_model.neighbor_list_3N);
fprintf('Selected E/t1=%.12g, T=%.12g.\n',energy_selected,full(transmission_selected));

%% Plot the local current intensity (Fig. 4f)
plot_manuscript_current(coord_deform,j_current,energy_selected,...
    transmission_selected,save_path);
fprintf('Saved the two maps in %s.\n',save_path);

%% Local functions

function [ux,uy]=evaluate_displacement(x,y,displacement_mode)
ux=displacement_mode.ux(x,y);
uy=displacement_mode.uy(x,y);
end

function [duxdx,duxdy,duydx,duydy]=get_displacement_gradient(...
    x,y,displacement_mode)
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

function [strain_c,target_valley,strain_ratio]=...
    find_critical_normal_strain(strain_c_input,strain_ratio_input,para_model)
strain_ratio=reshape(strain_ratio_input,1,2);
strain_ratio=strain_ratio/max(strain_ratio);

F_input=get_proportional_normal_F(strain_c_input,strain_ratio);
mass_input=get_two_valley_mass(F_input,para_model);
[~,target_valley]=min(abs(mass_input));

scan_max=max(0.25,2*strain_c_input);
cross_index=[];
for i_expand=1:4
    strain_scan=linspace(0,scan_max,201);
    mass_scan=zeros(size(strain_scan));
    for i=1:numel(strain_scan)
        F_def=get_proportional_normal_F(strain_scan(i),strain_ratio);
        mass_temp=get_two_valley_mass(F_def,para_model);
        mass_scan(i)=mass_temp(target_valley);
    end
    cross_index=find(mass_scan(1:end-1).*mass_scan(2:end)<=0);
    if ~isempty(cross_index); break; end
    scan_max=min(1,2*scan_max);
end
if isempty(cross_index)
    error(['No tensile critical strain was found for ratio [%s,%s] ',...
        'up to scalar amplitude %s.'],num2str(strain_ratio(1)),...
        num2str(strain_ratio(2)),num2str(scan_max));
end
[~,i_near]=min(abs(strain_scan(cross_index)-strain_c_input));
i_cross=cross_index(i_near);
strain_c=fzero(@(strain)get_target_normal_strain_mass(strain,...
    strain_ratio,target_valley,para_model),...
    strain_scan(i_cross:i_cross+1));
end

function F_def=get_proportional_normal_F(strain,strain_ratio)
F_def=diag(1+strain.*strain_ratio);
end

function mass=get_target_normal_strain_mass(...
    strain,strain_ratio,target_valley,para_model)
F_def=get_proportional_normal_F(strain,strain_ratio);
mass_all=get_two_valley_mass(F_def,para_model);
mass=mass_all(target_valley);
end

function [mass_valley,d0_valley]=...
    get_two_valley_mass(F_def,para_model)
[~,k_base]=get_pristine_valley(para_model.l);
mass_valley=zeros(1,2);
d0_valley=zeros(1,2);
for i=1:2
    [mass_valley(i),d0_valley(i)]=...
        get_local_mass(F_def,k_base(:,i),para_model);
end
end

function [b,k_valley]=get_pristine_valley(l)
A0=sqrt(3)*l;
A=[A0,0;A0/2,sqrt(3)*A0/2].';
b=2*pi*inv(A).';
k_valley=[b*[2/3;1/3],b*[1/3;2/3]];
end

function [mass,d0]=get_local_mass(F_def,k_initial,para_model)
k_affine=F_def.'\k_initial;
option=optimset('Display','off','TolX',1e-9,'TolFun',1e-14,...
    'MaxIter',100,'MaxFunEvals',300);
k_valley=fminsearch(@(k)get_offdiag_norm(k,F_def,para_model),...
    k_affine,option);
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

function local_result=get_local_mass_map(...
    x_grid,y_grid,displacement_mode,para_model)
nx=numel(x_grid);
ny=numel(y_grid);
[X_grid,Y_grid]=meshgrid(x_grid,y_grid);
[ux,uy]=evaluate_displacement(X_grid,Y_grid,displacement_mode);
[duxdx,duxdy,duydx,duydy]=...
    get_displacement_gradient(X_grid,Y_grid,displacement_mode);
normal_strain_amplitude=get_normal_strain_amplitude(...
    duxdx,duydy,para_model.strain_ratio);
mass_all=nan(ny,nx,2);
d0_all=nan(ny,nx,2);
for ix=1:nx
    for iy=1:ny
        F_def=[1+duxdx(iy,ix),duxdy(iy,ix);...
            duydx(iy,ix),1+duydy(iy,ix)];
        [mass_valley,d0_valley]=...
            get_two_valley_mass(F_def,para_model);
        mass_all(iy,ix,:)=mass_valley;
        d0_all(iy,ix,:)=d0_valley;
    end
    if mod(ix,max(1,round(nx/10)))==0
        fprintf('  local mass %d/%d\n',ix,nx);
    end
end

local_result.X_deform=X_grid+ux;
local_result.Y_deform=Y_grid+uy;
local_result.normal_strain_amplitude=normal_strain_amplitude;
local_result.mass_all=mass_all;
local_result.mass_target=mass_all(:,:,para_model.target_valley);
local_result.d0_all=d0_all;
end

function amplitude=get_normal_strain_amplitude(exx,eyy,strain_ratio)
denominator=sum(strain_ratio.^2);
amplitude=(strain_ratio(1).*exx+strain_ratio(2).*eyy)./denominator;
end

function line=extract_theory_mass_line(x_grid,y_grid,amplitude_map,...
    critical_strain,strain_ratio,displacement_mode,y_center)
value_map=amplitude_map-critical_strain;
y_zero=nan(size(x_grid));
for ix=1:numel(x_grid)
    crossings=find_zero_crossings(value_map(:,ix));
    if isempty(crossings); continue; end
    roots=nan(size(crossings));
    for i_root=1:numel(crossings)
        i_cross=crossings(i_root);
        y1=y_grid(i_cross);
        y2=y_grid(i_cross+1);
        v1=value_map(i_cross,ix);
        v2=value_map(i_cross+1,ix);
        if v1==0
            roots(i_root)=y1;
        elseif v2==0
            roots(i_root)=y2;
        else
            roots(i_root)=fzero(@(y)get_normal_strain_residual(...
                x_grid(ix),y,critical_strain,strain_ratio,...
                displacement_mode),[y1,y2]);
        end
    end
    reference=get_branch_reference(y_zero,ix,y_center);
    [~,i_near]=min(abs(roots-reference));
    y_zero(ix)=roots(i_near);
end
line=map_reference_line(x_grid,y_zero,displacement_mode);
end

function value=get_normal_strain_residual(...
    x,y,critical_strain,strain_ratio,displacement_mode)
[duxdx,~,~,duydy]=get_displacement_gradient(x,y,displacement_mode);
amplitude=get_normal_strain_amplitude(duxdx,duydy,strain_ratio);
value=amplitude-critical_strain;
end

function line=extract_actual_mass_line(x_grid,y_grid,mass_map,...
    theory_line,displacement_mode,y_center)
y_zero=nan(size(x_grid));
for ix=1:numel(x_grid)
    crossings=find_zero_crossings(mass_map(:,ix));
    if isempty(crossings); continue; end
    roots=nan(size(crossings));
    for i_root=1:numel(crossings)
        i_cross=crossings(i_root);
        roots(i_root)=linear_zero(y_grid(i_cross),y_grid(i_cross+1),...
            mass_map(i_cross,ix),mass_map(i_cross+1,ix));
    end
    if isfinite(theory_line.y_reference(ix))
        reference=theory_line.y_reference(ix);
    else
        reference=get_branch_reference(y_zero,ix,y_center);
    end
    [~,i_near]=min(abs(roots-reference));
    y_zero(ix)=roots(i_near);
end
line=map_reference_line(x_grid,y_zero,displacement_mode);
end

function crossings=find_zero_crossings(value)
finite_pair=isfinite(value(1:end-1)) & isfinite(value(2:end));
crossings=find(finite_pair & value(1:end-1).*value(2:end)<=0);
end

function reference=get_branch_reference(y_zero,ix,y_center)
previous=find(isfinite(y_zero(1:max(ix-1,1))),1,'last');
if ix>1 && ~isempty(previous)
    reference=y_zero(previous);
else
    reference=y_center;
end
end

function y0=linear_zero(y1,y2,v1,v2)
if v1==0
    y0=y1;
elseif v2==0
    y0=y2;
elseif v2==v1
    y0=(y1+y2)/2;
else
    y0=y1-v1*(y2-y1)/(v2-v1);
end
end

function line=map_reference_line(x_reference,y_reference,displacement_mode)
[ux,uy]=evaluate_displacement(x_reference,y_reference,displacement_mode);
line.x_reference=x_reference;
line.y_reference=y_reference;
line.x_deform=x_reference+ux;
line.y_deform=y_reference+uy;
end

function [energy_min,energy_max]=get_common_bulk_gap(local_result,mass_line,x_grid,...
    y_grid,x_slice,side_offset)
valence=[];
conduction=[];
for ix_slice=1:numel(x_slice)
    [~,ix]=min(abs(x_grid-x_slice(ix_slice)));
    y0=mass_line.y_reference(ix);
    if ~isfinite(y0); continue; end
    for sign_side=[-1,1]
        y_side=y0+sign_side*side_offset;
        if y_side<min(y_grid) || y_side>max(y_grid); continue; end
        mass_valley=zeros(1,2);
        d0_valley=zeros(1,2);
        for i_valley=1:2
            mass_valley(i_valley)=interp1(y_grid,...
                local_result.mass_all(:,ix,i_valley),y_side,'linear');
            d0_valley(i_valley)=interp1(y_grid,...
                local_result.d0_all(:,ix,i_valley),y_side,'linear');
        end
        valence(end+1)=max(d0_valley-abs(mass_valley)); %#ok<AGROW>
        conduction(end+1)=min(d0_valley+abs(mass_valley)); %#ok<AGROW>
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
min_stability_ratio=para_compute.gamma_stability_ratio;
gamma_max_left=zeros(size(energy_probe));
gamma_max_right=zeros(size(energy_probe));
gamma_stability_left=zeros(size(energy_probe));
gamma_stability_right=zeros(size(energy_probe));

% Keep lead modes whose broadening persists as eta is reduced.
for i_energy=1:numel(energy_probe)
    [~,Gamma_left]=get_lead_self_energy(energy_probe(i_energy),...
        eta_negf,H_left_00,H_left_01);
    [~,Gamma_right]=get_lead_self_energy(energy_probe(i_energy),...
        eta_negf,H_right_00,H_right_01);
    [~,Gamma_left_low_eta]=get_lead_self_energy(energy_probe(i_energy),...
        eta_negf/10,H_left_00,H_left_01);
    [~,Gamma_right_low_eta]=get_lead_self_energy(energy_probe(i_energy),...
        eta_negf/10,H_right_00,H_right_01);
    eigen_left=max(real(eig(full(Gamma_left))),0);
    eigen_right=max(real(eig(full(Gamma_right))),0);
    eigen_left_low_eta=max(real(eig(full(Gamma_left_low_eta))),0);
    eigen_right_low_eta=max(real(eig(full(Gamma_right_low_eta))),0);
    gamma_max_left(i_energy)=max([0;eigen_left]);
    gamma_max_right(i_energy)=max([0;eigen_right]);
    gamma_max_left_low_eta=max([0;eigen_left_low_eta]);
    gamma_max_right_low_eta=max([0;eigen_right_low_eta]);
    gamma_stability_left(i_energy)=gamma_max_left_low_eta/...
        max(gamma_max_left(i_energy),realmin);
    gamma_stability_right(i_energy)=gamma_max_right_low_eta/...
        max(gamma_max_right(i_energy),realmin);
end

score_left=min(gamma_max_left/gamma_tol-1,...
    gamma_stability_left/min_stability_ratio-1);
score_right=min(gamma_max_right/gamma_tol-1,...
    gamma_stability_right/min_stability_ratio-1);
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

function [Transmission,X_left]=get_transmission_NEGF(E_e,eta_negf,H_center,...
    H_left_00,H_left_01,H_right_00,H_right_01,index_left,index_right)
[Sigma_left,Gamma_left]=get_lead_self_energy(E_e,eta_negf,...
    H_left_00,H_left_01);
[Sigma_right,Gamma_right]=get_lead_self_energy(E_e,eta_negf,...
    H_right_00,H_right_01);

[U_left,D_left]=eig(full(Gamma_left),'vector');
gamma_scale=max(real(D_left));
index_gamma=find(real(D_left)>max(gamma_scale*1e-12,0));
if isempty(index_gamma)
    B_contact_left=zeros(size(Gamma_left,1),0);
else
    B_contact_left=U_left(:,index_gamma)*...
        diag(sqrt(real(D_left(index_gamma))));
end

N=size(H_center,1);
B_left=sparse(N,size(B_contact_left,2));
B_left(index_left,:)=B_contact_left;
Sigma_total_left=sparse(N,N);
Sigma_total_right=sparse(N,N);
Sigma_total_left(index_left,index_left)=Sigma_left;
Sigma_total_right(index_right,index_right)=Sigma_right;
M=(E_e+1i*eta_negf)*speye(N)-H_center-...
    Sigma_total_left-Sigma_total_right;
X_left=M\B_left;

X_left_at_right=X_left(index_right,:);
Transmission=real(sum(sum(conj(X_left_at_right).*...
    (Gamma_right*X_left_at_right))));
end

function j_current=get_current_NEGF(H_center,X_left,coord_ideal,...
    neighbor_list_1N,neighbor_list_2N,neighbor_list_3N)
e_charge=1.60217663e-19;
h_const=4.135667696e-15;
pref_vec=4*e_charge/h_const;
neighbor_all=[neighbor_list_1N(:,1:2);neighbor_list_2N(:,1:2);...
    neighbor_list_3N(:,1:2)];
Natom=size(H_center,1);
i_atom=neighbor_all(:,1);
j_atom=neighbor_all(:,2);
linear_index=sub2ind([Natom,Natom],j_atom,i_atom);
H_ji=full(H_center(linear_index));
% The figure uses left injection with f_L=1 and f_R=0.
green_lesser_ij=sum(X_left(i_atom,:).*conj(X_left(j_atom,:)),2);
j_bond=pref_vec*imag(H_ji.*green_lesser_ij);

j_current=zeros(3,Natom);
for m=1:size(neighbor_all,1)
    i_atom=neighbor_all(m,1);
    j_atom=neighbor_all(m,2);
    current_val=j_bond(m);
    vec_ij=coord_ideal(:,j_atom)-coord_ideal(:,i_atom);
    j_current(:,i_atom)=j_current(:,i_atom)+current_val*vec_ij;
end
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
    if max(norm(h,'fro'),norm(h_tilde,'fro'))<tol; break; end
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
% Generate adjacent cells with the same direct displacement mode, then
% freeze the boundary coupling as a locally periodic electrode.
coord_lead00=para_model.coord_ideal(:,index_lead);
coord_type=para_model.coord_type(index_lead);
coord_ideal_all=[coord_lead00-A_lead,coord_lead00,...
    coord_lead00+A_lead];
[ux,uy]=evaluate_displacement(coord_ideal_all(1,:),...
    coord_ideal_all(2,:),displacement_mode);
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

function [index_left,index_right,A_left,A_right]=...
    get_lead_index(coord_ideal,l)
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

function plot_manuscript_mass(local,reference_channel_line,model_title,save_path)
mass_scale=max(abs(local.mass_target(:)));
if mass_scale==0; mass_scale=1; end
z_line=(max(local.mass_target(:))+0.05*mass_scale)*...
    ones(size(reference_channel_line.x_deform));

fig=figure('Visible','on','Units','centimeters','Position',[3,3,8,4]);
surf(local.X_deform,local.Y_deform,local.mass_target,'EdgeColor','none');
view(2); hold on; axis equal tight; box on;
colormap(redblue_colormap(256));
caxis([-0.08,0.08]);
plot3(reference_channel_line.x_deform,reference_channel_line.y_deform,...
    z_line,'-.','Color',[0.10,0.60,0.20],'LineWidth',1.8);
ax=gca;
ax.FontSize=14;
ax.LineWidth=1;
yticks([0,100,200]);

print(fig,'-dpng','-r1000',fullfile(save_path,[model_title,'_mass.png']));
savefig(fig,fullfile(save_path,[model_title,'_mass.fig']));
end

function plot_manuscript_current(coord_deform,j_current,energy,transmission,save_path)
fig=figure('Units','centimeters','Position',[3,3,8,4]);
hold on;
Jx_raw=j_current(1,:);
Jy_raw=j_current(2,:);
x=coord_deform(1,:);
y=coord_deform(2,:);
index_bound=boundary(x',y',0.0);
x_bound=x(index_bound);
y_bound=y(index_bound);
grid_res=800;
x_edge=linspace(min(x)-0.5,max(x)+0.5,grid_res);
y_edge=linspace(min(y)-0.5,max(y)+0.5,grid_res);
[X_grid,Y_grid]=meshgrid(x_edge,y_edge);
in_mask=inpolygon(X_grid,Y_grid,x_bound,y_bound);

% Smooth each current component separately before taking the magnitude.
sigma=1.42*1.5;
Gx=exp(-(x_edge(:)-x).^2/(2*sigma^2));
Gy=exp(-(y_edge(:)-y).^2/(2*sigma^2));
Jx_grid=(Gy.*Jx_raw)*Gx.';
Jy_grid=(Gy.*Jy_raw)*Gx.';
J_mag_grid=sqrt(Jx_grid.^2+Jy_grid.^2);
J_mag_grid(~in_mask)=nan;
h=pcolor(X_grid,Y_grid,J_mag_grid);
plot(x_bound,y_bound,'k-','LineWidth',1);
shading interp;
set(h,'EdgeColor','none');
axis equal tight;
box on;
view(2);
colormap(slanCM('inferno'));
J_max=max(J_mag_grid(:),[],'omitnan');
if J_max>0; caxis([0,J_max]*0.8); end
ax=gca;
ax.FontSize=14;
xticks([-200,-100,0,100,200]);
yticks([0,100,200]);

figure_name=sprintf('L1_R0_E%s_T%s',num2str(energy),num2str(transmission));
print(fig,'-dpng','-r1000',fullfile(save_path,[figure_name,'.png']));
savefig(fig,fullfile(save_path,[figure_name,'.fig']));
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
