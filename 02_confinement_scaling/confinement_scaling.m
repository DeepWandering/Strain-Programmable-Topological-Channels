% Calculate channel confinement scaling in a zigzag Haldane nanoribbon.
% Scan the NEGF channel width, fit the selected interval, and plot the result.
clear all;

%% Environment and input
basedir_fem=fileparts(mfilename('fullpath'));
repo_root=fileparts(basedir_fem);
addpath(genpath(fullfile(repo_root,'common')));
model_dir=fullfile(repo_root,'model','nanoribbon');

ny_Atom=60;
nL=50;
input_file_name=fullfile(model_dir,sprintf('Haldane_nanoribbon_zigzag_nyAtom_%d_nxL_%d.dat',ny_Atom,nL));

%% Ribbon and NEGF parameters
[Natom,coord_ideal,coord_type]=read_lmp_data(input_file_name);

l=1.42;
A=diag([3*l,1,1]);
nearest_distance=[l,sqrt(3)*l,2*l];
t1=1;
t0=1*t1;
t2=1/3*t1;
t3=0*t1;
phi_0=-pi/3;

para_model.coord_ideal=coord_ideal;
para_model.coord_deform=coord_ideal;
para_model.coord_type=coord_type;
para_model.Natom=Natom;
para_model.A=A;
para_model.A_strain=A;
para_model.l=l;
para_model.nearest_distance=nearest_distance;
para_model.t=[t0,t1,t2,t3];
para_model.phi_0=phi_0;

% Place the strain anchor at the transverse midpoint of the reference ribbon.
y_c=(min(coord_ideal(2,:))+max(coord_ideal(2,:)))/2;
fit_indices=8:63; % Samples of the reference gradient grid.

para_compute.periodicity_dims=[0,0];
para_compute.enable_NNN=true;
para_compute.kpoint=[0;0;0];
para_compute.beta=3.37;
para_compute.strain_c=0.1963783237269027;
para_compute.delta_strain=para_compute.strain_c;
para_compute.y_c=y_c;
para_compute.E_e=-0.36;
para_compute.eta=1e-8;
para_compute.n_ident=10;

fprintf('MATLAB %s (%s)\n',version,version('-release'));
fprintf('Ribbon: %d rows x %d cells, %d atoms\n',ny_Atom,nL,Natom);
fprintf('Geometry: %s\n',input_file_name);

%% Strain-gradient grid
gradient_ref=linspace(1/20^2,0.5,1000)';
% Convert the gradient at the strain anchor to the deformed coordinate.
stretch_c=1+para_compute.strain_c;
gradient_current=gradient_ref/stretch_c;
x_current=sqrt(stretch_c)*(1./sqrt(gradient_ref));

in_fit=false(size(gradient_ref));
in_fit(fit_indices)=true;
assert(nnz(in_fit)>=2,'Select at least two distinct fit indices.');

%% NEGF strain-gradient scan
para_model=prepare_model(para_model,para_compute);
sigma_J=zeros(size(gradient_ref));
y_center=zeros(size(gradient_ref));
scan_timer=tic;
for k=1:numel(gradient_ref)
    [sigma_J(k),y_center(k)]=calculate_width(para_model,para_compute,gradient_ref(k));
    assert(isfinite(sigma_J(k)) && sigma_J(k)>0 && isfinite(y_center(k)),...
        'Invalid channel statistics at scan point %d.',k);
    if k==1 || mod(k,50)==0 || k==numel(gradient_ref)
        fprintf('NEGF %d/%d: k=%.12g, g_current=%.12g, sigma_J=%.12g A (%.1f s elapsed)\n',...
            k,numel(gradient_ref),gradient_ref(k),gradient_current(k),sigma_J(k),toc(scan_timer));
    end
end

%% Fit the selected interval
[x_current,order]=sort(x_current);
gradient_ref=gradient_ref(order);
gradient_current=gradient_current(order);
sigma_J=sigma_J(order);
y_center=y_center(order);
in_fit=in_fit(order);
x_fit=x_current(in_fit);
fit_design=[x_fit,ones(size(x_fit))];
[Q,R]=qr(fit_design,0);
parameter=R\(Q'*sigma_J(in_fit));
fprintf('Free-intercept fit (%d points): A=%.15g, B=%.15g\n',...
    nnz(in_fit),parameter(1),parameter(2));

%% Draw fitting
% Choose the nearest computed point at each uniformly spaced target in x.
x_target=linspace(min(x_current),max(x_current),30);
index_plot=zeros(size(x_target));
for k=1:numel(x_target)
    [~,index_plot(k)]=min(abs(x_current-x_target(k)));
end
index_plot=unique(index_plot);

fig=figure('Units','centimeters','Position',[2,2,7,7]);
ax=axes('Parent',fig);
hold(ax,'on');
h_data=scatter(ax,x_current(index_plot),sigma_J(index_plot),25,'o',...
    'MarkerEdgeColor','k','MarkerFaceColor','none','DisplayName','NEGF data');
% Extend the displayed line beyond the fit interval.
x_fit_line=linspace(0,max(x_current)+5,100)';
h_fit=plot(ax,x_fit_line,parameter(1)*x_fit_line+parameter(2),'r-',...
    'LineWidth',1.5,'DisplayName','Fit line');
xline(ax,min(x_fit),'k:','HandleVisibility','off');
xline(ax,max(x_fit),'k:','HandleVisibility','off');
xlim(ax,[0,ceil(max(x_current))+1]);
ylim(ax,[0,ceil(max(sigma_J)+2)]);
legend(ax,[h_fit,h_data],'Location','northwest','FontSize',12,'Box','on','Color','w');
box(ax,'on');
% Match the font setting of the reference export, including MATLAB's fallback.
ax.FontName='Airal';
ax.FontSize=14;

%% Save plot

save_path=fullfile(basedir_fem,'results',sprintf('ny%d_nL%d',ny_Atom,nL));
if ~isfolder(save_path)
    mkdir(save_path);
end

figure_basename=sprintf('A_%.3f_B_%.3f',parameter(1),parameter(2));
print(fig,'-dpng','-r1000',fullfile(save_path,[figure_basename,'.png']));
savefig(fig,fullfile(save_path,[figure_basename,'.fig']));
close(fig);
fprintf('Saved the confinement plot in %s\n',save_path);

%% Local functions
function para_model=prepare_model(para_model,para_compute)
[para_model.neighbor_list_1N,para_model.neighbor_list_2N,para_model.neighbor_list_3N]=...
    get_all_neighbor_list(para_model,para_compute,para_model.nearest_distance);
end

function [sigma_J,y_center]=calculate_width(para_model,para_compute,k_gradient)
coord_ideal=para_model.coord_ideal;
coord_type=para_model.coord_type;
coord_y=coord_ideal(2,:);
strain_offset=coord_y-para_compute.y_c;
z=(k_gradient/para_compute.delta_strain)*strain_offset;
% Integrate the bounded tanh strain profile in the reference coordinates.
log_cosh=abs(z)+log1p(exp(-2*abs(z)))-log(2);
coord_deform=coord_ideal;
coord_deform(2,:)=coord_y+para_compute.strain_c*strain_offset+...
    (para_compute.delta_strain^2/k_gradient)*log_cosh;
para_model.coord_deform=coord_deform;
H_center=get_Hamiltonian(para_model,para_compute);

% Left and right semi-infinite leads
cell_length=sqrt(3)*para_model.l;
x_min=min(coord_ideal(1,:)); x_max=max(coord_ideal(1,:));
index_lead_left=find(coord_ideal(1,:)<x_min+cell_length-0.01);
index_lead_right=find(coord_ideal(1,:)>x_max-cell_length+0.01);
assert(~any(ismember(index_lead_left,index_lead_right)),...
    'The ribbon is too short for distinct left and right lead cells.');
para_lead=para_model;
para_lead.coord_type=coord_type(index_lead_left);
[H_left_00,H_left_01]=get_lead_H(para_lead,para_compute,...
    coord_ideal(:,index_lead_left),coord_deform(:,index_lead_left),...
    [-cell_length;0;0],para_model.nearest_distance);
para_lead.coord_type=coord_type(index_lead_right);
[H_right_00,H_right_01]=get_lead_H(para_lead,para_compute,...
    coord_ideal(:,index_lead_right),coord_deform(:,index_lead_right),...
    [cell_length;0;0],para_model.nearest_distance);
gs_left=get_surface_g(para_compute.E_e,full(H_left_00),full(H_left_01));
gs_right=get_surface_g(para_compute.E_e,full(H_right_00),full(H_right_01));
Sigma_left=H_left_01*gs_left*H_left_01';
Sigma_right=H_right_01*gs_right*H_right_01';

% Sparse Green function and bond current for injection from the left
Natom=para_model.Natom;
Ez=para_compute.E_e+1i*para_compute.eta;
green_matrix=Ez*speye(Natom)-H_center;
green_matrix(index_lead_left,index_lead_left)=...
    green_matrix(index_lead_left,index_lead_left)-Sigma_left;
green_matrix(index_lead_right,index_lead_right)=...
    green_matrix(index_lead_right,index_lead_right)-Sigma_right;
% For lead occupations [1,0], only the left-lead columns of Gr are needed.
rhs=sparse(index_lead_left,1:numel(index_lead_left),1,Natom,numel(index_lead_left));
green_left=green_matrix\rhs;
Gamma_left=1i*(Sigma_left-Sigma_left');
green_weight=green_left*Gamma_left;
neighbor_1N=vertcat(para_model.neighbor_list_1N{1}{:});
neighbor_2N=vertcat(para_model.neighbor_list_2N{1}{:});
neighbor_3N=vertcat(para_model.neighbor_list_3N{1}{:});
neighbor_all=[neighbor_1N;neighbor_2N(:,1:4);neighbor_3N];
i_atom=neighbor_all(:,1); j_atom=neighbor_all(:,2);
Gn_ij=sum(green_weight(i_atom,:).*conj(green_left(j_atom,:)),2);
H_ji=full(H_center(sub2ind([Natom,Natom],j_atom,i_atom)));
pref_vec=4*1.60217663e-19/(4.135667696e-15);
j_bond=pref_vec*imag(H_ji.*Gn_ij);
vec_ij=coord_ideal(:,j_atom)-coord_ideal(:,i_atom);
j_current=zeros(3,Natom);
for i_direction=1:3
    j_current(i_direction,:)=accumarray(i_atom,...
        j_bond.*vec_ij(i_direction,:)',[Natom,1])';
end

% Measure the second moment in deformed y after trimming both device ends.
safe_margin=para_compute.n_ident*cell_length;
idx_valid=find(coord_deform(1,:)>x_min+safe_margin & ...
    coord_deform(1,:)<x_max-safe_margin);
assert(~isempty(idx_valid),'The ribbon has no interior atoms after trimming the device ends.');
j_norm=vecnorm(j_current(:,idx_valid),2,1);
coord_y_deform=coord_deform(2,idx_valid);
y_center=sum(j_norm.*coord_y_deform)/sum(j_norm);
sigma_J=sqrt(sum((coord_y_deform-y_center).^2.*j_norm)/sum(j_norm));
end

% Surface Green function from Sancho-Rubio decimation.
function gs=get_surface_g(E_e,H00,H01)

eta=10^-8;
Ez=E_e+1i*eta;
I=eye(size(H00));

h=H01;
h_tilde=H01';
Es=Ez*I-H00;
Eb=Ez*I-H00;

max_iter=100;
tol=10^-12;

for lambda=1:max_iter

    g=Eb\I;

    h_curr=h;
    h_tilde_curr=h_tilde;

    h=h_curr*g*h_curr;
    h_tilde=h_tilde_curr*g*h_tilde_curr;

    Es=Es-h_curr*g*h_tilde_curr;

    Eb=Eb-h_curr*g*h_tilde_curr-h_tilde_curr*g*h_curr;
    if norm(h)<tol
        break
    end

end

gs=Es\I;

end

% Strained Haldane Hamiltonian using reference and deformed bond lengths.
function H=get_Hamiltonian(para_model,para_compute)

hopping_energy = para_model.t;
nearest_distance = para_model.nearest_distance;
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
if isfield(para_compute, 'enable_NNN')
    enable_NNN = para_compute.enable_NNN;
else
    enable_NNN = false;
end

kpoint=para_compute.kpoint;

    H=sparse(Natom,Natom);
    k=[kpoint(1);kpoint(2);kpoint(3)];

    t0=hopping_energy(1);
    for n=1:Natom

        if coord_type(n)==1
            H(n,n)=H(n,n)+t0;
        else
            H(n,n)=H(n,n)-t0;
        end

    end

    t1=hopping_energy(2);
    for n_1N=1:size(neighbor_list_1N,2)
        neighbor_1N=neighbor_list_1N{n_1N};
        neighbor_1N=vertcat(neighbor_1N{:});
        for n=1:size(neighbor_1N,1)

            i_atom=neighbor_1N(n,1);
            j_atom=neighbor_1N(n,2);

            index_offset_x=neighbor_1N(n,3);
            index_offset_y=neighbor_1N(n,4);

            Rcoord_offset=coord_ideal(:,j_atom)-coord_ideal(:,i_atom)+...
                index_offset_x*A(:,1)+index_offset_y*A(:,2);
            Rcoord_deform_offset=coord_deform(:,j_atom)-coord_deform(:,i_atom)+...
                index_offset_x*A_strain(:,1)+index_offset_y*A_strain(:,2);

            phase= k.'*Rcoord_deform_offset;

            strain_d=norm(Rcoord_deform_offset);
            aCC=norm(Rcoord_offset);
            modified_t1=t1*exp( -beta*( strain_d/aCC - 1 ) );

            H(i_atom,j_atom)=H(i_atom,j_atom) + exp( 1i*phase )*modified_t1;
        end
    end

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

                    Rcoord_offset=coord_ideal(:,j_atom)-coord_ideal(:,i_atom)+...
                        index_offset_x*A(:,1)+index_offset_y*A(:,2);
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

    t3=hopping_energy(4);
    for n_3N=1:size(neighbor_list_3N,2)
        neighbor_3N=neighbor_list_3N{n_3N};
        neighbor_3N=vertcat(neighbor_3N{:});
        for n=1:size(neighbor_3N,1)

            i_atom=neighbor_3N(n,1);
            j_atom=neighbor_3N(n,2);

            index_offset_x=neighbor_3N(n,3);
            index_offset_y=neighbor_3N(n,4);

            Rcoord_offset=coord_ideal(:,j_atom)-coord_ideal(:,i_atom)+...
                index_offset_x*A(:,1)+index_offset_y*A(:,2);
            Rcoord_deform_offset=coord_deform(:,j_atom)-coord_deform(:,i_atom)+...
                index_offset_x*A_strain(:,1)+index_offset_y*A_strain(:,2);

            phase= k.'*Rcoord_deform_offset;

            strain_d=norm(Rcoord_deform_offset);
            aCC=norm(Rcoord_offset);
            modified_t3=t3*exp( -beta*( strain_d/aCC - 1 ) );

            H(i_atom,j_atom)=H(i_atom,j_atom) + exp( 1i*phase )*modified_t3;
        end
    end

    % Restore Hermiticity after floating-point accumulation.
    H=1/2*(H+H');

end

% First-neighbor entries store [i, j, cell offset x, cell offset y].
function Neighbors_1N=buildNeighborListPeriodic_1N(para_model,para_compute)

coord_ideal=para_model.coord_ideal;
A=para_model.A;
periodicity_dims=para_compute.periodicity_dims;
Natom = size(coord_ideal,2);
cutoff_radius_1N=para_compute.cutoff_radius_1N;

tolerance=1e-3;

% Bin reference coordinates by cutoff length.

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

offset_x_range=0;
if periodicity_dims(1)==1
    offset_x_range=[-1,0,1];
end

offset_y_range=0;
if periodicity_dims(2)==1
    offset_y_range=[-1,0,1];
end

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

% Search this bin and its adjacent bins.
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

% Second-neighbor entries append the signed turn around a common neighbor.
function Neighbors_2N=buildNeighborListPeriodic_2N(para_model,para_compute)

coord_ideal=para_model.coord_ideal;
Natom = para_model.Natom;
A=para_model.A;
Neighbors_1N=para_model.neighbor_list_1N{1};
periodicity_dims=para_compute.periodicity_dims;

cutoff_radius_1N=para_compute.cutoff_radius_1N;

cutoff_radius_2N=para_compute.cutoff_radius_2N;

tolerance=1e-3;

% Bin reference coordinates by cutoff length.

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

offset_x_range=0;
if periodicity_dims(1)==1
    offset_x_range=[-1,0,1];
end

offset_y_range=0;
if periodicity_dims(2)==1
    offset_y_range=[-1,0,1];
end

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

% Search this bin and its adjacent bins.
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

% Third-neighbor entries use the same layout as first-neighbor entries.
function Neighbors_3N=buildNeighborListPeriodic_3N(para_model,para_compute)

coord_ideal=para_model.coord_ideal;
A=para_model.A;
periodicity_dims=para_compute.periodicity_dims;
Natom = size(coord_ideal,2);
cutoff_radius_3N=para_compute.cutoff_radius_3N;

tolerance=1e-3;

% Bin reference coordinates by cutoff length.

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

offset_x_range=0;
if periodicity_dims(1)==1
    offset_x_range=[-1,0,1];
end

offset_y_range=0;
if periodicity_dims(2)==1
    offset_y_range=[-1,0,1];
end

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

% Search this bin and its adjacent bins.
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

% Build the three neighbor shells in order so the second shell can use the first.
function [neighbor_list_1N,neighbor_list_2N,neighbor_list_3N]=get_all_neighbor_list(para_model,para_compute,nearest_distance)

distance_1N=nearest_distance(1);
distance_2N=nearest_distance(2);
distance_3N=nearest_distance(3);

neighbor_list_1N={};
for i=1:numel(distance_1N)
    para_compute.cutoff_radius_1N=distance_1N(i);
    neighbor_list_1N{i}=buildNeighborListPeriodic_1N(para_model,para_compute);
end
    para_model.neighbor_list_1N=neighbor_list_1N;

neighbor_list_2N={};
for i=1:numel(distance_2N)
    para_compute.cutoff_radius_2N=distance_2N(i);
    neighbor_list_2N{i}=buildNeighborListPeriodic_2N(para_model,para_compute);
end
    para_model.neighbor_list_2N=neighbor_list_2N;

neighbor_list_3N={};
for i=1:numel(distance_3N)
    para_compute.cutoff_radius_3N=distance_3N(i);
    neighbor_list_3N{i}=buildNeighborListPeriodic_3N(para_model,para_compute);
end

end

% Extract the central cell and adjacent coupling from a three-cell lead.
function [H_00,H_01]=get_lead_H(para_model,para_compute,coord_lead00,coord_lead00_deform,A_lead,nearest_distance)

Natom_lead = size(coord_lead00, 2);

coord_lead_m1 = coord_lead00 - A_lead(:,1);
coord_lead_11 = coord_lead00 + A_lead(:,1);
coord_lead_all = [coord_lead_m1, coord_lead00, coord_lead_11];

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

idx_0 = (Natom_lead + 1) : (2 * Natom_lead);
idx_1 = (2 * Natom_lead + 1) : (3 * Natom_lead);

H_00 = H_all(idx_0, idx_0);

H_01 = H_all(idx_0, idx_1);

end

function [Natom,coord_data,coord_type]=read_lmp_data(filename)
% Read atomic coordinates and sublattice types from the nanoribbon structure.
fid=fopen(filename,'r');
if fid<0
    error('Cannot open the nanoribbon data file: %s',filename);
end
file_cleanup=onCleanup(@() fclose(fid)); 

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
