% Compute four-terminal transmission and the current-intensity map of a
% triaxially strained hexagon for Fig. 4(h).
clear

%% Environment and input
basedir_fem = fileparts(mfilename('fullpath'));
repo_root = fileparts(basedir_fem);
addpath(genpath(fullfile(repo_root, 'common')));

N = 40;
model_dir = fullfile(repo_root, 'model', 'triaxial_hexagon');
input_file_name = sprintf('triaxial_Haldane_%d_deformed.lammpstrj', N);
input_file = fullfile(model_dir, input_file_name);

para_compute.E0 = 0.05;
para_compute.eta = 1e-8;
para_compute.lead_width_fraction = 0.45;
para_compute.f_lead = [1, 0, 1, 0];

lead_width_fraction = para_compute.lead_width_fraction;
if ~isfinite(lead_width_fraction) || lead_width_fraction <= 0 || lead_width_fraction >= 1/2
    error('The lead width fraction must be between 0 and 1/2.');
end

save_path = fullfile(basedir_fem, 'result', 'highChern_transport');
transmission_path = fullfile(save_path, 'transmission');
current_path = fullfile(save_path, 'current');
if ~isfolder(transmission_path)
    mkdir(transmission_path);
end
if ~isfolder(current_path)
    mkdir(current_path);
end

[coord_ideal, coord_type, coord_deform] = read_lmp_lammpstrj(input_file);
Natom = size(coord_ideal, 2);

%% Central Hamiltonian
l = 1.42;
nearest_distance = [l, l*sqrt(3), l*2];

% Reference translation vectors used by the neighbor search.
A = [3*l, 0, 0; 0, 1, 0; 0, 0, 1];
para_model.coord_ideal = coord_ideal;
para_model.coord_deform = coord_deform;
para_model.coord_type = coord_type;
para_model.Natom = Natom;
para_model.A = A;
para_model.A_strain = A;
para_model.t = [0.2, 1, 0.5, 0.5];
para_model.phi_0 = -pi/2; % Clockwise second-neighbor paths have positive nu.

para_compute.periodicity_dims = [0, 0];
para_compute.kpoint = [0; 0; 0];
para_compute.beta = 3.37;

[neighbor_list_1N, neighbor_list_2N, neighbor_list_3N] = ...
    get_all_neighbor_list(para_model, para_compute, nearest_distance);
para_model.neighbor_list_1N = neighbor_list_1N;
para_model.neighbor_list_2N = neighbor_list_2N;
para_model.neighbor_list_3N = neighbor_list_3N;
H_center = get_Hamiltonian(para_model, para_compute);

%% Four contacts and lead Hamiltonians
% Select contacts on the ideal lattice and use deformed bonds for hopping.

Nedge = 4;
R = 3*l/sqrt(3)*N;
Rboundary = R-(l*2)/2*Nedge*1.01;
index_lead_left = [];
index_lead_right = [];
for i = 1:size(coord_ideal,2)
    x = coord_ideal(1,i);
    y = coord_ideal(2,i);
    if sqrt(3)*x+y+sqrt(3)*Rboundary<0
        index_lead_left = [index_lead_left,i];
    end
    if y-Rboundary*sqrt(3)/2>0
        index_lead_right = [index_lead_right,i];
    end
end

s_left = [1/2,-sqrt(3)/2,0]*coord_ideal;
s_right = coord_ideal(1,:);
s_left_min = min(s_left(index_lead_left));
s_left_max = max(s_left(index_lead_left));
s_right_min = min(s_right(index_lead_right));
s_right_max = max(s_right(index_lead_right));
width_left = lead_width_fraction*(s_left_max-s_left_min);
width_right = lead_width_fraction*(s_right_max-s_right_min);

index_lead = cell(1,4);
index_lead{1} = index_lead_left(s_left(index_lead_left)>=s_left_max-width_left-1e-5);
index_lead{2} = index_lead_right(s_right(index_lead_right)>=s_right_max-width_right-1e-5);
index_lead{3} = index_lead_right(s_right(index_lead_right)<=s_right_min+width_right+1e-5);
index_lead{4} = index_lead_left(s_left(index_lead_left)<=s_left_min+width_left+1e-5);
transport_vector = [-sqrt(3)/2,0,0,-sqrt(3)/2;...
                  -1/2,1,1,-1/2;...
                     0,0,0,0];
A_lead = 3*l*transport_vector;

index_contact = [index_lead{:}];
if length(unique(index_contact))~=length(index_contact)
    error('The lead contacts overlap.');
end

H_lead_00 = cell(1, 4);
H_lead_01 = cell(1, 4);
Natom_lead = zeros(1, 4);
for i_lead = 1:4
    index = index_lead{i_lead};
    coord_lead00 = coord_ideal(:, index);
    coord_lead_deform00 = coord_deform(:, index);
    Natom_lead(i_lead) = size(coord_lead00, 2);
    if Natom_lead(i_lead) == 0
        error('Lead %d has no contact atoms.', i_lead);
    end

    % Match the inner principal layer to the ideal device coordinates.
    coord_lead_m1 = coord_lead00 - A_lead(:, i_lead);
    index_inner = zeros(1, Natom_lead(i_lead));
    for i_atom = 1:Natom_lead(i_lead)
        [distance, index_inner(i_atom)] = min(vecnorm(coord_ideal - coord_lead_m1(:, i_atom)));
        if distance > 1e-3*l
            error('Cannot match the inner principal layer of lead %d.', i_lead);
        end
    end
    coord_lead_deform_m1 = coord_deform(:, index_inner);

    % Extrapolate the outer layer using the inner-to-boundary displacement.
    lead_step = coord_lead_deform00 - coord_lead_deform_m1;
    coord_lead11 = coord_lead00 + A_lead(:, i_lead);
    coord_lead_deform11 = coord_lead_deform00 + lead_step;
    coord_lead0022 = [coord_lead_m1, coord_lead00, coord_lead11];
    coord_lead_deform0022 = [coord_lead_deform_m1, coord_lead_deform00, coord_lead_deform11];
    para_model.coord_ideal = coord_lead0022;
    para_model.coord_deform = coord_lead_deform0022;
    para_model.coord_type = repmat(coord_type(index), 1, 3);
    para_model.Natom = size(coord_lead0022, 2);
    [para_model.neighbor_list_1N, para_model.neighbor_list_2N, para_model.neighbor_list_3N] = ...
        get_all_neighbor_list(para_model, para_compute, nearest_distance);
    H0022 = get_Hamiltonian(para_model, para_compute);
    n = Natom_lead(i_lead);

    % Freeze the boundary layer and its coupling to the outer layer.
    H_lead_00{i_lead} = full(H0022(n+1:2*n, n+1:2*n));
    H_lead_01{i_lead} = full(H0022(n+1:2*n, 2*n+1:3*n));
    if norm(H0022(1:n, 2*n+1:3*n), 'fro') > 1e-12
        error('Lead %d has hopping beyond adjacent principal layers.', i_lead);
    end
end

%% Four-terminal transmission
E0 = para_compute.E0;
eta = para_compute.eta;
Ez = E0 + 1i*eta;
contact_column = cell(1, 4);
Gamma = cell(1, 4);
Sigma_total = sparse(Natom, Natom);
for i_lead = 1:4
    contact_column{i_lead} = sum(Natom_lead(1:i_lead-1)) + (1:Natom_lead(i_lead));
    gs = get_surface_g(E0, H_lead_00{i_lead}, H_lead_01{i_lead}, eta);
    tau = H_lead_01{i_lead}';
    Sigma = tau'*gs*tau;
    Gamma{i_lead} = 1i*(Sigma - Sigma');
    Gamma{i_lead} = (Gamma{i_lead} + Gamma{i_lead}')/2;

    broadening_eigenvalues = real(eig(Gamma{i_lead}, 'vector'));
    if min(broadening_eigenvalues) < -1e-8*max(1, max(broadening_eigenvalues))
        error('The broadening matrix of lead %d has a significant negative eigenvalue.', i_lead);
    end
    index = index_lead{i_lead};
    Sigma_total(index, index) = Sigma_total(index, index) + Sigma;
end

% Solve for the Green-function columns at the contacts.
B = sparse(index_contact, 1:length(index_contact), 1, Natom, length(index_contact));
M = Ez*speye(Natom) - H_center - Sigma_total;
green_contact = M\B;

% Tij is transmission from lead j to lead i, without spin degeneracy.
Transmission = nan(4, 4);
for j_lead = 1:4
    for i_lead = 1:4
        if i_lead ~= j_lead
            Gij = green_contact(index_lead{i_lead}, contact_column{j_lead});
            Transmission(i_lead, j_lead) = ...
                real(trace(Gamma{i_lead}*Gij*Gamma{j_lead}*Gij'));
        end
    end
end
% Use the propagating modes of lead 1 to evaluate its Fisher-Lee reflection.
N1 = get_lead_mode_number(E0, H_lead_00{1}, H_lead_01{1});
[U, D] = eig(Gamma{1}, 'vector');
[D, order] = sort(real(D), 'descend');
if N1 > 0 && D(N1) <= 0
    error('The propagating modes of lead 1 are inconsistent with its broadening matrix.');
end
W1 = U(:, order(1:N1))*diag(sqrt(max(D(1:N1), 0)));
G11 = green_contact(index_lead{1}, contact_column{1});
r11 = eye(N1) - 1i*W1'*G11*W1;
R11 = real(trace(r11'*r11));

fprintf('\nE/t1=%.8f\n', E0);
fprintf('N1=%d, R11=%.10g, T21=%.10g, T31=%.10g, T41=%.10g\n', ...
    N1, R11, Transmission(2, 1), Transmission(3, 1), Transmission(4, 1));
writematrix(Transmission, fullfile(transmission_path, 'E0_transmission_matrix.csv'));

%% Bond current and site current
f_lead = para_compute.f_lead;
e_charge = 1.60217663e-19; % C
h_const = 4.135667696*10^-15; % eV s
pref_vec = 2*e_charge/h_const;

% Evaluate the correlation function only at nonzero Hamiltonian entries.
[index_i, index_j] = find(H_center);
correlation_bond = zeros(length(index_i), 1);
for i_lead = 1:4
    if f_lead(i_lead) == 0
        continue
    end
    Gi = green_contact(:, contact_column{i_lead});
    [U, D] = eig(Gamma{i_lead}, 'vector');
    source_wave = Gi*U*diag(sqrt(max(real(D), 0)));
    correlation_bond = correlation_bond + f_lead(i_lead)*...
        sum(source_wave(index_i, :).*conj(source_wave(index_j, :)), 2);
end
green_lesser = sparse(index_i, index_j, correlation_bond, Natom, Natom);
j_bond = pref_vec*imag((H_center.').*green_lesser);

% Sum outgoing bond currents along their ideal-lattice directions.

j_current = zeros(3, Natom);

neighbor_1N=neighbor_list_1N{1};
neighbor_1N=vertcat(neighbor_1N{:});
neighbor_2N=neighbor_list_2N{1};
neighbor_2N=vertcat(neighbor_2N{:});
neighbor_3N=neighbor_list_3N{1};
neighbor_3N=vertcat(neighbor_3N{:});

neighbor_all=[neighbor_1N;neighbor_2N(:,1:4);neighbor_3N];

for m=1:size(neighbor_all,1)
    i_atom = neighbor_all(m, 1);
    j_atom = neighbor_all(m, 2);

    current_val = j_bond(i_atom, j_atom);

    vec_ij = coord_ideal(:,j_atom) - coord_ideal(:,i_atom);

    j_current(:,i_atom) = j_current(:,i_atom) + current_val * vec_ij;

end

%% Current-intensity map
shrink_factor = 0.1;
fig=figure('units','centimeters','Position',[3, 3, 7, 7]);
hold on;

% Smooth the signed components before taking the magnitude.
Jx_raw = j_current(1, :);
Jy_raw = j_current(2, :);

x = coord_deform(1, :);
y = coord_deform(2, :);

% Mask the grid outside the deformed atomic boundary.
index_bound = boundary(x', y', shrink_factor);

x_bound = x(index_bound);
y_bound = y(index_bound);

grid_res = 800;
x_edge = linspace(min(x)-0.5, max(x)+0.5, grid_res);
y_edge = linspace(min(y)-0.5, max(y)+0.5, grid_res);
[X_grid, Y_grid] = meshgrid(x_edge, y_edge);

in_mask = inpolygon(X_grid, Y_grid, x_bound, y_bound);

sigma = 1.42*1.5;
Jx_grid = zeros(grid_res, grid_res);
Jy_grid = zeros(grid_res, grid_res);

for k = 1:length(x)
    dist2_grid = (X_grid - x(k)).^2 + (Y_grid - y(k)).^2;
    weight = exp(-dist2_grid / (2 * sigma^2));

    Jx_grid = Jx_grid + Jx_raw(k) * weight;
    Jy_grid = Jy_grid + Jy_raw(k) * weight;
end

J_mag_grid = sqrt(Jx_grid.^2 + Jy_grid.^2);
J_mag_grid(~in_mask) = NaN;

h = pcolor(X_grid, Y_grid, J_mag_grid);

plot(x_bound, y_bound, 'k-', 'LineWidth', 1);

shading interp;
set(h, 'EdgeColor', 'none');
axis equal;
box on
view(2);

if exist('slanCM','file')
    colormap(slanCM('inferno'));
else
    colormap(hot(256));
end
cb = colorbar;
cb.Ticks=[];
caxis([0,max(J_mag_grid(:))]*0.8)

ax=gca;
ax.FontSize=14;

xticks([-100,0,100])
yticks([-100,0,100])
ax.Position=[0.14,0.11,0.775,0.815];
cb.Position=[0.93,0.11,0.04,0.815];

current_tag = sprintf('current_E0_f1_%s_f2_%s_f3_%s_f4_%s', ...
    num2str(f_lead(1)), num2str(f_lead(2)), num2str(f_lead(3)), num2str(f_lead(4)));
print(fig, '-dpng', '-r1000', fullfile(current_path, [current_tag, '.png']));
savefig(fig, fullfile(current_path, [current_tag, '.fig']));
close(fig);

%% Local functions

function [coord_ideal, coord_type, coord_deform] = read_lmp_lammpstrj(filename)
[fid, message] = fopen(filename, 'r');
if fid < 0
    error('Cannot open trajectory %s (%s).', filename, message);
end
file_cleanup = onCleanup(@() fclose(fid));

first_frame = [];
last_frame = [];
atom_count = [];
line = fgetl(fid);
while ischar(line)
    if strcmp(strtrim(line), 'ITEM: NUMBER OF ATOMS')
        atom_count = str2double(fgetl(fid));
    elseif strcmp(strtrim(line), 'ITEM: ATOMS id type x y z')
        if isempty(atom_count) || ~isfinite(atom_count) || atom_count < 1 || atom_count ~= fix(atom_count)
            error('Invalid atom count in trajectory %s.', filename);
        end
        block_data = textscan(fid, '%f %f %f %f %f', atom_count, 'CollectOutput', true);
        last_frame = block_data{1};
        if size(last_frame, 1) ~= atom_count || any(~isfinite(last_frame(:)))
            error('Incomplete or invalid coordinate frame in trajectory %s.', filename);
        end
        if isempty(first_frame)
            first_frame = last_frame;
        end
    end
    line = fgetl(fid);
end
if isempty(first_frame)
    error('No coordinate frames with columns id type x y z in trajectory %s.', filename);
end

% Atom order may vary between LAMMPS frames.
first_frame = sortrows(first_frame, 1);
last_frame = sortrows(last_frame, 1);
if ~isequal(first_frame(:, 1), last_frame(:, 1))
    error('Atom IDs differ between the first and last frames of %s.', filename);
end
coord_ideal = first_frame(:, 3:5).';
coord_type = first_frame(:, 2).';
coord_deform = last_frame(:, 3:5).';
end

function gs = get_surface_g(E_e, H00, H01, eta)
% Sancho-Rubio decimation and Dyson backward-error check.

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
    if max(norm(h,'fro'),norm(h_tilde,'fro'))<tol
        break
    end

end

if max(norm(h,'fro'),norm(h_tilde,'fro'))>=tol
    error('The surface Green function did not converge in %d iterations.',max_iter);
end
gs=Es\I;
% Apply up to three Newton corrections to the surface Dyson equation.
for i_refine=1:3
    M=Ez*I-H00-H01*gs*H01';
    F=M*gs-I;
    backward_error=norm(F,'fro')/(norm(M,'fro')*norm(gs,'fro')+norm(I,'fro'));
    if backward_error<=1e-10
        break;
    end
    J=kron(I,M)-kron((H01'*gs).',H01);
    correction=J\(-F(:));
    gs=gs+reshape(correction,size(gs));
end
M=Ez*I-H00-H01*gs*H01';
backward_error=norm(M*gs-I,'fro')/(norm(M,'fro')*norm(gs,'fro')+norm(I,'fro'));
if backward_error>1e-10
    error('The surface Green function has excessive Dyson backward error: %.3e.',backward_error);
end

end

function H = get_Hamiltonian(para_model, para_compute)
hopping_energy = para_model.t;
A = para_model.A;
A_strain = para_model.A_strain;
coord_ideal = para_model.coord_ideal;
coord_deform = para_model.coord_deform;
Natom = para_model.Natom;
coord_type = para_model.coord_type;
neighbor_list_1N = para_model.neighbor_list_1N;
neighbor_list_2N = para_model.neighbor_list_2N;
neighbor_list_3N = para_model.neighbor_list_3N;
phi_0 = para_model.phi_0;
beta = para_compute.beta;
kpoint = para_compute.kpoint;

H=spalloc(Natom,Natom,13*Natom);
k=[kpoint(1);kpoint(2);kpoint(3)];

t0=hopping_energy(1);
for n=1:Natom

    if coord_type(n)==1
        H(n,n)=H(n,n)+t0;
    else
        H(n,n)=H(n,n)-t0;
    end

end

% First-neighbor hopping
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

% Second-neighbor hopping, including the directed Haldane phase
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

% Third-neighbor hopping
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

% Enforce Hermiticity after assembling the bond hoppings.
H = 1/2*(H + H');
end

function [neighbor_list_1N, neighbor_list_2N, neighbor_list_3N] = ...
    get_all_neighbor_list(para_model, para_compute, nearest_distance)
para_compute.cutoff_radius_1N = nearest_distance(1);
para_compute.cutoff_radius_2N = nearest_distance(2);
para_compute.cutoff_radius_3N = nearest_distance(3);

neighbor_list_1N = {buildNeighborListPeriodic_1N(para_model, para_compute)};
para_model.neighbor_list_1N = neighbor_list_1N;
neighbor_list_2N = {buildNeighborListPeriodic_2N(para_model, para_compute)};
neighbor_list_3N = {buildNeighborListPeriodic_3N(para_model, para_compute)};
end

function Neighbors_1N=buildNeighborListPeriodic_1N(para_model,para_compute)
% Build the first-neighbor list with a cell-based spatial search.

coord_ideal=para_model.coord_ideal;
A=para_model.A;
periodicity_dims=para_compute.periodicity_dims;
Natom = size(coord_ideal,2);
cutoff_radius_1N=para_compute.cutoff_radius_1N;

tolerance=1e-3;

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
% Build the second-neighbor list with a cell-based spatial search.

coord_ideal=para_model.coord_ideal;
Natom = para_model.Natom;
A=para_model.A;
Neighbors_1N=para_model.neighbor_list_1N{1};
periodicity_dims=para_compute.periodicity_dims;

cutoff_radius_1N=para_compute.cutoff_radius_1N;

cutoff_radius_2N=para_compute.cutoff_radius_2N;

tolerance=1e-3;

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
                    % Clockwise i-to-k-to-j paths have positive nu.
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
% Build the third-neighbor list with a cell-based spatial search.

coord_ideal=para_model.coord_ideal;
A=para_model.A;
periodicity_dims=para_compute.periodicity_dims;
Natom = size(coord_ideal,2);
cutoff_radius_3N=para_compute.cutoff_radius_3N;

tolerance=1e-3;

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

function Nmode = get_lead_mode_number(E_e, H00, H01)

% The generalized Bloch eigenproblem does not require an inverse of H01.
n=size(H00,1);
I=eye(n);
[V,D]=eig([E_e*I-H00,-H01';I,zeros(n)],...
    [H01,zeros(n);zeros(n),I],'vector');
index=find(isfinite(D) & abs(abs(D)-1)<1e-7);
lambda=D(index);
phi=V(n+1:2*n,index);
Nin=0;
Nout=0;
mode_error=0;
while ~isempty(lambda)
    % Diagonalize velocity in each degenerate Bloch subspace.
    group=find(abs(lambda-lambda(1))<1e-7);
    z=mean(lambda(group));
    z=z/abs(z);
    [Q,S,~]=svd(phi(:,group),'econ');
    keep=diag(S)>1e-8*max(diag(S));
    Q=Q(:,keep);
    Hk=H00+H01*z+H01'/z;
    mode_error=max(mode_error,norm((Hk-E_e*I)*Q,'fro')/max(1,norm(Hk,'fro')));
    velocity=Q'*(1i*(H01*z-H01'/z))*Q;
    velocity=real(eig((velocity+velocity')/2));
    if any(abs(velocity)<1e-8)
        error('Near-zero group velocity at E=%.8g. Choose an energy away from the mode threshold.',E_e);
    end
    Nin=Nin+sum(velocity<0);
    Nout=Nout+sum(velocity>0);
    lambda(group)=[];
    phi(:,group)=[];
end
if Nin~=Nout || mode_error>1e-7
    error('Lead mode classification failed. Incoming modes: %d, outgoing modes: %d.', Nin, Nout);
end
Nmode=Nin;
end
