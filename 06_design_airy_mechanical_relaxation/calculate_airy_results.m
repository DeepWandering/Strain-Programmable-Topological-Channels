% Calculate strain, valley mass and bond-resolved NEGF for the three Airy configurations.
clearvars;

%% Environment and input
project_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(project_dir);
addpath(genpath(fullfile(repo_root,'common')));
default_case = jsondecode(fileread(fullfile(project_dir,'case.json')));
save_path = fullfile(project_dir,'result',default_case.case_id);
para_model = jsondecode(fileread(fullfile(save_path,'case.json')));
para_compute = struct('strain_grid_A',5,'interior_margin_A',20);
case_id = para_model.case_id;
structure_dir = fullfile(save_path,'structure');

%% Read and verify the three configurations
undeformed = read_lammps_atoms(fullfile(structure_dir,[case_id '_undeformed.dat']),false);
analytic = read_lammps_atoms(fullfile(structure_dir,[case_id '_md_initial.dat']),false);
fem = read_lammps_atoms(fullfile(save_path,'fem',[case_id '_fem_relaxed.lammpstrj']),true);
md = read_lammps_atoms(fullfile(save_path,'md',[case_id '_md_relaxed.lammpstrj']),true);
reference = undeformed(:,3:5);
types = undeformed(:,2);
positions = {analytic(:,3:5),fem(:,3:5),md(:,3:5)};
assert(isequal(undeformed(:,1:2),analytic(:,1:2),fem(:,1:2),md(:,1:2)), ...
    'The atom IDs and sublattices must match in all four coordinate files.');
lo = min(reference(:,1:2),[],1); hi = max(reference(:,1:2),[],1);
fixed = any(reference(:,1:2)==lo | reference(:,1:2)==hi,2);
assert(size(reference,1)==para_model.geometry.nx*para_model.geometry.ny);
assert(max(abs(reference(:,1:2)+airy_field(reference,para_model)-positions{1}(:,1:2)),[],'all')<1e-9, ...
    'The analytic coordinates differ from the case snapshot.');
fem_input = fullfile(save_path,'fem','airy_fem.inp');
if ~isfile(fem_input)
    fem_input = fullfile(project_dir,'FEM_relaxed','airy_fem.inp');
end
fem_perimeter = interpolate_fem_perimeter(reference(fixed,:),[lo;hi],fem_input,para_model);
fem_summary = struct('perimeter_interpolation_error_A', ...
    max(abs(positions{2}(fixed,:)-fem_perimeter),[],'all'), ...
    'perimeter_analytic_difference_A',max(abs(positions{2}(fixed,:)-positions{1}(fixed,:)),[],'all'));
assert(fem_summary.perimeter_interpolation_error_A<1e-7, ...
    'FEM perimeter differs from the quadratic interpolation of the prescribed displacement by %.6g A.', ...
    fem_summary.perimeter_interpolation_error_A);
fprintf('FEM perimeter interpolation error: %.3g A.\n',fem_summary.perimeter_interpolation_error_A);
assert(max(abs(positions{3}(fixed,:)-positions{1}(fixed,:)),[],'all')<1e-9 && ...
    max(abs(positions{3}(:,3)))<1e-12,'The MD perimeter or plane was not preserved.');
topology = reference_topology(reference,types,para_model.reference_bond_A);
md_summary = check_md_log(fullfile(save_path,'md','log.lammps'),para_model.md);
assert(all(vecnorm(positions{3}(topology.NN(:,2),:)-positions{3}(topology.NN(:,1),:),2,2)<2), ...
    'At least one original nearest-neighbor bond is missing.');
md_summary.displacement_rms_A = sqrt(mean(sum((positions{3}(~fixed,:)-positions{1}(~fixed,:)).^2,2)));

%% Recover maximum principal strain on a common reference grid
strain_grids = cell(1,3);
principal_strain = cell(1,3);
for k = 1:3
    [~,grid] = grid_displacement_gradient(reference,positions{k}, ...
        para_compute.strain_grid_A,para_compute.interior_margin_A);
    F = reshape(grid.F,[],4);
    linear_max = (F(:,1)+F(:,4))/2-1+hypot((F(:,1)-F(:,4))/2,(F(:,2)+F(:,3))/2);
    strain_grids{k} = grid;
    principal_strain{k} = reshape(100*linear_max,size(grid.F,1),size(grid.F,2));
end

%% Generate the reference mass triangulation
[cell_A,cell_B,mass_mesh] = mass_triangulation(reference,types,topology,para_model.reference_bond_A);
save(fullfile(save_path,'triangulation.mat'),'-struct','mass_mesh');

%% Recover actual-bond valley mass and its zero contour
span = para_model.sections.central_fraction;
sections_x = linspace(span*lo(1),span*hi(1),para_model.sections.count).';
analytic_line = analytic_mass_line(sections_x,lo(2),hi(2),para_model);
mass_results = cell(1,3);
for k = 1:3
    mass_results{k} = bond_mass(reference,positions{k},topology,analytic_line, ...
        para_model,cell_A,cell_B,mass_mesh);
end

%% Recompute transmission, site currents, and material-cut profiles
transport = calculate_transport(reference,types,positions,sections_x,para_model);
figure_energy = para_model.energy.representative_E_over_t1;
[difference,q] = min(abs(transport.spatial_energies-figure_energy));
assert(difference<1e-12,'The figure energy must be included in the spatial energies.');
md_summary.left_transmission = transport.transmission(transport.spatial_index(q),1,3);
md_summary.mean_current_width_A = mean(transport.cuts{3,1,q}.sigma_y);
md_summary.current_centroid_rms_to_analytic_A = sqrt(mean( ...
    (transport.cuts{3,1,q}.y_centroid-transport.cuts{1,1,q}.y_centroid).^2));

%% Save results for the figure script
save(fullfile(save_path,'airy_results.mat'),'para_model','para_compute','positions', ...
    'strain_grids','principal_strain','mass_results','transport','fem_summary','md_summary','-v7.3');
fprintf('%s: MD T = %.8f, centroid RMS = %.4f A, mean width = %.4f A.\n', ...
    case_id,md_summary.left_transmission,md_summary.current_centroid_rms_to_analytic_A, ...
    md_summary.mean_current_width_A);

%% Local functions
function expected = interpolate_fem_perimeter(reference,limits,input_path,c)
% A CPS8R edge interpolates the prescribed displacement at its three nodes.
input = fileread(input_path);
first = regexp(input,'(?m)^\*Node[ \t]*\r?$','end','once','ignorecase');
last = regexp(input,'(?m)^\*Element,','start','once','ignorecase');
assert(~isempty(first) && ~isempty(last) && first<last, ...
    'Missing Abaqus nodes in %s.',input_path);
rows = sscanf(strrep(input(first+1:last-1),',',' '),'%f',[3,Inf]).';
xy = 10*rows(:,2:3);
edge_tolerance_A = 1e-8;
assert(~isempty(xy) && max(abs([min(xy,[],1);max(xy,[],1)]-limits),[],'all')<edge_tolerance_A, ...
    'The FEM mesh and reference lattice have different bounds.');

expected = reference;
covered = false(size(reference,1),1);
for normal = 1:2
    tangent = 3-normal;
    for side = 1:2
        at_side = abs(reference(:,normal)-limits(side,normal))<edge_tolerance_A;
        on_edge = abs(xy(:,normal)-limits(side,normal))<edge_tolerance_A;
        edge = sortrows(xy(on_edge,:),tangent);
        coordinate = edge(:,tangent);
        assert(numel(coordinate)>=3 && mod(numel(coordinate),2)==1 && all(diff(coordinate)>0), ...
            'Expected three-node CPS8R elements along the FEM boundary.');
        vertices = coordinate(1:2:end);
        assert(all(abs(coordinate(2:2:end)-(vertices(1:end-1)+vertices(2:end))/2)<edge_tolerance_A), ...
            'The CPS8R midside nodes must lie at the edge midpoints.');
        query = min(max(reference(at_side,tangent),vertices(1)),vertices(end));
        element = discretize(query,vertices);
        left = 2*element-1;
        xi = 2*(query-coordinate(left))./(coordinate(left+2)-coordinate(left))-1;
        u = airy_field(edge,c);
        expected(at_side,1:2) = reference(at_side,1:2) + ...
            (xi.*(xi-1)/2).*u(left,:) + (1-xi.^2).*u(left+1,:) + ...
            (xi.*(xi+1)/2).*u(left+2,:);
        covered(at_side) = true;
    end
end
assert(all(covered),'At least one perimeter atom was not mapped to a FEM edge.');
end

function atoms = read_lammps_atoms(path,is_dump)
file = fopen(path,'r');
assert(file>=0,'Could not open %s.',path);
cleanup = onCleanup(@() fclose(file));
if is_dump
    assert(strcmp(fgetl(file),'ITEM: TIMESTEP'),'Invalid snapshot: %s.',path);
    fgetl(file);
    assert(strcmp(fgetl(file),'ITEM: NUMBER OF ATOMS'));
    count = str2double(fgetl(file));
    for k = 1:4; fgetl(file); end
    assert(strcmp(fgetl(file),'ITEM: ATOMS id type x y z'),'Unexpected snapshot columns.');
else
    count = NaN;
    line = fgetl(file);
    while ischar(line) && ~startsWith(strtrim(line),'Atoms')
        match = regexp(line,'^\s*(\d+)\s+atoms\s*$','tokens','once');
        if ~isempty(match); count = str2double(match{1}); end
        line = fgetl(file);
    end
    assert(ischar(line),'Missing Atoms section in %s.',path);
end
assert(isfinite(count) && count>0,'Invalid atom count in %s.',path);
data = textscan(file,'%f%f%f%f%f',count,'CollectOutput',true);
atoms = sortrows(data{1},1);
assert(size(atoms,1)==count && all(isfinite(atoms),'all') && ...
    isequal(atoms(:,1),(1:count).'),'Invalid or missing atom data in %s.',path);
end

function summary = check_md_log(path,md)
logtext = fileread(path);
completed = regexp(logtext,'(?m)^AIRY_CG_COMPLETE\s*$','once');
stops = regexp(logtext,'Stopping criterion\s*=\s*([^\r\n]+)','tokens');
energy = regexp(logtext,'Energy initial, next-to-last, final\s*=\s*([^\r\n]+)','tokens');
assert(~isempty(completed) && numel(stops)==2 && numel(energy)==2,'Expected two completed CG stages.');
forces = zeros(1,2);
for stage = 1:2
    reason = strtrim(stops{stage}{1});
    assert(any(strcmp(reason,{'force tolerance','energy tolerance'})), ...
        'CG stage %d stopped at %s.',stage,reason);
    marker = sprintf('(?m)^AIRY_CG_FINAL %d ([^\r\n]+)',stage);
    fields = regexp(logtext,marker,'tokens','once');
    assert(~isempty(fields),'Missing CG stage %d diagnostics.',stage);
    stats = sscanf(fields{1},'%f');
    assert(numel(stats)==8 && stats(4)==0 && stats(5)<1e-12,'Invalid CG terminal state.');
    forces(stage) = stats(2);
end
final_energy = sscanf(energy{end}{1},'%f');
assert(numel(final_energy)==3,'Invalid last-step energy record.');
relative_step = abs(final_energy(3)-final_energy(2))/(0.5*(abs(final_energy(3))+abs(final_energy(2))+1e-8));
assert(all(forces<=md.final_force_tolerance_eV_A) && relative_step<=md.relative_energy_tolerance, ...
    'The CG solution failed the residual-force or relative-energy requirement.');
summary = struct('max_free_force_eV_A',forces(2),'relative_energy_step',relative_step, ...
    'stage_max_free_force_eV_A',forces,'stopping_reasons',{[stops{:}]});
end

function line = analytic_mass_line(x,ymin,ymax,c)
y = linspace(ymin,ymax,161).';
roots = zeros(size(x));
for k = 1:numel(x)
    values = target_mass([repmat(x(k),size(y)),y],c);
    crossings = find((values(1:end-1)<0)~=(values(2:end)<0));
    assert(all(isfinite(values)) && isscalar(crossings),'Expected one analytic target-valley crossing.');
    roots(k) = fzero(@(v) target_mass([x(k),v],c),y(crossings:crossings+1));
end
xyz = [x,roots]+airy_field([x,roots],c);
line = table(x,roots,xyz(:,1),xyz(:,2),'VariableNames',{'X_ref_A','Y_analytic_A','x_mass_A','y_mass_A'});
end

function value = target_mass(points,c)
[~,grad] = airy_field(points,c);
values = analytic_mass(grad,c);
value = values(:,1);
end

function transport = calculate_transport(reference,types,positions,sections_x,c)
% Use the same analytic semi-infinite leads and actual interface bonds.
ny = c.geometry.ny;
n = size(reference,1);
end_atoms = {1:ny,n-ny+1:n};
lead = cell(1,2);
coupling = cell(3,2);
period = c.sections.period_A;
for side = 1:2
    end_cell = end_atoms{side};
    cell_ref = reference(end_cell,:);
    triplet = [cell_ref-[period,0,0];cell_ref;cell_ref+[period,0,0]];
    triplet_types = repmat(types(end_cell),3,1);
    middle = ny+(1:ny);
    outer = (side-1)*2*ny+(1:ny);
    triplet_analytic = triplet;
    triplet_analytic(:,1:2) = triplet(:,1:2)+airy_field(triplet,c);
    lead_H = hamiltonian(triplet,triplet_analytic,triplet_types,c);
    lead{side} = {full(lead_H(middle,middle)),full(lead_H(middle,outer))};
    for k = 1:3
        mixed = triplet_analytic;
        mixed(middle,:) = positions{k}(end_cell,:);
        interface_H = hamiltonian(triplet,mixed,triplet_types,c);
        coupling{k,side} = full(interface_H(middle,outer));
    end
end

eta = c.energy.eta_over_t1;
energies = linspace(c.energy.working_window_over_t1(1), ...
    c.energy.working_window_over_t1(2),c.energy.sample_count).';
spatial = c.energy.spatial_energies_over_t1(:);
[error,spatial_index] = min(abs(energies-spatial.'),[],1);
assert(all(error<1e-12) && numel(unique(spatial_index))==numel(spatial), ...
    'Each spatial energy must match a different point in the transmission scan.');
T = zeros(numel(energies),2,3);
diagnostics = struct('linear_residual',T,'mode_count',T, ...
    'surface_residual',zeros(numel(energies),2),'propagating',false(size(T)));
currents = cell(3,2,numel(spatial));
cuts = currents; profiles = currents; bond_flux = currents; injectivity = currents;
cut_error = zeros(3,2,numel(spatial));
continuity = cut_error;

% Surface Green functions are shared by all configurations.
surface = cell(numel(energies),2,2);
for e = 1:numel(energies)
    for side = 1:2
        [surface{e,side,1},diagnostics.surface_residual(e,side)] = ...
            surface_green(energies(e),eta,lead{side}{:});
        [surface{e,side,2},fine_residual] = surface_green(energies(e),eta/10,lead{side}{:});
        diagnostics.surface_residual(e,side) = max(diagnostics.surface_residual(e,side),fine_residual);
    end
end

for k = 1:3
    [H,pairs] = hamiltonian(reference,positions{k},types,c);
    assert(ishermitian(H),'The device Hamiltonian is not Hermitian.');
    hops = full(H(sub2ind([n,n],pairs(:,2),pairs(:,1))));
    raw = cell(2,numel(spatial));
    for e = 1:numel(energies)
        q = find(spatial_index==e,1);
        A = (energies(e)+1i*eta)*speye(n)-H;
        gamma = cell(1,2);
        for side = 1:2
            v = coupling{k,side};
            sigma = v*surface{e,side,1}*v';
            A(end_atoms{side},end_atoms{side}) = A(end_atoms{side},end_atoms{side})-sigma;
            gamma{side} = 1i*(sigma-sigma');
            finer = v*surface{e,side,2}*v';
            w = max(real(eig(gamma{side},'vector')));
            ratio = max(real(eig(1i*(finer-finer'),'vector')))/max(w,1e-15);
            diagnostics.propagating(e,side,k) = w>1e-5 && ratio>0.5 && ratio<2 && ...
                diagnostics.surface_residual(e,side)<1e-6;
        end
        factor = decomposition(A,'lu');
        for side = 1:2
            [t,flux,weight,residual,modes] = inject_modes(A,factor,end_atoms, ...
                gamma,side,c.energy.gamma_relative_cutoff,pairs,hops,~isempty(q));
            T(e,side,k) = t;
            diagnostics.linear_residual(e,side,k) = residual;
            diagnostics.mode_count(e,side,k) = modes;
            if ~isempty(q)
                raw{side,q} = flux;
                bond_flux{k,side,q} = flux;
                injectivity{k,side,q} = weight;
                currents{k,side,q} = site_current(pairs,flux,positions{k});
                div = accumarray([pairs(:,1);pairs(:,2)],[flux;-flux],[n,1]);
                interior = ny+1:n-ny;
                continuity(k,side,q) = max(abs(div(interior)+2*eta*weight(interior)));
                assert(continuity(k,side,q)<1e-6,'Bond current fails the continuity check.');
            end
        end
        fprintf('NEGF %d/3, E/t1 = %+.5f, TL = %.8f, TR = %.8f\n', ...
            k,energies(e),T(e,1,k),T(e,2,k));
    end
    [section_cuts,section_profiles,errors] = current_sections( ...
        sections_x,reference,positions{k},pairs,raw,T(spatial_index,:,k).',c,k==1);
    cuts(k,:,:) = reshape(section_cuts,1,2,[]);
    profiles(k,:,:) = reshape(section_profiles,1,2,[]);
    cut_error(k,:,:) = reshape(errors,1,2,[]);
end
assert(all(isfinite(T),'all') && max(diagnostics.linear_residual,[],'all')<1e-6, ...
    'The device Green function solve did not meet the residual tolerance.');
transport = struct('energies',energies,'spatial_energies',spatial,'spatial_index',spatial_index, ...
    'transmission',T,'diagnostics',diagnostics,'pairs',pairs,'bond_flux',{bond_flux}, ...
    'injectivity',{injectivity},'currents',{currents},'cuts',{cuts},'profiles',{profiles}, ...
    'continuity_max',continuity,'cut_flux_error',cut_error);
end

function [H,pairs] = hamiltonian(reference,xyz,types,c)
% Assemble the Haldane Hamiltonian using directed NN and NNN offsets.
p = c.electronic;
assert(p.t3_over_t1==0,'The Hamiltonian requires t3=0.');
pitch = c.reference_bond_A*[sqrt(3),1]/2;
ij = 1+round((reference(:,1:2)-min(reference(:,1:2),[],1))./pitch);
n = size(ij,1);
shape = max(ij,[],1);
lookup = zeros(shape);
lookup(sub2ind(shape,ij(:,1),ij(:,2))) = 1:n;
offsets = [1,1,0;1,-1,0;0,2,0;2,0,-1;1,3,1;1,-3,1];
bond = cell(6,1);
t = bond;
for k = 1:6
    j_grid = ij+offsets(k,1:2);
    i = find(all(j_grid>=1 & j_grid<=shape,2));
    j = lookup(sub2ind(shape,j_grid(i,1),j_grid(i,2)));
    keep = j>0; i = i(keep); j = j(keep);
    j = j(:);
    ratio = vecnorm(xyz(j,:)-xyz(i,:),2,2)./vecnorm(reference(j,:)-reference(i,:),2,2);
    hand = offsets(k,3);
    if hand==0
        assert(all(types(i)~=types(j)));
        unstrained = 1;
    else
        assert(all(types(i)==types(j)));
        unstrained = p.t2_over_t1*exp(1i*hand*pi*p.phi_over_pi*(3-2*types(i)));
    end
    bond{k} = [i,j];
    t{k} = unstrained.*exp(-p.beta*(ratio-1));
end
pairs = vertcat(bond{:});
t = vertcat(t{:});
i = pairs(:,1); j = pairs(:,2); ids = (1:n).';
H = sparse([i;j;ids],[j;i;ids],[t;conj(t);p.M_over_t1*(3-2*types)],n,n);
end

function [g,residual] = surface_green(E,eta,H0,H1)
% Sancho-Rubio decimation of the analytic semi-infinite lead.
I = eye(size(H0,1));
z0 = (E+1i*eta)*I-H0;
surface = z0; bulk = z0; a = H1; b = H1';
for iteration = 1:150
    updates = bulk\[a,b];
    ga = updates(:,1:size(I,1));
    gb = updates(:,size(I,1)+1:end);
    ab = a*gb; ba = b*ga;
    surface = surface-ab;
    bulk = bulk-ab-ba;
    a = a*ga; b = b*gb;
    if max([abs(a(:));abs(b(:))])<1e-13
        g = surface\I;
        residual = norm((z0-H1*g*H1')*g-I,'fro')/sqrt(size(I,1));
        return;
    end
end
error('Surface decimation did not converge at E/t1 = %.8g.',E);
end

function [T,flux,weight,residual,count] = inject_modes(A,factor,ends,gamma,side,cutoff,pairs,hops,store_current)
% Solve only the contact modes retained in Gamma; do not form the device inverse.
[U,D] = eig(gamma{side},'vector');
D = real(D);
assert(min(D)>=-max(1,max(D))*1e-8,'Contact Gamma is not positive semidefinite.');
keep = D>max(max(D)*cutoff,1e-15);
count = nnz(keep);
n = size(A,1);
receiving = ends{3-side};
modes = U(:,keep).*sqrt(D(keep)).';
T = 0; residual = 0; flux = []; weight = [];
if store_current
    flux = zeros(size(pairs,1),1);
    weight = zeros(n,1);
end
for first = 1:24:count
    columns = first:min(first+23,count);
    rhs = zeros(n,numel(columns));
    rhs(ends{side},:) = modes(:,columns);
    X = factor\rhs;
    out = X(receiving,:);
    T = T+real(sum(conj(out).*(gamma{3-side}*out),'all'));
    residual = max(residual,norm(A*X-rhs,'fro')/max(norm(rhs,'fro'),eps));
    if store_current
        weight = weight+sum(abs(X).^2,2);
        for b = 1:8000:size(pairs,1)
            section = b:min(b+7999,size(pairs,1));
            density = sum(X(pairs(section,1),:).*conj(X(pairs(section,2),:)),2);
            flux(section) = flux(section)+2*imag(hops(section).*density);
        end
    end
end
end

function current = site_current(pairs,flux,xyz)
ends = [pairs(:,1);pairs(:,2)];
weighted = flux.*(xyz(pairs(:,2),1:2)-xyz(pairs(:,1),1:2));
n = size(xyz,1);
current = [accumarray(ends,[weighted(:,1);weighted(:,1)],[n,1]), ...
           accumarray(ends,[weighted(:,2);weighted(:,2)],[n,1])]/2;
end

function [u,grad,eps,stress]=airy_field(points,c)
p=c.geometry; a=c.airy;
assert(strcmp(a.formula,'SI_S81') && a.orientation_rad==0 && a.c2_A==0,...
    'The field implementation requires zigzag SI S81.');
X=points(:,1)-p.X0_A; Y=points(:,2)-p.Y0_A;
nu=a.nu; g=a.g_inv_A; s=a.s; k=a.k_inv_A;
c1=-g*p.target_amplitude_A/(2*k);
z=k*Y; si=sin(k*X); co=cos(k*X); sh=sinh(z); ch=cosh(z);
f=2*ch+(1+nu)*z.*sh; h=(1-nu)*sh-(1+nu)*z.*ch;
ux=s*X+g*X.*Y-c1*(f.*co-2);
uy=-nu*(s*Y+g*Y.^2/2)-g*X.^2/2+c1*h.*si;
g11=s+g*Y+c1*k*f.*si;
g12=g*X-c1*k*((3+nu)*sh+(1+nu)*z.*ch).*co;
g21=-g*X+c1*k*h.*co;
g22=-nu*(s+g*Y)-c1*k*(2*nu*ch+(1+nu)*z.*sh).*si;
u=[ux,uy]; grad=[g11,g12,g21,g22]; eps=[g11,g22,(g12+g21)/2];
stress=[(g11+nu*g22)/(1-nu^2),(g22+nu*g11)/(1-nu^2),eps(:,3)/(1+nu)];
end

function mass=analytic_mass(g,c)
p=c.electronic; assert(p.t3_over_t1==0,'Mass rule currently requires t3=0.');
l=c.reference_bond_A; d1=l/2*[sqrt(3),1;-sqrt(3),1;0,-2];
d2=[d1(1,:)-d1(2,:);d1(1,:)-d1(3,:);d1(2,:)-d1(3,:)];
t1=zeros(size(g,1),3); t2=t1;
for a=1:3
    for shell=1:2
        if shell==1; v=d1(a,:); t=1; else; v=d2(a,:); t=p.t2_over_t1; end
        x=(1+g(:,1))*v(1)+g(:,2)*v(2); y=g(:,3)*v(1)+(1+g(:,4))*v(2);
        hop=t*exp(-p.beta*(hypot(x,y)/norm(v)-1));
        if shell==1; t1(:,a)=hop; else; t2(:,a)=hop; end
    end
end
cosine=(t1(:,3).^2-t1(:,1).^2-t1(:,2).^2)./(2*t1(:,1).*t1(:,2));
valid=abs(cosine)<1 & ((1+g(:,1)).*(1+g(:,4))-g(:,2).*g(:,3)>0);
mass=nan(size(g,1),2);
for valley=1:2
    hand=sign(sin(p.phi_over_pi*pi))*(3-2*valley); u1=hand*acos(min(max(cosine,-1),1));
    u2=pi-angle(t1(:,1)+t1(:,2).*exp(-1i*u1)); theta=[u1,u2,u2-u1];
    m=p.M_over_t1-2*sin(p.phi_over_pi*pi)*sum(t2.*sin(theta).*[1,-1,1],2);
    m(~valid)=nan; mass(:,valley)=m;
end
end

function topology=reference_topology(reference,types,ell)
% Exact reference lookup for zigzag graphene. Zero denotes a missing neighbor.
pitch=[sqrt(3)*ell/2,ell/2];
grid=(reference(:,1:2)-min(reference(:,1:2),[],1))./pitch;
ij=round(grid)+1;
assert(max(abs(grid-(ij-1)),[],'all')<1e-4,'Reference coordinates are off the honeycomb grid.');
shape=max(ij,[],1);
idx=sub2ind(shape,ij(:,1),ij(:,2));
assert(numel(unique(idx))==size(ij,1) && all(ismember(types,[1 2])));
lookup=zeros(shape); lookup(idx)=1:size(ij,1);
sgn=2*(types==1)-1;
d1=[-1,-1;1,-1;0,2];
d2=[-2,0;-1,-3;1,-3];
nn=neighbors(lookup,ij,sgn.*d1(:,1).',sgn.*d1(:,2).');
d2=[d2;-d2];
nnn=neighbors(lookup,ij,d2(:,1).',d2(:,2).');
topology=struct('nn',nn,'nnn',nnn,'NN',pairs_of(nn),'NNN',pairs_of(nnn));
end

function n=neighbors(lookup,ij,dx,dy)
x=ij(:,1)+dx; y=ij(:,2)+dy;
ok=x>=1 & x<=size(lookup,1) & y>=1 & y<=size(lookup,2);
n=zeros(size(x));
n(ok)=lookup(sub2ind(size(lookup),x(ok),y(ok)));
end

function pairs=pairs_of(neighbors)
i=repmat((1:size(neighbors,1)).',1,size(neighbors,2));
take=neighbors>i;
pairs=[i(take),neighbors(take)];
end

function [F,grid]=grid_displacement_gradient(reference,xyz,spacing,margin)
% Interpolate both sublattices, differentiate on the reference grid, then sample F.
validateattributes(spacing,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(margin,{'numeric'},{'scalar','real','finite','nonnegative'});
ref=reference(:,1:2);
lo=min(ref,[],1); hi=max(ref,[],1);
n=max(round((hi-lo)/spacing),3);
x=linspace(lo(1),hi(1),n(1)+1); y=linspace(lo(2),hi(2),n(2)+1);
dx=x(2)-x(1); dy=y(2)-y(1);
[X,Y]=meshgrid(x,y);
u=xyz(:,1:2)-ref;
U=zeros([size(X),2]); Fgrid=zeros([size(X),4]); F=zeros(size(ref,1),4);
interpolator=scatteredInterpolant(ref(:,1),ref(:,2),u(:,1),'linear','none');
for component=1:2
    interpolator.Values=u(:,component);
    U(:,:,component)=interpolator(X,Y);
    Fgrid(:,:,2*component-1)=fd_columns(U(:,:,component),dx);
    Fgrid(:,:,2*component)=fd_columns(U(:,:,component).',dy).';
end
Fgrid(:,:,1)=Fgrid(:,:,1)+1;
Fgrid(:,:,4)=Fgrid(:,:,4)+1;
for component=1:4
    F(:,component)=interp2(x,y,Fgrid(:,:,component),ref(:,1),ref(:,2),'linear',NaN);
end
valid=all(isfinite(F),2);
inner_lo=max(lo+margin,[x(2),y(2)]);
inner_hi=min(hi-margin,[x(end-1),y(end-1)]);
interior=valid & all(ref>=inner_lo & ref<=inner_hi,2);
grid=struct('x_A',x,'y_A',y,'displacement_A',U,'F',Fgrid,'valid_atom',valid,...
    'interior_atom',interior,'target_spacing_A',spacing,'dx_A',dx,'dy_A',dy,...
    'interior_margin_A',margin);
end

function d=fd_columns(u,h)
% Second-order centered interior and one-sided endpoints.
d=zeros(size(u));
d(:,2:end-1)=(u(:,3:end)-u(:,1:end-2))/(2*h);
d(:,1)=(-3*u(:,1)+4*u(:,2)-u(:,3))/(2*h);
d(:,end)=(3*u(:,end)-4*u(:,end-1)+u(:,end-2))/(2*h);
end

function [A,B,mesh] = mass_triangulation(reference,types,topology,ell)
% Triangulate the complete A/B cell centers on the integer honeycomb grid.
nn=topology.nn; nnn=topology.nnn;
A=find(types==1 & all(nn>0,2) & all(nnn>0,2));
B=nn(A,3); valid=all(nn(B,:)>0,2) & all(nnn(B,:)>0,2);
A=A(valid); B=B(valid);
assert(~isempty(A) && all(types(B)==2),'The ribbon needs complete A/B cells.');
check_phase(reference,nn,nnn,A,B);
centers=(reference(A,1:2)+reference(B,1:2))/2;
pitch=ell*[sqrt(3),1]/2;
ij=round((centers-min(centers,[],1))./pitch)+1;
shape=max(ij,[],1);
assert(all(shape>1),'The complete A/B cell centers must span an area.');
lookup=zeros(shape);
lookup(sub2ind(shape,ij(:,1),ij(:,2)))=(1:numel(A)).';

% The shortest edges form the interior triangles. Close the two vertical
% hull edges by joining consecutive centers on each outermost column.
j=neighbors(lookup,ij,[2,1,1],[0,3,-3]);
i=repmat((1:numel(A)).',1,3);
pairs=[i(j>0),j(j>0)];
for edge_x=[1,shape(1)]
    edge=find(ij(:,1)==edge_x);
    [~,order]=sort(ij(edge,2));
    edge=edge(order);
    pairs=[pairs;edge(1:end-1),edge(2:end)];
end
mesh=struct('cell_ids',int64(A),'centers',centers, ...
    'pairs',int32(unique(sort(pairs,2),'rows')));
end

function result=bond_mass(reference,xyz,topology,frozen,cfg,A,B,mesh)
% Reconstruct both valleys on the common reference triangulation.
nn=topology.nn; nnn=topology.nnn;
centers=mesh.centers;
deformed=(xyz(A,1:2)+xyz(B,1:2))/2;
p=cfg.electronic;
t1=(hops(reference,xyz,A,nn(A,:),1,p.beta)+hops(reference,xyz,B,nn(B,:),1,p.beta))/2;
tA=hops(reference,xyz,A,nnn(A,:),p.t2_over_t1,p.beta);
tB=hops(reference,xyz,B,nnn(B,:),p.t2_over_t1,p.beta);
tA=(tA(:,1:3)+tA(:,4:6))/2; tB=(tB(:,1:3)+tB(:,4:6))/2;
[mass,d0,residual,margin]=local_mass(t1,tA,tB,p);
assert(all(isfinite(mass),'all'),'Merged Dirac points in local periodic cells.');

pairs=mesh.pairs;
i=pairs(:,1); j=pairs(:,2);
dx=centers(j,1)-centers(i,1);
lo=min(centers(i,1),centers(j,1)); hi=max(centers(i,1),centers(j,1));
x=frozen.X_ref_A; yr=frozen.Y_analytic_A;
field=[mass,deformed];
profile=@(at)section_profile(at,centers,field,i,j,dx,lo,hi);
selected=nan(numel(x),3); counts=zeros(numel(x),2);
root_rows=cell(numel(x),2); sections=cell(numel(x),1);
for k=1:numel(x)
    [y,values]=profile(x(k));
    assert(all(diff(values(:,4))>0),'The deformed section must be monotone in y.');
    sections{k}=[y,values];
    for valley=1:2
        roots=section_roots(y,values(:,valley));
        counts(k,valley)=numel(roots);
        physical=interp1(y,values(:,3:4),roots,'linear');
        root_rows{k,valley}=[repmat([k,valley,x(k)],numel(roots),1),roots,physical];
        if valley==1 && ~isempty(roots)
            [~,near]=min(abs(roots-yr(k)));
            selected(k,:)=[roots(near),physical(near,:)];
        end
    end
end
names={'section','valley','X_ref_A','Y_ref_A','x_def_A','y_def_A'};
roots=array2table(vertcat(root_rows{:}),'VariableNames',names);
lines=table(x,yr,selected(:,1),selected(:,2),selected(:,3),counts(:,1),...
    'VariableNames',{'X_ref_A','Y_analytic_A','Y_ref_A','x_def_A','y_def_A','target_valley_roots'});
difference=lines.y_def_A-frozen.y_mass_A;
summary=struct('complete_AB_cells',numel(A),'section_count',numel(x),...
    'local_max_offdiag_residual',max(residual,[],'all'),'local_min_triangle_margin',min(margin),...
    'target_crossings_minmax',[min(counts(:,1)),max(counts(:,1))],...
    'partner_root_count',sum(counts(:,2)),'mean_physical_offset_A',mean(difference,'omitnan'),...
    'rms_physical_offset_A',sqrt(mean(difference.^2,'omitnan')));
span = [min(centers(:,1)), max(centers(:,1))];
full_line = extend_mass_line(lines,span,profile);
result = struct('deformed',deformed,'mass',mass,'line',full_line, ...
    'central_line',lines,'crossings',roots,'summary',summary);
end

function [y,values]=section_profile(x,centers,field,i,j,dx,lo,hi)
keep=lo<=x & x<=hi & dx~=0;
a=i(keep); b=j(keep);
fraction=(x-centers(a,1))./dx(keep);
[y,order]=sort(centers(a,2)+fraction.*(centers(b,2)-centers(a,2)));
values=field(a,:)+fraction.*(field(b,:)-field(a,:));
values=values(order,:);
if isempty(y); return; end
distinct=[true;diff(y)>1e-10]; y=y(distinct); values=values(distinct,:);
end

function roots=section_roots(y,m)
z=find(m(1:end-1).*m(2:end)<0);
fraction=-m(z)./(m(z+1)-m(z));
roots=sort([y(m==0);y(z)+fraction.*(y(z+1)-y(z))]);
end

function full=extend_mass_line(lines,span,profile)
% Extend from the existing branch toward each end of the cell-center hull.
x=lines.X_ref_A;
spacing=median(diff(x));
assert(isfinite(spacing) && spacing>0,'The central sections must have positive spacing.');
left=linspace(span(1),x(1),1+ceil(max(0,x(1)-span(1))/spacing)).';
right=linspace(x(end),span(2),1+ceil(max(0,span(2)-x(end))/spacing)).';
seeds=lines.Y_ref_A([1,end]);
missing=~isfinite(seeds);
fallback=lines.Y_analytic_A([1,end]);
seeds(missing)=fallback(missing);
left=continue_branch(flipud(left(1:end-1)),seeds(1),profile);
right=continue_branch(right(2:end),seeds(2),profile);
names={'X_ref_A','Y_ref_A','x_def_A','y_def_A','target_valley_roots'};
full=[array2table(flipud(left),'VariableNames',names);lines(:,names);...
      array2table(right,'VariableNames',names)];
end

function points=continue_branch(x,previous_y,profile)
points=[x,nan(numel(x),3),zeros(numel(x),1)];
for k=1:numel(x)
    [y,values]=profile(x(k));
    if numel(y)<2; continue; end
    roots=section_roots(y,values(:,1));
    points(k,5)=numel(roots);
    if isempty(roots); continue; end
    [~,near]=min(abs(roots-previous_y));
    previous_y=roots(near);
    physical=interp1(y,values(:,3:4),previous_y,'linear');
    points(k,2:4)=[previous_y,physical];
end
end

function check_phase(ref,nn,nnn,A,B)
directions=[1,-1,1];
for k=1:3
    for s=[1,-1]
        sites=A;
        if s==-1; sites=B; end
        other=nnn(sites,k); n1=nn(sites,:); n2=nn(other,:);
        common=(n1==n2(:,1) | n1==n2(:,2) | n1==n2(:,3)) & n1>0;
        assert(all(sum(common,2)==1),'Expected one common NN for NNN phase.');
        middle=sum(n1.*common,2);
        u=ref(middle,:)-ref(sites,:); v=ref(other,:)-ref(middle,:);
        sign_phase=-sign(u(:,1).*v(:,2)-u(:,2).*v(:,1));
        assert(all(sign_phase==s*directions(k)),'Reference hopping phase convention changed.');
    end
end
end

function t=hops(ref,xyz,sites,indices,prefactor,beta)
t=zeros(size(indices));
for k=1:size(indices,2)
    j=indices(:,k);
    ratio=vecnorm(xyz(j,:)-xyz(sites,:),2,2)./vecnorm(ref(j,:)-ref(sites,:),2,2);
    t(:,k)=prefactor*exp(-beta*(ratio-1));
end
end

function [mass,d0,residual,margin]=local_mass(t1,tA,tB,p)
hand=sign(sin(p.phi_over_pi*pi));
assert(p.t3_over_t1==0 && abs(sin(p.phi_over_pi*pi))>1e-12,'Expected t3=0 and nonzero sin(phi).');
a=t1(:,1); b=t1(:,2); c=t1(:,3);
cosine=(c.^2-a.^2-b.^2)./(2*a.*b);
valid=abs(cosine)<1;
margin=min([a+b-c,a+c-b,b+c-a],[],2);
mass=nan(size(a,1),2); d0=mass; residual=mass;
phi=p.phi_over_pi*pi*[1,-1,1];
for valley=1:2
    q1=hand*(3-2*valley)*acos(min(max(cosine,-1),1));
    q2=pi-angle(a+b.*exp(-1i*q1));
    angles=[q1,q2,q2-q1];
    aa=p.M_over_t1+2*sum(tA.*cos(angles+phi),2);
    bb=-p.M_over_t1+2*sum(tB.*cos(angles-phi),2);
    mass(valid,valley)=(aa(valid)-bb(valid))/2;
    d0(valid,valley)=(aa(valid)+bb(valid))/2;
    residual(valid,valley)=abs(c(valid)+a(valid).*exp(1i*q2(valid))+b(valid).*exp(1i*(q2(valid)-q1(valid))));
end
end

function [cuts,profiles,error]=current_sections(x,ref,xyz,ij,flux,T,cfg,is_analytic)
opts=cfg.sections;
w=opts.bin_width_A;
bins=w*(floor((min(xyz(:,2))-5)/w):ceil((max(xyz(:,2))+5)/w));
mid=(bins(1:end-1)+bins(2:end)).'/2; nb=numel(mid);
i=ij(:,1); j=ij(:,2); dx=ref(j,1)-ref(i,1);
xmin=min(ref(i,1),ref(j,1)); xmax=max(ref(i,1),ref(j,1));
ymin=min(ref(:,2)); ymax=max(ref(:,2));
low=ref(:,2)==ymin; high=ref(:,2)==ymax;
[low_x,L]=unique(ref(low,1)); low_y=xyz(low,2); low_y=low_y(L);
[high_x,H]=unique(ref(high,1)); high_y=xyz(high,2); high_y=high_y(H);
smooth_kernel=opts.smooth_weights(:)/sum(opts.smooth_weights);
radius=opts.peak_gaussian_sigma_bins*4;
offset=(-radius:radius).';
gaussian=exp(-.5*(offset/opts.peak_gaussian_sigma_bins).^2); gaussian=gaussian/sum(gaussian);
count = size(flux,2);
rows=zeros(numel(x),12,2,count); profile_rows=zeros(numel(x)*nb,5,2,count); error=zeros(2,count);
shift=opts.subcuts_within_period(:)*opts.period_A;
for m=1:numel(x)
    if is_analytic
        edge=[x(m),ymin;x(m),ymax];
        u=airy_field(edge,cfg);
        edge_y=edge(:,2)+u(:,2);
    else
        edge_y=[interp1(low_x,low_y,x(m));interp1(high_x,high_y,x(m))];
    end
    pick=cell(numel(shift),1); location=pick; direction=pick;
    for r=1:numel(shift)
        at=x(m)+shift(r);
        b=find(xmin<=at & at<xmax);
        a=(at-ref(i(b),1))./dx(b);
        pick{r}=b;
        location{r}=xyz(i(b),1:2)+a.*(xyz(j(b),1:2)-xyz(i(b),1:2));
        direction{r}=sign(dx(b));
    end
    b=vertcat(pick{:}); pos=vertcat(location{:}); hand=vertcat(direction{:});
    bin=discretize(pos(:,2),bins);
    assert(all(isfinite(bin)));
    sub_lengths=cellfun(@numel,pick);
    sub_index=repelem((1:numel(shift)).',sub_lengths);
    left_edge=mid<edge_y(1)+opts.edge_band_A; right_edge=mid>edge_y(2)-opts.edge_band_A;
    profile_row=(m-1)*nb+(1:nb);
    for q=1:count
        for d=1:2
            signed=(3-2*d)*hand.*flux{d,q}(b);
            net=accumarray(sub_index,signed,[numel(shift),1]);
            error(d,q)=max(error(d,q),max(abs(net-T(d,q)))/max(T(d,q),1e-15));
            weight=signed/numel(shift);
            raw=accumarray(bin,weight,[nb,1]);
            smooth=conv(raw,smooth_kernel,'same');
            positive=max(smooth,0); forward=sum(positive);
            centroid=dot(positive,mid)/max(forward,1e-15);
            width=sqrt(dot(positive,(mid-centroid).^2)/max(forward,1e-15));
            env=conv(raw,gaussian,'same'); [~,peak_idx]=max(env); peak=mid(peak_idx);
            secondary=false(size(mid));
            secondary(2:end-1)=positive(2:end-1)>positive(1:end-2) & ...
                               positive(2:end-1)>positive(3:end);
            secondary=secondary & abs(mid-peak)>2*width;
            edge_fraction=sum(positive(left_edge | right_edge))/max(forward,1e-15);
            xp=max(weight,0);
            xflux=dot(xp,pos(:,1))/max(sum(xp),1e-15);
            rows(m,:,d,q)=[x(m),xflux,centroid,width,peak,edge_y.',edge_fraction,sum(weight),...
                           max([0;positive(secondary)])/max(max(positive),1e-15),forward,sum(max(-smooth,0))];
            profile_rows(profile_row,:,d,q)=[repmat(x(m),nb,1),mid,raw,smooth,env];
        end
    end
end
cuts=cell(2,count); profiles=cuts;
cut_names={'X_ref_A','x_flux','y_centroid','sigma_y','y_peak','y_lower','y_upper','edge15',...
           'net_flux','secondary_ratio','forward_flux','backward_flux'};
profile_names={'X_ref_A','y_def','signed_flux','smoothed_signed_flux','peak_envelope'};
for q=1:count
    for d=1:2
        cuts{d,q}=array2table(rows(:,:,d,q),'VariableNames',cut_names);
        profiles{d,q}=array2table(profile_rows(:,:,d,q),'VariableNames',profile_names);
    end
end
end
