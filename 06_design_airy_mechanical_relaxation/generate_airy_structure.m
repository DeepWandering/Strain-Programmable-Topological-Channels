% Generate the reference lattice and Airy-deformed input for MD relaxation.
clearvars;

%% Environment and input
project_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(project_dir);
addpath(genpath(fullfile(repo_root,'common')));
para_model = jsondecode(fileread(fullfile(project_dir, 'case.json')));
save_path = fullfile(project_dir, 'result', para_model.case_id);
structure_dir = fullfile(save_path, 'structure');
if ~isfolder(structure_dir); mkdir(structure_dir); end
for name = {'fem', 'md'}
    directory = fullfile(save_path, name{1});
    if ~isfolder(directory); mkdir(directory); end
end

%% Generate the zigzag lattice in transport-cell order
ell = para_model.reference_bond_A;
[reference, types] = zigzag_lattice(para_model.geometry.nx, para_model.geometry.ny, ell);
lo = min(reference, [], 1);
hi = max(reference, [], 1);
para_model.geometry.x_min_A = lo(1);
para_model.geometry.x_max_A = hi(1);
para_model.geometry.y_min_A = lo(2);
para_model.geometry.y_max_A = hi(2);
para_model.geometry.Lx_A = para_model.geometry.nx * sqrt(3) * ell;
para_model.geometry.W_A = hi(2) - lo(2);
para_model.sections.period_A = sqrt(3) * ell;
fixed = any(reference(:,1:2) == lo(1:2) | reference(:,1:2) == hi(1:2), 2);
degree = reference_degree(reference, ell);
analytic = reference;
analytic(:,1:2) = reference(:,1:2) + airy_displacement(reference, para_model);

%% Write the two LAMMPS data files and MD inputs
case_id = para_model.case_id;
write_lammps_data(fullfile(structure_dir, [case_id '_undeformed.dat']), reference, types, reference);
write_lammps_data(fullfile(structure_dir, [case_id '_md_initial.dat']), analytic, types, reference);
write_md_groups(fullfile(structure_dir, 'boundary_groups.inc'), fixed, para_model.md);
file = fopen(fullfile(structure_dir, 'reference_degree.dat'), 'w');
assert(file >= 0, 'Could not open the coordination file.');
fprintf(file, '%d\n', numel(degree));
fprintf(file, '%d %d\n', [(1:numel(degree)).', degree].');
fclose(file);
file = fopen(fullfile(save_path, 'case.json'), 'w');
assert(file >= 0, 'Could not write the case snapshot.');
fprintf(file, '%s\n', jsonencode(para_model));
fclose(file);
fprintf('%s: %d atoms, %d fixed perimeter atoms.\n', case_id, numel(types), nnz(fixed));

%% Local functions
function [reference, types] = zigzag_lattice(nx, ny, ell)
validateattributes(nx, {'numeric'}, {'scalar','integer','>=',3});
validateattributes(ny, {'numeric'}, {'scalar','integer','>=',4});
assert(mod(ny,2)==0, 'The number of atoms per zigzag period must be even.');
rows = (0:ny-1).';
y_offset = [0;1;3;4];
x_offset = [0;1;1;0];
sublattice = [2;1;2;1];
index = mod(rows,4)+1;
x = x_offset(index) + 2*(0:nx-1);
y = 6*floor(rows/4)+y_offset(index);
reference = [x(:)*sqrt(3)*ell/2, repmat(y,nx,1)*ell/2, zeros(nx*ny,1)];
reference = reference - (min(reference,[],1)+max(reference,[],1))/2;
types = repmat(sublattice(index), nx, 1);
end

function degree = reference_degree(reference, ell)
grid = round((reference(:,1:2)-min(reference(:,1:2),[],1))./[sqrt(3)*ell/2,ell/2])+2;
shape = max(grid,[],1)+1;
occupied = false(shape);
occupied(sub2ind(shape,grid(:,1),grid(:,2))) = true;
degree = zeros(size(grid,1),1);
offsets = [1,1; 1,-1; 0,2; -1,-1; -1,1; 0,-2];
for k = 1:size(offsets,1)
    neighbors = grid+offsets(k,:);
    inside = neighbors(:,2)>=1 & neighbors(:,2)<=shape(2);
    degree(inside) = degree(inside)+occupied(sub2ind(shape,neighbors(inside,1),neighbors(inside,2)));
end
assert(all(degree>=1 & degree<=3), 'Unexpected reference coordination.');
end

function write_lammps_data(path, xyz, types, reference)
box = [min(min(xyz,[],1),min(reference,[],1))-20; ...
       max(max(xyz,[],1),max(reference,[],1))+20];
file = fopen(path, 'w');
assert(file >= 0, 'Could not open %s for writing.', path);
cleanup = onCleanup(@() fclose(file));
fprintf(file, 'Planar carbon ribbon with electronic sublattice types\n\n%d atoms\n2 atom types\n\n', numel(types));
axes_names = 'xyz';
for k = 1:3
    fprintf(file, '%.17g %.17g %clo %chi\n', box(1,k),box(2,k),axes_names(k),axes_names(k));
end
fprintf(file, '\nMasses\n\n1 12.011\n2 12.011\n\nAtoms # atomic\n\n');
fprintf(file, '%d %d %.17g %.17g %.17g\n', [(1:numel(types)).',types,xyz].');
end

function write_md_groups(path, fixed, md)
file = fopen(path, 'w');
assert(file >= 0, 'Could not open %s for writing.', path);
cleanup = onCleanup(@() fclose(file));
fprintf(file, 'variable pair_settings string "%s"\n', md.pair_style);
fprintf(file, 'variable etol equal %.17g\n', md.relative_energy_tolerance);
fprintf(file, 'variable ftol equal %.17g\n', md.final_force_tolerance_eV_A);
fprintf(file, 'variable continuation_ftol equal %.17g\n', md.continuation_force_tolerance_eV_A);
fprintf(file, 'variable maxiter equal %d\nvariable maxeval equal %d\n', md.max_iterations,md.max_evaluations);
fprintf(file, 'variable nfixed equal %d\nvariable natoms equal %d\n', nnz(fixed),numel(fixed));
ids = find(fixed);
for first = 1:100:numel(ids)
    fprintf(file, 'group boundary id');
    fprintf(file, ' %d', ids(first:min(first+99,numel(ids))));
    fprintf(file, '\n');
end
fprintf(file, 'group free subtract all boundary\n');
end

function u = airy_displacement(points, c)
% Zigzag SI S81 field, expressed in the reference coordinates.
p = c.geometry;
a = c.airy;
assert(strcmp(a.formula,'SI_S81') && a.orientation_rad==0 && a.c2_A==0);
X = points(:,1)-p.X0_A;
Y = points(:,2)-p.Y0_A;
nu = a.nu; g = a.g_inv_A; s = a.s; k = a.k_inv_A;
c1 = -g*p.target_amplitude_A/(2*k);
z = k*Y;
f = 2*cosh(z)+(1+nu)*z.*sinh(z);
h = (1-nu)*sinh(z)-(1+nu)*z.*cosh(z);
u = [s*X+g*X.*Y-c1*(f.*cos(k*X)-2), ...
     -nu*(s*Y+g*Y.^2/2)-g*X.^2/2+c1*h.*sin(k*X)];
end
