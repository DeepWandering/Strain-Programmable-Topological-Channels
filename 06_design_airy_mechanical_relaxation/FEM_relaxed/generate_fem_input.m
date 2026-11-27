% Generate a structured CPS8R Abaqus input with the prescribed Airy boundary displacement.
clearvars;

%% Environment and mesh parameters
project_dir = fileparts(fileparts(mfilename('fullpath')));
repo_root = fileparts(project_dir);
addpath(genpath(fullfile(repo_root,'common')));
para_model = jsondecode(fileread(fullfile(project_dir,'case.json')));
save_path = fullfile(project_dir,'result',para_model.case_id);
snapshot = fullfile(save_path,'case.json');
if isfile(snapshot)
    para_model = jsondecode(fileread(snapshot));
end
fem_dir = fullfile(save_path,'fem');
if ~isfolder(fem_dir); mkdir(fem_dir); end
path = fullfile(fem_dir,'airy_fem.inp');
submission_input = fullfile(project_dir,'FEM_relaxed','airy_fem.inp');

g = para_model.geometry;
bounds_nm = 0.1*[g.x_min_A,g.x_max_A,g.y_min_A,g.y_max_A];
mesh_size_nm = para_model.mesh_sizes_nm(end);
nx = [];  % Set both counts explicitly to override the target mesh size.
ny = [];
if isempty(nx); nx = ceil(diff(bounds_nm(1:2))/mesh_size_nm); end
if isempty(ny); ny = ceil(diff(bounds_nm(3:4))/mesh_size_nm); end
validateattributes(nx, {'numeric'}, {'scalar','integer','positive'});
validateattributes(ny, {'numeric'}, {'scalar','integer','positive'});
assert(abs(para_model.airy.nu-para_model.material.nu)<1e-12, ...
    'The Airy and elastic Poisson ratios must match.');

%% Mesh the rectangle and export the Abaqus deck
[nodes,elements,boundary] = rectangle_mesh(bounds_nm,nx,ny);
write_input(path,nodes,elements,boundary,para_model);

%% Update the deck used by the submission command
pending_input = [tempname(fileparts(submission_input)),'.inp'];
[copied,message] = copyfile(path,pending_input);
assert(copied,'Could not stage the Abaqus input: %s',message);
[updated,message] = movefile(pending_input,submission_input,'f');
assert(updated,'Could not update the Abaqus submission input: %s',message);
fprintf('%d x %d CPS8R elements.\nSubmission input: %s\nCase copy: %s\n', ...
    nx,ny,submission_input,path);

%% Local functions
function [nodes,conn,boundary] = rectangle_mesh(bounds,nx,ny)
[ix,iy] = ndgrid(0:2*nx,0:2*ny);
keep = mod(ix,2)==0 | mod(iy,2)==0;
ids = zeros(size(keep));
ids(keep) = 1:nnz(keep);
nodes = [bounds(1)+ix(keep)*diff(bounds(1:2))/(2*nx), ...
         bounds(3)+iy(keep)*diff(bounds(3:4))/(2*ny)];
boundary = ix(keep)==0 | ix(keep)==2*nx | iy(keep)==0 | iy(keep)==2*ny;
[i,j] = ndgrid(1:2:2*nx,1:2:2*ny);
i = i(:); j = j(:);
offsets = [0,0;2,0;2,2;0,2;1,0;2,1;1,2;0,1];
conn = zeros(numel(i),8);
for k = 1:8
    conn(:,k) = ids(sub2ind(size(ids),i+offsets(k,1),j+offsets(k,2)));
end
end

function write_input(path,nodes,conn,boundary,c)
m = c.material;
labels = find(boundary);
u = 0.1*airy_displacement(10*nodes(boundary,:),c);
file = fopen(path,'w');
assert(file>=0,'Could not write %s.',path);
cleanup = onCleanup(@() fclose(file));
fprintf(file,'*Heading\nStandalone Airy linear recovery; nm nN GPa\n*Node\n');
fprintf(file,'%d, %.15g, %.15g\n',[(1:size(nodes,1)).',nodes].');
fprintf(file,'*Element, type=CPS8R, elset=ALL_ELEMENTS\n');
fprintf(file,'%d, %d, %d, %d, %d, %d, %d, %d, %d\n',[(1:size(conn,1)).',conn].');
fprintf(file,'*Material, name=GRAPHENE_LINEAR\n*Elastic\n%.15g, %.15g\n',m.Y2D_N_per_m/m.thickness_nm,m.nu);
fprintf(file,'*Solid Section, elset=ALL_ELEMENTS, material=GRAPHENE_LINEAR\n%.15g\n',m.thickness_nm);
fprintf(file,'*Step, name=LOAD, nlgeom=NO\n*Static\n1., 1.\n*Boundary\n');
fprintf(file,'%d, 1, 1, %.15g\n%d, 2, 2, %.15g\n',[labels,u(:,1),labels,u(:,2)].');
fprintf(file,'*Output, field, frequency=1\n*Node Output\nU, RF\n*Element Output, directions=YES\nS, E, COORD\n');
fprintf(file,'*Output, history, frequency=1\n*Energy Output\nALLSE, ALLWK, ALLAE\n*End Step\n');
assert(isempty(ferror(file)),'Could not finish writing %s.',path);
end

function u = airy_displacement(points,c)
% Apply the same zigzag SI S81 field as in the structure generator.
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
