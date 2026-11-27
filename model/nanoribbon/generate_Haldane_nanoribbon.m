% Generate a Haldane nanoribbon and write its structure as a LAMMPS data file.
clear all;

%% Environment and input
basedir_fem=fileparts(mfilename('fullpath'));
model_dir=fileparts(basedir_fem);
save_path=basedir_fem;
diary(fullfile(save_path,'generate_Haldane_nanoribbon.log'));
fprintf('MATLAB version: %s\n',version);

input_file_name=fullfile(model_dir,'haldane_bulk','Haldane_model.dat');
fprintf('Input file: %s\n',input_file_name);
[Nb,coord_data,coord_type]=read_lmp_data(input_file_name);

% The distance of the nearest atom
l=1.42;
%lattic basis vector: A and the length: a0
nearest_distance=1.42;
a0=nearest_distance*sqrt(3);
A=[a0,          0,            0;
   a0*cos(pi/3),a0*sin(pi/3), 0;
   0,           0,            a0].';


fprintf('data read completed\n\n');

%% generating
tic;
fprintf('data preprocessing...\n');

% The distance of the nearest atom
nearest_distance=l;

% Rotation matrix.
Rotate=@(theta)[cos(theta),-sin(theta),0;sin(theta),cos(theta),0;0,0,1];

% ***********************************************



% % Ribbon type and number of atoms along y.
% ribbon_type='armchair';
% nWatom=40;

% Use an even number of atoms along y for a zigzag ribbon.
ribbon_type='zigzag';
nWatom=60;

% % Choose the number of unit cells along x for an approximately square ribbon.
% nL=round(sqrt(3)/4*nWatom);

% Number of unit cells along x.
nL=50;

% ***********************************************



if isequal(ribbon_type,'armchair')
    
    % nL and nW count hexagonal cells along the armchair and zigzag directions.
    % nWatom counts atoms along the zigzag direction. An even count gives an asymmetric ribbon along y.

%     nW=(nWatom-1)/2;
    % Cutoff radius.
    R_cut=l*1.1;

    Length=nL*3*l;
    Width=(nWatom-1)*l*sqrt(3)/2;
    
    % Center the armchair unit cell at the origin.
    % Find the geometric center of the unit cell.
    coord_data=Rotate(-pi/6)*coord_data;
    A=Rotate(-pi/6)*A;
    
    centroid=mean(coord_data,2);

    coord_data=coord_data-centroid;
    % Define the ribbon bounds above the reference unit cell.
    vertex1=[-Length/2; 0;0]+[-1e-6;-1e-6;0];% Tolerance.
    vertex2=[ Length/2; 0;0]+[ 1e-6;-1e-6;0];
    vertex3=[ Length/2;Width;0]+[ 1e-6; 1e-6;0];
    vertex4=[-Length/2;Width;0]+[-1e-6; 1e-6;0];


    
elseif isequal(ribbon_type,'zigzag')
    
    % nL and nW count hexagonal cells along the armchair and zigzag directions.
    % nWatom is the even number of atoms along the armchair direction (y).

    nW=(nWatom-2)/2;
    % Cutoff radius.
    R_cut=l*1.1;

    Length=nL*sqrt(3)*l;
    Width=(nW*3/2*l+1/2*l);
    
    coord_data=Rotate(pi/3)*coord_data;
    A=Rotate(pi/3)*A;
    
    % Offset the zigzag unit-cell center from the origin by sqrt(3)*l/3.
    % Find the geometric center of the unit cell.
    centroid=mean(coord_data,2);

    coord_data=coord_data-centroid-[1/3*sqrt(3)*l;0;0];

    % Define the ribbon bounds relative to the reference unit cell.
    vertex1=[-Length/2; -l;0]+[-1e-6;-1e-6;0];
    vertex2=[ Length/2; -l;0]+[ 1e-6;-1e-6;0];
    vertex3=[ Length/2;-l+Width;0]+[ 1e-6; 1e-6;0];
    vertex4=[-Length/2;-l+Width;0]+[-1e-6; 1e-6;0];
    
    
end


vertex=[vertex1 vertex2 vertex3 vertex4];

Nvertex=size(vertex,2);


% Find the range of lattice-vector coefficients relative to the origin.
% Store the lower and upper bounds for the two in-plane coefficients in nlimit.
% Convert Cartesian coordinates to coordinates in the nonorthogonal lattice basis.
% The lattice vectors v1, v2, and v3 form the columns of V.
% Let a be the Cartesian coordinates and c the lattice coordinates.
% Then V*c = a, so c = inv(V)*a.
temp_nlimit=zeros(3,Nvertex);
for i=1:Nvertex
        temp_nlimit(:,i)=inv(A)*vertex(:,i);
end

%Set the bounds for the lattice-vector coefficients.
nlimit(1,1)=fix( min( temp_nlimit(1,:) ) )-5;
nlimit(1,2)=fix( max( temp_nlimit(1,:) ) )+5;
nlimit(2,1)=fix( min( temp_nlimit(2,:) ) )-5;
nlimit(2,2)=fix( max( temp_nlimit(2,:) ) )+5;

nx=nlimit(1,1):nlimit(1,2);
ny=nlimit(2,1):nlimit(2,2);


% Generate the lattice.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Collect the atom coordinates inside the ribbon polygon.
coord_temp=[];
coord_type=[];
for i=nx
    for j=ny
        
        pointcoord=i*A(:,1)+j*A(:,2);
%         inside=inpolygon(pointcoord(1,:),pointcoord(2,:),vertex(1,:),vertex(2,:));
        
 
        for m=1:Nb
            coord_m=pointcoord+coord_data(:,m);
            inside=inpolygon(coord_m(1,:),coord_m(2,:),vertex(1,:),vertex(2,:));
%             outside=isInsidePolygon( polygonVertex(100,R_cut),pointcoord+coord_data(:,m) );
            outside=0;
%             inside=1;
           if inside && ~outside
                temp_point=coord_data(:,m)+pointcoord;
                coord_temp=[coord_temp,temp_point];
                coord_type=[coord_type,m];
           end
        end
        
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Keep atoms with finite coordinates in coord_double.


%Assemble the final atom coordinates.
inf_columns=isinf(coord_temp);
inf_columns=any(inf_columns,1);
coord_double=coord_temp(:, ~inf_columns);
% coord_double=coord_double+centroid;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Plot the ribbon.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure;
hold on;
%Plot the ribbon polygon.
x = vertex(1,:);
y = vertex(2,:);
% Draw the polygon boundary.
pl=plot([x, x(1)], [y, y(1)], '-o','LineWidth',2); % '-o' connects the vertices with lines and adds circle markers.
pl.Color=[0.8500 0.3250 0.0980 0.2];
% % Plot the cutoff region.
% 
% vertex=polygonVertex(100,R_cut);
% x = vertex(1,:);
% y = vertex(2,:);
% plot([x, x(1)], [y, y(1)], '--','LineWidth',2); % '--' draws a dashed outline.


% % Plot the bonds.
% [row,col,~,~]=judge_neighbor(coord_double,nearest_distance);
% 
% plot_bond(coord_double,row,col,3)

%Plot the atoms.
scatter(coord_double(1,:),coord_double(2,:),'filled','k');

% %Identify nearest neighbors.
% [row,col]=judge_neighbor(coord_double,nearest_distance);
% %Draw the bonds.
% plot_bond(coord_double,row,col);

axis equal;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% write into lammps data file
% mass of atoms
atom_mass=ones(1,size(coord_double,2))*12;


% box boundary
% the first, second, third col represent x, y, z boundary
box_scale=zeros(2,3);
box_scale(:,1)=[vertex1(1);vertex2(1)];
box_scale(:,2)=[vertex1(2);vertex3(2)];
box_scale(:,3)=[-5;5];



% tilt=[A(1,2);0;0];
tilt=[0;0;0];


% % atom bond
% [row,col,~,~]=judge_neighbor(coord_double,nearest_distance);


% Nbond=0;
% for i = 1:size(row,1)
%     if row(i)<col(i)
%         Nbond=Nbond+1;
%     end
% end


datafilename=fullfile(save_path,sprintf('Haldane_nanoribbon_%s_nyAtom_%d_nxL_%d.dat',ribbon_type,nWatom,nL));

write_lmp_data(coord_double,coord_type,atom_mass,box_scale,tilt,datafilename)

fprintf('Wrote %s\n',datafilename);
diary off;

%% function [Natom,coord_data,coord_type]=read_lmp_data(filename)
function [Natom,coord_data,coord_type]=read_lmp_data(filename)

% filename=['data\',filename];
%open the file
fid=fopen(filename,"r");

% atoms number
while true
    line=fgetl(fid);
    if ischar(line)
        
        % ------------------------------------------------
        % atoms number
        if contains(line,'atoms')
            matches=regexp(line, '[-+]?[0-9]*\.?[0-9]+','match');
            temp_vector=str2double(matches);
            Natom=temp_vector(1);
        end
        % ------------------------------------------------
        
        % ------------------------------------------------
        % atom types
        if contains(line,'atom types')
            matches=regexp(line, '[-+]?[0-9]*\.?[0-9]+','match');
            temp_vector=str2double(matches);
            Ntype=temp_vector(1);
        end
        % ------------------------------------------------
        
        % ------------------------------------------------    
        % box and lattice vector
        if contains(line,'xlo') && contains(line,'xhi')
            matches=regexp(line, '[-+]?[0-9]*\.?[0-9]+','match');
            temp_vector=str2double(matches);
            xlo=temp_vector(1);
            xhi=temp_vector(2);
        end

        if contains(line,'ylo') && contains(line,'yhi')
            matches=regexp(line, '[-+]?[0-9]*\.?[0-9]+','match');
            temp_vector=str2double(matches);
            ylo=temp_vector(1);
            yhi=temp_vector(2);
        end       

        if contains(line,'zlo') && contains(line,'zhi')
            matches=regexp(line, '[-+]?[0-9]*\.?[0-9]+','match');
            temp_vector=str2double(matches);
            zlo=temp_vector(1);
            zhi=temp_vector(2);
        end      
        
        if contains(line,'xy') && contains(line,'xz') && contains(line,'yz')
            matches=regexp(line, '[-+]?[0-9]*\.?[0-9]+','match');
            temp_vector=str2double(matches);
            xy=temp_vector(1);
            xz=temp_vector(2);
            yz=temp_vector(3);
        end
        % ------------------------------------------------
        
        % ------------------------------------------------
        % atom mass

        if contains(line,'Masses')
            atom_mass=zeros(1,Ntype);
            while true
                line=fgets(fid);
                if ~isempty(strtrim(line))
                    temp_vector=str2num(line);
                    atom_mass(1)=temp_vector(2);
                    break;
                end
            end
            
            for i=2:Ntype
                line=fgets(fid); 
                temp_vector=str2num(line);
                atom_mass(i)=temp_vector(2);
            end
        end
        % ------------------------------------------------
        
        
        % ------------------------------------------------

        % atoms coord and type 
        if contains(line,'Atoms')
            coord_info=zeros(5,Natom);
            while true
                line=fgetl(fid);
                if ~isempty(strtrim(line))
                    temp_vector=str2num(line);
                    coord_info(:,1)=temp_vector;
                    break;
                end
            end
            
            for i=2:Natom
                line=fgetl(fid); 
                temp_vector=str2num(line);
                coord_info(:,i)=temp_vector;
            end
            break;
        end
            
        
        % ------------------------------------------------
    end
    
end
coord_type=coord_info(2,:);
coord_data=coord_info(3:5,:);

%close file
fclose(fid);

end

%% Read a custom input file.
function [title,a0,length,t,Nb,coord_data,Np,A,hspoint_coeff,dim]=input_data(filename)

% filename=['data\',filename];
%open the file
fid=fopen(filename,"r");

%the title:note the line break
title=fgets(fid);
title = regexprep(title, '\s+$', '');  % Remove trailing whitespace.

%the length of lattice vector
a0=str2double( fgets(fid) );

%nearest-distant in different kind of bond
length=str2num( fgets(fid) );

%hopping energy in different kind of bond
t=str2num( fgets(fid) );

%read Nb:number of atoms in a primitive cell
Nb=str2double( fgets(fid) );
 
coord_data=zeros(3,Nb);

for m=1:Nb
    
    coord_data(:,m)=str2num( fgets(fid) ).';
    
end

%read Np:number of primitive cell 
Np=str2double( fgets(fid) );

%read lattice vector
A=zeros(3,3);
for m=1:3
    
    A(:,m)=str2num( fgets(fid) ).';
    
end

%read hspoint: 
%number of hspoint:Nhsp
Nhsp=str2double( fgets(fid) );

%coefficient of reciprocal lattice vector
hspoint_coeff=zeros(3,Nhsp);

for m=1:Nhsp
    
    hspoint_coeff(:,m)=str2num( fgets(fid) ).';
    
end

%dimension of problem
dim=str2double( fgets(fid) );

%close file
fclose(fid);

end

%% function [row,col,Rcoord_double,Rnorms]=judge_neighbor(coord_double,nearest_distance)
function [row,col,Rcoord_double,Rnorms]=judge_neighbor(coord_double,nearest_distance)

Natom=size(coord_double,2);

%Relative coordinate between any two atoms
Rcoord_double=zeros(Natom,Natom,3);

% !!!! Rj-Ri 
for i=1:3
    x=coord_double(i,:);
    Rcoord_double(:,:,i)=x-x.';
end

norm_each_x=Rcoord_double.*Rcoord_double;

%Identify nearest neighbors by distance.
Rnorms=sqrt( sum(norm_each_x,3) );

[row, col] = find(Rnorms > 0.99*nearest_distance & Rnorms < 1.01*nearest_distance);

end

%% function plot_bond(coord_double,row,col,linewidth)
function plot_bond(coord_double,row,col,linewidth)

Nbond=size(row,1);

% Set the RGB values for light gray.
light_gray = [200, 200, 200] / 255; % MATLAB RGB values range from 0 to 1.

for i=1:Nbond
   x=[coord_double(1,row(i)),coord_double(1,col(i))];
   y=[coord_double(2,row(i)),coord_double(2,col(i))];
   
   plot(x, y, '-','LineWidth',linewidth,'Color', light_gray); % '-' draws a solid line without markers.
   hold on; 
end

end

%% function write_lmp_data(coord_double,coord_type,atom_mass,box_scale,tilt,datafilename)
function write_lmp_data(coord_double,coord_type,atom_mass,box_scale,tilt,datafilename)

atom_type=sort( unique(coord_type) );
ntype=size(atom_type,2);



fID=fopen(datafilename,'w');

fprintf(fID,'#Lammps data file from MATLAB\n\n');

% atom number
fprintf(fID,'%d atoms\n',size(coord_double,2));
% % bond number
% fprintf(fID,'%d bonds\n',size(atom_bond,1));
% atom type
fprintf(fID,'%d atom types\n\n',ntype);
% % bond type
% fprintf(fID,'%d bond types\n\n',1);
% boundary scale
fprintf(fID,'%f %f xlo xhi\n',box_scale(1,1),box_scale(2,1));
fprintf(fID,'%f %f ylo yhi\n',box_scale(1,2),box_scale(2,2));
fprintf(fID,'%f %f zlo zhi\n',box_scale(1,3),box_scale(2,3));
% tilt
fprintf(fID,'%f %f %f xy xz yz\n\n',tilt(1),tilt(2),tilt(3));
% mass
fprintf(fID,'Masses\n\n');
% mass for each type
for i = 1:ntype
    fprintf(fID,'%d %f\n',atom_type(i),atom_mass(i));
end
fprintf(fID,'\n');
%Leave a blank line after the Atoms section header.
fprintf(fID,'Atoms\n\n');
for i = 1:size(coord_double,2)
    fprintf(fID,'%d %d %f %f %f\n',i,coord_type(i),...
        coord_double(1,i),coord_double(2,i),coord_double(3,i));
end
% fprintf(fID,'\n');
% %Leave a blank line after the Bonds section header.
% fprintf(fID,'Bonds\n\n');
% 
% for i =1:size(atom_bond,1)
%     fprintf(fID,'%d ',atom_bond(i,:));
%     fprintf(fID,'\n');
% end

fprintf('lammps data write completed\n');


fclose(fID);
end
