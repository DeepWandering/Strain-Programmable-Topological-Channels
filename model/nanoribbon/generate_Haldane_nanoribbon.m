% generate haldane nanoribbon
clear all;
%% environment configuration
diary( sprintf('relax_haldane_nanoribbon.txt') );
disp(datetime('now'));
%并行线程
num_process=12;

% 在代码中添加环境检查
disp('===== 环境诊断 =====');
fprintf('MATLAB版本: %s\n', version);
fprintf('物理核心数: %d\n', feature('numcores'));
fprintf('逻辑核心数: %d\n', feature('numthreads'));
fprintf('并行工具箱版本: %s\n', ver('parallel').Version);

fprintf('file path setting...\n');
% set file path
basedir_fem = mfilename('fullpath');
basedir_fem = fileparts(basedir_fem);

addpath(fullfile(basedir_fem));
addpath(genpath(fullfile(basedir_fem,'code')));
addpath(genpath(fullfile(basedir_fem,'A_data')));

fprintf('file path set completed\n\n');

%% preprocessing
% diary( sprintf('relax_Graphene_bump_Np.txt') );
fprintf('data reading...\n');

input_file_name='parameter_haldane_x-armchair_y-zigzag.dat';
fprintf('input_file_name=%s\n',input_file_name);

% [model_title,a0,l,t,Nb,coord_data,Np,A,hspoint_coeff,dim]=input_data(input_file_name);


% read file
input_file_name=sprintf('haldane_model.dat');
fprintf('input_file_name=%s\n',input_file_name);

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

% 旋转矩阵
Rotate=@(theta)[cos(theta),-sin(theta),0;sin(theta),cos(theta),0;0,0,1];

% ***********************************************



% % 纳米带类型与沿y方向原子个数
% ribbon_type='armchair';
% nWatom=40;

% zigzag 沿y方向的原子个数是偶数个
ribbon_type='zigzag';
nWatom=60;

% % 沿x方向的原胞个数 近似方形
% nL=round(sqrt(3)/4*nWatom);

% 沿x方向的原胞个数
nL=50;

% ***********************************************



if isequal(ribbon_type,'armchair')
    
    % nL，沿armchair方向的蜂窝个数，nW沿zigzag方向的蜂窝个数
    % nWatom 沿zigzag方向的原子个数（仅限于奇数个，偶数个也可以，沿y方向不对称）

%     nW=(nWatom-1)/2;
    % 切除半径
    R_cut=l*1.1;

    Length=nL*3*l;
    Width=(nWatom-1)*l*sqrt(3)/2;
    
    % 对于armchair，可以将原胞的中心移动至原点
    % 求一个原胞坐标的几何中心
    coord_data=Rotate(-pi/6)*coord_data;
    A=Rotate(-pi/6)*A;
    
    centroid=mean(coord_data,2);

    coord_data=coord_data-centroid;
    % 从中心位于的原点的原胞向上复制
    vertex1=[-Length/2; 0;0]+[-1e-6;-1e-6;0];%容差
    vertex2=[ Length/2; 0;0]+[ 1e-6;-1e-6;0];
    vertex3=[ Length/2;Width;0]+[ 1e-6; 1e-6;0];
    vertex4=[-Length/2;Width;0]+[-1e-6; 1e-6;0];


    
elseif isequal(ribbon_type,'zigzag')
    
    % nL，沿armchair方向的蜂窝个数，nW沿zigzag方向的蜂窝个数
    % nWatom 沿y-armchair方向的原子个数（仅限于偶数个）

    nW=(nWatom-2)/2;
    % 切除半径
    R_cut=l*1.1;

    Length=nL*sqrt(3)*l;
    Width=(nW*3/2*l+1/2*l);
    
    coord_data=Rotate(pi/3)*coord_data;
    A=Rotate(pi/3)*A;
    
    % 对于zigzag，可以将原胞的中心偏离原点1/3*sqrt(3)*l
    % 求一个原胞坐标的几何中心
    centroid=mean(coord_data,2);

    coord_data=coord_data-centroid-[1/3*sqrt(3)*l;0;0];

    % 从中心位于的原点的原胞向上复制
    vertex1=[-Length/2; -l;0]+[-1e-6;-1e-6;0];
    vertex2=[ Length/2; -l;0]+[ 1e-6;-1e-6;0];
    vertex3=[ Length/2;-l+Width;0]+[ 1e-6; 1e-6;0];
    vertex4=[-Length/2;-l+Width;0]+[-1e-6; 1e-6;0];
    
    
end


vertex=[vertex1 vertex2 vertex3 vertex4];

Nvertex=size(vertex,2);


% 确定基矢前系数的取值范围，默认几何中心在原点
% 确定nlimit(2,2),二维
% 在直角坐标系下的一个向量，在非正交坐标系下的坐标：
% 非正交坐标系基矢，v1,v2,v3=>V
% 直角坐标系下的向量为a，非正交坐标系的向量为c
% 则有，Vc=a  ===>  c=inv(V)a
temp_nlimit=zeros(3,Nvertex);
for i=1:Nvertex
        temp_nlimit(:,i)=inv(A)*vertex(:,i);
end

%得到基矢系数范围
nlimit(1,1)=fix( min( temp_nlimit(1,:) ) )-5;
nlimit(1,2)=fix( max( temp_nlimit(1,:) ) )+5;
nlimit(2,1)=fix( min( temp_nlimit(2,:) ) )-5;
nlimit(2,2)=fix( max( temp_nlimit(2,:) ) )+5;

nx=nlimit(1,1):nlimit(1,2);
ny=nlimit(2,1):nlimit(2,2);


% 生成晶格
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%定义coord，即在图形内的原子坐标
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

%将非Inf的原子挑出，存入coord_double


%组合成最终的原子坐标coord_double
inf_columns=isinf(coord_temp);
inf_columns=any(inf_columns,1);
coord_double=coord_temp(:, ~inf_columns);
% coord_double=coord_double+centroid;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% 绘制
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure;
hold on;
%绘制多边形
x = vertex(1,:);
y = vertex(2,:);
% 画多边形
pl=plot([x, x(1)], [y, y(1)], '-o','LineWidth',2); % '-o' 表示用线连接点，并显示点标记
pl.Color=[0.8500 0.3250 0.0980 0.2];
% % 画切除区域
% 
% vertex=polygonVertex(100,R_cut);
% x = vertex(1,:);
% y = vertex(2,:);
% plot([x, x(1)], [y, y(1)], '--','LineWidth',2); % '-o' 表示用线连接点，并显示点标记


% % 绘制键
% [row,col,~,~]=judge_neighbor(coord_double,nearest_distance);
% 
% plot_bond(coord_double,row,col,3)

%绘制原子图
scatter(coord_double(1,:),coord_double(2,:),'filled','k');

% %判断最近邻原子
% [row,col]=judge_neighbor(coord_double,nearest_distance);
% %画出原子键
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


save_path=fullfile(basedir_fem,'A_data','Haldane_nanoribbon');
if ~isfolder(save_path)
    mkdir(save_path); % Creates all necessary parent foldersend
end
datafilename=fullfile(save_path,sprintf('Haldane_nanoribbon_%s_nyAtom_%d_nxL_%d.dat',ribbon_type,nWatom,nL));

write_lmp_data(coord_double,coord_type,atom_mass,box_scale,tilt,datafilename)

fprintf('data write to lmp dat completed\n\n');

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

%% 读取自定义input file function [title,a0,length,t,Nb,coord_data,Np,A,hspoint_coeff,dim]=input_data(filename)
function [title,a0,length,t,Nb,coord_data,Np,A,hspoint_coeff,dim]=input_data(filename)

% filename=['data\',filename];
%open the file
fid=fopen(filename,"r");

%the title:note the line break
title=fgets(fid);
title = regexprep(title, '\s+$', '');  % 清除末尾的空白字符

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

%判断是否最近邻
Rnorms=sqrt( sum(norm_each_x,3) );

[row, col] = find(Rnorms > 0.99*nearest_distance & Rnorms < 1.01*nearest_distance);

end

%% function plot_bond(coord_double,row,col,linewidth)
function plot_bond(coord_double,row,col,linewidth)

Nbond=size(row,1);

% 定义浅灰色的RGB值
light_gray = [200, 200, 200] / 255; % MATLAB中颜色值的范围是0到1

for i=1:Nbond
   x=[coord_double(1,row(i)),coord_double(1,col(i))];
   y=[coord_double(2,row(i)),coord_double(2,col(i))];
   
   plot(x, y, '-','LineWidth',linewidth,'Color', light_gray); % '-' 表示用线连接点，不显示点标记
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
%Atoms 关键词后必须空一格
fprintf(fID,'Atoms\n\n');
for i = 1:size(coord_double,2)
    fprintf(fID,'%d %d %f %f %f\n',i,coord_type(i),...
        coord_double(1,i),coord_double(2,i),coord_double(3,i));
end
% fprintf(fID,'\n');
% %Bonds 关键词后必须空一格
% fprintf(fID,'Bonds\n\n');
% 
% for i =1:size(atom_bond,1)
%     fprintf(fID,'%d ',atom_bond(i,:));
%     fprintf(fID,'\n');
% end

fprintf('lammps data write completed\n');


fclose(fID);
end
