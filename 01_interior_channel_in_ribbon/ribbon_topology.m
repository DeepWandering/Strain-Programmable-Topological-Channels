% Compute and plot the band structure, hybrid Wannier flow centers (HWFC),
% and Gaussian-weighted transverse density near the Fermi energy.

clear all;
%% Environment and input

diary('ribbon_topology.log');
disp(datetime('now'));
fprintf('MATLAB version: %s\n', version);

basedir_fem = fileparts(mfilename('fullpath'));
repo_root = fileparts(basedir_fem);
addpath(genpath(fullfile(repo_root,'common')));
model_dir = fullfile(repo_root,'model','nanoribbon');

% Number of atoms across the ribbon and unit cells along it.
ribbon_type='zigzag';
ny_Atom=40;
nL=1;
model_title=sprintf('Haldane_nanoribbon_%s_nyAtom_%d_nxL_%d',ribbon_type,ny_Atom,nL);
input_file_name=fullfile(model_dir,sprintf('%s.dat',model_title));
model_title=sprintf('%s_%dx%d',ribbon_type,ny_Atom,nL);
[Natom,coord_double,coord_type]=read_lmp_data(input_file_name);
fprintf('Input file: %s\n',input_file_name);

%% Reference lattice and neighbor lists
tic;
l=1.42;
if isequal(ribbon_type,'armchair')
    A=[3*l,0, 0;...
        0, 1, 0;...
        0, 0, 1]*nL;
elseif isequal(ribbon_type,'zigzag')
    A=[sqrt(3)*l,0, 0;...
        0, 1, 0;...
        0, 0, 1]*nL;
end

para_model.coord_double=coord_double;
para_model.Natom=Natom;
para_model.A=A;
% Apply periodic boundary conditions only along the ribbon axis.
para_compute.periodicity_dims=[1,0];

para_compute.cutoff_radius_NN=l;
para_model.neighbor_list_NN={buildNeighborListPeriodic_NN(para_model,para_compute)};
para_compute.cutoff_radius_NNN=l*sqrt(3);
para_model.neighbor_list_NNN={buildNeighborListPeriodic_NNN(para_model,para_compute)};

%% Strain profile and deformed lattice
coord_y=coord_double(2,:);
ysmin=0;
ysmax=0.4;
E_Fermi=-0.36;
% Search within this energy window around the Fermi level for the edge-band pair.
E_cross_search_window=0.2;
strain_mode='linear'; % Use 'square' for a quadratic strain profile.
strain_title=sprintf('%s_ysmin_%s_ymax_%s',strain_mode,num2str(ysmin),num2str(ysmax));

if strcmp(strain_mode,'linear')
    % Fit the strain at the two edges and integrate it to obtain the displacement.
    fit_x=[min(coord_y),max(coord_y)];
    fit_y=[ysmin,ysmax];
    p=polyfit(fit_x,fit_y,1);
    p_disp=[1/2*p(1),p(2),0];
    output_title=sprintf('linear_ysmin_%s_ysmax_%s',num2str(ysmin),num2str(ysmax));
elseif strcmp(strain_mode,'square')
    % Fit the strain at the two edges and at the center.
    fit_x=[min(coord_y),(min(coord_y)+max(coord_y))/2,max(coord_y)];
    fit_y=[ysmin,ysmax,ysmin];
    p=polyfit(fit_x,fit_y,2);
    p_disp=[1/3*p(1),1/2*p(2),p(3),0];
    output_title=sprintf('square_ysmin_%s_ysmax_%s',num2str(ysmax),num2str(ysmin));
else
    error('Unsupported strain profile: %s',strain_mode);
end

y_disp=polyval(p_disp,coord_y);
coord_y_deform=coord_y+y_disp;
coord_deform=coord_double;
coord_deform(2,:)=coord_y_deform;

%% Bloch wavevectors and band calculation
% The transverse displacement leaves the periodic lattice vector unchanged.
para_model.A_strain=A;
para_model.coord_deform=coord_deform;
b_strain=reciprocal_lattice_vector(para_model.A_strain);
hspoint_coeff=[-0.5, 0, 0; ...
                  0, 0, 0; ...
                0.5, 0, 0].';
hspoint=high_symmetry_point(hspoint_coeff,b_strain);
hsnum=size(hspoint,2)-1;
knumber=201;
kpoint=zeros(3,hsnum*knumber);
for j=1:hsnum
    kx=linspace(hspoint(1,j),hspoint(1,j+1),knumber);
    ky=linspace(hspoint(2,j),hspoint(2,j+1),knumber);
    kz=linspace(hspoint(3,j),hspoint(3,j+1),knumber);
    kpoint(:,(j-1)*knumber+1:j*knumber)=[kx;ky;kz];
end

% Sublattice potential, hopping amplitudes, and next-nearest-neighbor phase.
M=1;
t0=M;
t1=t0;
t2=1/3*t1;
phi_0=-pi/3;
para_model.t=[t0,t1,t2];
para_model.phi_0=phi_0;
para_model.coord_type=coord_type;
para_compute.beta=3.37;
para_compute.enable_NNN=true;
para_compute.kpoint=kpoint;
[E,wave_function]=calculate_E_WaveFunction(para_model,para_compute);

%% Band position and edge-state crossing

probability=wave_function.*conj(wave_function);
position_exception=zeros(size(E));

for p=1:size(kpoint,2)
    % Weight the reference transverse coordinates by the state probabilities.
    position_exception(:,p)=coord_y*probability(:,:,p);
end

scatter_size_bulk=1.2;
scatter_size_fermi=8;
gap_color=[1,1,0];
gap_alpha=0.25;

% Find the closest adjacent band pair within the Fermi-energy search window.
band_gap_pair=abs(E(2:end,:)-E(1:end-1,:));
band_mid_pair=(E(2:end,:)+E(1:end-1,:))/2;
band_pair_search_mask=abs(band_mid_pair-E_Fermi)<=E_cross_search_window;
edge_pair_candidate_index=find(band_pair_search_mask);
if isempty(edge_pair_candidate_index)
    error('No adjacent band pair found near E_Fermi. Please increase E_cross_search_window.');
end
[~,edge_pair_order]=min(band_gap_pair(edge_pair_candidate_index));
edge_pair_linear_index=edge_pair_candidate_index(edge_pair_order);
[edge_band_index,edge_cross_k_index]=ind2sub(size(band_gap_pair),edge_pair_linear_index);
edge_band_pair=[edge_band_index,edge_band_index+1];
E_edge_crossing=mean(E(edge_band_pair,edge_cross_k_index));
fprintf('edge crossing: band %d-%d, k index %d, E=%g\n',...
    edge_band_pair(1),edge_band_pair(2),edge_cross_k_index,E_edge_crossing);

% Mark the two selected bands for highlighting in the band plot.
fermi_band_mask=false(size(E));
fermi_band_mask(edge_band_pair,:)=true;

% Find the bulk-band edges after excluding the selected edge bands.
E_bulk_lower=NaN(1,size(E,2));
E_bulk_upper=NaN(1,size(E,2));
for p=1:size(E,2)
    E_bulk_p=E(:,p);
    E_bulk_p(fermi_band_mask(:,p))=NaN;
    E_lower_p=E_bulk_p(E_bulk_p<E_edge_crossing);
    E_upper_p=E_bulk_p(E_bulk_p>E_edge_crossing);
    if ~isempty(E_lower_p)
        E_bulk_lower(p)=max(E_lower_p);
    end
    if ~isempty(E_upper_p)
        E_bulk_upper(p)=min(E_upper_p);
    end
end
gap_valid=~isnan(E_bulk_lower)&~isnan(E_bulk_upper);
gap_valid=gap_valid&E_bulk_upper>E_bulk_lower;
% Use the common bulk gap over the valid wavevectors for the shaded region.
if any(gap_valid)
    E_gap_lower=max(E_bulk_lower(gap_valid));
    E_gap_upper=min(E_bulk_upper(gap_valid));
    if E_gap_upper<=E_gap_lower
        E_gap_lower=NaN;
        E_gap_upper=NaN;
    end
else
    E_gap_lower=NaN;
    E_gap_upper=NaN;
end

%% Plot the ribbon band structure
fprintf('Plotting the ribbon band structure...\n');

    fig=figure('unit','centimeters','Position',[3,5,10,10]);
    hold on

    Elimit= 2;
    Elimit_up=Elimit;
    Elimit_dw=-Elimit;

    % kx
    kplot=kpoint(1,:);

    % Normalize the plotted wavevector to [-1, 1].
    kplot=(kplot-min(kplot))/(max(kplot)-min(kplot))*2*1-1;
    khspoint=linspace(min(kplot),max(kplot),size(hspoint,2));
    % Normalize only the displayed energy and transverse position.
    E_plot=E/t1;
    y_b=min(coord_y);
    W_rib=max(coord_y)-y_b;
    position_plot=(position_exception-y_b)/W_rib;
    E_min=min(E_plot.').';
    E_max=max(E_plot.').';

    index_min=E_min(:,1)>Elimit_dw-abs(Elimit_dw)*0.1&E_min(:,1)<Elimit_up+abs(Elimit_up)*0.1;
    index_max=E_max(:,1)>Elimit_dw-abs(Elimit_dw)*0.1&E_max(:,1)<Elimit_up+abs(Elimit_up)*0.1;

    index=find((index_min+index_max)~=0);

    % Shade the common bulk gap.
    if ~isnan(E_gap_lower)&&~isnan(E_gap_upper)
        fill([min(kplot),max(kplot),max(kplot),min(kplot)],...
            [E_gap_lower,E_gap_lower,E_gap_upper,E_gap_upper]/t1,...
            gap_color,'EdgeColor','none','FaceAlpha',gap_alpha);
    end

    for i=1:size(index,1)

        % Highlight the selected edge bands with larger markers.
        scatter_size=ones(size(E(i,:)))*scatter_size_bulk;
        scatter_size(fermi_band_mask(i,:))=scatter_size_fermi;
        scatter(kplot,E_plot(i,:),scatter_size,position_plot(i,:),'filled')

    end

    for j=1:length(khspoint)
    xline(khspoint(j), '--k');
    end

    colormap(slanCM('coolwarm'));

    xticks([min(kplot),(max(kplot)+min(kplot))/2,max(kplot)]);
    xticklabels({'-1','0','1'})
    yticks([-Elimit,0,Elimit]);

    ax = gca;
    set(ax,'FontSize',14,'LabelFontSizeMultiplier',1,'TitleFontSizeMultiplier',1);
    xlim([min(kplot),max(kplot)]);
    ylim([-Elimit,Elimit])

    set(ax,'YTick',[-Elimit,0,Elimit])
    ax.XAxis.TickLabelInterpreter = 'tex';
    ax.YAxis.TickLabelInterpreter = 'tex';
    ax.YAxis.FontName = 'Arial';

    if ysmin==0 && ysmax==0
        strain_label='unstrained';
    else
        strain_label='strained';
    end
    xlabel(ax,'$k_x a_x/\pi$','Interpreter','latex');
    ylabel(ax,'$E/t_1$','Interpreter','latex');
    title(ax,{'ribbon band structure',strain_label});

    caxis(ax,[0,1]);
    cb=colorbar(ax);
    cb.Ticks=[0,0.5,1];
    cb.FontSize=12;
    cb.Label.Interpreter='latex';
    cb.Label.String='$\langle y\rangle/W_{\mathrm{rib}}$';
    cb.Label.FontSize=12;

    ax.Position=[0.21,0.18,0.54,0.66];
    cb.Position=[0.78,0.20,0.03,0.62];

    box on;
    ax.Layer = 'top';

%% Save the band structure
    save_path = fullfile(basedir_fem,'results','topology',model_title,...
        sprintf('t0_%s_t1_%s_t2_%s_phi_%spi',num2str(t0),num2str(t1),num2str(t2),num2str(phi_0/pi)),...
        strain_title,'Yexception');
    if ~isfolder(save_path)
        mkdir(save_path); % Creates all necessary parent folders
    end

    PNGfile_name = sprintf('%s_Yexception.png',...
        output_title);
    FIGfile_name = sprintf('%s_Yexception.fig',...
        output_title);

    % PNG
    print('-dpng','-r1000',fullfile(save_path, PNGfile_name))
    % FIG
    savefig(fig, fullfile(save_path, FIGfile_name));
    close(fig);

fprintf('Band structure plot completed.\n\n');

%% Plot hybrid Wannier flow centers (HWFC)

para_compute.wave_function=wave_function;
hwc_nanoribbon=HWFC_fixed_N(para_model,para_compute);
% Rescale the transverse centers by the ratio of reference to deformed width.

hwc_nanoribbon=hwc_nanoribbon/(max(coord_y_deform)-min(coord_y_deform))*...
    (max(coord_y)-min(coord_y));

a=1.42;

figure;
hold on

% Highlight the region on the topological side of the ribbon.
scatter_color=[192, 224, 248]/255*0.9;
for i=1:Natom/2
    % Plot centers in this region.
    index=find(hwc_nanoribbon(i,:)<coord_y(19)-a/2-(0.91));
    if ~isempty(index)
        scatter(kplot(index),hwc_nanoribbon(i,index),ones(size(hwc_nanoribbon(i,index)))*2,scatter_color,'filled')
    end

    % Emphasize centers within the selected transverse interval.
    index=find(hwc_nanoribbon(i,:)>coord_y(7)-(0.91)&hwc_nanoribbon(i,:)<coord_y(9)+(0.83));
    if ~isempty(index)
        scatter(kplot(index),hwc_nanoribbon(i,index),ones(size(hwc_nanoribbon(i,index)))*8,scatter_color,'filled')
    end
end

% Highlight the transition region.
scatter_color=[115, 169, 41]/255;
for i=1:Natom/2

    index=find(hwc_nanoribbon(i,:)>coord_y(19)-a/2-(0.91)&hwc_nanoribbon(i,:)<coord_y(23)-a/2+(0.83));
    if ~isempty(index)
        scatter(kplot(index),hwc_nanoribbon(i,index),ones(size(hwc_nanoribbon(i,index)))*8,scatter_color,'filled')
    end
end

% Highlight the region on the trivial side of the ribbon.
scatter_color=[1, 1, 1]*0.5;
for i=1:Natom/2
    % Plot centers in this region.
    index=find(hwc_nanoribbon(i,:)>coord_y(23)-a/2+(0.83));
    if ~isempty(index)
        scatter(kplot(index),hwc_nanoribbon(i,index),ones(size(hwc_nanoribbon(i,index)))*2,scatter_color,'filled')
    end

    % Emphasize centers within the selected transverse interval.
    index=find(hwc_nanoribbon(i,:)>coord_y(33)+a/2-(1.6)&hwc_nanoribbon(i,:)<coord_y(35)+a/2+(0.83));
    if ~isempty(index)
        scatter(kplot(index),hwc_nanoribbon(i,index),ones(size(hwc_nanoribbon(i,index)))*8,scatter_color,'filled')
    end
end

    fig = gcf;
    set(fig,'unit','centimeters','Position',[3,5,9.1,9.8]);

    xticks([min(kplot),(max(kplot)+min(kplot))/2,max(kplot)]);
    xticklabels({'-1','0','1'});

    ax = gca;
    ax.FontSize=14;
    xlim([min(kplot),max(kplot)]);
    ylim([min(hwc_nanoribbon(:))-a,max(hwc_nanoribbon(:))+a])
    ax.XAxis.TickLabelInterpreter = 'none';
    ax.YAxis.TickLabelInterpreter = 'none';
    ax.YAxis.FontName = 'Arial';

    box on

    xlabel(ax,'$k_x a_x/\pi$','Interpreter','latex');
    ylabel(ax,'$\bar{y}_n\;(\mathrm{\AA})$','Interpreter','latex');
    title(ax,'Hybrid Wannier function centers');
    ax.Position=[0.18,0.17,0.76,0.73];

%% Save the HWFC plot
    save_path = fullfile(basedir_fem,'results','topology',model_title,...
        sprintf('t0_%s_t1_%s_t2_%s_phi_%spi',num2str(t0),num2str(t1),num2str(t2),num2str(phi_0/pi)),...
        strain_title,'HWFC');
    if ~isfolder(save_path)
        mkdir(save_path); % Creates all necessary parent folders
    end

    PNGfile_name = sprintf('HWFC_new.png');
    FIGfile_name = sprintf('HWFC_new.fig');

    % PNG
    print('-dpng','-r1000',fullfile(save_path, PNGfile_name))
    % FIG
    savefig(fig, fullfile(save_path, FIGfile_name));
    close(fig);

fprintf('HWFC plot completed.\n\n');

%% Plot Gaussian-weighted density near the Fermi energy

fprintf('Plotting the Gaussian-weighted density near the Fermi energy...\n');

% Sum the probability of each state with a Gaussian energy weight.
% This includes contributions from both edge bands near the Fermi level.
wavefunction_broadening=0.01;
dos_weight=1/(wavefunction_broadening*sqrt(2*pi))*...
    exp(-0.5*(E-E_Fermi).^2/wavefunction_broadening^2);
probability_weight=bsxfun(@times,real(probability),reshape(dos_weight,[1,size(dos_weight)]));
ldos_atom=squeeze(sum(sum(probability_weight,2),3));

% Group neighboring A/B sites from bottom to top in the reference geometry
% to reduce sublattice oscillations in the zigzag ribbon.
[coord_y_sort,atom_sort_index]=sort(coord_y(:));
ldos_atom_sort=ldos_atom(atom_sort_index);
Npair=floor(Natom/2);
y_pair=zeros(Npair,1);
probability_pair=zeros(Npair,1);
for i=1:Npair
    pair_index=(2*i-1):(2*i);
    y_pair(i)=mean(coord_y_sort(pair_index));
    probability_pair(i)=mean(ldos_atom_sort(pair_index));
end

% Normalize the distribution because only the relative position profile is
% meaningful for this figure.
probability_pair=probability_pair/max(probability_pair);

fprintf('Gaussian-weighted density near the Fermi energy: E_Fermi=%g, broadening=%g\n',...
    E_Fermi,wavefunction_broadening);

fig=figure('unit','centimeters','Position',[3,5,6,12]);
hold on

% Color the profile using the same transverse position scale as the bands.
y_color=(y_pair-min(coord_y))/(max(coord_y)-min(coord_y));
scatter(probability_pair,y_pair,30,y_color,'filled');
% Smooth the profile along y with shape-preserving interpolation.
y_fine=linspace(min(y_pair),max(y_pair),200);
probability_smooth=interp1(y_pair,probability_pair,y_fine,'pchip');
plot(probability_smooth,y_fine,'-','Color',[0.5,0.5,0.5],'LineWidth',1);
colormap(slanCM('coolwarm'));

% Figure settings
ax = gca;
set(ax,'FontSize',14,'LabelFontSizeMultiplier',1,'TitleFontSizeMultiplier',1);
xlim([0,1.05]);
ylim([min(coord_y),max(coord_y)]);
ax.XAxis.TickLabelInterpreter = 'none';
ax.YAxis.TickLabelInterpreter = 'none';
ax.XAxis.FontName = 'Arial';
ax.YAxis.FontName = 'Arial';
xticks([0,0.5,1]);
caxis(ax,[0,1]);
xlabel(ax,'Normalized density');
ylabel(ax,['y (',char(197),')'],'Interpreter','none');
title(ax,{'Transverse density'},'Interpreter','tex');
box on


%% Save the density plot
    save_path = fullfile(basedir_fem,'results','topology',model_title,...
        sprintf('t0_%s_t1_%s_t2_%s_phi_%spi',num2str(t0),num2str(t1),num2str(t2),num2str(phi_0/pi)),...
        strain_title,'wavefunction_distribution');
    if ~isfolder(save_path)
        mkdir(save_path); % Creates all necessary parent folders
    end

    PNGfile_name = sprintf('wavefunction_distribution_EFermi.png');
    FIGfile_name = sprintf('wavefunction_distribution_EFermi.fig');

    % PNG
    print('-dpng','-r1000',fullfile(save_path, PNGfile_name))
    % FIG
    savefig(fig, fullfile(save_path, FIGfile_name));
    close(fig);

fprintf('Density plot completed.\n\n');

diary off
toc;

%% Local functions
function [E,wave_function]=calculate_E_WaveFunction(para_model,para_compute)

% Reference and deformed lattice data for the tight-binding Hamiltonian.
hopping_energy = para_model.t;
A = para_model.A;
A_strain = para_model.A_strain;
coord_double = para_model.coord_double;
coord_deform = para_model.coord_deform;
Natom = para_model.Natom;
coord_type = para_model.coord_type;
neighbor_list_NN=para_model.neighbor_list_NN;
neighbor_list_NNN=para_model.neighbor_list_NNN;
phi_0=para_model.phi_0;

% Bond-length sensitivity and next-nearest-neighbor switch.
beta = para_compute.beta;
% Next-nearest-neighbor hopping defaults to off if the switch is absent.
if isfield(para_compute, 'enable_NNN')
    enable_NNN = para_compute.enable_NNN;
else
    enable_NNN = false;
end

kpoint=para_compute.kpoint;
Nkpoint=size(kpoint,2);

% energy size
E=zeros(Natom,size(kpoint,2));
wave_function=zeros(Natom,Natom,size(kpoint,2));

for p=1:Nkpoint
    % Build the Hamiltonian at this Bloch wavevector.
    H=zeros(Natom,Natom);

    k=[kpoint(1,p);kpoint(2,p);kpoint(3,p)];

    % onsite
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
    for n_NN=1:size(neighbor_list_NN,2)
        neighbor_NN=neighbor_list_NN{n_NN};
        neighbor_NN=vertcat(neighbor_NN{:});
        for n=1:size(neighbor_NN,1)

            i_atom=neighbor_NN(n,1);
            j_atom=neighbor_NN(n,2);

            index_offset_x=neighbor_NN(n,3);
            index_offset_y=neighbor_NN(n,4);

            % Reference bond vector, including the periodic image offset.
            Rcoord_offset=coord_double(:,j_atom)-coord_double(:,i_atom)+...
                index_offset_x*A(:,1)+index_offset_y*A(:,2);
            % Deformed bond vector, including the periodic image offset.
            Rcoord_deform_offset=coord_deform(:,j_atom)-coord_deform(:,i_atom)+...
                index_offset_x*A_strain(:,1)+index_offset_y*A_strain(:,2);

            % Bloch phase.
            phase= k.'*Rcoord_deform_offset;

            % Scale t1 by the change in bond length.
            strain_d=norm(Rcoord_deform_offset);
            aCC=norm(Rcoord_offset); % Reference bond length from the input lattice.
            modified_t1=t1*exp( -beta*( strain_d/aCC - 1 ) );

            H(i_atom,j_atom)=H(i_atom,j_atom) + exp( 1i*phase )*modified_t1;
        end
    end

    % Next-nearest-neighbor hopping.
    if enable_NNN
        if isempty(neighbor_list_NNN) && size(neighbor_list_NNN, 2) ~= 5
        else
            t2=hopping_energy(3);

            for n_NNN=1:size(neighbor_list_NNN,2)
                neighbor_NNN=neighbor_list_NNN{n_NNN};
                neighbor_NNN=vertcat(neighbor_NNN{:});

                for n=1:size(neighbor_NNN,1)

                    i_atom=neighbor_NNN(n,1);
                    j_atom=neighbor_NNN(n,2);
                    index_offset_x=neighbor_NNN(n,3);
                    index_offset_y=neighbor_NNN(n,4);
                    nu=neighbor_NNN(n,5);

                    % Reference bond vector.
                    Rcoord_offset=coord_double(:,j_atom)-coord_double(:,i_atom)+...
                        index_offset_x*A(:,1)+index_offset_y*A(:,2);
                    % Deformed bond vector.
                    Rcoord_deform_offset=coord_deform(:,j_atom)-coord_deform(:,i_atom)+...
                        index_offset_x*A(:,1)+index_offset_y*A(:,2);

                    % Bloch phase from the deformed geometry.
                    phase= k.'*Rcoord_deform_offset;
                    % Haldane phase set by the next-nearest-neighbor hopping direction.
                    phi=nu*phi_0;

                    % Scale t2 by the change in bond length.
                    strain_d=norm(Rcoord_deform_offset);
                    aCC=norm(Rcoord_offset); % Reference bond length from the input lattice.
                    modified_t2=t2*exp( -beta*( strain_d/aCC - 1 ) );
                    H(i_atom,j_atom)=H(i_atom,j_atom) + exp( 1i*phase )*exp( 1i*phi )*modified_t2;
                end
            end
        end
    end

    % Remove floating-point asymmetry before diagonalization.
    H=1/2*(H+H');
    [V,D]=eig(H);
    % Sort the eigenvalues and corresponding eigenvectors.
    [E(:,p),index]=sort(diag(D));
    wave_function(:,:,p)=V(:, index);

    % Report progress.
    progress = (p) / (Nkpoint);
    if mod(progress*100,10)<(1/(Nkpoint))*100
        disp(['Processing ', num2str(progress*100) ,'%']);
    end
end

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

function b=reciprocal_lattice_vector(A)
% Construct reciprocal lattice vectors from the direct basis.
b1=2*pi*( cross(A(:,2),A(:,3)) )/( A(:,1).'*cross(A(:,2),A(:,3)) );
b2=2*pi*( cross(A(:,3),A(:,1)) )/( A(:,1).'*cross(A(:,2),A(:,3)) );
b3=2*pi*( cross(A(:,1),A(:,2)) )/( A(:,1).'*cross(A(:,2),A(:,3)) );
b=[b1,b2,b3];

end

function [hspoint]=high_symmetry_point(hspoint_coeff,b)

size_hspoint=size(hspoint_coeff);
hspoint=zeros( size_hspoint );

for m=1:size_hspoint(2)
    hspoint(:,m)=sum( hspoint_coeff(:,m).'.*b,2 );
end
end

function Neighbors_NN=buildNeighborListPeriodic_NN(para_model,para_compute)

% Find nearest neighbors with a cell list. Each row is [i, j, dx, dy].
% The offsets dx and dy specify the periodic image of atom j.

% Reference coordinates, periodicity flags, and cutoff.
coord_double=para_model.coord_double;
A=para_model.A;
periodicity_dims=para_compute.periodicity_dims;
Natom = size(coord_double,2);
cutoff_radius_NN=para_compute.cutoff_radius_NN;

tolerance=1e-3; % Tolerance for matching distances in the input lattice.

% Build the spatial cell list.

x_min=min(coord_double(1,:));x_max=max(coord_double(1,:));
y_min=min(coord_double(2,:));y_max=max(coord_double(2,:));

% Include the periodic lattice vertices when bounding the search region.
vertex=[0*A(:,1)+0*A(:,2),...
        1*A(:,1)+0*A(:,2),...
        1*A(:,1)+1*A(:,2),...
        0*A(:,1)+1*A(:,2)];

% Pad the search region for atoms near the lattice boundary.

cell_x_min=min(x_min,min(vertex(1,:)))-cutoff_radius_NN*1.1;
cell_x_max=max(x_max,max(vertex(1,:)))+cutoff_radius_NN*1.1;
cell_y_min=min(y_min,min(vertex(2,:)))-cutoff_radius_NN*1.1;
cell_y_max=max(y_max,max(vertex(2,:)))+cutoff_radius_NN*1.1;

Lx=cell_x_max-cell_x_min;
Ly=cell_y_max-cell_y_min;

% Divide the padded search region into cells.
L_cell=cutoff_radius_NN;
Nx_cell=floor(Lx/L_cell)+1;
Ny_cell=floor(Ly/L_cell)+1;
Cells=cell(Nx_cell,Ny_cell);

% Include periodic images only along the enabled directions.
offset_x_range=0;
if periodicity_dims(1)==1
    offset_x_range=[-1,0,1];
end

offset_y_range=0;
if periodicity_dims(2)==1
    offset_y_range=[-1,0,1];
end

% Assign atoms and their periodic images to cells.
for i=1:Natom

    for index_offset_x=offset_x_range
        for index_offset_y=offset_y_range
           coord_offset=coord_double(:,i)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

           ix_cell=floor((coord_offset(1)-cell_x_min)/L_cell)+1;
           iy_cell=floor((coord_offset(2)-cell_y_min)/L_cell)+1;

           if ix_cell>0 && ix_cell<=Nx_cell && iy_cell>0 && iy_cell<=Ny_cell
               Cells{ix_cell,iy_cell}=[Cells{ix_cell,iy_cell};i,index_offset_x,index_offset_y];
           end

        end
    end

end

% Search for nearest neighbors.
Neighbors_NN=cell(Natom,1);

for i_atom=1:Natom
    coord_i=coord_double(:,i_atom);

    ix_cell=floor((coord_double(1,i_atom)-cell_x_min)/L_cell)+1;
    iy_cell=floor((coord_double(2,i_atom)-cell_y_min)/L_cell)+1;

    % Search the current cell and its adjacent cells, clipped to the grid.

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
        % Include the candidate atom's periodic image offset.
        coord_j=coord_double(:,j_atom)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

        dist_NN=norm(coord_j-coord_i);

        if abs(dist_NN - cutoff_radius_NN) < tolerance
            Neighbors_NN{i_atom}=[Neighbors_NN{i_atom};i_atom, j_atom, index_offset_x, index_offset_y];
            Neighbors_NN{j_atom}=[Neighbors_NN{j_atom};j_atom, i_atom,-index_offset_x,-index_offset_y];
        end
    end
end

end

function Neighbors_NNN=buildNeighborListPeriodic_NNN(para_model,para_compute)

% Find next-nearest neighbors with a cell list. Each row is [i, j, dx, dy, nu].
% The offset selects the image of atom j, and nu sets the Haldane phase sign.

% Reference coordinates, periodicity flags, and cutoffs.
coord_double=para_model.coord_double;
Natom = para_model.Natom;
A=para_model.A;
% Use the nearest-neighbor shell to identify the hopping direction.
Neighbors_NN=para_model.neighbor_list_NN{1};
periodicity_dims=para_compute.periodicity_dims;

cutoff_radius_NN=para_compute.cutoff_radius_NN;

cutoff_radius_NNN=para_compute.cutoff_radius_NNN;

tolerance=1e-3; % Tolerance for matching distances in the input lattice.

% Build the spatial cell list.

x_min=min(coord_double(1,:));x_max=max(coord_double(1,:));
y_min=min(coord_double(2,:));y_max=max(coord_double(2,:));

% Include the periodic lattice vertices when bounding the search region.
vertex=[0*A(:,1)+0*A(:,2),...
        1*A(:,1)+0*A(:,2),...
        1*A(:,1)+1*A(:,2),...
        0*A(:,1)+1*A(:,2)];

% Pad the search region for atoms near the lattice boundary.

cell_x_min=min(x_min,min(vertex(1,:)))-cutoff_radius_NNN*1.1;
cell_x_max=max(x_max,max(vertex(1,:)))+cutoff_radius_NNN*1.1;
cell_y_min=min(y_min,min(vertex(2,:)))-cutoff_radius_NNN*1.1;
cell_y_max=max(y_max,max(vertex(2,:)))+cutoff_radius_NNN*1.1;

Lx=cell_x_max-cell_x_min;
Ly=cell_y_max-cell_y_min;

% Divide the padded search region into cells.
L_cell=cutoff_radius_NNN;
Nx_cell=floor(Lx/L_cell)+1;
Ny_cell=floor(Ly/L_cell)+1;
Cells=cell(Nx_cell,Ny_cell);

% Include periodic images only along the enabled directions.
offset_x_range=0;
if periodicity_dims(1)==1
    offset_x_range=[-1,0,1];
end

offset_y_range=0;
if periodicity_dims(2)==1
    offset_y_range=[-1,0,1];
end

% Assign atoms and their periodic images to cells.
for i=1:Natom

    for index_offset_x=offset_x_range
        for index_offset_y=offset_y_range
           coord_offset=coord_double(:,i)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

           ix_cell=floor((coord_offset(1)-cell_x_min)/L_cell)+1;
           iy_cell=floor((coord_offset(2)-cell_y_min)/L_cell)+1;

           if ix_cell>0 && ix_cell<=Nx_cell && iy_cell>0 && iy_cell<=Ny_cell
               Cells{ix_cell,iy_cell}=[Cells{ix_cell,iy_cell};i,index_offset_x,index_offset_y];
           end

        end
    end

end

% Search for next-nearest neighbors.
Neighbors_NNN=cell(Natom,1);

for i_atom=1:Natom
    coord_i=coord_double(:,i_atom);

    ix_cell=floor((coord_double(1,i_atom)-cell_x_min)/L_cell)+1;
    iy_cell=floor((coord_double(2,i_atom)-cell_y_min)/L_cell)+1;

    % Search the current cell and its adjacent cells, clipped to the grid.

    neighbor_ix_cell=max(1,ix_cell-1):min(Nx_cell,ix_cell+1);
    neighbor_iy_cell=max(1,iy_cell-1):min(Ny_cell,iy_cell+1);

    candidate_cells=Cells(neighbor_ix_cell,neighbor_iy_cell);

    candidate_info=vertcat(candidate_cells{:});

    for j=1:size(candidate_info,1)
        j_atom=candidate_info(j,1);

        index_offset_x=candidate_info(j,2);
        index_offset_y=candidate_info(j,3);
        % Include the candidate atom's periodic image offset.
        coord_j=coord_double(:,j_atom)+index_offset_x*A(:,1)+index_offset_y*A(:,2);

        dist_NNN=norm(coord_j-coord_i);

        if abs(dist_NNN - cutoff_radius_NNN) < tolerance
            % Identify a common nearest neighbor of the two sites.
            neighbor_i=Neighbors_NN{i_atom};
            for n_neighbor_i=1:size(neighbor_i,1)
                k_atom=neighbor_i(n_neighbor_i,2);
                offset_k_x=neighbor_i(n_neighbor_i,3);
                offset_k_y=neighbor_i(n_neighbor_i,4);
                offset_vector=offset_k_x*A(:,1)+offset_k_y*A(:,2);
                coord_k=coord_double(:,k_atom)+offset_vector;
                dist_NN=norm(coord_k-coord_j);

                if abs(dist_NN-cutoff_radius_NN) < tolerance
                    % Determine the hopping direction along i -> k -> j.
                    vec1=coord_k-coord_i;
                    vec2=coord_j-coord_k;

                    cross_z=cross(vec1,vec2);
                    % Clockwise hopping has nu=+1 and counterclockwise hopping has nu=-1.
                    nu=-sign(cross_z(3));
                    Neighbors_NNN{i_atom}=[Neighbors_NNN{i_atom};i_atom, j_atom, index_offset_x, index_offset_y, nu];
                    % A common nearest neighbor determines the hopping direction.
                    break;
                end
            end

        end

    end
end

end

% Project the transverse position operator into the fixed half-filled subspace.
function hwc_nanoribbon=HWFC_fixed_N(para_model,para_compute)

coord_deform=para_model.coord_deform;
Natom=para_model.Natom;

kpoint=para_compute.kpoint;
wave_function=para_compute.wave_function;

% Use the transverse coordinates of the deformed lattice.
y=coord_deform(2,:);
Y=diag(y);

% Diagonalization sorts the band eigenvectors in ascending energy.
index_occupied=1:Natom/2;
hwc_nanoribbon=NaN(Natom/2,size(kpoint,2));
for i=1:size(kpoint,2)

    U_occupied=wave_function(:,index_occupied,i);

    Y_occupied=U_occupied'*Y*U_occupied;

    hwc=real(eig(Y_occupied));

    hwc_nanoribbon(1:size(index_occupied,2),i)=hwc;

end

end
