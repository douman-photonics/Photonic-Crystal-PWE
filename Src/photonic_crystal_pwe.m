
%% 2D Photonic Crystal - Plane Wave Expansion
% Square lattice of dielectric rods in air
%
% Author: Douman
% Project: Photonic Crystal PWE
% Version: 1.0

clear;
clc;
close all;

%% 1. Physical parameters

a = 1.0;
r = 0.2*a;

n_rod = 3.4;
n_background = 1.0;

eps_rod = n_rod^2;
eps_background = n_background^2;

filling_fraction = pi*r^2/a^2;

%% 2. Reciprocal lattice truncation

M = 8;

m_values = -M:M;
n_values = -M:M;

[m_grid,n_grid] = meshgrid(m_values,n_values);

m = m_grid(:);
n = n_grid(:);

num_waves = length(m);

%% 3. Reciprocal lattice vectors

Gx = (2*pi/a)*m;
Gy = (2*pi/a)*n;

G_magnitude = sqrt(Gx.^2 + Gy.^2);

%% 5. Construct dielectric matrix

eps_matrix = zeros(num_waves,num_waves);

for i = 1:num_waves

    for j = 1:num_waves

        dm = m(i)-m(j);
        dn = n(i)-n(j);

        G_difference = (2*pi/a)*sqrt(dm^2+dn^2);

        if G_difference == 0

            eps_matrix(i,j) = ...
                eps_background + ...
                (eps_rod-eps_background)*filling_fraction;

        else

            x = G_difference*r;

            eps_matrix(i,j) = ...
                (eps_rod-eps_background)* ...
                filling_fraction* ...
                2*besselj(1,x)/x;

        end

    end

end

%% 6. Display numerical information

fprintf('\nPHOTONIC CRYSTAL PARAMETERS\n');
fprintf('---------------------------\n');

fprintf('Lattice constant       : %.4f\n',a);
fprintf('Rod radius             : %.4f\n',r);
fprintf('Rod refractive index   : %.4f\n',n_rod);
fprintf('Background index       : %.4f\n',n_background);
fprintf('Filling fraction       : %.6f\n',filling_fraction);

fprintf('\nPLANE WAVE EXPANSION\n');
fprintf('---------------------------\n');

fprintf('Truncation parameter M : %d\n',M);
fprintf('Number of plane waves  : %d\n',num_waves);

fprintf('\nDIELECTRIC MATRIX\n');
fprintf('---------------------------\n');

fprintf('Matrix dimensions      : %d x %d\n',...
    size(eps_matrix,1),size(eps_matrix,2));

fprintf('Average permittivity   : %.6f\n',...
    eps_matrix(1,1));

fprintf('Symmetry error         : %.3e\n',...
    norm(eps_matrix-eps_matrix','fro'));

fprintf('Minimum eigenvalue     : %.6f\n',...
    min(eig(eps_matrix)));

fprintf('\nCOMPUTATION COMPLETED\n');

%% 7. Construct the eigenvalue problem

% Reduced wave vector at Gamma point
qx = 0;
qy = 0;

% Dimensionless reciprocal-space vectors
px = qx + m;
py = qy + n;

% Matrix A: diagonal matrix
A = diag(px.^2 + py.^2);

% Matrix B: dielectric matrix
B = eps_matrix;

%% 8. Solve the generalized eigenvalue problem

eigenvalues = eig(A,B);

% Remove negligible imaginary numerical components
eigenvalues = real(eigenvalues);

% Sort eigenvalues in ascending order
eigenvalues = sort(eigenvalues);

% Calculate normalized frequencies
normalized_frequencies = sqrt(max(eigenvalues,0));

%% 9. Display eigenvalue results

fprintf('\nEIGENVALUE ANALYSIS AT GAMMA POINT\n');
fprintf('----------------------------------\n');

fprintf('Number of eigenvalues : %d\n',length(eigenvalues));

fprintf('\nFirst 10 eigenvalues and normalized frequencies:\n');

fprintf('Band       Eigenvalue       Frequency\n');

for j = 1:min(10,length(eigenvalues))

    fprintf('%4d    %12.6f    %12.6f\n',...
        j,eigenvalues(j),normalized_frequencies(j));

end

fprintf('\nCOMPUTATION COMPLETED\n');

%% 10. Define the high-symmetry path

% Number of points in each segment
N_points = 41;

% Gamma -> X
q_GX = [linspace(0,0.5,N_points)', ...
        zeros(N_points,1)];

% X -> M
q_XM = [0.5*ones(N_points,1), ...
        linspace(0,0.5,N_points)'];

% M -> Gamma
q_MG = [linspace(0,0.5,N_points)', ...
        linspace(0.5,0,N_points)'];

% Combine segments without duplicate endpoints
q_path = [q_GX;
          q_XM(2:end,:);
          q_MG(2:end,:)];

num_kpoints = size(q_path,1);

%% 11. Calculate the band structure

num_bands = 10;

band_frequencies = zeros(num_bands,num_kpoints);
eigenvectors = zeros(length(m),num_bands,num_kpoints);

for ik = 1:num_kpoints

    qx = q_path(ik,1);
    qy = q_path(ik,2);

    % Construct matrix A
    px = qx + m;
    py = qy + n;

    A = diag(px.^2 + py.^2);

    % Solve generalized eigenvalue problem
    [V,D] = eig(A,eps_matrix);

    lambda = diag(D);

    % Sort eigenvalues and corresponding eigenvectors
    [lambda,idx] = sort(real(lambda));

    V = V(:,idx);

    eigenvectors(:,:,ik) = V(:,1:num_bands);

    % Calculate normalized frequencies
    band_frequencies(:,ik) = ...
        sqrt(max(lambda(1:num_bands),0));

end

%% 12. Define the distance along the k-path

k_distance = zeros(num_kpoints,1);

for ik = 2:num_kpoints

    dq = q_path(ik,:) - q_path(ik-1,:);

    k_distance(ik) = k_distance(ik-1) + norm(dq);

end

%% 13. Display calculation information

fprintf('\nPHOTONIC BAND STRUCTURE\n');
fprintf('-----------------------\n');

fprintf('Number of k-points : %d\n',num_kpoints);
fprintf('Number of bands    : %d\n',num_bands);

fprintf('\nBand structure calculation completed.\n');

%% 14. Photonic Band Gap Analysis

num_gaps = num_bands - 1;

gap_widths = zeros(num_gaps,1);
relative_gaps = zeros(num_gaps,1);

lower_edges = zeros(num_gaps,1);
upper_edges = zeros(num_gaps,1);

fprintf('\nPHOTONIC BAND GAP ANALYSIS\n');
fprintf('-------------------------\n');

fprintf('Gap    Lower edge    Upper edge    Gap width    Relative gap (%%)\n');

for band = 1:num_gaps

    % Maximum frequency of the lower band
    lower_edges(band) = max(band_frequencies(band,:));

    % Minimum frequency of the upper band
    upper_edges(band) = min(band_frequencies(band+1,:));

    % Gap width
    gap_widths(band) = ...
        upper_edges(band) - lower_edges(band);

    % Relative gap
    if gap_widths(band) > 0

        midgap = ...
            (upper_edges(band)+lower_edges(band))/2;

        relative_gaps(band) = ...
            100*gap_widths(band)/midgap;

        fprintf('%3d-%-3d  %10.6f  %10.6f  %10.6f  %10.4f\n',...
            band,band+1,...
            lower_edges(band),...
            upper_edges(band),...
            gap_widths(band),...
            relative_gaps(band));

    else

        fprintf('%3d-%-3d  %10.6f  %10.6f  No gap\n',...
            band,band+1,...
            lower_edges(band),...
            upper_edges(band));

    end

end

%% 15. Photonic Density of States

frequency_values = band_frequencies(:);

num_bins = 150;

[counts, bin_edges] = histcounts(frequency_values,num_bins);

dos_frequency = (bin_edges(1:end-1) + ...
                 bin_edges(2:end))/2;

DOS = counts / max(counts);

%% 16. Photonic Band Structure and DOS Plot

figure('Color','w','Position',[100 100 1100 550]);

tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% LEFT: Photonic Band Structure
ax1 = nexttile;

plot(k_distance,band_frequencies','LineWidth',1.4);

xlabel('Wave vector');
ylabel('Normalized frequency (\omega a / 2\pi c)');
title('(a) Photonic Band Structure');

xticks([k_distance(1),k_distance(41), ...
        k_distance(81),k_distance(end)]);

xticklabels({'\Gamma','X','M','\Gamma'});

grid on;
box on;

ylim([min(frequency_values) max(frequency_values)]);

% RIGHT: Photonic Density of States
ax2 = nexttile;

barh(dos_frequency,DOS,1, ...
     'FaceColor',[0.2 0.5 0.8], ...
     'EdgeColor','none');

xlabel('Normalized DOS');
ylabel('Normalized frequency (\omega a / 2\pi c)');
title('(b) Photonic Density of States');

grid on;
box on;

ylim([min(frequency_values) max(frequency_values)]);

% Match frequency axes
linkaxes([ax1 ax2],'y');
exportgraphics(gcf,'band_structure_dos.png','Resolution',300);
savefig(gcf,'band_structure_dos.fig');