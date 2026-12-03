clear; clc; close all;

%% Step 1: Assumptions and Parameters
%Inviscid, Incompressible, 2D, Single-Phase Flow, Infinitesimal
%Perturbations, Quasi-parallel flow
N     = 100;          % Number of Chebyshev collocation points (Matrix size: N+1)
L     = 10.0;        % Domain mapping scaling factor
Um    = 0.5;         % Mean velocity (One velocity is stagnant)
dU    = 0.5;         % Velocity shear half-width (One velocity is stagnant)
omega = 0.22;        % frequency

%% Step 2: Discretization of the Chebyshev Domain [-1,1]
j_vec = (0:N)';
xi = cos(pi * j_vec / N);


%% Change of Spatial Differentiation to a Algebraic Calculation with
%The Chebyshev Differentiation Matrix
D_xi = zeros(N+1, N+1);
c = [2; ones(N-1, 1); 2]; 

for i = 1:N+1
    for k = 1:N+1
        if i ~= k
            D_xi(i,k) = (c(i)/c(k)) * ((-1)^(i+k)) / (xi(i) - xi(k));
        end
    end
end

for i = 1:N+1
    D_xi(i,i) = -sum(D_xi(i, :));
end

%% Infinite Domain mapping 

y = L * xi ./ sqrt(1 - xi.^2);
y(1) = 1e6;   
y(end) = -1e6; 

%The physical differentiation matrices (mapped domain)
inv_h = (1 - xi.^2).^(1.5) / L;
M = diag(inv_h);

Dy  = M * D_xi;
Dy2 = Dy * Dy;

%% Step 3: The Velocity Profile and its Second Spatial Derivative
U_y  = Um + dU * tanh(y);
U2_y = -2 * dU * tanh(y) .* (sech(y).^2);

U   = diag(U_y);
U2  = diag(U2_y);

%% Step 4: The Transformed Rayleigh Equation in the eigenvalue problem
%And the matrix polynomial operators
I = eye(N+1);
Z = zeros(N+1, N+1);

A3 = -U;
A2 = omega * I;
A1 = U * Dy2 - U2;
A0 = -omega * Dy2;

%% Step 5: The boundary conditions (Perturbation decays -> inf from the shear flow layer)
% Truncate matrices to interior nodes (rows/columns 2 to N) to force phi(1)=0 and phi(end)=0
A0_int = A0(2:N, 2:N);
A1_int = A1(2:N, 2:N);
A2_int = A2(2:N, 2:N);
A3_int = A3(2:N, 2:N);

N_int = N - 1;
I_int = eye(N_int);
Z_int = zeros(N_int, N_int);

%% Step 6: The linearized form of the eigenvalue problem (A*x=alpha*B*x)
A_comp = [   Z_int,    I_int,    Z_int; ...
             Z_int,    Z_int,    I_int; ...
          -A0_int,  -A1_int,  -A2_int ];
      
B_comp = [   I_int,    Z_int,    Z_int; ...
             Z_int,    I_int,    Z_int; ...
             Z_int,    Z_int,   A3_int ];

% Eigenvalue solver
alphas = eig(A_comp, B_comp);
alphas = alphas(isfinite(alphas) & ~isnan(alphas));

% Extract components
alpha_r = real(alphas);
alpha_i = imag(alphas);

%% Step 7: Spectrum Plotting, Filtering
figure('Color', [1 1 1], 'Position', [200, 200, 650, 500]);

% Plot background stable and continuous spectrum modes
plot(alpha_r, alpha_i, 'ko', 'MarkerSize', 4, 'MarkerFaceColor', [0.7 0.7 0.7], 'MarkerEdgeColor', [0.7 0.7 0.7]);
hold on; grid on;

% Dynamic filter targeting the unstable spatial shear layer mode
unstable_idx = find(alpha_r > 0.05 & alpha_r < 1.0 & alpha_i < -0.001 & alpha_i > -0.6);

if ~isempty(unstable_idx)
    % Isolate the dominant unstable mode (the one with the largest growth rate / lowest negative imag part)
    [~, sort_idx] = sort(alpha_i(unstable_idx), 'ascend');
    dom_idx = unstable_idx(sort_idx(1));
    
    % Highlight found unstable modes
    scatter(alpha_r(unstable_idx), alpha_i(unstable_idx), 60, 'r', 'filled', 'MarkerEdgeColor', 'k');
    
    % Display Non-Dimensional Theoretical values
    disp('=================== STABILITY ANALYSIS RESULTS ===================');
    fprintf('Found %d unstable spatial mode(s).\n', length(unstable_idx));
    fprintf('Dominant Theoretical Wavenumber (alpha_r^*):         %.4f\n', alpha_r(dom_idx));
    fprintf('Dominant Theoretical Spatial Growth Rate (alpha_i^*): %.4f\n', alpha_i(dom_idx));
    
    % --- DIRECT METRIC SCALE COMPARISON WITH EXPERIMENT ---
    R_characteristic = 0.005; % R_0 = 0.5 cm from d = 1 cm nozzle geometry
    alpha_i_physical = alpha_i(dom_idx) / R_characteristic; 
    

    fprintf('Theoretical Spatial Growth Rate:  %8.4f m^-1\n', alpha_i_physical);

else
    disp('No physically unstable modes found for these parameters.');
end

% Plot formatting
yline(0, 'k--', 'LineWidth', 1.5);
xlabel('Real(\alpha) [Non-Dimensional Wavenumber]', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Imag(\alpha) [Non-Dimensional Spatial Growth Rate]', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Clean Spatial Eigenspectrum (\\omega = %.2f)', omega), 'FontSize', 14);
xlim([0, 1.5]);
ylim([-0.6, 0.4]);
set(gca, 'FontSize', 11);
