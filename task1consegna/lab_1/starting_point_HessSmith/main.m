%% Hess-Smith Method - Main Script (Complete & Validated)
clc; clear; close all;
addpath mat_functions

%% Input Parameters
U_inf_mag = 1;      % Freestream velocity magnitude [m/s]
AoA = 1;            % Angle of attack [deg] (User Input)
Chord = 1;          % Chord length [m]
NPanels_req = 101;  % Requested number of panels

% Calculate velocity components based on Angle of Attack
U_inf_x = U_inf_mag * cos(deg2rad(AoA));
U_inf_y = U_inf_mag * sin(deg2rad(AoA));
U_inf = [U_inf_x; U_inf_y];

%% Geometry Generation
% Generates profile coordinates analytically (Clockwise order for Hess-Smith)
[x, y] = createProfile('0008', NPanels_req, Chord);
geo.x = x;
geo.y = y;

% Plot Geometry Check
% figure(1); plot(x, y, 'o-'); axis equal; grid on; title('Discretized Profile');

%% Panel Discretization & Initialization
% alpha_geo contains the geometric angle of each panel (vector)
[centers, normals, tangent, extrema_1, extrema_2, alpha_geo, lengths, L2G, G2L] = CreatePanels(geo);

% Update NPanels based on actual geometry generated (Crucial Step)
NPanels = size(centers, 1);
fprintf('Geometry Processed. Actual Number of Panels: %d\n', NPanels);

% System Initialization
NCols = NPanels + 1;
NRows = NCols;
A = zeros(NRows, NCols);
B = zeros(NRows, 1);

%% Matrix Assembly (Influence Coefficients)
% Loop over Control Points (i)
for i = 1:NPanels
    local_center = centers(i, :)';
    local_normal = normals(i, :)';
    
    % Loop over Source/Vortex Panels (j)
    for j = 1:NPanels
        local_extreme_1 = extrema_1(j, :)';
        local_extreme_2 = extrema_2(j, :)';
        L2G_mat = squeeze(L2G(j, :, :));
        G2L_mat = squeeze(G2L(j, :, :));
        
        % Calculate Induced Velocities (Geometric Influence)
        u_s = uSource(local_center, local_extreme_1, local_extreme_2, L2G_mat, G2L_mat);
        u_v = uVortex(local_center, local_extreme_1, local_extreme_2, L2G_mat, G2L_mat);
        
        % Fill Matrix A: Projection on Normal (Non-penetration condition)
        A(i, j)       = dot(u_s, local_normal); % Source influence
        A(i, end)     = A(i, end) + dot(u_v, local_normal); % Vortex influence (cumulative)
    end
end

%% Kutta Condition (Last Row of Matrix A)
% Imposes continuity of tangential velocity at Trailing Edge (Panel 1 and N)
first_center  = centers(1, :)';
first_tangent = tangent(1, :)';
last_center   = centers(end, :)';
last_tangent  = tangent(end, :)';

last_col_sum = 0; % Accumulator for vortex influence on Kutta condition

for j = 1:NPanels
    local_extreme_1 = extrema_1(j, :)';
    local_extreme_2 = extrema_2(j, :)';
    L2G_mat = squeeze(L2G(j, :, :));
    G2L_mat = squeeze(G2L(j, :, :));
    
    u_s_first = uSource(first_center, local_extreme_1, local_extreme_2, L2G_mat, G2L_mat);
    u_s_last  = uSource(last_center,  local_extreme_1, local_extreme_2, L2G_mat, G2L_mat);
    
    u_v_first = uVortex(first_center, local_extreme_1, local_extreme_2, L2G_mat, G2L_mat);
    u_v_last  = uVortex(last_center,  local_extreme_1, local_extreme_2, L2G_mat, G2L_mat);
    
    % Source contribution to Kutta Eq.
    A(end, j) = dot(u_s_first, first_tangent) + dot(u_s_last, last_tangent);
    
    % Vortex contribution accumulator
    last_col_sum = last_col_sum + dot(u_v_first, first_tangent) + dot(u_v_last, last_tangent);
end
A(end, end) = last_col_sum;

%% Known Terms Vector (B)
% Non-penetration boundary condition: u_inf * n + u_ind * n = 0 -> u_ind * n = - u_inf * n
for i = 1:NPanels
    B(i) = -dot(U_inf, normals(i, :)');
end
% Kutta condition RHS
B(end) = -dot(U_inf, first_tangent + last_tangent);

%% Solve Linear System
solution = linsolve(A, B);

%% Post-Processing: Velocity and Cp Calculation
q_source = solution(1:NPanels);
gamma = solution(end);

Vt = zeros(NPanels, 1);
Cp = zeros(NPanels, 1);

for i = 1:NPanels
    local_center = centers(i, :)';
    local_tangent = tangent(i, :)';
    
    % Start with Freestream Velocity projected on tangent
    v_tan = dot(U_inf, local_tangent);
    
    for j = 1:NPanels
        local_extreme_1 = extrema_1(j, :)';
        local_extreme_2 = extrema_2(j, :)';
        L2G_mat = squeeze(L2G(j, :, :));
        G2L_mat = squeeze(G2L(j, :, :));
        
        u_s = uSource(local_center, local_extreme_1, local_extreme_2, L2G_mat, G2L_mat);
        u_v = uVortex(local_center, local_extreme_1, local_extreme_2, L2G_mat, G2L_mat);
        
        % Add induced velocities
        v_tan = v_tan + q_source(j) * dot(u_s, local_tangent) + gamma * dot(u_v, local_tangent);
    end
    
    Vt(i) = v_tan;
    Cp(i) = 1 - (Vt(i) / U_inf_mag)^2;
end

%% Aerodynamic Coefficients

% 1. Kutta-Joukowsky Method (Theoretical)
% Cl = 2 * Gamma_Total / (V * c)
Gamma_Total = gamma * sum(lengths);
Cl_KJ = 2 * Gamma_Total / (U_inf_mag * Chord);

% 2. Pressure Integration Method (Numerical Integration)
% Force = -Cp * Length * Normal
% Lift Direction Vector (Perpendicular to Wind)
alpha_rad = deg2rad(AoA); % Use AoA (User Input), NOT alpha_geo!
n_lift = [-sin(alpha_rad); cos(alpha_rad)]; 

Cl_Pressure = 0;
for i = 1:NPanels
    dF_vec = -Cp(i) * (lengths(i) / Chord) * normals(i, :)';
    Cl_Pressure = Cl_Pressure + dot(dF_vec, n_lift);
end

%% Moment Coefficient Calculation (About Leading Edge)
Cm_LE = 0;
LE_Point = [0; 0]; 

for i = 1:NPanels
    cp_i = Cp(i);
    l_i  = lengths(i);
    n_i  = normals(i, :)'; 
    c_i  = centers(i, :)'; 
    
    % Moment Arm Vector r
    r_i = c_i - LE_Point;
    
    % Cross Product (r x n) along Z
    cross_product_z = r_i(1) * n_i(2) - r_i(2) * n_i(1);
    
    % Contribution to Moment
    dCm = -cp_i * (l_i / Chord) * cross_product_z;
    Cm_LE = Cm_LE + dCm;
end

%% Final Results Display
fprintf('\n---------------- RESULTS ----------------\n');
fprintf('AoA: %.1f deg\n', AoA);
fprintf('Cl (Kutta-Joukowsky):   %.4f\n', Cl_KJ);
fprintf('Cl (Pressure Integral): %.4f\n', Cl_Pressure);
fprintf('Cm (Leading Edge):      %.4f\n', Cm_LE);
fprintf('-----------------------------------------\n');

%% Plotting (Cp Distribution)
figure('Name', 'Cp Distribution', 'Color', 'w', 'NumberTitle', 'off');
plot(centers(:,1), -Cp, 'b-', 'LineWidth', 2);
grid on; set(gca, 'YDir', 'reverse');
xlabel('$x/c$', 'FontSize', 14, 'Interpreter', 'latex');
ylabel('$-C_p$', 'FontSize', 14, 'Interpreter', 'latex');
title(['Cp Distribution - NACA 0008, AoA = ' num2str(AoA) '^\circ'], 'FontSize', 12);
legend('Hess-Smith', 'Location', 'northeast');