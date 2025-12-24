clear all; clc;

%% 1. DATI DI INPUT (Dalla tua ala rettangolare)
b = 20;             % Apertura alare [m]
chord_rect = 2;     % Corda dell'ala rettangolare [m]
AR = 10;            % Aspect Ratio (b^2 / S)
alpha_deg = 10;     % Angolo d'attacco di prova (coerente con config.RotationAngle_Y)

% Parametri Ambientali (dalla tua configurazione)
U_inf = 60;         % [m/s]
rho = 1.225;        % [kg/m^3]
q = 0.5 * rho * U_inf^2; % Pressione dinamica

%% 2. DEFINIZIONE ALA ELLITTICA EQUIVALENTE
% Per avere stessa S e stesso AR dell'ala rettangolare:
S = b * chord_rect;             % Superficie = 40 m^2
c0_ell = (4 * S) / (pi * b);    % Corda radice ellittica (~2.546 m)

fprintf('=====================================================\n');
fprintf('   RIFERIMENTO ANALITICO: ALA ELLITTICA EQUIVALENTE\n');
fprintf('=====================================================\n');
fprintf('Apertura Alare (b):      %.2f m\n', b);
fprintf('Superficie (S):          %.2f m^2\n', S);
fprintf('Aspect Ratio (AR):       %.2f\n', AR);
fprintf('Corda Radice (c0):       %.4f m\n', c0_ell);
fprintf('Angolo d''attacco (alpha): %.2f deg\n', alpha_deg);
fprintf('-----------------------------------------------------\n');

%% 3. CALCOLO AERODINAMICO ANALITICO (Teoria di Prandtl)
alpha_rad = deg2rad(alpha_deg);
a0 = 2 * pi; % Slope del profilo 2D (teoria profili sottili)

% Pendenza della retta di portanza 3D per ala ellittica
% Formula: CL_alpha = a0 / (1 + a0 / (pi * AR))
CL_alpha = a0 / (1 + a0 / (pi * AR));

% Calcolo Coefficienti
CL = CL_alpha * alpha_rad;
CDi = (CL^2) / (pi * AR); % Per ala ellittica il fattore di Oswald e = 1

% Calcolo Forze
Lift = CL * q * S;
Drag = CDi * q * S;

%% 4. STAMPA RISULTATI A VIDEO
fprintf('RISULTATI ANALITICI (da confrontare con Weissinger):\n');
fprintf('Coefficiente Portanza (CL):   %10.4f\n', CL);
fprintf('Coefficiente Resistenza (CDi): %10.6f\n', CDi);
fprintf('Portanza Totale (L):          %10.2f N\n', Lift);
fprintf('Resistenza Indotta (Di):      %10.4f N\n', Drag);
fprintf('Efficienza (L/Di):            %10.2f\n', CL/CDi);
fprintf('=====================================================\n');

