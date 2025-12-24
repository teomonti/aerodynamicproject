close all
clear all
clc

%% 1. Configuration: 2 Bodies (Wing + Tail)
U_Inf_Mag = 60; % Velocità asintotica [m/s]
beta = 0;       % Angolo di derapata
U_Inf = [cosd(beta) sind(beta) 0] .* U_Inf_Mag;
rho = 1.225;    % Densità aria

% --- Configurazione Multi-Corpo ---
config.NBodies = 2; % 1 = Ala, 2 = Coda

% Dimensioni (Vettori 2x1: [Ala; Coda])
config.RootChord = [2; 1.4];        % Corda alla radice [m]
config.DihedralAngle = [0; 0];          % Angolo di diedro [°]
config.SweepAngle = [0; 0];             % Angolo di freccia [°]
config.TaperRatio = [1; 0.8/1.4];   % Rapporto di rastremazione
config.AspectRatio = [10; 3.4^2/3.74];% Allungamento alare
config.Span = [20; 3.4];                % Apertura alare

% Posizionamento nello spazio (La coda è spostata indietro e in alto)
config.LEPosition_X = [0; 4.25];        % X posizione bordo d'attacco
config.LEPosition_Y = [0; 0];           % Y posizione bordo d'attacco
config.LEPosition_Z = [0; -0.65];       % Z posizione bordo d'attacco

% Rotazioni
config.RotationAngle_X = [0; 0];
config.RotationAngle_Y = [10; 10];      % Angolo di incidenza
config.RotationAngle_Z = [0; 0];

% Discretizzazione (Mesh)
config.SemiSpanwiseDiscr = [20; 20];    % Pannelli semi-apertura (Ala, Coda)
config.ChordwiseDiscr = [20; 20];       % Pannelli corda (Ala, Coda)

%% 2. Preliminary computations
config.SemiSpan = config.Span./2;
config.Surface = 2 * (config.SemiSpan .* config.RootChord .* ( 1 + config.TaperRatio ) ./ 2);
config.SurfaceProjected = config.Surface .* cosd(config.DihedralAngle);
config.TipChord = config.RootChord .* config.TaperRatio;
config.MAC = (2/3) .* config.RootChord .* ( (1 + config.TaperRatio + config.TaperRatio.^2)./(1 + config.TaperRatio));
RefArea = config.Surface(1); 

%% 3. Create the geometry structure
ControlPoints = cell(config.NBodies, 1);
InducedPoints = cell(config.NBodies, 1);
Normals = cell(config.NBodies, 1);
InfiniteVortices = cell(config.NBodies, 1);
Vortices = cell(config.NBodies, 1);
internalMesh = cell(config.NBodies, 1);
WingExtremes = cell(config.NBodies, 1);

for iBody = 1:config.NBodies
    [ControlPoints{iBody}, InducedPoints{iBody}, Normals{iBody}, InfiniteVortices{iBody}, Vortices{iBody}, internalMesh{iBody}, WingExtremes{iBody}] = createStructure(config, iBody);
end

%% 4. Matrices initialization
NPanelsVec = 2 * config.SemiSpanwiseDiscr .* config.ChordwiseDiscr; 
NPanelsTot = sum(NPanelsVec);
matrixA = zeros(NPanelsTot, NPanelsTot);
knownTerm = zeros(NPanelsTot, 1);

%% 5. Construction of the matrix
rowIndex = 0;
for iBody = 1:config.NBodies
    for ChordPanel_i = 1:config.ChordwiseDiscr(iBody)
        for SpanPanel_i = 1:2*config.SemiSpanwiseDiscr(iBody)
            
            rowIndex = rowIndex + 1;
            columnIndex = 0;
            
            ControlPointHere = ControlPoints{iBody}{ChordPanel_i, SpanPanel_i}.Coords;
            LocalNormal = Normals{iBody}{ChordPanel_i, SpanPanel_i}.Coords;
            
            for jCorpo = 1:config.NBodies
                for ChordPanel_j = 1:config.ChordwiseDiscr(jCorpo)
                    for SpanPanel_j = 1:2*config.SemiSpanwiseDiscr(jCorpo)
                        
                        columnIndex = columnIndex + 1;
                        
                        % 1. Influence semi-infinite vortex (Side A)
                        Extreme_1 = InfiniteVortices{jCorpo}{ChordPanel_j, SpanPanel_j}.Root.toInfty;
                        Extreme_2 = InfiniteVortices{jCorpo}{ChordPanel_j, SpanPanel_j}.Root.onWing;
                        U = vortexInfluence(ControlPointHere, Extreme_1, Extreme_2);
                        
                        % 2. Influence finite vortex (Bound Vortex)
                        Extreme_1 = Vortices{jCorpo}{ChordPanel_j, SpanPanel_j}.Root;
                        Extreme_2 = Vortices{jCorpo}{ChordPanel_j, SpanPanel_j}.Tip;
                        U = U + vortexInfluence(ControlPointHere, Extreme_1, Extreme_2);
                        
                        % 3. Influence semi-infinite vortex (Side B)
                        Extreme_1 = InfiniteVortices{jCorpo}{ChordPanel_j, SpanPanel_j}.Tip.onWing;
                        Extreme_2 = InfiniteVortices{jCorpo}{ChordPanel_j, SpanPanel_j}.Tip.toInfty;
                        U = U + vortexInfluence(ControlPointHere, Extreme_1, Extreme_2);
                        
                        matrixA(rowIndex, columnIndex) = dot(U, LocalNormal);
                    end
                end
            end
        end
    end
end

%% 6. Construction of the Known Term (RHS)
rowIndex = 0;
for iBody = 1:config.NBodies
    for ChordPanel_i = 1:config.ChordwiseDiscr(iBody)
        for SpanPanel_i = 1:2*config.SemiSpanwiseDiscr(iBody)
            rowIndex = rowIndex + 1;
            LocalNormal = Normals{iBody}{ChordPanel_i, SpanPanel_i}.Coords;
            knownTerm(rowIndex) = -dot(U_Inf, LocalNormal);
        end
    end
end

%% 7. Solve the linear system
Solution = linsolve(matrixA, knownTerm);

Gamma = cell(config.NBodies, 1);
rowIndex = 0;
for iBody = 1:config.NBodies
    Gamma{iBody} = zeros( config.ChordwiseDiscr(iBody), config.SemiSpanwiseDiscr(iBody)*2 );
    for ChordPanel_i = 1:config.ChordwiseDiscr(iBody)
        for SpanPanel_i = 1:2*config.SemiSpanwiseDiscr(iBody)
            rowIndex = rowIndex + 1;
            Gamma{iBody}(ChordPanel_i, SpanPanel_i) = Solution(rowIndex);
        end
    end
end

%% 8. Visualization
figure('Name', 'Circulation Distribution');
subplot(2,1,1);
pcolor(Gamma{1}); shading interp; colorbar; title('Circulation Distribution - Main Wing');
axis equal tight;
subplot(2,1,2);
pcolor(Gamma{2}); shading interp; colorbar; title('Circulation Distribution - Tail');
axis equal tight;

%% 9. Compute the 2D and 3D Lift (Wing + Tail)
fprintf('\n================ AERODYNAMIC RESULTS ================\n');
fprintf('Configuration: Wing + Tail\n');
fprintf('Velocity: %.2f m/s\n', U_Inf_Mag);
fprintf('Density:  %.3f kg/m^3\n', rho);
fprintf('-----------------------------------------------------\n');

TotalSystemLift = 0;
DynamicPressure = 0.5 * rho * U_Inf_Mag^2;
% Struttura per salvare la Portanza 2D per ogni striscia (serve dopo per la resistenza)
LiftDistribution_2D = cell(config.NBodies, 1); 

for iBody = 1:config.NBodies
    
    [N_Chord, N_Span] = size(Gamma{iBody});
    Delta_b = config.Span(iBody) / N_Span; 
    delta = config.DihedralAngle(iBody);
    
    BodyLift = 0;
    LiftDistribution_2D{iBody} = zeros(1, N_Span);
    
    for i = 1:N_Span
        Gamma_Section = sum(Gamma{iBody}(:, i));
        
        % Portanza 2D (N/m) della sezione
        L_2D_Section = rho * U_Inf_Mag * Gamma_Section * cosd(delta);
        LiftDistribution_2D{iBody}(i) = L_2D_Section;
        
        % Integrazione
        BodyLift = BodyLift + L_2D_Section * Delta_b;
    end
    
    TotalSystemLift = TotalSystemLift + BodyLift;
    
    if iBody == 1
        BodyName = 'Main Wing';
    else
        BodyName = 'Tail Plane';
    end
    fprintf('%s Lift: \t%10.4f N\n', BodyName, BodyLift);
end

CL_System = TotalSystemLift / (DynamicPressure * RefArea);

fprintf('-----------------------------------------------------\n');
fprintf('TOTAL SYSTEM LIFT:  %10.4f N\n', TotalSystemLift);
fprintf('SYSTEM CL (Ref S_w): %10.4f\n', CL_System);
fprintf('-----------------------------------------------------\n');

%% 10. Compute Induced Drag
TotalSystemDrag = 0;

for iBody = 1:config.NBodies
    
    [N_Chord, N_Span] = size(Gamma{iBody});
    Delta_b = config.Span(iBody) / N_Span;
    
    BodyDrag = 0;
    
    for iStrip = 1:N_Span
        
        TargetPoint = InducedPoints{iBody}{1, iStrip}.Coords;
        LocalNormal = Normals{iBody}{1, iStrip}.Coords;
        V_ind_Vector = [0 0 0];
        
        for jBody = 1:config.NBodies
             [N_Chord_J, N_Span_J] = size(Gamma{jBody});
             
             for jChord = 1:N_Chord_J
                 for jSpan = 1:N_Span_J
                     
                     G = Gamma{jBody}(jChord, jSpan);
                     
                     % Gamba sinistra (Root side)
                     StartP = InfiniteVortices{jBody}{jChord, jSpan}.Root.onWing;
                     EndP   = InfiniteVortices{jBody}{jChord, jSpan}.Root.toInfty;
                     vel_leg1 = vortexInfluence(TargetPoint, EndP, StartP); 
                     
                     % Gamba destra (Tip side)
                     StartP = InfiniteVortices{jBody}{jChord, jSpan}.Tip.onWing;
                     EndP   = InfiniteVortices{jBody}{jChord, jSpan}.Tip.toInfty;
                     vel_leg2 = vortexInfluence(TargetPoint, StartP, EndP);
                     
                     V_ind_Vector = V_ind_Vector + (vel_leg1 + vel_leg2) * G;
                 end
             end
        end
        
        v_ind_scalar = dot(V_ind_Vector, LocalNormal);
        
        % CORREZIONE SEGNO MENO PER IL DOWNWASH
        alpha_ind = -atan( v_ind_scalar / U_Inf_Mag );
        
        L_2D_Curr = LiftDistribution_2D{iBody}(iStrip);
        D_2D_Section = L_2D_Curr * sin(alpha_ind);
        
        BodyDrag = BodyDrag + D_2D_Section * Delta_b;
    end
    
    TotalSystemDrag = TotalSystemDrag + BodyDrag;
    
    if iBody == 1
        BodyName = 'Main Wing';
    else
        BodyName = 'Tail Plane';
    end
    fprintf('%s Ind. Drag: \t%10.4f N\n', BodyName, BodyDrag);
end

CDi_System = TotalSystemDrag / (DynamicPressure * RefArea);

if TotalSystemDrag ~= 0
    Efficiency = TotalSystemLift / TotalSystemDrag;
else
    Efficiency = 0;
end

fprintf('-----------------------------------------------------\n');
fprintf('TOTAL SYSTEM DRAG:  %10.4f N\n', TotalSystemDrag);
fprintf('SYSTEM CDi (Ref Sw): %10.4f\n', CDi_System);
fprintf('Efficiency (L/D):    %10.2f\n', Efficiency);
fprintf('=====================================================\n');