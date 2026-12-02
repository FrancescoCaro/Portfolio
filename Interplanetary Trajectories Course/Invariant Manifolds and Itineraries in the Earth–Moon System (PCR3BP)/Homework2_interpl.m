% Invariant manifolds of the Lyapunov orbits around L1 and L2 in the planar
% Earth-Moon CR3BP (non-dimensional synodic frame, state [x y u v]).
%
% What the script does (all at the same Jacobi constant, C = 3.1470):
%   1. monodromy matrix and stable/unstable eigenvectors of one L1 and one L2 orbit
%   2. stable/unstable manifolds, cut with the sections x = 1-mu (Sigma) and y = 0 (Sigma_2)
%   3. one trajectory for each itinerary {X,[M],E}, {E,[M],X}, {E,[M],E}, {X,[M],X}
%   4. homoclinic and heteroclinic connections between the two orbits
%   5. numbers for the report (report_numbers.txt) and figures as vector PDF (figs_report/)
%
% Notes
%   - the initial conditions of the two orbits (x0, v0, T) come from a previous
%     continuation of the Lyapunov families; they are hard-coded below
%   - needs MATLAB R2020a or later (exportgraphics is used for the PDF figures)
%   - local functions are at the end of the file
%
% Author: Francesco Caroletta

clc, clear all, close all 
format long e
set(groot,'defaultLineLineWidth',2)
set(groot,'defaultAxesFontSize',15)
s = settings;
s.matlab.appearance.figure.GraphicsTheme.TemporaryValue= "light";

%% PARAMETERS DEFINITION

% Primary bodies constants
GM_Earth = 3.98600436e5; % Gravitational parameter of the Earth [km^3/sec^2]
GM_Moon = 4.902799e3; % Gravitational parameter of the Moon [km^3/sec^2]
R = 384400; % Distance between the two primary bodies [km]

% CR3BP constants
global mu
mu = GM_Moon/(GM_Moon + GM_Earth); 
alpha0 = 1e-4;

% Lagrange points L1 and L2 (Earth-Moon, mu as above)
xL1 = 8.369151452912266e-01;
xL2 = 1.155682150188108e+00;

% ode113 options
options = odeset('RelTol',3e-14, 'AbsTol', 1e-14);

% Perturbation 
eps = 40; % [km]

%% MONODROMY MATRIX M COMPUTATION - C = 3.1470

% --- M1 computation ---
% Initial conditions for LL1
x01 = 0.8152591153; v01 = 0.2150861799; T1 = 2.85863759; % Lyapunov orbit L1 at C = 3.1470 (from the family continuation)
X01 = [x01,0,0,v01]';
span_LL1 = linspace(0,1,200);

% Initial conditions: 4 state + 16 STM
I = eye(4,4);
STM_ic = reshape(I,16,1);
X01_full = [X01;STM_ic];

% Simulation of one orbit 
[t1, X1] = ode113(@(t,X)Model_and_transition(t,X,T1),span_LL1,X01_full,options);

% Extraction of the final state
X1f = X1(end,:);

% Extraction of M1
phi1 = X1f(5:20);
M1 = reshape(phi1,4,4);

% Eigenvectors computation
[V1,D1] = eig(M1);
lambda1 = diag(D1);
Eu1 = V1(:,1);
Es1 = V1(:,2);


% --- M2 computation ---
% Initial conditions for LL2
x02 = 1.1154242732; v02 = 0.1995577370; T2 = 3.427911079; % Lyapunov orbit L2 at C = 3.1470 (from the family continuation)
X02 = [x02,0,0, v02]';
span_LL2 = linspace(0,1,200);

% Initial conditions: 4 state + 16 STM
X02_full = [X02;STM_ic];

% Simulation of one orbit 
[t2, X2] = ode113(@(t,X)Model_and_transition(t,X,T2),span_LL2,X02_full,options);

% Extraction of the final state
X2f = X2(end,:);

% Extraction of M2
phi2 = X2f(5:20);
M2 = reshape(phi2,4,4);

% Eigenvectors computation
[V2,D2] = eig(M2);
lambda2 = diag(D2);
Eu2 = V2(:,1);
Es2 = V2(:,2);


%% MANIFOLDS COMPUTATION FOR LL1

% Initialization
N1 = length(t1);
epsMan = eps/R; % adimensional epsilon
Cross1 = nan(N1,4,4);        % state at the crossing
Tcross1 = nan(N1,4);         % arrival time
Traj1  = cell(N1,4);         % complete trajectories

% Options with the event function
dir1 = 0;  
opt = odeset('RelTol',3e-14,'AbsTol',1e-14,'Events', @(t,X) event_poincare(t,X,dir1));
tmax = 10;

for i = 1:N1-1

    % Initial conditions at node i
    p = X1(i,1:4)';

    % STM at node i
    phi = X1(i, 5:20);
    STM = reshape(phi,4,4);

    % Eigenvectors update and normalization
    Eu = STM*Eu1; Eu = Eu/norm(Eu(1:2));
    Es = STM*Es1; Es = Es/norm(Es(1:2));
    
    % Initial conditions for stable and unstable manifolds
    X0 = [p + epsMan*Eu, p - epsMan*Eu, ...
          p + epsMan*Es, p - epsMan*Es];
    
    % Verse of the integration 
    tspan = {[0 tmax], [0 tmax], [0 -tmax], [0 -tmax]};

    for b = 1:4
        [~, Xt, te, Xe] = ode113(@(t,X) model4(t,X), tspan{b}, X0(:,b), opt);

        Traj1{i,b} = Xt;                 % trajectory until the end of integration

        if ~isempty(te)                 % if the section has been reached the values at the crossing are stored
            Cross1(i,:,b) = Xe(end,:);
            Tcross1(i,b)  = te(end);
        end                             
    end

end

%% MANIFOLDS COMPUTATION FOR LL2

% Initialization
N2 = length(t2);
Cross2 = nan(N2,4,4);        % state at the crossing
Tcross2 = nan(N2,4);         % arrival time
Traj2  = cell(N2,4);         % complete trajectories

% Options with the event function
dir2 = 0;  
opt = odeset('RelTol',3e-14,'AbsTol',1e-14,'Events', @(t,X) event_poincare(t,X,dir2));

for i = 1:N2-1

    % Initial conditions at node i
    p = X2(i,1:4)';

    % STM at node i
    phi = X2(i, 5:20);
    STM = reshape(phi,4,4);

    % Eigenvectors update and normalization
    Eu = STM*Eu2; Eu = Eu/norm(Eu(1:2));
    Es = STM*Es2; Es = Es/norm(Es(1:2));
    
    % Initial conditions for stable and unstable manifolds
    X0 = [p + epsMan*Eu, p - epsMan*Eu, ...
          p + epsMan*Es, p - epsMan*Es];
    
    % Verse of the integration 
    tspan = {[0 tmax], [0 tmax], [0 -tmax], [0 -tmax]};

    for b = 1:4
        [~, Xt, te, Xe] = ode113(@(t,X) model4(t,X), tspan{b}, X0(:,b), opt);

        Traj2{i,b} = Xt;                 % trajectory until the end of integration

        if ~isempty(te)                 % if the section has been reached the values at the crossing are stored
            Cross2(i,:,b) = Xe(end,:);
            Tcross2(i,b)  = te(end);
        end                             
    end

end


%% PLOT OF THE MANIFOLDS OF LL1 AND LL2 
step      = 4;      % plot one node every 'step' 
onlyCross = false;   % only branches that reach the section x = 1-mu if true

% Palette: LL1 = yellow shades, LL2 = blue shades
col.L1u = [0.80 0.55 0.00];   % LL1 unstable (dark yellow / amber)
col.L1s = [1.00 0.85 0.20];   % LL1 stable   (light yellow)
col.L2u = [0.00 0.20 0.60];   % LL2 unstable (dark blue)
col.L2s = [0.35 0.70 1.00];   % LL2 stable   (light blue)

figure(1), clf, hold on, axis equal, grid on, box on
xlabel('x [-]'), ylabel('y [-]')

% Handles for the legend
hL1u = plot(NaN,NaN,'Color',col.L1u,'LineWidth',2);
hL1s = plot(NaN,NaN,'Color',col.L1s,'LineWidth',2);
hL2u = plot(NaN,NaN,'Color',col.L2u,'LineWidth',2);
hL2s = plot(NaN,NaN,'Color',col.L2s,'LineWidth',2);

% Branches: 1,2 = unstable (+,-), 3,4 = stable (+,-)
for orb = 1:2
    if orb == 1, Traj = Traj1; Cross = Cross1; N = N1;
    else,        Traj = Traj2; Cross = Cross2; N = N2;
    end
    for i = 1:step:N-1
        for b = 1:4
            if isempty(Traj{i,b}), continue, end
            if onlyCross && isnan(Cross(i,1,b)), continue, end

            if orb == 1 && b <= 2, c = col.L1u;
            elseif orb == 1,       c = col.L1s;
            elseif b <= 2,         c = col.L2u;
            else,                  c = col.L2s;
            end

            plot(Traj{i,b}(:,1), Traj{i,b}(:,2), 'Color', c, 'LineWidth', 1)
        end
    end
end

% Lyapunov orbits on top
plot(X1(:,1), X1(:,2), 'k', 'LineWidth', 2)
plot(X2(:,1), X2(:,2), 'k', 'LineWidth', 2)

% Moon, libration points and Poincare section
plot(1-mu, 0, 'ko', 'MarkerFaceColor', [.5 .5 .5], 'MarkerSize', 10)
plot([xL1 xL2], [0 0], 'kx', 'MarkerSize', 10, 'LineWidth', 2)
hSigma = xline(1-mu, 'r-', 'LineWidth', 2);
text(xL1, -0.015, 'L_1', 'HorizontalAlignment','center', 'VerticalAlignment','top')
text(xL2, -0.015, 'L_2', 'HorizontalAlignment','center', 'VerticalAlignment','top')
text(1-mu, -0.015, 'Moon', 'HorizontalAlignment','center', 'VerticalAlignment','top')

% Zoom around the Moon
xlim([0.80 1.20])
ylim([-0.12 0.12])

legend([hL1u hL1s hL2u hL2s hSigma], ...
       {'LL1 unstable','LL1 stable','LL2 unstable','LL2 stable','\Sigma'}, ...
       'Location','northeastoutside')
title('Invariant manifolds of LL1 and LL2')


%% ITINERARY {X,[M],E} & {E,[M],X}
% Unstable LL2  vs  Stable LL1 

% Settings 
yLim  = 0.15;    % keep only |y| <= yLim   (discards far-away returns)
vLim  = 2;       % keep only |u|,|v| <= vLim (discards close passages to the Moon)
tCut  = 5;       % keep only |arrival time| <= tCut
useY  = true;    % keep only y > 0
useU  = true;    % keep only u < 0 (real motion from L2 towards L1)

% Branches to compare 
% Each entry: {Cross array, branch index, name, color}
colU2 = [0.00 0.20 0.60];    % LL2 unstable (dark blue)
colS1 = [0.95 0.75 0.05];    % LL1 stable   (yellow)

setU2 = {Cross2, Tcross2, [1 2]};   % LL2 unstable, branches + and -
setS1 = {Cross1, Tcross1, [3 4]};   % LL1 stable,   branches + and -

% Window filter (NaN-masking keeps the node ordering) 
filt = @(P,Tc) filterWindow(P,Tc,yLim,vLim,tCut);

U2 = cell(1,2);  S1 = cell(1,2);
for k = 1:2
    b = setU2{3}(k);
    U2{k} = filt(squeeze(setU2{1}(:,:,b)), setU2{2}(:,b));
    b = setS1{3}(k);
    S1{k} = filt(squeeze(setS1{1}(:,:,b)), setS1{2}(:,b));
end

% Diagnostics BEFORE the sign filters
allU2 = [U2{1}; U2{2}];  allU2 = allU2(~isnan(allU2(:,1)),:);
allS1 = [S1{1}; S1{2}];  allS1 = allS1(~isnan(allS1(:,1)),:);
fprintf('LL2 unstable: %d pts | y>0: %d, y<0: %d | u>0: %d, u<0: %d\n', ...
    size(allU2,1), sum(allU2(:,2)>0), sum(allU2(:,2)<0), sum(allU2(:,3)>0), sum(allU2(:,3)<0));
fprintf('LL1 stable  : %d pts | y>0: %d, y<0: %d | u>0: %d, u<0: %d\n', ...
    size(allS1,1), sum(allS1(:,2)>0), sum(allS1(:,2)<0), sum(allS1(:,3)>0), sum(allS1(:,3)<0));

% Sign filters (rows removed from the plot become NaN) 
for k = 1:2
    if useY
        U2{k}(U2{k}(:,2) <= 0, :) = NaN;
        S1{k}(S1{k}(:,2) <= 0, :) = NaN;
    end
    if useU
        U2{k}(U2{k}(:,3) >= 0, :) = NaN;
        S1{k}(S1{k}(:,3) >= 0, :) = NaN;
    end
end

% Plots 
figure(2), clf

subplot(1,2,1), hold on, grid on, box on
for k = 1:2
    h1 = plot(U2{k}(:,2), U2{k}(:,4), '.-', 'Color', colU2, 'MarkerSize', 8, 'LineWidth', 1);
    h2 = plot(S1{k}(:,2), S1{k}(:,4), '.-', 'Color', colS1, 'MarkerSize', 8, 'LineWidth', 1);
    if k == 1, hA = h1; hB = h2; end
end
xlabel('y [-]'), ylabel('v [-]'), title('y - v cuts')
legend([hA hB], {'LL2 unstable','LL1 stable'}, 'Location','best')

subplot(1,2,2), hold on, grid on, box on
for k = 1:2
    h1 = plot(U2{k}(:,2), U2{k}(:,3), '.-', 'Color', colU2, 'MarkerSize', 8, 'LineWidth', 1);
    h2 = plot(S1{k}(:,2), S1{k}(:,3), '.-', 'Color', colS1, 'MarkerSize', 8, 'LineWidth', 1);
    if k == 1, hA = h1; hB = h2; end
end
xlabel('y [-]'), ylabel('u [-]'), title('y - u cuts')
legend([hA hB], {'LL2 unstable','LL1 stable'}, 'Location','best')

sgtitle('Manifold cuts on \Sigma: x = 1-\mu')



C0   = jacobi_const(x01, v01);      % Jacobi constant of the L1/L2 pair (C = 3.1470)
tEnd = 10;                          % integration time on each side
optT = odeset('RelTol',3e-14,'AbsTol',1e-14);

% Outline of the two cuts in the y-v plane 
P_U2 = [U2{1}; U2{2}];  P_U2 = P_U2(~isnan(P_U2(:,1)), :);
P_S1 = [S1{1}; S1{2}];  P_S1 = P_S1(~isnan(P_S1(:,1)), :);

% Polygon around each cloud (shrink factor 0..1: 0 = convex hull, 1 = tight)
kU = boundary(P_U2(:,2), P_U2(:,4), 0.8);
kS = boundary(P_S1(:,2), P_S1(:,4), 0.8);
polU = P_U2(kU, [2 4]);
polS = P_S1(kS, [2 4]);

% Candidate points: inside both polygons and admissible (u^2 > 0)
[Yg, Vg] = meshgrid(linspace(0.03, 0.098, 300), linspace(-0.6, 0.6, 600));
yq = Yg(:);  vq = Vg(:);

inBoth = inpolygon(yq, vq, polU(:,1), polU(:,2)) & ...
         inpolygon(yq, vq, polS(:,1), polS(:,2));

u2 = nan(size(yq));
for j = find(inBoth)'
    u2(j) = 2*potential(1-mu, yq(j)) - C0 - vq(j)^2;
end
ok = inBoth & (u2 > 0);
assert(any(ok), 'No admissible point in the shared region: check filters/polygons');

% Choose the point farthest from the boundaries of both regions 
Pb = [polU; polS];
idx = find(ok);
dmin = zeros(numel(idx),1);
for j = 1:numel(idx)
    dmin(j) = min(hypot(Pb(:,1)-yq(idx(j)), Pb(:,2)-vq(idx(j))));
end
[~, jbest] = max(dmin);
ystar = yq(idx(jbest));
vstar = vq(idx(jbest));
ustar = -sqrt(u2(idx(jbest)));      % u < 0: motion from L2 towards L1

X0 = [1-mu; ystar; ustar; vstar];
fprintf('Initial point: y = %.5f, u = %.5f, v = %.5f\n', ystar, ustar, vstar);
fprintf('Check Jacobi: C = %.10f (target %.10f)\n', ...
        2*potential(X0(1),X0(2)) - (X0(3)^2 + X0(4)^2), C0);

% Propagation forward and backward 
[~, Xf] = ode113(@(t,X) model4(t,X), [0  tEnd], X0, optT);  
[~, Xb] = ode113(@(t,X) model4(t,X), [0 -tEnd], X0, optT);   

% Itinerary check 
% Past: should reach x > xL2 (exterior X). Future: should go below xL1 (Earth realm E)
pastX   = max(Xb(:,1)) > xL2;
futureE = min(Xf(:,1)) < xL1;
fprintf('Past reaches X (x > xL2): %d | Future reaches E (x < xL1): %d\n', pastX, futureE);
if pastX && futureE
    disp('Itinerary {X,[M],E} verified')
else
    disp('Itinerary NOT verified: change the point or tEnd')
end

% Plot of inward and outward transit trajectories 
colTr1 = [0.55 0.00 0.75];            % {X,[M],E}  (purple)
colTr2 = [1.00 0.00 1.00];            % {E,[M],X}  (magenta)
xw = [0.6 1.5];  yw = [-0.3 0.3];     % plot window
Uf = @(x,y) (x.^2+y.^2)/2 + (1-mu)./sqrt((x+mu).^2+y.^2) + mu./sqrt((x+mu-1).^2+y.^2);

figure(3), clf, hold on, box on, grid on
set(gcf,'Color','w')

% Forbidden region (2U < C) in grey
[Xg,Yg] = meshgrid(linspace(xw(1),xw(2),800), linspace(yw(1),yw(2),800));
[~,hFr] = contourf(Xg, Yg, double(2*Uf(Xg,Yg) < C0), [0.5 0.5]);
hFr.FaceColor = [0.6 0.6 0.6];  hFr.LineColor = 'k';  hFr.LineWidth = 1.5;

% Legend handles
hL1u = plot(NaN,NaN,'Color',col.L1u,'LineWidth',2);
hL1s = plot(NaN,NaN,'Color',col.L1s,'LineWidth',2);
hL2u = plot(NaN,NaN,'Color',col.L2u,'LineWidth',2);
hL2s = plot(NaN,NaN,'Color',col.L2s,'LineWidth',2);

% All four manifolds (also the branches that never reach Sigma), clipped to the window
step  = 3;
TrAll = {Traj1, Traj2};
colM  = {col.L1u, col.L1s;             % row = orbit, column = unstable / stable
         col.L2u, col.L2s};
for orb = 1:2
    Nn = size(TrAll{orb},1);
    for i = 1:step:Nn-1
        for b = 1:4
            T = TrAll{orb}{i,b};
            if isempty(T), continue, end
            outW = T(:,1) < xw(1) | T(:,1) > xw(2) | abs(T(:,2)) > yw(2);
            T(outW,:) = NaN;
            plot(T(:,1), T(:,2), 'Color', colM{orb, 1+(b>2)}, 'LineWidth', 0.6)
        end
    end
end

% Lyapunov orbits
plot(X1(:,1), X1(:,2), 'k', 'LineWidth', 2)
plot(X2(:,1), X2(:,2), 'k', 'LineWidth', 2)

% Trajectories: stop at the first exit from the window
outF = @(T) T(:,1) < xw(1) | T(:,1) > xw(2) | abs(T(:,2)) > yw(2);
Xf_p = Xf;  iF = find(outF(Xf_p),1);  if ~isempty(iF), Xf_p = Xf_p(1:iF-1,:); end
Xb_p = Xb;  iB = find(outF(Xb_p),1);  if ~isempty(iB), Xb_p = Xb_p(1:iB-1,:); end

Xtr  = [flipud(Xb_p); Xf_p(2:end,:)];      % {X,[M],E}
Xtr2 = [Xtr(:,1), -Xtr(:,2)];              % {E,[M],X}: mirror image (symmetry (y,t) -> (-y,-t))

hTr1 = plot(Xtr(:,1),  Xtr(:,2),  'Color', colTr1, 'LineWidth', 2.5);
hTr2 = plot(Xtr2(:,1), Xtr2(:,2), 'Color', colTr2, 'LineWidth', 2.5);

% Sigma: drawn only in the allowed gap
yy  = linspace(yw(1), yw(2), 4001);
okY = 2*Uf(1-mu, yy) >= C0;
hSig = plot([1-mu 1-mu], [min(yy(okY)) max(yy(okY))], 'r-', 'LineWidth', 4);

% Moon, libration points, initial points
plot(1-mu, 0, 'ko', 'MarkerFaceColor', [.5 .5 .5], 'MarkerSize', 8)
hLp = plot([xL1 xL2], [0 0], 'kx', 'MarkerSize', 9, 'LineWidth', 2);
h0  = plot(X0(1),  X0(2), 'p', 'MarkerSize', 9, 'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'k');
plot(X0(1), -X0(2), 'p', 'MarkerSize', 9, 'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'k')

xlabel('x [-]'), ylabel('y [-]')
xlim(xw), ylim(yw)
legend([hL1s hL1u hL2s hL2u hTr1 hTr2 hSig hLp h0], ...
       {'LL1 W^s','LL1 W^u','LL2 W^s','LL2 W^u','\{X,[M],E\}','\{E,[M],X\}','\Sigma','L_1, L_2','Initial points'}, ...
       'Location','northwest')
title('Inward and outward transit trajectories')

% Highlight the initial point on the cuts
figure(2)

subplot(1,2,1), hold on
h0v = plot(ystar, vstar, 'p', 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
           'MarkerEdgeColor', 'k', 'DisplayName', 'Chosen initial point');
legend([hA hB h0v], {'LL2 unstable','LL1 stable','Chosen initial point'}, 'Location','best')

subplot(1,2,2), hold on
h0u = plot(ystar, ustar, 'p', 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
           'MarkerEdgeColor', 'k', 'DisplayName', 'Chosen initial point');
legend([hA hB h0u], {'LL2 unstable','LL1 stable','Chosen initial point'}, 'Location','best')



%% NON-TRANSIT ITINERARIES: {E,[M],E} (LL1, c=1) and {X,[M],X} (LL2, c=2)
epsMan = 40/R;   tminY = 0.05;
tCutY  = 5;                        % max |t| for the Sigma_2 crossings in the cuts (main pass is at |t| ~ 3)
                                   % later crossings come after many turns around the Moon and mess up the cuts
tArc    = 5;                       % max time of the arcs in the trajectory plot
nStride = 3;                       % use one orbit node every nStride for the arcs (keeps the mesh readable)
vLimY   = 8;                       % window on |u|,|v| for the cuts (v goes down to about -7 near the Moon)
tolJump = 0.25;                    % break the line if two consecutive nodes jump more than this
nCross  = 1;                       % only the first crossing of Sigma_2 for each branch

% arcs that end up inside the Moon make ode113 fail ("Unable to meet integration tolerances"),
% so they are stopped there and thrown away.
% Rimp(c) = radius for the arcs of LL1 (c=1) and LL2 (c=2), Sigma_2 starts outside of it
% Rimp(2) = 0 keeps the whole curve down to the Moon
RMoon = 1737.4/R;                  % lunar radius [nd]
Rimp  = [RMoon, 0];
optN = odeset('RelTol',1e-12,'AbsTol',1e-12,'Events',@(t,X) event_necks(t,X,xL1,xL2));
% neck crossings + Moon impact (to pick the initial point and check the itinerary)
optP = odeset('RelTol',1e-12,'AbsTol',1e-12,'Events',@(t,X) event_necks_moon(t,X,xL1,xL2,RMoon));
optT = odeset('RelTol',3e-14,'AbsTol',1e-14);

% Moon realm = between the two Lyapunov orbits
xwinM = [max(X1(:,1)) + 2e-3, min(X2(:,1)) - 2e-3];

% Sigma_2 = piece of the x axis next to the Moon, on the side where the branches exit:
% right of the Moon for LL1 (towards E), left of it for LL2 (towards X)
xSigC  = {[1-mu+Rimp(1)+1e-6, xwinM(2)], [xwinM(1), 1-mu-Rimp(2)-1e-6]};
isOutC = {@(x) x < xL1, @(x) x > xL2};           % E for LL1, X for LL2
% Sigma_2 for the arcs of the trajectory plot (Moon as a point) and options without impact
xSigA = {[1-mu, xwinM(2)], [xwinM(1), 1-mu]};
optA  = odeset('RelTol',1e-12,'AbsTol',1e-12,'Events',@event_y0);

% x range and sign of v for the initial point on Sigma_2 (u = 0)
xrC   = {[1-mu+0.005, xwinM(2)-0.002], [xwinM(1)+0.002, 1-mu-0.005]};   % outside the lunar disk
vSgnC = [+1, -1];                                % v > 0 right of the Moon, v < 0 left

Xo   = {X1, X2};    EuO = {Eu1, Eu2};    EsO = {Es1, Es2};
nm   = {'E,[M],E', 'X,[M],X'};
colU = {col.L1u, col.L2u};   colS = {col.L1s, col.L2s};
xw = [0.3 1.55];  yw = [-0.3 0.3];
Uf   = @(x,y) (x.^2+y.^2)/2 + (1-mu)./sqrt((x+mu).^2+y.^2) + mu./sqrt((x+mu-1).^2+y.^2);
inW  = @(T) T(:,1)>=xw(1) & T(:,1)<=xw(2) & abs(T(:,2))<=yw(2);
outW = @(T) ~inW(T);
% arcs that exit from the wrong neck and come back (e.g. LL1 arcs reaching L2) are not plotted
strayC = {@(T) max(T(:,1)) > xL2, @(T) min(T(:,1)) < xL1};

for c = 1:2
    % 1. cuts on Sigma_2 (y = 0) and manifold arcs
    % the crossing window is Sigma_2 itself, so the cuts only have points of the section
    optY = odeset('RelTol',1e-12,'AbsTol',1e-12,'Events',@(t,X) event_y0_moon(t,X,Rimp(c)));
    warning('off','MATLAB:ode113:IntegrationTolNotMet')     % arcs touching the Moon when Rimp = 0
    % cuts: short propagation (first pass through Sigma_2 only)
    [Cu, Cs, ~, ~] = cuts_y0(Xo{c}, EuO{c}, EsO{c}, xSigC{c}, xSigC{c}, isOutC{c}, outW, ...
                             nCross, epsMan, tCutY, tminY, optY, vLimY, tolJump);
    % arcs for the trajectory plot: propagated until they cross Sigma_2,
    % or until they leave the window from the exterior neck
    [TrU, TrS] = manifold_arcs(Xo{c}(1:nStride:end,:), EuO{c}, EsO{c}, xSigA{c}, isOutC{c}, outW, ...
                               epsMan, tArc, tminY, optA);
    warning('on','MATLAB:ode113:IntegrationTolNotMet')

    % 2. initial point on Sigma_2 (y = 0, u = 0, v from the Jacobi constant)
    % keep the points whose first neck is L1 (c = 1, E) or L2 (c = 2, X);
    % by the symmetry the past is the mirror of the future
    xg   = linspace(xrC{c}(1), xrC{c}(2), 120);
    good = false(size(xg));
    for j = 1:numel(xg)
        kj = 2*potential(xg(j),0) - C0;
        if kj <= 0, continue, end
        [~,~,~,~,ie] = ode113(@model4, [0 10], [xg(j); 0; 0; vSgnC(c)*sqrt(kj)], optP);
        if ~isempty(ie), good(j) = (ie(1) == c); end
    end
    assert(any(good), 'No valid initial point found on Sigma_2: widen xrC');
    d  = diff([0 good 0]);  a = find(d == 1);  b = find(d == -1) - 1;
    [~,m] = max(b - a);                              % longest run of valid points
    xs = xg(round((a(m)+b(m))/2));                   % middle of the run
    vs = vSgnC(c)*sqrt(2*potential(xs,0) - C0);
    X0 = [xs; 0; 0; vs];
    fprintf('{%s}: x* = %.5f, v* = %.5f, C = %.10f (target %.10f)\n', nm{c}, xs, vs, ...
            2*potential(xs,0) - vs^2, C0);

    % 3. itinerary check
    [~,~,~,~,ieF] = ode113(@model4, [0  10], X0, optP);
    [~,~,~,~,ieB] = ode113(@model4, [0 -10], X0, optP);
    okIt = ~isempty(ieF) && ~isempty(ieB) && ieF(1)==c && ieB(1)==c;
    fprintf('   itinerary {%s} verified: %d\n', nm{c}, okIt);
    rep.NT(c) = struct('x',xs,'v',vs,'okIt',okIt,'nCu',sum(~isnan(Cu(:,1))),'nCs',sum(~isnan(Cs(:,1))));   % needed later for the report

    % 4. propagation (stops when it exits the window)
    [~, Xf] = ode113(@model4, [0  8], X0, optT);
    [~, Xb] = ode113(@model4, [0 -8], X0, optT);
    iF = find(~inW(Xf),1);  if ~isempty(iF), Xf = Xf(1:iF-1,:); end
    iB = find(~inW(Xb),1);  if ~isempty(iB), Xb = Xb(1:iB-1,:); end
    Xtr = [flipud(Xb); Xf(2:end,:)];

    % 5. plot of the cuts
    allP = [Cu; Cs];  allP = allP(~any(isnan(allP),2),:);
    padx = 0.05*(max(allP(:,1)) - min(allP(:,1)));
    figure(3+c), clf, set(gcf,'Color','w','Position',[100 100 1150 480])
    for k = 1:2                                     % k = 1: x-u, k = 2: x-v
        j = k + 1;                                  % column of Cu/Cs (2 = u, 3 = v)
        subplot(1,2,k), hold on, grid on, box on
        hs = plot(Cs(:,1), Cs(:,j), '-', 'Color', colS{c}, 'LineWidth', 3.5);      % stable (thick, under)
        hu = plot(Cu(:,1), Cu(:,j), '-', 'Color', colU{c}, 'LineWidth', 1.3);      % unstable (thin, over)
        if k == 1
            yline(0, 'k:', 'LineWidth', 1, 'HandleVisibility','off')               % u = 0: symmetry axis
            h0 = plot(xs, 0, 'p', 'MarkerSize', 8, 'MarkerFaceColor','r', 'MarkerEdgeColor','k');
            ylabel('u [-]'), title('x - u cuts')
        else
            h0 = plot(xs, vs, 'p', 'MarkerSize', 8, 'MarkerFaceColor','r', 'MarkerEdgeColor','k');
            ylabel('v [-]'), title('x - v cuts')
        end
        xlabel('x [-]')
        xlim([min(min(allP(:,1)), xs)-padx, max(max(allP(:,1)), xs)+padx])
        legend([hu hs h0], {'W^u','W^s','Initial point'}, 'Location','best')
    end
    sgtitle(['Manifold cuts on \Sigma_2: \{' nm{c} '\}'], 'FontWeight','bold')

    % 6. trajectory plot
    figure(5+c), clf, hold on, box on, grid on, set(gcf,'Color','w')
    [Xg,Yg] = meshgrid(linspace(xw(1),xw(2),800), linspace(yw(1),yw(2),800));
    [~,hFr] = contourf(Xg, Yg, double(2*Uf(Xg,Yg) < C0), [0.5 0.5]);
    hFr.FaceColor = [0.6 0.6 0.6];  hFr.LineColor = 'k';  hFr.LineWidth = 1.5;
    colWs = colU{c};  colWu = colS{c};              % W^s dark, W^u light
    hWs = plot(NaN,NaN,'Color',colWs,'LineWidth',1.5);
    hWu = plot(NaN,NaN,'Color',colWu,'LineWidth',1.5);
    for i = 1:size(TrU,1)-1                         % W^u first (under), W^s on top
        for k = 1:2                                 % both branches (+ and -)
            T = TrU{i,k};  if ~isempty(T) && ~strayC{c}(T), plot(T(:,1), T(:,2), 'Color', colWu, 'LineWidth', 1); end
        end
    end
    for i = 1:size(TrS,1)-1
        for k = 1:2
            T = TrS{i,k};  if ~isempty(T) && ~strayC{c}(T), plot(T(:,1), T(:,2), 'Color', colWs, 'LineWidth', 1); end
        end
    end
    plot(Xo{c}(:,1), Xo{c}(:,2), 'k', 'LineWidth', 2)
    hSig = plot(xSigA{c}, [0 0], 'b-', 'LineWidth', 3);
    text(xSigA{c}(1), 0.03, '\Sigma_2', 'Color','b', 'FontSize',16, 'VerticalAlignment','bottom')
    hTr  = plot(Xtr(:,1), Xtr(:,2), 'r', 'LineWidth', 2);
    xlim(xw), ylim(yw), xlabel('x (nd)'), ylabel('y (nd)')
    set(gca,'FontName','Times New Roman')
    legend([hWs hWu hSig hTr], {sprintf('LL%d W^s',c), sprintf('LL%d W^u',c), '\Sigma_2', nm{c}}, ...
           'Location','northwest')
end



%% OPTIONAL: HOMOCLINIC AND HETEROCLINIC CONNECTIONS (C = 3.1470)
% uses variables from the previous sections (X1, X2, Cross*, Tcross*, Traj*, Eu*, Es*, C0, col, Rimp, xSigC, ...)
NnH   = size(X1,1);                           % nodes along the orbits (last = first)
Z0H   = {X01_full, X02_full};                 % initial state + STM of LL1, LL2
TH    = {T1, T2};                             % periods (tau in [0,1])
XoH   = {X1, X2};
EuH   = {Eu1, Eu2};   EsH = {Es1, Es2};
colUH = {col.L1u, col.L2u};   colSH = {col.L1s, col.L2s};
optO  = options;                              % ode113 options for the orbits
optHs = odeset('RelTol',3e-14,'AbsTol',1e-14,'Events',@(t,X) event_poincare(t,X,0));   % section x = 1-mu
tMan  = 10;                                   % max time of the manifold arcs
TUd   = sqrt(R^3/(GM_Earth+GM_Moon))/86400;   % time unit [days]
UfH   = @(x,y) (x.^2+y.^2)/2 + (1-mu)./sqrt((x+mu).^2+y.^2) + mu./sqrt((x+mu-1).^2+y.^2);

%% 1. HOMOCLINIC CONNECTIONS (W^u and W^s of the same orbit meet on Sigma_2)
% by the symmetry W^s is the mirror of W^u, so the cuts meet where the W^u cut crosses u = 0
% (symmetric connection). Found with a scan + fzero on the phase
tHomo = 5;   rMinH = 0.01;   scanH = 2;       % max time, min distance from the Moon, scan stride (nodes)
hom = struct('c',{},'x',{},'v',{},'tc',{},'tau',{},'Arc',{});
warning('off','MATLAB:ode113:IntegrationTolNotMet')
for c = 1:2
    optH = odeset('RelTol',1e-12,'AbsTol',1e-12,'Events',@(t,X) event_y0_moon(t,X,Rimp(c)));
    ii   = 1:scanH:NnH-1;
    for sg = [1 -1]
        uu = nan(1,numel(ii));   xx = nan(1,numel(ii));
        for q = 1:numel(ii)
            p  = XoH{c}(ii(q),1:4)';   STM = reshape(XoH{c}(ii(q),5:20),4,4);
            Xc = man_cross_y0(p, STM, EuH{c}, sg, xSigC{c}, epsMan, tHomo, tminY, optH);
            if abs(Xc(1)-(1-mu)) > rMinH, uu(q) = Xc(3);  xx(q) = Xc(1); end
        end
        % sign change of u between two consecutive nodes
        for q = find(uu(1:end-1).*uu(2:end) < 0 & abs(diff(uu)) < 0.5 & abs(diff(xx)) < 0.05)
            fu  = @(tau) crossing_u(tau, Z0H{c}, TH{c}, EuH{c}, sg, xSigC{c}, epsMan, tHomo, tminY, optH, optO);
            try
                tau = fzero(fu, [ii(q)-1, ii(q+1)-1]/(NnH-1));
            catch
                continue                           % no valid bracket (arc too close to the Moon): skip
            end
            [p, STM] = orbit_phase(Z0H{c}, TH{c}, tau, optO);
            [Xc, tc, Arc] = man_cross_y0(p, STM, EuH{c}, sg, xSigC{c}, epsMan, tHomo, tminY, optH);
            if abs(Xc(3)) < 1e-9 && abs(Xc(1)-(1-mu)) > rMinH
                hom(end+1) = struct('c',c,'x',Xc(1),'v',Xc(4),'tc',tc,'tau',tau,'Arc',Arc); %#ok<SAGROW>
            end
        end
    end
end
warning('on','MATLAB:ode113:IntegrationTolNotMet')

fprintf('\nHomoclinic connections (symmetric, u = 0 on Sigma_2):\n');
for q = 1:numel(hom)
    X0h = [hom(q).x; 0; 0; hom(q).v];
    [~, Xb] = ode113(@model4, [0 -hom(q).tc], X0h, optO);        % back to the orbit along the arc
    fprintf(['  LL%d: x* = %.6f, v* = %.6f, tau = %.6f | time orbit -> Sigma_2 = %.4f (%.2f days) | ' ...
             'C = %.8f (target %.8f) | closure = %.1e\n'], ...
            hom(q).c, hom(q).x, hom(q).v, hom(q).tau, abs(hom(q).tc), abs(hom(q).tc)*TUd, ...
            2*potential(X0h(1),0) - X0h(4)^2, C0, norm(Xb(end,1:2) - hom(q).Arc(1,1:2)));
end

%% 2. HETEROCLINIC CONNECTIONS (W^u of one orbit meets W^s of the other on Sigma)
% on Sigma the state is fixed by (y,u), v comes from C: the intersections of the cuts in the y-u plane are candidates,
% the ones with the same v are real connections and are refined with Newton on the two phases
yLimH = 0.15;  vLimH = 2;  tCutH = 5;  vTolH = 0.05;     % window of the cuts and tolerance on v
CrossH = {Cross1, Cross2};   TcrH = {Tcross1, Tcross2};
pairs  = [2 1; 1 2];                           % [orbit of W^u, orbit of W^s]: LL2 -> LL1 and LL1 -> LL2
sgB    = [1 -1 1 -1];                          % branches 1..4: p + eps*E, p - eps*E (unstable 1,2; stable 3,4)
het    = struct('r',{},'a',{},'b',{},'X',{},'tau',{},'tcu',{},'tcs',{},'Au',{},'As',{},'dX',{});
cutsH  = cell(2,4);
for r = 1:2
    a = pairs(r,1);  b = pairs(r,2);
    P = cell(1,4);
    for bb = 1:4
        orb = a*(bb <= 2) + b*(bb > 2);
        P{bb} = filterWindow(squeeze(CrossH{orb}(:,:,bb)), TcrH{orb}(:,bb), yLimH, vLimH, tCutH);   % rows [x y u v]
    end
    cutsH(r,:) = P;
    for bu = 1:2
        for bs = 3:4
            [fa, fb] = polyline_intersections(P{bu}(:,[2 3]), P{bs}(:,[2 3]));      % y-u plane
            for q = 1:numel(fa)
                vu = interp_node(P{bu}(:,4), fa(q));   vs = interp_node(P{bs}(:,4), fb(q));
                if abs(vu - vs) > vTolH, continue, end        % same (y,u) but different v: not a connection
                w0 = ([fa(q) fb(q)] - 1)/(NnH-1);
                [w, Xu, Xs, Au, As, tcu, tcs, res, ok] = refine_hetero(w0, Z0H{a}, TH{a}, EuH{a}, sgB(bu), ...
                        Z0H{b}, TH{b}, EsH{b}, sgB(bs), epsMan, tMan, optHs, optO);
                if ~ok || abs(Xu(4) - Xs(4)) > 1e-4
                    fprintf('  (LL%d -> LL%d, branches %d/%d: candidate rejected, res = %.1e, |dv| = %.1e)\n', ...
                            a, b, bu, bs, res, abs(Xu(4) - Xs(4)));
                    continue
                end
                het(end+1) = struct('r',r,'a',a,'b',b,'X',Xu,'tau',w,'tcu',tcu,'tcs',tcs,'Au',Au,'As',As, ...
                                    'dX',norm(Xu - Xs)); %#ok<SAGROW>
            end
        end
    end
end

fprintf('\nHeteroclinic connections (Sigma: x = 1-mu):\n');
for q = 1:numel(het)
    fprintf(['  LL%d -> LL%d: y = %.6f, u = %.6f, v = %.6f | tau_u = %.5f, tau_s = %.5f | ' ...
             'time %.3f + %.3f = %.3f (%.1f days) | C = %.8f | |dX| = %.1e\n'], ...
            het(q).a, het(q).b, het(q).X(2), het(q).X(3), het(q).X(4), het(q).tau(1), het(q).tau(2), ...
            abs(het(q).tcu), abs(het(q).tcs), abs(het(q).tcu)+abs(het(q).tcs), ...
            (abs(het(q).tcu)+abs(het(q).tcs))*TUd, ...
            2*potential(het(q).X(1),het(q).X(2)) - (het(q).X(3)^2 + het(q).X(4)^2), het(q).dX);
end

%% 3. PLOTS
colHet = {[0.00 0.60 0.30], [0.85 0.33 0.10]};            % LL2 -> LL1 (green), LL1 -> LL2 (orange)

% (a) cuts on Sigma with the connections
figure(10), clf, set(gcf,'Color','w','Position',[100 100 1150 800])
for r = 1:2
    a = pairs(r,1);  b = pairs(r,2);
    for k = 1:2                                    % k = 1: y-v, k = 2: y-u
        j = 5 - k;                                 % column of [x y u v]: 4 = v, 3 = u
        subplot(2,2,2*(r-1)+k), hold on, grid on, box on
        for bu = 1:2
            hU = plot(cutsH{r,bu}(:,2), cutsH{r,bu}(:,j), '.-', 'Color', colUH{a}, 'MarkerSize', 6, 'LineWidth', 1);
        end
        for bs = 3:4
            hS = plot(cutsH{r,bs}(:,2), cutsH{r,bs}(:,j), '.-', 'Color', colSH{b}, 'MarkerSize', 6, 'LineWidth', 1);
        end
        hs = [hU hS];  lg = {sprintf('LL%d W^u',a), sprintf('LL%d W^s',b)};
        for q = find([het.r] == r)
            hH = plot(het(q).X(2), het(q).X(j), 'p', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k');
        end
        if any([het.r] == r), hs(end+1) = hH;  lg{end+1} = 'Heteroclinic connections'; end %#ok<SAGROW>
        xlabel('y [-]'),  if k == 1, ylabel('v [-]'), title('y - v cuts'), else, ylabel('u [-]'), title('y - u cuts'), end
        legend(hs, lg, 'Location', 'best')
    end
end
sgtitle('Heteroclinic connections on \Sigma: x = 1-\mu')

% (b) heteroclinic trajectories
xwH = [0.6 1.5];  ywH = [-0.3 0.3];
figure(11), clf, hold on, box on, grid on, set(gcf,'Color','w')
[XgH,YgH] = meshgrid(linspace(xwH(1),xwH(2),800), linspace(ywH(1),ywH(2),800));
[~,hFr] = contourf(XgH, YgH, double(2*UfH(XgH,YgH) < C0), [0.5 0.5]);
hFr.FaceColor = [0.6 0.6 0.6];  hFr.LineColor = 'k';  hFr.LineWidth = 1.5;
hL1u = plot(NaN,NaN,'Color',col.L1u,'LineWidth',2);   hL1s = plot(NaN,NaN,'Color',col.L1s,'LineWidth',2);
hL2u = plot(NaN,NaN,'Color',col.L2u,'LineWidth',2);   hL2s = plot(NaN,NaN,'Color',col.L2s,'LineWidth',2);
TrAllH = {Traj1, Traj2};   colMH = {col.L1u, col.L1s; col.L2u, col.L2s};
for orb = 1:2                                      % manifolds in the background (thin)
    for i = 1:3:size(TrAllH{orb},1)-1
        for bb = 1:4
            Tm = TrAllH{orb}{i,bb};
            if isempty(Tm), continue, end
            Tm(Tm(:,1) < xwH(1) | Tm(:,1) > xwH(2) | abs(Tm(:,2)) > ywH(2), :) = NaN;
            plot(Tm(:,1), Tm(:,2), 'Color', 0.5*colMH{orb,1+(bb>2)} + 0.5, 'LineWidth', 0.5)
        end
    end
end
plot(X1(:,1), X1(:,2), 'k', 'LineWidth', 2)
plot(X2(:,1), X2(:,2), 'k', 'LineWidth', 2)
hHet = gobjects(1,2);   lgHet = cell(1,2);
for q = 1:numel(het)                               % W^u arc (forward) + W^s arc (reversed): orbit -> orbit
    Pth = [het(q).Au(:,1:2); flipud(het(q).As(:,1:2))];
    hHet(het(q).r) = plot(Pth(:,1), Pth(:,2), 'Color', colHet{het(q).r}, 'LineWidth', 2.5);
    lgHet{het(q).r} = sprintf('LL%d \\rightarrow LL%d', het(q).a, het(q).b);
    plot(het(q).X(1), het(q).X(2), 'p', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k')
end
yyH = linspace(ywH(1), ywH(2), 4001);   okH = 2*UfH(1-mu, yyH) >= C0;
hSigH = plot([1-mu 1-mu], [min(yyH(okH)) max(yyH(okH))], 'r-', 'LineWidth', 4);
plot(1-mu, 0, 'ko', 'MarkerFaceColor', [.5 .5 .5], 'MarkerSize', 8)
hLpH = plot([xL1 xL2], [0 0], 'kx', 'MarkerSize', 9, 'LineWidth', 2);
xlabel('x [-]'), ylabel('y [-]'), xlim(xwH), ylim(ywH)
okLg = isgraphics(hHet);
legend([hL1s hL1u hL2s hL2u hHet(okLg) hSigH hLpH], ...
       [{'LL1 W^s','LL1 W^u','LL2 W^s','LL2 W^u'}, lgHet(okLg), {'\Sigma','L_1, L_2'}], 'Location', 'northwest')
title('Heteroclinic connections between LL1 and LL2')

% (c) homoclinic trajectories, arcs stopped at Sigma_2 like in the non-transit plots
xwO = [0.7 1.3];  ywO = [-0.2 0.2];
figure(12), clf, set(gcf,'Color','w','Position',[100 100 1150 480])
warning('off','MATLAB:ode113:IntegrationTolNotMet')
for c = 1:2
    [TrUh, TrSh] = manifold_arcs(XoH{c}(1:nStride:end,:), EuH{c}, EsH{c}, xSigA{c}, isOutC{c}, outW, ...
                                 epsMan, tArc, tminY, optA);
    subplot(1,2,c), hold on, box on, grid on
    [XgO,YgO] = meshgrid(linspace(xwO(1),xwO(2),800), linspace(ywO(1),ywO(2),800));
    [~,hFr] = contourf(XgO, YgO, double(2*UfH(XgO,YgO) < C0), [0.5 0.5]);
    hFr.FaceColor = [0.6 0.6 0.6];  hFr.LineColor = 'k';  hFr.LineWidth = 1.5;
    colWs = colUH{c};  colWu = colSH{c};            % W^s dark, W^u light, as in the other plots
    hWs = plot(NaN,NaN,'Color',colWs,'LineWidth',1.5);
    hWu = plot(NaN,NaN,'Color',colWu,'LineWidth',1.5);
    for i = 1:size(TrUh,1)-1                        % W^u first, W^s on top
        for k = 1:2
            Tm = TrUh{i,k};
            if ~isempty(Tm), Tm(Tm(:,1) < xwO(1) | Tm(:,1) > xwO(2) | abs(Tm(:,2)) > ywO(2), :) = NaN;
                plot(Tm(:,1), Tm(:,2), 'Color', colWu, 'LineWidth', 0.5); end
        end
    end
    for i = 1:size(TrSh,1)-1
        for k = 1:2
            Tm = TrSh{i,k};
            if ~isempty(Tm), Tm(Tm(:,1) < xwO(1) | Tm(:,1) > xwO(2) | abs(Tm(:,2)) > ywO(2), :) = NaN;
                plot(Tm(:,1), Tm(:,2), 'Color', colWs, 'LineWidth', 0.5); end
        end
    end
    plot(XoH{c}(:,1), XoH{c}(:,2), 'k', 'LineWidth', 2)
    hSg = plot(xSigA{c}, [0 0], 'b-', 'LineWidth', 3);
    hs  = [hWs hWu hSg];   lg = {sprintf('LL%d W^s',c), sprintf('LL%d W^u',c), '\Sigma_2'};
    for q = find([hom.c] == c)
        Lp  = [hom(q).Arc(:,1:2); flipud([hom(q).Arc(:,1), -hom(q).Arc(:,2)])];   % W^u arc + its mirror (W^s arc)
        hLp = plot(Lp(:,1), Lp(:,2), 'r', 'LineWidth', 2.5);
        h0  = plot(hom(q).x, 0, 'p', 'MarkerSize', 10, 'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'k');
        hs  = [hs hLp h0];   lg = [lg, {sprintf('LL%d homoclinic', c), 'Initial point'}]; %#ok<AGROW>
    end
    xlabel('x [-]'), ylabel('y [-]'), xlim(xwO), ylim(ywO)
    legend(hs, lg, 'Location', 'northwest')
    title(sprintf('Homoclinic connection of LL%d', c))
end
warning('on','MATLAB:ode113:IntegrationTolNotMet')


%% REPORT: NUMERICAL RESULTS AND FIGURES
% only prints numbers (also saved in report_numbers.txt) and saves the figures as PDF,
% nothing above is changed
diary off
if exist('report_numbers.txt','file'), delete('report_numbers.txt'); end
diary('report_numbers.txt')

TUs    = sqrt(R^3/(GM_Earth+GM_Moon));      % time unit [s]
TUdR   = TUs/86400;                         % time unit [days]
VUk    = R/TUs;                             % velocity unit [km/s]
RMoonK = 1737.4;                            % lunar radius [km]
bn     = {'W^u (+)','W^u (-)','W^s (+)','W^s (-)'};

%% R1. MODEL, UNITS, LIBRATION POINTS
fprintf('\n================ R1. MODEL, UNITS AND LIBRATION POINTS ================\n');
fprintf('mu = GM_Moon/(GM_Earth+GM_Moon) = %.15e\n', mu);
fprintf('GM_Earth = %.8e km^3/s^2 | GM_Moon = %.6e km^3/s^2 | R = %.0f km\n', GM_Earth, GM_Moon, R);
fprintf('Units: length = %.0f km | time = %.6f s = %.6f days | velocity = %.6f km/s\n', R, TUs, TUdR, VUk);
fprintf('Earth at x = %.9f | Moon at x = %.9f\n', -mu, 1-mu);
fprintf('L1: x = %.12f (%.1f km from the Moon, Earth side) | C(L1) = %.8f\n', xL1, (1-mu-xL1)*R, 2*potential(xL1,0));
fprintf('L2: x = %.12f (%.1f km from the Moon, far side)   | C(L2) = %.8f\n', xL2, (xL2-(1-mu))*R, 2*potential(xL2,0));
fprintf('Manifold displacement: eps = %.0f km = %.6e nd | ode113: RelTol = %.0e, AbsTol = %.0e\n', ...
        eps, epsMan, options.RelTol, options.AbsTol);
fprintf('Jacobi constant: C = 2U - (u^2+v^2) | target C0 = %.10f\n', C0);

%% R2. LYAPUNOV ORBITS OF THE PAIR
fprintf('\n================ R2. LYAPUNOV ORBITS (SAME JACOBI CONSTANT) ================\n');
Orb = {X1, X2};   xo = [x01 x02];   vo = [v01 v02];   To = [T1 T2];   xLo = [xL1 xL2];
Cor = zeros(1,2);
for c = 1:2
    Xc = Orb{c};
    Cc = zeros(size(Xc,1),1);
    for i = 1:size(Xc,1)
        Cc(i) = 2*potential(Xc(i,1),Xc(i,2)) - (Xc(i,3)^2 + Xc(i,4)^2);
    end
    Cor(c) = jacobi_const(xo(c), vo(c));
    fprintf('LL%d: x0 = %.10f, v0 = %.10f, T = %.9f nd = %.4f days\n', c, xo(c), vo(c), To(c), To(c)*TUdR);
    fprintf('     C = %.10f | max|C-C0| along the orbit = %.2e | closure ||x(T)-x(0)|| = %.2e\n', ...
            Cor(c), max(abs(Cc - Cc(1))), norm(Xc(end,1:4) - Xc(1,1:4)));
    fprintf('     x in [%.6f, %.6f] | |y|max = %.6f | semi-axes: Ax = %.0f km, Ay = %.0f km | |x0-xL| = %.6f (%.0f km)\n', ...
            min(Xc(:,1)), max(Xc(:,1)), max(abs(Xc(:,2))), ...
            (max(Xc(:,1))-min(Xc(:,1)))/2*R, max(abs(Xc(:,2)))*R, abs(xo(c)-xLo(c)), abs(xo(c)-xLo(c))*R);
end
fprintf('Pair: |C(LL1)-C(LL2)| = %.2e | both inside [3.1370, 3.1493]: %d\n', abs(Cor(1)-Cor(2)), ...
        all(Cor >= 3.1370 & Cor <= 3.1493));

%% R3. MONODROMY AND STABILITY
fprintf('\n================ R3. MONODROMY MATRICES AND STABILITY ================\n');
Mo = {M1, M2};   Lo = {lambda1, lambda2};   Euo = {Eu1, Eu2};   Eso = {Es1, Es2};
for c = 1:2
    [~, io] = sort(abs(Lo{c}), 'descend');
    lam = Lo{c}(io);
    fprintf('LL%d: eigenvalues of M (sorted by modulus):\n', c);
    for k = 1:4
        fprintf('     lambda_%d = %+.10e %+.3e i | |lambda| = %.10e\n', k, real(lam(k)), imag(lam(k)), abs(lam(k)));
    end
    lu = abs(Lo{c}(1));   ls = abs(Lo{c}(2));
    fprintf('     used for the manifolds: lambda_u = %.8e (Eu), lambda_s = %.8e (Es) | order OK (|lu|>1, |ls|<1): %d\n', ...
            lu, ls, lu > 1 && ls < 1);
    fprintf('     lambda_u*lambda_s = %.12f | det(M) = %.12f | trace(M) = %.8f | |lambda_c-1| = %.2e, %.2e\n', ...
            lu*ls, det(Mo{c}), trace(Mo{c}), abs(lam(2)-1), abs(lam(3)-1));
    fprintf('     e-folding time of the unstable direction: T/ln(lambda_u) = %.3f nd = %.2f days\n', ...
            To(c)/log(lu), To(c)/log(lu)*TUdR);
    Eu_ = real(Euo{c}(1:2))/norm(real(Euo{c}(1:2)));   Es_ = real(Eso{c}(1:2))/norm(real(Eso{c}(1:2)));
    fprintf('     directions at the initial point (position part, unit norm): Eu = [%+.6f, %+.6f], Es = [%+.6f, %+.6f]\n', ...
            Eu_(1), Eu_(2), Es_(1), Es_(2));
end

%% R4. MANIFOLDS REACHING x = 1-mu
fprintf('\n================ R4. MANIFOLD BRANCHES ON Sigma (x = 1-mu) ================\n');
Tco = {Tcross1, Tcross2};
for c = 1:2
    fprintf('LL%d: %d orbit nodes used, max propagation time %g nd = %.1f days\n', c, size(Tco{c},1)-1, tmax, tmax*TUdR);
    for b = 1:4
        v = Tco{c}(:,b);   nok = sum(~isnan(v));
        if nok > 0
            fprintf('     %-8s: %3d branches reach Sigma | |t| in [%.3f, %.3f] nd = [%.2f, %.2f] days\n', ...
                    bn{b}, nok, min(abs(v)), max(abs(v)), min(abs(v))*TUdR, max(abs(v))*TUdR);
        else
            fprintf('     %-8s:   0 branches reach Sigma\n', bn{b});
        end
    end
end

%% R5. ITINERARIES
fprintf('\n================ R5. ITINERARIES (initial point in the Moon realm) ================\n');
fprintf('Transit cuts on Sigma: window |y|<=%.2f, |u|,|v|<=%.1f, |t|<=%.1f nd | y>0 filter: %d | u<0 filter: %d\n', ...
        yLim, vLim, tCut, useY, useU);
fprintf('     points kept: LL2 W^u = %d, LL1 W^s = %d | shared region area (y-v plane) = %.3e | distance of the chosen point from its boundary = %.4f\n', ...
        size(P_U2,1), size(P_S1,1), sum(inBoth)*((0.098-0.03)/299)*(1.2/599), dmin(jbest));
fprintf('Non-transit cuts on Sigma_2: |u|,|v|<=%.1f, |t|<=%.1f nd, first crossing only (%d), jump tolerance %.2f\n', ...
        vLimY, tCutY, nCross, tolJump);
for c = 1:2
    fprintf('     LL%d: Sigma_2 x in [%.5f, %.5f] | points kept: W^u = %d, W^s = %d\n', c, ...
            xSigC{c}(1), xSigC{c}(2), rep.NT(c).nCu, rep.NT(c).nCs);
end

itN   = {'{X,[M],E}', '{E,[M],X}', '{E,[M],E}', '{X,[M],X}'};
itSec = {'Sigma (x = 1-mu)', 'Sigma (x = 1-mu)', 'Sigma_2 (y = 0)', 'Sigma_2 (y = 0)'};
itX0  = {[1-mu; ystar; ustar; vstar], [1-mu; -ystar; -ustar; vstar], ...
         [rep.NT(1).x; 0; 0; rep.NT(1).v], [rep.NT(2).x; 0; 0; rep.NT(2).v]};
itF   = [1 2 1 2];                    % expected neck in the future (1 = L1, towards Earth; 2 = L2, exterior)
itB   = [2 1 1 2];                    % expected neck in the past
evL   = {'L1 neck', 'L2 neck', 'Moon impact'};
optR  = odeset('RelTol',3e-14,'AbsTol',1e-14,'Events',@(t,X) event_necks_moon(t,X,xL1,xL2,RMoonK/R));
itOK  = false(1,4);   itT = zeros(1,4);
for k = 1:4
    X0k = itX0{k};
    [tfw, Xfw, ~, ~, ief] = ode113(@model4, [0  20], X0k, optR);
    [tbw, Xbw, ~, ~, ieb] = ode113(@model4, [0 -20], X0k, optR);
    itOK(k) = ~isempty(ief) && ~isempty(ieb) && ief(1) == itF(k) && ieb(1) == itB(k);
    fut = 'none';   if ~isempty(ief), fut = evL{ief(1)}; end
    pst = 'none';   if ~isempty(ieb), pst = evL{ieb(1)}; end
    rr  = [hypot(Xfw(:,1)+mu-1, Xfw(:,2)); hypot(Xbw(:,1)+mu-1, Xbw(:,2))];
    Ck  = 2*potential(X0k(1),X0k(2)) - (X0k(3)^2 + X0k(4)^2);
    itT(k) = (abs(tfw(end)) + abs(tbw(end)))*TUdR;
    fprintf('\n%s | initial point on %s\n', itN{k}, itSec{k});
    fprintf('     X0 = [x %.9f, y %+.9f, u %+.9f, v %+.9f] (nd)\n', X0k);
    fprintf('     distance from the Moon = %.0f km | u = %+.4f km/s, v = %+.4f km/s, speed = %.4f km/s (rotating frame)\n', ...
            hypot(X0k(1)-(1-mu), X0k(2))*R, X0k(3)*VUk, X0k(4)*VUk, hypot(X0k(3),X0k(4))*VUk);
    fprintf('     C = %.10f (target %.10f, diff %.1e)\n', Ck, C0, Ck-C0);
    fprintf('     future: %s at t = %.4f nd (%.2f days) | past: %s at t = %.4f nd (%.2f days) | total %.2f days\n', ...
            fut, abs(tfw(end)), abs(tfw(end))*TUdR, pst, abs(tbw(end)), abs(tbw(end))*TUdR, itT(k));
    fprintf('     minimum altitude over the Moon surface = %.0f km | itinerary verified: %d\n', min(rr)*R - RMoonK, itOK(k));
end
fprintf('\nSummary of the itineraries:\n');
for k = 1:4
    fprintf('     %-12s verified = %d | total time between the two necks = %.2f days\n', itN{k}, itOK(k), itT(k));
end

%% R6. HOMOCLINIC AND HETEROCLINIC
fprintf('\n================ R6. HOMOCLINIC AND HETEROCLINIC CONNECTIONS ================\n');
fprintf('Homoclinic (symmetric, u = 0 on Sigma_2): %d found\n', numel(hom));
for q = 1:numel(hom)
    Xh = [hom(q).x; 0; 0; hom(q).v];
    fprintf('     LL%d: x* = %.6f (%.0f km from the Moon), v* = %+.6f (%+.4f km/s) | orbit phase tau = %.6f\n', ...
            hom(q).c, hom(q).x, abs(hom(q).x-(1-mu))*R, hom(q).v, hom(q).v*VUk, hom(q).tau);
    fprintf('          time orbit -> Sigma_2 = %.4f nd = %.2f days | whole loop (orbit -> orbit) = %.2f days | C = %.10f\n', ...
            abs(hom(q).tc), abs(hom(q).tc)*TUdR, 2*abs(hom(q).tc)*TUdR, 2*potential(Xh(1),0) - Xh(4)^2);
end
fprintf('Heteroclinic on Sigma (x = 1-mu): %d found (LL2->LL1: %d, LL1->LL2: %d)\n', numel(het), ...
        sum([het.a] == 2), sum([het.a] == 1));
for q = 1:numel(het)
    Xs_ = het(q).As(end,1:4)';
    fprintf('     LL%d -> LL%d: y = %+.6f (%+.0f km), u = %+.6f, v = %+.6f (nd) | phases tau_u = %.6f, tau_s = %.6f\n', ...
            het(q).a, het(q).b, het(q).X(2), het(q).X(2)*R, het(q).X(3), het(q).X(4), het(q).tau(1), het(q).tau(2));
    fprintf('          t(W^u) = %.3f nd (%.2f d), t(W^s) = %.3f nd (%.2f d), total = %.2f days | C = %.10f\n', ...
            abs(het(q).tcu), abs(het(q).tcu)*TUdR, abs(het(q).tcs), abs(het(q).tcs)*TUdR, ...
            (abs(het(q).tcu)+abs(het(q).tcs))*TUdR, ...
            2*potential(het(q).X(1),het(q).X(2)) - (het(q).X(3)^2 + het(q).X(4)^2));
    fprintf('          mismatch between the two manifolds on Sigma: %.2e m in position, %.2e m/s in velocity\n', ...
            norm(het(q).X(1:2)-Xs_(1:2))*R*1e3, norm(het(q).X(3:4)-Xs_(3:4))*VUk*1e3);
end

%% R7. FIGURES (PDF)
fprintf('\n================ R7. FIGURES ================\n');
figDir  = 'figs_report';
if ~exist(figDir,'dir'), mkdir(figDir); end
figList = {1,  'manifolds_LL1_LL2';      % all manifolds of LL1 and LL2
           2,  'cuts_transit';           % cuts on Sigma with the chosen initial point
           3,  'transit_trajectories';   % {X,[M],E} and {E,[M],X}
           4,  'cuts_E_M_E';             % cuts on Sigma_2, LL1
           5,  'cuts_X_M_X';             % cuts on Sigma_2, LL2
           6,  'traj_E_M_E';
           7,  'traj_X_M_X';
           10, 'het_cuts';
           11, 'het_trajectories';
           12, 'homoclinic'};
for q = 1:size(figList,1)
    hF = findobj(0,'Type','figure','Number',figList{q,1});
    if isempty(hF)
        fprintf('     figure %d not found: skipped\n', figList{q,1});
        continue
    end
    fn = fullfile(figDir, ['fig_' figList{q,2} '.pdf']);
    try
        exportgraphics(hF, fn, 'ContentType', 'vector');
        fprintf('     saved %s\n', fn);
    catch ME
        fprintf('     figure %d NOT saved: %s\n', figList{q,1}, ME.message);
    end
end
diary off
fprintf('\nAll the numbers above are also in report_numbers.txt\n');


%% LOCAL FUNCTIONS

% Jacobi integral function and derivatives
function [U, Ux, Uy, Uxx, Uyy, Uxy] = potential(x, y)
    global mu

    % Distances from the two primary bodies
    r1 = sqrt((x+mu)^2 + y^2);
    r2 = sqrt((x+mu-1)^2+y^2);

    % Potential 
    U = (x^2+y^2)/2 + (1-mu)/r1 + mu/r2;

    % First derivatives
    Ux = x - (1-mu)*(x+mu)/r1^3 - mu*(x+mu-1)/r2^3;
    Uy = y - (1-mu)*y/r1^3 - mu*y/r2^3;

    % Second derivatives 
    Uxx = 1 - (1 - mu)/r1^3 - mu/r2^3 ...
      + 3*(1 - mu)*(x + mu)^2/r1^5 + 3*mu*(x - 1 + mu)^2/r2^5;
    Uyy = 1 - (1 - mu)/r1^3 - mu/r2^3 ...
      + 3*(1 - mu)*y^2/r1^5 + 3*mu*y^2/r2^5;
    Uxy = 3*(1 - mu)*(x + mu)*y/r1^5 + 3*mu*(x - 1 + mu)*y/r2^5;

end

% Jacobian matrix A
function A = jacobian(x,y)
    global mu

    % Distances from the two primary bodies
    r1 = sqrt((x+mu)^2 + y^2);
    r2 = sqrt((x+mu-1)^2+y^2);

    % Partial derivatives of the potential
    Uxx = 1 - (1 - mu)/r1^3 - mu/r2^3 ...
      + 3*(1 - mu)*(x + mu)^2/r1^5 + 3*mu*(x - 1 + mu)^2/r2^5;
    Uyy = 1 - (1 - mu)/r1^3 - mu/r2^3 ...
      + 3*(1 - mu)*y^2/r1^5 + 3*mu*y^2/r2^5;
    Uxy = 3*(1 - mu)*(x + mu)*y/r1^5 + 3*mu*(x - 1 + mu)*y/r2^5;

    % Initialize the A matrix
    A = zeros(4,4);

    % First row
    A(1,3) = 1;

    % Second row
    A(2,4) = 1;

    % Third row
    A(3,1) = Uxx;
    A(3,2) = Uxy;
    A(3,4) = 2;

    % Fourth row
    A(4,1) = Uxy;
    A(4,2) = Uyy;
    A(4,3) = -2;

end

% State and transition matrix 
function dX = Model_and_transition(~,X,T)
    global mu
    
    % Initialization (4 state elements + 16 STM elements)
    dX = zeros(20,1);

    % Extract state for readability
    x = X(1);
    y = X(2);
    u = X(3);
    v = X(4);

    % Distances from the two primary bodies
    r1 = sqrt((x+mu)^2 + y^2);
    r2 = sqrt((x+mu-1)^2+y^2);

    % First derivatives of the potential U
    Ux = x - (1-mu)*(x+mu)/r1^3 - mu*(x+mu-1)/r2^3;
    Uy = y - (1-mu)*y/r1^3 - mu*y/r2^3;

    % State integration
    dX(1) = T*u;
    dX(2) = T*v;
    dX(3) = (2*v + Ux)*T;
    dX(4) = (-2*u + Uy)*T;

    % STM integration
    % STM is 4x4 -> 16 elements -> indices from 5 to 20
    phi = X(5:20);
    PHI = reshape(phi, 4,4);

    A = jacobian(x,y);
    dphi =T*A*PHI;
    

    dX(5:20) = reshape(dphi, 16, 1);

end

% Event function to stop the integration at the Poincaré section
function [value, isterminal, direction] = event_poincare(~, X, dir)
    global mu
    value      = X(1) - (1 - mu);   
    isterminal = 1;                 
    direction  = dir;               
end

% dynamics without the STM
function dX = model4(~, X)
    global mu

    x = X(1);
    y = X(2);
    u = X(3);
    v = X(4);
    
    % Distances from the primary bodies
    r1 = sqrt((x+mu)^2 + y^2);
    r2 = sqrt((x+mu-1)^2 + y^2);
    
    % Potential terms
    Ux = x - (1-mu)*(x+mu)/r1^3 - mu*(x+mu-1)/r2^3;
    Uy = y - (1-mu)*y/r1^3 - mu*y/r2^3;

    dX = [u;
          v;
          2*v + Ux;
          -2*u + Uy];
end

function P = filterWindow(P, Tc, yLim, vLim, tCut)
    keep = ~any(isnan(P),2) ...
         & abs(P(:,2)) <= yLim ...
         & abs(P(:,3)) <= vLim ...
         & abs(P(:,4)) <= vLim ...
         & abs(Tc)     <= tCut;
    P(~keep,:) = NaN;      % NaN instead of deleting, so the lines break there
end


function C = jacobi_const(x0,v0)
    U = potential(x0,0);
    C = 2*U - v0^2;
end


function [value, isterminal, direction] = event_y0(~, X)
    value = X(2);  isterminal = 0;  direction = 0;     % records ALL crossings of y = 0
end

function [value, isterminal, direction] = event_necks(~, X, xa, xb)
    value = [X(1)-xa; X(1)-xb];  isterminal = [1; 1];  direction = [0; 0];
end

function [Cu, Cs, TrU, TrS] = cuts_y0(Xorb, Eu0, Es0, xwin, xSig, isOut, outW, nCross, epsMan, tmaxY, tminY, optY, vLim, tolJump)
    N = size(Xorb,1);
    CuA = nan(N,3,2,nCross);  CsA = nan(N,3,2,nCross);   % [node, (x u v), branch, crossing order]
    TrU = cell(N,2);  TrS = cell(N,2);
    for i = 1:N-1
        p   = Xorb(i,1:4)';
        STM = reshape(Xorb(i,5:20),4,4);
        Eu = STM*Eu0;  Eu = Eu/norm(Eu(1:2));
        Es = STM*Es0;  Es = Es/norm(Es(1:2));
        for k = 1:2
            sg = 3 - 2*k;                                % +1, -1
            [~,Xt,te,Xe] = ode113(@model4, [0  tmaxY], p + sg*epsMan*Eu, optY);   % unstable
            [idx, TrU{i,k}] = valid_crossings(Xt, te, Xe, xwin, xSig, isOut, outW, tminY, nCross);
            for n = 1:numel(idx), CuA(i,:,k,n) = Xe(idx(n),[1 3 4]); end
            [~,Xt,te,Xe] = ode113(@model4, [0 -tmaxY], p + sg*epsMan*Es, optY);   % stable
            [idx, TrS{i,k}] = valid_crossings(Xt, te, Xe, xwin, xSig, isOut, outW, tminY, nCross);
            for n = 1:numel(idx), CsA(i,:,k,n) = Xe(idx(n),[1 3 4]); end
        end
    end
    CuA(N,:,:,:) = CuA(1,:,:,:);  CsA(N,:,:,:) = CsA(1,:,:,:);   % node N = node 1
    Cu = stack_cuts(CuA, vLim, tolJump);
    Cs = stack_cuts(CsA, vLim, tolJump);
end

function [idx, Tr] = valid_crossings(Xt, te, Xe, xwin, xSig, isOut, outW, tminY, nCross)
    idx = [];  Tr = [];
    if isempty(te), return, end
    idx   = find(abs(te) > tminY & Xe(:,1) >= xwin(1) & Xe(:,1) <= xwin(2), nCross);
    onSig = any(abs(te) > tminY & Xe(:,1) >= xSig(1) & Xe(:,1) <= xSig(2));
    if ~onSig, return, end
    ie = find(outW(Xt), 1);                      % first exit from the plot window
    if ~isempty(ie) && ie > 1 && isOut(Xt(ie,1))
        Tr = Xt(1:ie-1, 1:2);
    end
end

function out = stack_cuts(CA, vLim, tolJump)
    out = zeros(0,3);
    for k = 1:size(CA,3)
        for n = 1:size(CA,4)
            cv = cut_clean(reshape(CA(:,:,k,n), size(CA,1), 3), vLim, tolJump);
            if isempty(cv), continue, end
            if ~isempty(out), out(end+1,:) = nan(1,3); end %#ok<AGROW>
            out = [out; cv]; %#ok<AGROW>
        end
    end
end

function [xs, vs] = pick_symmetric_point(target, xr, C0, optN)
    % points (x, y=0, u=0, v>0): by symmetry the past is the mirror of the future.
    % keep those whose first neck is L1 (target 1, E) or L2 (target 2, X)
    xg = linspace(xr(1), xr(2), 120);
    good = false(size(xg));
    for j = 1:numel(xg)
        k = 2*potential(xg(j),0) - C0;
        if k <= 0, continue, end
        [~,~,~,~,ie] = ode113(@model4, [0 10], [xg(j);0;0;sqrt(k)], optN);
        if ~isempty(ie), good(j) = (ie(1) == target); end
    end
    assert(any(good), 'No valid point found: widen xr');
    d = diff([0 good 0]);  a = find(d == 1);  b = find(d == -1) - 1;
    [~,m] = max(b - a);                                 % longest run of valid points
    xs = xg(round((a(m)+b(m))/2));                      % middle of the run
    vs = sqrt(2*potential(xs,0) - C0);
end


function out = cut_clean(C, vLim, tolJump)
    % window on u, v, then NaN rows where the curve jumps to another loop of the tube
    C(any(abs(C(:,2:3)) > vLim, 2), :) = NaN;
    ok = find(~any(isnan(C),2));
    P  = C(ok,:);
    d  = sqrt(sum(diff(P).^2, 2));
    jump = [false; (d > tolJump) | (diff(ok) > 1)];
    out = zeros(0,3);
    for j = 1:size(P,1)
        if jump(j), out(end+1,:) = nan(1,3); end %#ok<AGROW>
        out(end+1,:) = P(j,:);                    %#ok<AGROW>
    end
end

% crossings of y = 0 (recorded, not terminal) + Moon impact of radius Rm (terminal)
function [value, isterminal, direction] = event_y0_moon(~, X, Rm)
    global mu
    r2 = sqrt((X(1)+mu-1)^2 + X(2)^2);
    value = [X(2); r2 - Rm];  isterminal = [0; 1];  direction = [0; 0];
end

% crossings of the necks x = xa, x = xb (terminal) + Moon impact of radius Rm (terminal)
function [value, isterminal, direction] = event_necks_moon(~, X, xa, xb, Rm)
    global mu
    r2 = sqrt((X(1)+mu-1)^2 + X(2)^2);
    value = [X(1)-xa; X(1)-xb; r2 - Rm];  isterminal = [1; 1; 1];  direction = [0; 0; 0];
end

% manifold arcs for the trajectory plot: each arc goes from the orbit node until it crosses Sigma_2 (xSig);
% arcs that never cross it are kept until they leave the window from the exterior neck
function [TrU, TrS] = manifold_arcs(Xorb, Eu0, Es0, xSig, isOut, outW, epsMan, tmaxY, tminY, optY)
    N = size(Xorb,1);
    TrU = cell(N,2);  TrS = cell(N,2);
    for i = 1:N-1
        p   = Xorb(i,1:4)';
        STM = reshape(Xorb(i,5:20),4,4);
        Eu = STM*Eu0;  Eu = Eu/norm(Eu(1:2));
        Es = STM*Es0;  Es = Es/norm(Es(1:2));
        for k = 1:2
            sg = 3 - 2*k;                                % +1, -1
            [t,Xt,te,Xe] = ode113(@model4, [0  tmaxY], p + sg*epsMan*Eu, optY);   % unstable
            TrU{i,k} = trim_arc(t, Xt, te, Xe, xSig, isOut, outW, tminY);
            [t,Xt,te,Xe] = ode113(@model4, [0 -tmaxY], p + sg*epsMan*Es, optY);   % stable
            TrS{i,k} = trim_arc(t, Xt, te, Xe, xSig, isOut, outW, tminY);
        end
    end
end

% cut one arc at its first crossing of Sigma_2, or keep it all if it exits from the exterior neck
function Tr = trim_arc(t, Xt, te, Xe, xSig, isOut, outW, tminY)
    Tr = [];
    if isempty(Xt), return, end
    ic = [];
    if ~isempty(te)
        ic = find(abs(te) > tminY & Xe(:,1) >= xSig(1) & Xe(:,1) <= xSig(2), 1);
    end
    if ~isempty(ic)                                      % crosses Sigma_2: stop there
        Tr = [Xt(abs(t) <= abs(te(ic)), 1:2); Xe(ic,1:2)];
        return
    end
    ie = find(outW(Xt), 1);                              % never crosses it: keep it if it exits from the exterior
    if ~isempty(ie) && ie > 1 && isOut(Xt(ie,1))
        Tr = Xt(1:ie-1, 1:2);
    end
end


% state and STM of the orbit at phase tau in [0,1)
function [p, STM] = orbit_phase(Z0, T, tau, options)
    tau = mod(tau, 1);
    if tau == 0
        Z = Z0;
    else
        [~, Zt] = ode113(@(t,X) Model_and_transition(t,X,T), [0 tau], Z0, options);
        Z = Zt(end,:)';
    end
    p   = Z(1:4);
    STM = reshape(Z(5:20),4,4);
end

% first crossing of Sigma_2 (y = 0, x in xSig) of the unstable branch from the orbit node (p, STM)
function [Xc, tc, Arc] = man_cross_y0(p, STM, Eu0, sg, xSig, epsMan, tmax, tminY, optY)
    E = STM*Eu0;  E = E/norm(E(1:2));
    [t, Xt, te, Xe] = ode113(@model4, [0 tmax], p + sg*epsMan*E, optY);
    Xc = nan(4,1);  tc = NaN;  Arc = [];
    if isempty(te), return, end
    ic = find(abs(te) > tminY & Xe(:,1) >= xSig(1) & Xe(:,1) <= xSig(2), 1);
    if isempty(ic), return, end
    Xc  = Xe(ic,:)';
    tc  = te(ic);
    Arc = [Xt(abs(t) <= abs(tc), :); Xe(ic,:)];                 % arc from the orbit to Sigma_2
end

% u at the crossing of Sigma_2 vs orbit phase (for fzero)
function u = crossing_u(tau, Z0, T, Eu0, sg, xSig, epsMan, tmax, tminY, optY, options)
    [p, STM] = orbit_phase(Z0, T, tau, options);
    Xc = man_cross_y0(p, STM, Eu0, sg, xSig, epsMan, tmax, tminY, optY);
    u  = Xc(3);
end

% first crossing of x = 1-mu of the unstable (forward) or stable (backward) branch from phase tau
function [Xc, tc, Arc] = man_cross_sec(Z0, T, E0, tau, sg, unstable, epsMan, tmax, optS, options)
    [p, STM] = orbit_phase(Z0, T, tau, options);
    E = STM*E0;  E = E/norm(E(1:2));
    if unstable, tspan = [0 tmax]; else, tspan = [0 -tmax]; end
    [~, Xt, te, ~] = ode113(@model4, tspan, p + sg*epsMan*E, optS);
    if isempty(te), Xc = nan(4,1);  tc = NaN;  Arc = [];  return, end
    Xc  = Xt(end,:)';                                           % terminal event: last point = crossing
    tc  = te(end);
    Arc = Xt;
end

% Newton on the two orbit phases w = [tau_u tau_s] so that W^u(a) and W^s(b) have the same (y,u) on Sigma.
% the residual of the integration is ~1e-12 (noise), so I stop at 1e-10 (about 4 cm)
% and the step is limited to not jump to another part of the cut
function [w, Xu, Xs, Au, As, tcu, tcs, res, ok] = refine_hetero(w, Za, Ta, Eu0, sgu, Zb, Tb, Es0, sgs, epsMan, tmax, optS, optO)
    h = 1e-6;  tolN = 1e-10;  dwMax = 0.02;  ok = false;  res = Inf;
    Xu = nan(4,1);  Xs = Xu;  Au = [];  As = [];  tcu = NaN;  tcs = NaN;
    for it = 1:30
        [Xu, tcu, Au] = man_cross_sec(Za, Ta, Eu0, w(1), sgu, true,  epsMan, tmax, optS, optO);
        [Xs, tcs, As] = man_cross_sec(Zb, Tb, Es0, w(2), sgs, false, epsMan, tmax, optS, optO);
        if any(isnan([Xu; Xs])), return, end
        F   = [Xu(2) - Xs(2); Xu(3) - Xs(3)];
        res = norm(F, inf);
        if res < tolN, ok = true; return, end
        Xu2 = man_cross_sec(Za, Ta, Eu0, w(1)+h, sgu, true,  epsMan, tmax, optS, optO);
        Xs2 = man_cross_sec(Zb, Tb, Es0, w(2)+h, sgs, false, epsMan, tmax, optS, optO);
        if any(isnan([Xu2; Xs2])), return, end
        J  = [(Xu2(2:3) - Xu(2:3))/h, -(Xs2(2:3) - Xs(2:3))/h];
        dw = -(J\F)';
        w  = w + max(min(dw, dwMax), -dwMax);
    end
end

% intersections of two polylines (NaN rows break the line): fractional row indices on each one
function [fa, fb] = polyline_intersections(A, B)
    fa = [];  fb = [];
    for i = 1:size(A,1)-1
        if any(isnan(A(i:i+1,:)), 'all'), continue, end
        d1 = A(i+1,:) - A(i,:);
        for j = 1:size(B,1)-1
            if any(isnan(B(j:j+1,:)), 'all'), continue, end
            d2  = B(j+1,:) - B(j,:);
            den = d1(1)*d2(2) - d1(2)*d2(1);
            if abs(den) < 1e-14, continue, end
            w = B(j,:) - A(i,:);
            s = (w(1)*d2(2) - w(2)*d2(1))/den;
            r = (w(1)*d1(2) - w(2)*d1(1))/den;
            if s >= 0 && s <= 1 && r >= 0 && r <= 1
                fa(end+1,1) = i + s;  fb(end+1,1) = j + r; %#ok<AGROW>
            end
        end
    end
end

% linear interpolation at a fractional index
function y = interp_node(v, f)
    i = floor(f);  w = f - i;
    y = v(i)*(1-w) + v(min(i+1,numel(v)))*w;
end
