clear
clc
close all
addpath(genpath('C:\Users\Francesco\Documents\MATLAB\matt-weinstein-adigator-47059cc\'))

% z is used as the normalized time tau everywhere.
% ADiGator must be on the path (run startupadigator before)

%% seed for the random number generator
% so that we get the same random numbers (input weights and biases of the
% NN) every time we run. With a different seed the PoNN training can give
% different results.

% this seed worked well for me, can be changed a bit to see what happens
rng(2,'philox')

%% tolerances and physical data
Tol0=3e-14;
Tol1=1e-14;
options = odeset('RelTol',Tol0,'AbsTol',Tol1); % for ode113

% dimensional data
mu_km = 132712440018;   % sun grav. parameter [km^3/s^2]
Tmax_kN = 1.6574e-3;    % max thrust [kN]
qmax_kgs = 2.9693e-5;   % max mass flow rate [kg/s]
r0_km = 1.5e8;          % earth orbit radius [km]
rf_km = 2.28e8;         % mars orbit radius [km]
m0 = 2000;              % initial mass [kg]

% canonical units
DU = 1.5e8;                 % [km]
TU = sqrt(DU^3/mu_km);      % [s]
VU = DU/TU;                 % [km/s]
FU = m0*DU/TU^2;            % [kN]
TUday = TU/86400;           % TU in days

% nondimensional quantities
mu   = 1;
Tmax = Tmax_kN/FU;
qmax = qmax_kgs*TU/m0;
r0   = r0_km/DU;
rf   = rf_km/DU;
v0   = sqrt(mu/r0);
vf   = sqrt(mu/rf);

par = [r0, rf, v0, vf, mu, Tmax, qmax]; % goes into the loss

%% PoNN set up
% number of collocation points N and the time grid, number of neurons L,
% random input weights and biases

N = 50; % collocation points
L = 20; % neurons

z0 = -1;
zf = 1;
z = linspace(z0,zf,N)'; % collocation points, Nx1

W = 0.5*rand(L,1);  % input weights from U(0,1/2), like in the notes
B = 2*rand(L,1)-1;  % biases from U(-1,1)

%% initial guess X0
% output weights taken random in [0,1]

tf0 = 5*365.25/12*86400/TU;   % guess tf = 5 months [TU]
b0  = sqrt(2/tf0);            % since tau = b^2*t - 1 -> b^2 = 2/tf

X0 = [rand(5*L,1); b0]; % initial guess, (5L+1)x1

%% derivative file of the loss with adigator

%%% variable of differentiation
x = adigatorCreateDerivInput(size(X0),'x');

%%% overwrite the derivative file every time the code runs
adOpt = adigatorOptions('OVERWRITE',1);

%%% create the derivative file (function dL in dL.m)
adigator('lossFun',{x,z,W,B,N,L,par},'dL',adOpt);

%% optimizer

% the initial damping can be changed. Default is 0.01, other values like
% 10^n (n integer, positive or negative) can be tried. Lower damping means
% the optimizer tends to stay closer to the initial guess

optOpt = optimoptions('lsqnonlin','SpecifyObjectiveGradient',true,...
    'MaxIterations',1e3,'Algorithm','levenberg-marquardt',...
    'Display','iter','InitDamping',1e-1,...
    'ScaleProblem','Jacobian');

X = lsqnonlin(@(X) shellFun(X,z,W,B,N,L,par), ...
    X0,[],[],[],[],[],[],[],optOpt);

% shellFun(X,...) is where the loss and its gradient are computed

%% check the solution
% get the optimized parameters out of X
br   = X(1:L);
bv   = X(L+1:2*L);
blr  = X(2*L+1:3*L);
blvr = X(3*L+1:4*L);
blvt = X(4*L+1:5*L);
b    = X(5*L+1);

tf = 2/b^2; % transfer time [TU]

fprintf('\n================ RESULTS ================\n')
fprintf('Loss norm ||L(X)||      = %.3e\n', norm(shellFun(X,z,W,B,N,L,par)))
fprintf('Transfer time tf        = %.4f TU = %.2f days (%.2f months)\n', ...
    tf, tf*TUday, tf*TUday/(365.25/12))

% activation function and its derivative as function handles.
% no for loops here, batched multiplications instead: if the input is a
% vector of N points (Nx1) the output must be NxL.
% the batched multiplication (and division) is done with the '.' before
% the operator

act = @(x) tanh(x);
sigma = @(z) act(z*W'+B');
dsigma = @(z) (1-sigma(z).^2).*W';

% same thing for the switching functions and the CEs of states/costates

% switching functions for r (s = tau + 1)
phi1  = @(z) 1 - 3/4*(z+1).^2 + 1/4*(z+1).^3;
phi2  = @(z) (z+1) - (z+1).^2 + 1/4*(z+1).^3;
phi3  = @(z) 3/4*(z+1).^2 - 1/4*(z+1).^3;
phi4  = @(z) 1/4*(z+1).^3 - 1/2*(z+1).^2;
dphi1 = @(z) -3/2*(z+1) + 3/4*(z+1).^2;
dphi2 = @(z) 1 - 2*(z+1) + 3/4*(z+1).^2;
dphi3 = @(z) 3/2*(z+1) - 3/4*(z+1).^2;
dphi4 = @(z) 3/4*(z+1).^2 - (z+1);

% switching functions for v_theta
phiv1 = @(z) (1-z)/2;
phiv2 = @(z) (1+z)/2;

% mapping functions
hr  = @(z) sigma(z) - phi1(z).*sigma(-1) - phi2(z).*dsigma(-1) ...
                    - phi3(z).*sigma(1)  - phi4(z).*dsigma(1);
dhr = @(z) dsigma(z) - dphi1(z).*sigma(-1) - dphi2(z).*dsigma(-1) ...
                     - dphi3(z).*sigma(1)  - dphi4(z).*dsigma(1);
hv  = @(z) sigma(z) - phiv1(z).*sigma(-1) - phiv2(z).*sigma(1);

r = @(z) hr(z)*br + phi1(z)*r0 + phi3(z)*rf;  % r

vr = @(z) b^2*(dhr(z)*br + dphi1(z)*r0 + dphi3(z)*rf); % vr

v = @(z) hv(z)*bv + phiv1(z)*v0 + phiv2(z)*vf; % v_theta

lr = @(z) sigma(z)*blr; % lambda_r

lvr = @(z) sigma(z)*blvr; % lambda_vr

lvt = @(z) sigma(z)*blvt; % lambda_vtheta

% thrust direction (cos and sin of alpha)
% T^ = -p/|p| with p = [lambda_vr, lambda_vtheta]
pnorm = @(z) sqrt(lvr(z).^2 + lvt(z).^2);
cosAlpha = @(z) -lvr(z)./pnorm(z);
sinAlpha = @(z) -lvt(z)./pnorm(z);

% from t to tau
t2z = @(t) b^2*t - 1;

% check transversality: H(tf) = -Tmax/m(tf)*|p(tf)| has to be < 0
Htf = -Tmax/(1 - qmax*tf)*pnorm(1);
fprintf('H(tf)                   = %.3e (must be < 0)\n', Htf)

%% propagate the dynamics with the PoNN control
% ode113, state y = [r; theta; vr; vtheta; m], always max thrust

dyn = @(t,y) [ y(3);
               y(4)/y(1);
               y(4)^2/y(1) - mu/y(1)^2 + Tmax/y(5)*cosAlpha(t2z(t));
              -y(3)*y(4)/y(1)          + Tmax/y(5)*sinAlpha(t2z(t));
              -qmax ];

% finer test grid, without the training points
zTest = linspace(z0,zf,1000)';
zTest = zTest(min(abs(zTest - z'),[],2) > 1e-8); % drop the collocation points
tTest = (zTest + 1)/b^2;

tSpan = [0; tTest; tf];
y0 = [r0; 0; 0; v0; 1];
[tODE,Y] = ode113(dyn,tSpan,y0,options);

% PoNN on the same points
zAll = t2z(tODE);
zAll(1) = -1; zAll(end) = 1; % round-off could put them slightly outside [-1,1]
rP  = r(zAll);
vrP = vr(zAll);
vtP = v(zAll);
thP = cumtrapz(tODE, vtP./rP); % theta of the PoNN, integrating v/r

% errors on the test points only (endpoints excluded)
idx = 2:numel(tODE)-1;
rmse = @(a,b) sqrt(mean((a-b).^2));
RMSE_r  = rmse(rP(idx),  Y(idx,1));
RMSE_vr = rmse(vrP(idx), Y(idx,3));
RMSE_vt = rmse(vtP(idx), Y(idx,4));

% errors at tf
ef_r  = abs(rP(end)  - Y(end,1));
ef_vr = abs(vrP(end) - Y(end,3));
ef_vt = abs(vtP(end) - Y(end,4));

fprintf('\nState     RMSE             Final-time error\n')
fprintf('r  [DU]   %.3e        %.3e\n', RMSE_r,  ef_r)
fprintf('vr [VU]   %.3e        %.3e\n', RMSE_vr, ef_vr)
fprintf('vt [VU]   %.3e        %.3e\n', RMSE_vt, ef_vt)
fprintf('\nDimensional RMSE: r = %.1f km, vr = %.4f m/s, vt = %.4f m/s\n', ...
    RMSE_r*DU, RMSE_vr*VU*1e3, RMSE_vt*VU*1e3)
fprintf('Final mass              = %.2f kg\n', Y(end,5)*m0)

%% plots
% plot settings
saveFigs = true;                          % false if you don't want to save
figDir   = fullfile(pwd,'figures');       % where the images go
fs  = 12;                                 % font size
lw  = 1.6;                                % line width
cP  = [0.00 0.30 0.60];                   % PoNN (blue)
cO  = [0.90 0.45 0.10];                   % ode113 (orange)
cE  = [0.20 0.55 0.85];                   % earth orbit
cM  = [0.80 0.25 0.15];                   % mars orbit
cT  = [0.45 0.45 0.45];                   % thrust arrows
set(groot,'defaultAxesFontSize',fs, ...
          'defaultAxesTickLabelInterpreter','latex', ...
          'defaultTextInterpreter','latex', ...
          'defaultLegendInterpreter','latex', ...
          'defaultAxesBox','on', ...
          'defaultAxesXGrid','on','defaultAxesYGrid','on', ...
          'defaultAxesGridAlpha',0.25)

tDay = tODE*TUday;
ang  = linspace(0,2*pi,500);
nMk  = round(linspace(1,numel(tODE),20));  % where to put the ode113 markers

%%% fig 1 - trajectory
fig1 = figure('Name','Trajectory','Color','w','Units','centimeters', ...
              'Position',[2 2 18 15]);
hold on
hE = plot(r0*cos(ang), r0*sin(ang), '--', 'Color', cE, 'LineWidth', 1);
hM = plot(rf*cos(ang), rf*sin(ang), '--', 'Color', cM, 'LineWidth', 1);
% thrust arrows along the trajectory (inertial frame)
k  = round(linspace(1,numel(tODE),30));
ca = cosAlpha(zAll(k)); sa = sinAlpha(zAll(k)); th = Y(k,2);
ux = ca.*cos(th) - sa.*sin(th);
uy = ca.*sin(th) + sa.*cos(th);
hT = quiver(Y(k,1).*cos(th), Y(k,1).*sin(th), ux, uy, 0.25, ...
            'Color', cT, 'LineWidth', 1, 'MaxHeadSize', 0.4);
hP = plot(rP.*cos(thP), rP.*sin(thP), '-', 'Color', cP, 'LineWidth', 2.2);
hO = plot(Y(:,1).*cos(Y(:,2)), Y(:,1).*sin(Y(:,2)), '--', 'Color', cO, 'LineWidth', lw);
hS = plot(0, 0, 'o', 'MarkerSize', 12, 'MarkerFaceColor', [1 0.8 0.1], ...
          'MarkerEdgeColor', [0.9 0.6 0]);
hD = plot(Y(1,1)*cos(Y(1,2)), Y(1,1)*sin(Y(1,2)), 'o', 'MarkerSize', 8, ...
          'MarkerFaceColor', cE, 'MarkerEdgeColor', 'k');
hA = plot(Y(end,1)*cos(Y(end,2)), Y(end,1)*sin(Y(end,2)), 's', 'MarkerSize', 8, ...
          'MarkerFaceColor', cM, 'MarkerEdgeColor', 'k');
axis equal
xlim(1.15*rf*[-1 1]), ylim(1.15*rf*[-1 1])
xlabel('$x$ [DU]'), ylabel('$y$ [DU]')
title(sprintf('Time-optimal Earth--Mars transfer: $t_f = %.3f$ TU $= %.1f$ days', ...
      tf, tf*TUday))
legend([hE hM hP hO hT hS hD hA], {'Earth orbit','Mars orbit','PoNN', ...
       'ode113','Thrust direction','Sun','Departure','Arrival'}, ...
       'Location','eastoutside')

%%% fig 2 - states and control angle
fig2 = figure('Name','States','Color','w','Units','centimeters', ...
              'Position',[2 2 20 15]);
labels = {'$r$ [DU]', '$v_r$ [VU]', '$v_\theta$ [VU]'};
dataP  = [rP, vrP, vtP];
dataO  = Y(:,[1 3 4]);
for j = 1:3
    subplot(2,2,j), hold on
    plot(tDay, dataP(:,j), '-', 'Color', cP, 'LineWidth', 2.2)
    plot(tDay(nMk), dataO(nMk,j), 'o', 'Color', cO, 'LineWidth', 1.2, ...
         'MarkerSize', 6)
    xlim([0 tDay(end)])
    xlabel('$t$ [days]'), ylabel(labels{j})
    if j == 1
        legend('PoNN','ode113','Location','southeast')
    end
end
subplot(2,2,4)
alphaDeg = rad2deg(unwrap(atan2(sinAlpha(zAll), cosAlpha(zAll)))); % unwrap to avoid jumps
plot(tDay, alphaDeg, '-', 'Color', cP, 'LineWidth', 2.2)
xlim([0 tDay(end)])
xlabel('$t$ [days]'), ylabel('$\alpha$ [deg]')
sgtitle('PoNN prediction vs numerical propagation', 'Interpreter', 'latex', ...
        'FontSize', fs+2)

%%% fig 3 - error PoNN vs ode113
fig3 = figure('Name','Errors','Color','w','Units','centimeters', ...
              'Position',[2 2 18 11]);
semilogy(tDay, abs(rP-Y(:,1))+eps,  '-', 'LineWidth', lw), hold on
semilogy(tDay, abs(vrP-Y(:,3))+eps, '-', 'LineWidth', lw)
semilogy(tDay, abs(vtP-Y(:,4))+eps, '-', 'LineWidth', lw)
xlim([0 tDay(end)])
xlabel('$t$ [days]'), ylabel('$|$PoNN $-$ ode113$|$')
title('Difference between PoNN prediction and numerical propagation')
legend('$r$ [DU]','$v_r$ [VU]','$v_\theta$ [VU]','Location','southeast')

%% save figures
if saveFigs
    if ~exist(figDir,'dir')
        mkdir(figDir);
    end
    figs  = [fig1, fig2, fig3];
    names = {'trajectory','states','errors'};
    for j = 1:numel(figs)
        base = fullfile(figDir, names{j});
        if exist('exportgraphics','file')        % R2020a and newer
            exportgraphics(figs(j), [base '.png'], 'Resolution', 300)
            exportgraphics(figs(j), [base '.pdf'], 'ContentType', 'vector')
        else                                     % older versions
            print(figs(j), [base '.png'], '-dpng', '-r300')
            print(figs(j), [base '.pdf'], '-dpdf', '-bestfit')
        end
    end
    fprintf('\nFigures saved in: %s\n', figDir)
end
