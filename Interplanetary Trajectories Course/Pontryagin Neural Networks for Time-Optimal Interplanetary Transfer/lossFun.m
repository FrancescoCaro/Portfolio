function loss = lossFun(X,z,W,B,N,L,par)

% computes the vector of the ODE residuals (the vector, not its norm!).
% X has to be the first input.
%
% inputs:
%   X   - decision variables, (5L+1)x1: [beta_r; beta_v; beta_lr; beta_lvr; beta_lvt; b]
%   z   - collocation points in tau, Nx1
%   W,B - input weights and biases, Lx1 (fixed, ELM)
%   N,L - n. of collocation points and n. of neurons
%   par - [r0, rf, v0, vf, mu, Tmax, qmax], canonical units
%
% output:
%   loss - residuals, 5Nx1: [F_r; F_vt; F_lr; F_lvr; F_lvt]

%% parameters
r0   = par(1);
rf   = par(2);
v0   = par(3);
vf   = par(4);
mu   = par(5);
Tmax = par(6);
qmax = par(7);

%% decision variables
br   = X(1:L);          % weights for r
bv   = X(L+1:2*L);      % weights for v_theta
blr  = X(2*L+1:3*L);    % weights for lambda_r
blvr = X(3*L+1:4*L);    % weights for lambda_vr
blvt = X(4*L+1:5*L);    % weights for lambda_vtheta
b    = X(5*L+1);        % b^2 = 2/tf
c    = b^2;             % d/dt = c*d/dtau

%% hidden layer and switching functions (same as in the main)
% these don't depend on X so they're just numbers

% hidden layer + derivatives wrt tau (NxL)
% adigator doesn't like implicit expansion (NxL + 1xL) so I replicate the
% rows by hand with ones(N,1)
oneN = ones(N,1);
Wmat = oneN*W';                 % NxL
Bmat = oneN*B';                 % NxL
sig   = tanh(z*W' + Bmat);
dsig  = (1 - sig.^2).*Wmat;
ddsig = -2*sig.*(1 - sig.^2).*(Wmat.^2);

% hidden layer at tau=-1 and tau=1 (1xL)
sigm1  = tanh(-W' + B');
sigp1  = tanh( W' + B');
dsigm1 = (1 - sigm1.^2).*W';
dsigp1 = (1 - sigp1.^2).*W';

% switching functions for r: constraints on r and r' at both ends, s = tau+1
s = z + 1;
phi   = [1 - 3/4*s.^2 + 1/4*s.^3, ...
         s - s.^2 + 1/4*s.^3, ...
         3/4*s.^2 - 1/4*s.^3, ...
         1/4*s.^3 - 1/2*s.^2];
dphi  = [-3/2*s + 3/4*s.^2, ...
         1 - 2*s + 3/4*s.^2, ...
         3/2*s - 3/4*s.^2, ...
         3/4*s.^2 - s];
ddphi = [-3/2 + 3/2*s, ...
         -2 + 3/2*s, ...
         3/2 - 3/2*s, ...
         3/2*s - 1];

% h_r and derivatives (NxL)
hr   = sig   - phi(:,1)*sigm1   - phi(:,2)*dsigm1   - phi(:,3)*sigp1   - phi(:,4)*dsigp1;
dhr  = dsig  - dphi(:,1)*sigm1  - dphi(:,2)*dsigm1  - dphi(:,3)*sigp1  - dphi(:,4)*dsigp1;
ddhr = ddsig - ddphi(:,1)*sigm1 - ddphi(:,2)*dsigm1 - ddphi(:,3)*sigp1 - ddphi(:,4)*dsigp1;

% switching functions for v_theta (only v at the two ends)
phiv = [(1 - z)/2, (1 + z)/2];  % derivatives are just -1/2 and 1/2

% h_v and derivative (NxL)
hv  = sig  - phiv(:,1)*sigm1 - phiv(:,2)*sigp1;
dhv = dsig + 1/2*(oneN*sigm1) - 1/2*(oneN*sigp1);

%% CEs and derivatives
% for loop because adigator has problems with batched multiplications.
% derivatives are wrt tau here

% preallocation
r    = zeros(N,1); dr   = zeros(N,1); ddr  = zeros(N,1);
vt   = zeros(N,1); dvt  = zeros(N,1);
lr   = zeros(N,1); dlr  = zeros(N,1);
lvr  = zeros(N,1); dlvr = zeros(N,1);
lvt  = zeros(N,1); dlvt = zeros(N,1);

for i = 1:N % loop on the collocation points
    % r and first two derivatives
    r(i)   = hr(i,:)*br   + phi(i,1)*r0   + phi(i,3)*rf;
    dr(i)  = dhr(i,:)*br  + dphi(i,1)*r0  + dphi(i,3)*rf;
    ddr(i) = ddhr(i,:)*br + ddphi(i,1)*r0 + ddphi(i,3)*rf;

    % v_theta and derivative
    vt(i)  = hv(i,:)*bv  + phiv(i,1)*v0 + phiv(i,2)*vf;
    dvt(i) = dhv(i,:)*bv + (vf - v0)/2;

    % costates, no constraints
    lr(i)   = sig(i,:)*blr;
    dlr(i)  = dsig(i,:)*blr;
    lvr(i)  = sig(i,:)*blvr;
    dlvr(i) = dsig(i,:)*blvr;
    lvt(i)  = sig(i,:)*blvt;
    dlvt(i) = dsig(i,:)*blvt;
end

%% residuals
% vectorized ops are fine from here on

% go to time derivatives, d/dt = b^2 d/dtau
vr    = c*dr;        % vr
ar    = c^2*ddr;     % radial acc.
dvtdt = c*dvt;
dlrdt  = c*dlr;
dlvrdt = c*dlvr;
dlvtdt = c*dlvt;

% mass, full throttle all the time, t = (tau+1)/b^2
m = 1 - (qmax*(z + 1))./c;

% primer vector norm
p = sqrt(lvr.^2 + lvt.^2);

% state eqs, thrust along -p/|p|
Fr  = ar    - vt.^2./r + mu./r.^2 + Tmax./m.*lvr./p;
Fvt = dvtdt + vr.*vt./r           + Tmax./m.*lvt./p;

% costate eqs (lambda_theta = 0, lambda_m not needed)
Flr  = dlrdt  - (lvr.*(vt.^2 - 2*mu./r) - lvt.*vt.*vr)./r.^2;
Flvr = dlvrdt + lr - lvt.*vt./r;
Flvt = dlvtdt - (-2*lvr.*vt + lvt.*vr)./r;

loss = [Fr; Fvt; Flr; Flvr; Flvt]; % all residuals stacked, 5Nx1
