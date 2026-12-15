function [Q, c, H, h, a, b, info] = genera_A(n, maxProve, st, par)
% GENERA_A  CDT instances in R^n, n >= 3, with BOTH constraints active at the
% optimum of the unperturbed instance (Algorithm A).
%
% One starts from a degenerate instance with a continuum of optima and
% perturbs it. The data structure is:
%
%   Q = [a1  0 ; 0  B],   B = (b1-eta) I_{n-1} + eta*1*1',
%   h = gamma*e_1,        H = diag(rho1^-2, rho2^-2, ..., rho2^-2),
%   q = q1*e_1 + epsilon*sum_{i>=2} c_i e_i.
%
% The block B has smallest eigenvalue b1-eta with multiplicity n-2 on 1^perp,
% which gives a continuum of optima of dimension n-3 before the perturbation.
%
% The delicate step is the choice of q1. On dS_n the reduced value is
% phi(t) = a1 t^2 + lam (1-t^2) + q1 t with lam = b1 - eta, and
%   phi(sInt) - phi(1) = (sInt-1)[(a1-lam)(sInt+1) + q1],
% with sInt - 1 < 0: the intersection point beats the axial point e_1 if and
% only if q1 > (lam - a1)(1 + sInt). With q1 too small e_1 wins, where the
% ellipsoidal constraint is INACTIVE, and the instance is discarded later on.
%
% INPUT
%   n         dimension (>= 3)
%   maxProve  maximum number of draws (default 200)
%   st        (optional) private RandStream
%   par       (optional) struct with fields nGrid (default 20001),
%             epsilon1 (default 0.003)
%
% OUTPUT
%   Q, c, H, h   instance data (c and h are column vectors)
%   a, b         a = sqrt(diag(H)),  b = -(a.*h), as required by the bounds
%   info         .prove, .sInt, .q1, .q1min, .lam, .gamma, .rho1, .rho2,
%                .eta, .epsilon, .scarti
%
% Returns Q empty if nothing is found within maxProve draws.
%
% WARNING: code not executed while being written.

if nargin < 2 || isempty(maxProve), maxProve = 200; end
if nargin < 3 || isempty(st), st = RandStream('twister','Seed',sum(100*clock)); end
if nargin < 4, par = struct(); end
if ~isfield(par,'nGrid'),    par.nGrid    = 20001; end
if ~isfield(par,'epsilon1'), par.epsilon1 = 0.003; end

scarti = struct('discNegativo',0,'nessunaRadice',0,'q1minNonPositivo',0,'bordoE',0);
Q = [];  c = [];  H = [];  h = [];  a = [];  b = [];

for prova = 1:maxProve
    rho1  = 0.2 + 0.75*rand(st);
    rho2  = 0.2 + 0.75*rand(st);
    a1    = -4 + 2.8*rand(st);
    b1    = a1 + 0.5 + rand(st)*(-0.2 - a1 - 0.5);
    gamma = abs(1-rho1) + rand(st)*(1+rho1-abs(1-rho1));

    % ---- common abscissa of the points of dS_n cap dE ------------------
    A2 = 1/rho1^2 - 1/rho2^2;
    B2 = -2*gamma/rho1^2;
    C2 = gamma^2/rho1^2 + 1/rho2^2 - 1;
    if abs(A2) < 1e-12
        sInt = -C2/B2;
    else
        disc = B2^2 - 4*A2*C2;
        if disc < 0
            scarti.discNegativo = scarti.discNegativo + 1;  continue
        end
        r12 = (-B2 + [1 -1]*sqrt(disc))/(2*A2);
        r12 = r12(abs(r12) < 1);
        if isempty(r12)
            scarti.nessunaRadice = scarti.nessunaRadice + 1;  continue
        end
        sInt = max(r12);
    end

    delta = 0.005 + 0.045*rand(st);
    eta   = delta/(n-1);
    lam   = b1 - eta;                      % lambda_min(B)

    % ---- q1 above the threshold: the degenerate optimum is OFF axis ----
    q1min = (lam - a1)*(1 + sInt);
    if q1min <= 0
        scarti.q1minNonPositivo = scarti.q1minNonPositivo + 1;  continue
    end
    q1 = q1min*(1.05 + 0.95*rand(st));     % q1 in (1.05, 2.00)*q1min

    % ---- the minimum on dE cap S_n must not beat the intersection point -
    fInt = (a1-lam)*sInt^2 + lam + q1*sInt;
    U    = linspace(-1, 1, par.nGrid);
    x1E  = gamma + rho1*U;   rt2 = rho2^2*(1-U.^2);
    amm  = x1E.^2 + rt2 <= 1 + 1e-12;      % points of dE inside the ball
    fE   = a1*x1E.^2 + lam*rt2 + q1*x1E;
    if ~any(amm) || min(fE(amm)) < fInt - 1e-10
        scarti.bordoE = scarti.bordoE + 1;  continue
    end

    % ---- construction of the data and symmetry breaking ----------------
    epsilon = 0.003 + 0.027*rand(st);
    Q = zeros(n);   H = zeros(n);   h = zeros(n,1);   q = zeros(n,1);
    for i = 2:n
        q(i)    = epsilon*(2/i);
        Q(i,i)  = b1;
        H(i,i)  = 1/((rho2*(1 + par.epsilon1*rand(st)))^2);
        for j = i+1:n
            Q(i,j) = eta;   Q(j,i) = eta;
        end
    end
    Q(1,1) = a1;   H(1,1) = 1/rho1^2;   h(1) = gamma;   q(1) = q1;
    c = q;
    a = sqrt(diag(H));
    b = -(a.*h);

  info = struct('prove', prova, 'sInt', sInt, 'q1', q1, 'q1min', q1min, ...
                  'lam', lam, 'a1', a1, 'b1', b1, ...
                  'gamma', gamma, 'rho1', rho1, 'rho2', rho2, ...
                  'eta', eta, 'epsilon', epsilon, 'scarti', scarti);
    return
end

info = struct('prove', maxProve, 'sInt', NaN, 'q1', NaN, 'q1min', NaN, ...
              'lam', NaN, 'a1', NaN, 'b1', NaN, ...
              'gamma', NaN, 'rho1', NaN, 'rho2', NaN, ...
              'eta', NaN, 'epsilon', NaN, 'scarti', scarti);
warning('genera_A: no instance found in %d draws', maxProve);
end

% =========================================================================
