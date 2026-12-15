function [Q, q, H, h, z, info] = genera_n2(maxProve, st)
% GENERA_N2  CDT instances in R^2 with k* = infinite (Algorithm B).
%
% In dimension two the critical cone has dimension n-2 = 0 when both
% constraints are active, so (C1) is vacuous and k* turns out to be finite.
% The only possible configuration is the one with the SPHERICAL constraint
% INACTIVE at the optimum (mu0 = 0, critical cone of dimension n-1 = 1), and
% degeneracy is obtained by imposing the separation lambda* < lambda_min,
% which makes the admissible sets of (C0) and (C1) disjoint.
%
% Construction: one starts from the ellipsoid, maps it onto the unit ball
% through the change of variables u = A(x-h0), and in those coordinates builds
% by Martinez's theorem a local NONGLOBAL minimizer u_z on the unit sphere.
% Mapping back, z = h0 + A^{-1} u_z is a local nonglobal minimizer of f over E;
% if z lies inside the ball and beats both the global minimum over E and the
% boundary of the ball, then x* = z and the spherical constraint is inactive.
%
% INPUT
%   maxProve  maximum number of draws (default 2e5). The acceptance rate is
%             about one in two thousand, so it pays not to be parsimonious.
%   st        (optional) RandStream to use; if omitted a private one is
%             created, so as not to interfere with the global rand/randn.
%
% OUTPUT
%   Q, q      data of the objective  f(x) = x'Qx + q'x
%   H, h      ellipsoidal constraint  (x-h)'H(x-h) <= 1,  with H = A'A, h = h0
%   z         the optimum x* (local nonglobal minimizer of the TRS over E)
%   info      struct with .prove, .margineSecondOrdine, .lambdaStar,
%             .lambdaMin, .mu1, .fz, .scarti (count of the rejection reasons)
%   Q empty if no instance was found within maxProve.
%
% WARNING: code not executed while being written.

if nargin < 1 || isempty(maxProve), maxProve = 2e5; end
if nargin < 2 || isempty(st), st = RandStream('twister','Seed',sum(100*clock)); end

scarti = struct('secondOrdine',0,'zFuoriPalla',0,'xgDentroPalla',0, ...
                'noIntersezione',0,'zNonBatteBordo',0,'noSeparazione',0);
tauSO = 1e-6;                  % relative margin in the second-order check (17)
margSO = NaN;
Q=[]; q=[]; H=[]; h=[]; z=[];
T  = linspace(0, 2*pi, 20001);  Pb = [cos(T); sin(T)];     % boundary of the ball

for prova = 1:maxProve
    % ---- 1) ellipsoid, genuinely nonspherical --------------------------
    rho1 = 0.3 + 0.6*rand(st);
    rho2 = 0.3 + 0.6*rand(st);
    if abs(rho1/rho2 - 1) < 0.15, continue, end
    A  = diag([1/rho1, 1/rho2]);
    h0 = 0.35*randn(st, 2, 1);

    % ---- 2) local nonglobal minimizer in the u coordinates -------------
    % Martinez: with lambda1 < lambda2 < 0 and mu in (-lambda2, -lambda1), the
    % point u_z on the unit sphere with c_u = -2(Lambda + mu I) u_z is the local
    % NONGLOBAL minimizer of u'Lambda u + c_u'u over the ball, provided (17) holds.
    lam1 = -(0.5 + 2.5*rand(st));
    lam2 = lam1 + (0.2 + 1.5*rand(st));
    if lam2 >= 0, continue, end
    mu   = -lam2 + (-lam1 + lam2)*rand(st);
    th   = 2*pi*rand(st);
    uz   = [cos(th); sin(th)];
    L    = diag([lam1, lam2]);
    cu   = -2*(L + mu*eye(2))*uz;

    % ---- strict second-order check (17) --------------------------------
    % Lambda + mu*I must be POSITIVE DEFINITE on uz^perp, not merely positive
    % semidefinite. The non-strict form is only necessary: with equality, uz
    % can be a third-order saddle. Take Lambda = diag(-3,-1), mu = 2 and
    % uz = (1,1)/sqrt(2): the left-hand side of (17) vanishes, yet along the
    % unit circle at angle pi/4 + t the objective changes by
    % sin(2t) - 2*sin(t) = -t^3 + O(t^5), negative for every small t > 0, so
    % uz is not a local minimizer. Wang and Xia, SIAM J. Optim. 30 (2020)
    % 1980-1995, settle the boundary case exactly; here it is simply
    % discarded, since it has measure zero and a generator only needs some
    % instances, not all of them.
    [okSO, margSO] = secondorder_strict(L + mu*eye(2), uz, tauSO);
    if ~okSO
        scarti.secondOrdine = scarti.secondOrdine + 1;  continue
    end

    % ---- 3) back to the x coordinates ----------------------------------
    Qc = A*L*A;
    qc = A*cu - 2*Qc*h0;
    Hc = A'*A;   hc = h0;
    zc = h0 + A\uz;
    f  = @(x) x'*Qc*x + qc'*x;

    % ---- 4) checks on the configuration --------------------------------
    if norm(zc) > 1 - 1e-9                       % z must lie INSIDE the ball
        scarti.zFuoriPalla = scarti.zFuoriPalla + 1;  continue
    end
    ug = trs_pallina(L, cu);                     % global minimizer of f over E
    xg = h0 + A\ug;
    if norm(xg) <= 1                             % must lie OUTSIDE the ball
        scarti.xgDentroPalla = scarti.xgDentroPalla + 1;  continue
    end
    d   = Pb - hc;                               % points of dS inside E
    amm = sum(d.*(Hc*d), 1) <= 1 + 1e-12;
    if ~any(amm)
        scarti.noIntersezione = scarti.noIntersezione + 1;  continue
    end
    Pa = Pb(:, amm);
    fb = min(sum(Pa.*(Qc*Pa), 1) + qc'*Pa);      % minimum of f on dS cap E
    if f(zc) >= fb                               % z must beat the boundary
        scarti.zNonBatteBordo = scarti.zNonBatteBordo + 1;  continue
    end

    % ---- 5) separation lambda* < lambda_min ----------------------------
    cost = hc'*Hc*hc - 1;
    duale = @(l) valduale(Qc, qc, Hc, hc, max(l,0), cost);
    lamStar = max(fminbnd(@(l) -duale(l), 0, 60), 0);
    gh = 2*Hc*(zc - hc);                         % grad h1 at x* = z
    w  = [-gh(2); gh(1)];  w = w/norm(w);        % direction of the critical cone
    lamMin = -(w'*Qc*w)/(w'*Hc*w);
    if ~(lamStar < lamMin)
        scarti.noSeparazione = scarti.noSeparazione + 1;  continue
    end

    % ---- instance accepted ---------------------------------------------
    Q = Qc;  q = qc;  H = Hc;  h = hc;  z = zc;
    g  = 2*Qc*zc + qc;
    info = struct('prove', prova, 'margineSecondOrdine', margSO, ...
                  'lambdaStar', lamStar, 'lambdaMin', lamMin, ...
                  'mu1', -(g'*gh)/(gh'*gh), 'fz', f(zc), 'scarti', scarti);
    fprintf('  instance n=2 accepted at draw %d:  f(z) = %.9f\n', prova, f(zc));
    fprintf('    ||z|| = %.6f (< 1: spherical constraint INACTIVE)   mu1 = %.6f\n', norm(zc), info.mu1);
    fprintf('    lambda* = %.6f  <  lambda_min = %.6f   -> (C0) and (C1) disjoint, k* = INFINITE\n', ...
            lamStar, lamMin);
    return
end
info = struct('prove', maxProve, 'lambdaStar', NaN, 'lambdaMin', NaN, ...
              'mu1', NaN, 'fz', NaN, 'scarti', scarti);
warning('no instance found in %d draws; rejection reasons: %s', maxProve, ...
        evalc('disp(scarti)'));
end

% =========================================================================
