function [Q, c, H, h, z, info] = genera_casoB(n, maxProve, st)
% GENERA_CASOB  CDT instances in R^n with the ELLIPSOIDAL constraint inactive
%
% at the optimum. It is the mirror image of the construction of Algorithm B
% for n=2: there one built the local nonglobal minimizer of the trust region
% over the ELLIPSOID and wanted it interior to the ball; here one builds the
% local nonglobal minimizer of the trust region over the BALL and wants it
% interior to the ellipsoid. Unlike Algorithm B this works in every
% dimension, because Martinez's theorem holds in R^n.
%
% At the optimum one therefore has mu1 = 0 and the critical cone has dimension
% n-1: it is the population excluded by the filter on the active ellipsoidal
% constraint, and which therefore never appears in the samples of Algorithm A.
%
% Construction. One picks Q = diag(lam) with lam(1) < lam(2) < ... < 0, a
% multiplier mu in (-lam(2), -lam(1)) and a unit vector u_z; setting
%     c = -2*(Q + mu*I)*u_z,
% by Martinez's theorem u_z is the local NONGLOBAL minimizer of x'Qx + c'x
% over the unit ball, provided (17) holds strictly. One then picks an
% ellipsoid containing u_z in its interior but NOT the global minimizer.
%
% INPUT
%   n         dimension (>= 2)
%   maxProve  maximum number of draws (default 1e4)
%   st        (optional) private RandStream
%
% OUTPUT
%   Q, c      data of the objective  f(x) = x'Qx + c'x  (Q diagonal, neg. def.)
%   H, h      ellipsoidal constraint  (x-h)'H(x-h) <= 1
%   z         the candidate optimum: local nonglobal minimizer of the TRS on the ball
%   info      struct with .prove, .margineSecondOrdine, .fz, .h1z, .h1xg, .scarti
%   Q empty if no instance was found.
%
% WARNING: z is a strong candidate but is NOT guaranteed to be the global
% optimum: it has to be compared with the minimizers of the trust region over
% the ellipsoid and with a local search, as the main body does.
%
% WARNING: code not executed while being written.

if nargin < 2 || isempty(maxProve), maxProve = 1e4; end
if nargin < 3 || isempty(st), st = RandStream('twister','Seed',sum(100*clock)); end
scarti = struct('autovaloriVicini',0,'secondOrdine',0,'zNonInterno',0, ...
                'xgDentroE',0);
tauSO = 1e-6;                  % relative margin in the second-order check (17)
margSO = NaN;
Q=[]; c=[]; H=[]; h=[]; z=[];

for prova = 1:maxProve
    % ---- 1) objective with a local nonglobal minimizer on the ball -----
    lam = sort(-(0.5 + 2.5*rand(st, n, 1)));          % lam(1) < ... < 0
    if lam(2) - lam(1) < 0.2                          % lam(1) < lam(2) is needed, strictly
        scarti.autovaloriVicini = scarti.autovaloriVicini + 1;  continue
    end
    mu = -lam(2) + (-lam(1) + lam(2))*rand(st);       % mu in (-lam(2), -lam(1))
    v  = randn(st, n, 1);  uz = v/norm(v);
    Qc = diag(lam);
    cc = -2*(Qc + mu*eye(n))*uz;
    zc = uz;                                          % local nonglobal minimizer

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
    [okSO, margSO] = secondorder_strict(Qc + mu*eye(n), uz, tauSO);
    if ~okSO
        scarti.secondOrdine = scarti.secondOrdine + 1;  continue
    end

    % ---- 2) global minimizer of the trust region on the ball ----------
    xg = trs_globale(Qc, cc);

    % ---- 3) ellipsoid containing z but not x_g ------------------------
    a  = exp(-0.5 + rand(st, n, 1));                  % semiaxes 1./a
    Hc = diag(a.^2);
    hc = zc + 0.25*randn(st, n, 1)./a;                % centre close to z
    h1 = @(x) (x-hc)'*Hc*(x-hc) - 1;
    if h1(zc) > -0.02                                 % z must be INTERIOR to E
        scarti.zNonInterno = scarti.zNonInterno + 1;  continue
    end
    if h1(xg) <= 0                                    % x_g must lie OUTSIDE E
        scarti.xgDentroE = scarti.xgDentroE + 1;  continue
    end

    Q = Qc;  c = cc;  H = Hc;  h = hc;  z = zc;
    f = @(x) x'*Qc*x + cc'*x;
    info = struct('prove', prova, 'margineSecondOrdine', margSO, ...
                  'fz', f(zc), 'h1z', h1(zc), 'h1xg', h1(xg), ...
                  'scarti', scarti);
    % fprintf('  case B instance (n=%d) accepted at draw %d:  f(z) = %.9f\n', n, prova, f(zc));
    % fprintf('    ||z|| = %.6f (= 1: spherical constraint active)   h1(z) = %.4f (< 0: ellipsoid INACTIVE)\n', ...
    %         norm(zc), h1(zc));
    % fprintf('    h1(x_g) = %.4f (> 0: the global TRS minimizer is outside E)\n', h1(xg));
    return
end
info = struct('prove', maxProve, 'fz', NaN, 'h1z', NaN, 'h1xg', NaN, 'scarti', scarti);
warning('no instance found in %d draws', maxProve);
end

% =========================================================================
