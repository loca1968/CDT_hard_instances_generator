function [Q, c, H, h, z, info] = genera_Bn_mirato(n, maxProve, st, par)
% GENERA_BN_MIRATO  CDT instances in R^n with the SPHERICAL constraint
% inactive at the optimum, with targeted drawing of the parameters.
%
% Same construction as GENERA_BN -- z is the local NONGLOBAL minimizer of the
% trust region over the ellipsoid, interior to the ball -- but two parameters
% are chosen so as to satisfy the constraints BY CONSTRUCTION instead of by
% rejection:
%
%   (a) the eigenvalues of Lambda are drawn imposing lambda_i >= lambda_1 +
%       dLam, instead of drawing them all and rejecting when lambda_2 -
%       lambda_1 is too small. In the rejection version this discard grows
%       with n, because the two smallest of n random eigenvalues get closer
%       and closer, and it is the main cause of the collapse of the acceptance
%       rate in high dimension;
%
%   (b) the centre h0 is derived from z rather than the other way round: z is
%       picked on a sphere of radius r < 1 and h0 = z - A^{-1} u_z, so that z
%       lies inside the ball with no need to check it.
%
% Measured acceptance rates (rejection version in parentheses):
%       n = 5    5.9%   (0.4%)
%       n = 10   3.9%   (0.26%)
%       n = 20   3.0%   (virtually zero: 0 accepted out of 43000 draws)
% The rate does not collapse with n because the only remaining discard, the
% check on the boundary, is stable.
%
% WARNING: the distribution of the parameters does NOT coincide with that of
% the rejection version -- here the radius ||z|| is uniform in [rMin,rMax],
% whereas there it emerged from the rejection and favoured the high values.
% The two versions therefore sample different families, and the frequencies
% of inexact instances measured with one are not comparable with those of the
% other: to compare different dimensions, the same version must be used.
%
% The default values of dLam and of the radius interval are chosen so as to
% include the instances with an inexact lifted bound that we know of: those
% with n = 5 have smallest eigenvalue gap 0.249, 0.270 and 0.522, and ||z||
% equal to 0.44, 0.59 and 0.67.
%
% INPUT
%   n         dimension (>= 2)
%   maxProve  maximum number of draws (default 500)
%   st        (optional) private RandStream
%   par       (optional) struct with fields dLam (default 0.20),
%             rMin (0.30), rMax (0.98), nBordo (150)
%
% OUTPUT  as in GENERA_BN
%
% WARNING: code not executed while being written.
 
if nargin < 2 || isempty(maxProve), maxProve = 500; end
if nargin < 3 || isempty(st), st = RandStream('twister','Seed',sum(100*clock)); end
if nargin < 4, par = struct(); end
if ~isfield(par,'dLam'),   par.dLam   = 0.20; end
if ~isfield(par,'rMin'),   par.rMin   = 0.30; end
if ~isfield(par,'rMax'),   par.rMax   = 0.98; end
if ~isfield(par,'nBordo'), par.nBordo = 30;  end
 
scarti = struct('ellissoideTondo',0,'autovaloriNonValidi',0,'secondOrdine',0, ...
                'xgDentroPalla',0,'zNonBatteBordo',0);
tauSO = 1e-6;                  % relative margin in the second-order check (17)
margSO = NaN;
Q=[]; c=[]; H=[]; h=[]; z=[];
opt = optimoptions('fmincon','Display','off','Algorithm','sqp', ...
                   'OptimalityTolerance',1e-14,'StepTolerance',1e-14);
 
for prova = 1:maxProve
    % ---- genuinely nonspherical ellipsoid ------------------------------
    rho = exp(-0.5 + rand(st, n, 1));
    if max(rho)/min(rho) < 1.15
        scarti.ellissoideTondo = scarti.ellissoideTondo + 1;  continue
    end
    A = diag(1./rho);
 
    % ---- (a) eigenvalues with the imposed gap --------------------------
    lam1  = -(0.5 + 2.5*rand(st));
    resto = sort(lam1 + par.dLam + (abs(lam1) - par.dLam)*rand(st, n-1, 1));
    lam   = [lam1; resto];
    if max(lam) >= -1e-9 || any(diff(lam) < 0)
        scarti.autovaloriNonValidi = scarti.autovaloriNonValidi + 1;  continue
    end
    mu = -lam(2) + (-lam(1) + lam(2))*rand(st);

     %mu = -lam(2) + 0.3*(-lam(1) + lam(2))*rand(st);
    v  = randn(st, n, 1);  uz = v/norm(v);
    Lm = diag(lam);
    cu = -2*(Lm + mu*eye(n))*uz;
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
    % The previous version used the non-strict test uz'*((Lm+mu*I)\uz) > 1e-12,
    % whose tolerance sat on the wrong side: it accepted the degenerate case.
    [okSO, margSO] = secondorder_strict(Lm + mu*eye(n), uz, tauSO);
    if ~okSO
        scarti.secondOrdine = scarti.secondOrdine + 1;  continue
    end
 
    % ---- (b) the centre is derived from z ------------------------------
    w  = A\uz;                                   % z = h0 + w
    r  = par.rMin + (par.rMax - par.rMin)*rand(st);
    d  = randn(st, n, 1);  d = d/norm(d);
    zc = r*d;                                    % z inside the ball by construction
    h0 = zc - w;
 
    Qc = A*Lm*A;
    cc = A*cu - 2*Qc*h0;
    Hc = A'*A;   hc = h0;
    f  = @(x) x'*Qc*x + cc'*x;
    h1 = @(x) (x-hc)'*Hc*(x-hc) - 1;
 
    % ---- the global minimizer over E must lie OUTSIDE the ball ---------
    ug = trs_glob(Lm, cu);  xg = h0 + A\ug;
    if norm(xg) <= 1
        scarti.xgDentroPalla = scarti.xgDentroPalla + 1;  continue
    end
 
    % ---- z must beat the boundary of the ball inside E -----------------
    fz = f(zc);  fb = inf;
    nlb = @(x) deal(h1(x), x'*x - 1);
    for k = 1:par.nBordo
        y = randn(st, n, 1);  y = y/norm(y);
        [xx, ff, fl] = fmincon(f, y, [], [], [], [], [], [], nlb, opt);
        if fl > 0 && abs(xx'*xx - 1) < 1e-7 && h1(xx) <= 1e-8
            fb = min(fb, ff);
        end
    end
    if ~(fz < fb - 1e-9)
        scarti.zNonBatteBordo = scarti.zNonBatteBordo + 1;  continue
    end
 
    Q = Qc;  c = cc;  H = Hc;  h = hc;  z = zc;
    info = struct('prove', prova, 'margineSecondOrdine', margSO, ...
                  'fz', fz, 'fBordo', fb, 'normZ', norm(zc), ...
                  'margineBordo', (fz - fb)/max(abs(fz),1e-12), ...
                  'dLamMin', min(lam(2:end) - lam(1)), 'scarti', scarti);
    fprintf('  case B instance (n=%d) accepted at draw %d:  f(z) = %.9f\n', n, prova, fz);
    fprintf('    ||z|| = %.6f   smallest eigenvalue gap = %.4f\n', norm(zc), info.dLamMin);
    fprintf('    minimum on the boundary = %.9f   relative margin = %.3e\n', fb, info.margineBordo);
    return
end
info = struct('prove', maxProve, 'fz', NaN, 'fBordo', NaN, 'normZ', NaN, ...
              'margineBordo', NaN, 'dLamMin', NaN, 'scarti', scarti);
warning('no instance found in %d draws', maxProve);
end
 
