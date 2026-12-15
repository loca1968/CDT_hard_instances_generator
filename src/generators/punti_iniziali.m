function [X0, fval] = punti_iniziali(a1, b1, gamma, rho1, rho2, c, nGrid)
% PUNTI_INIZIALI  Optimal candidates for the rotationally symmetric family.
%
% For instances of the form
%   min x'Qx + c'x   s.t. ||x||^2 <= 1,  (x-h)'H(x-h) <= 1
%   Q = diag(a1, b1, ..., b1),   h = gamma*e_1,
%   H = diag(1/rho1^2, 1/rho2^2, ..., 1/rho2^2),   c = (q1, c_t)
% the problem is invariant under rotations of span(e_2,...,e_n) up to the
% transverse linear term c_t. Since Q is negative definite the minimum falls
% at an extreme point, hence on dS_n or on dE; and on each piece the transverse
% norm is FIXED by the first parameter, so that the term b1*||x_t||^2 is
% constant and the linear part is minimized by aligning x_t with -c_t.
% Everything thus reduces to two exact one-dimensional searches:
%
%   on dS_n:  f(t)   = (a1-b1)t^2 + b1 + q1*t - ||c_t||*sqrt(1-t^2),  t = x_1
%   on dE:    g(u)   = a1*x1^2 + b1*rho2^2(1-u^2) + q1*x1
%                      - ||c_t||*rho2*sqrt(1-u^2),  x1 = gamma + rho1*u
%
% each with its own feasibility constraint.
%
% The function returns the points attaining the minima of the two pieces, to be
% used as starting points for fmincon. They are far more reliable than a random
% multistart: in high dimension the two basins are narrow and the random search
% almost always finds only the wrong one.
%
% INPUT
%   a1, b1        eigenvalues of Q (a1 on the axis, b1 repeated); a1 < b1 < 0
%   gamma         abscissa of the centre of the ellipsoid
%   rho1, rho2    semiaxes of E: rho1 along e_1, rho2 transverse
%   c             n x 1 vector of the linear term; c(1) = q1, c(2:n) = c_t
%   nGrid         points of the 1-D grid (default 2e6)
%
% OUTPUT
%   X0    n x m matrix with the candidates as columns (m = 1 or 2)
%   fval  objective values at the candidates, in increasing order
%
% NOTE: if the transverse entries of H are not all equal (perturbation
% epsilon1 > 0) the reduction is no longer exact, but it remains an excellent
% starting point: it is enough to pass rho2 as the mean value.
 
if nargin < 7 || isempty(nGrid), nGrid = 2e6; end
c  = c(:);  n = numel(c);
q1 = c(1);  ct = c(2:end);  nct = norm(ct);
if nct < 1e-14
    dir = zeros(n-1,1);  dir(1) = 1;        % c_t zero: arbitrary direction
else
    dir = ct/nct;
end
 
cand = [];  vals = [];
 
% ---- piece 1: boundary of the sphere, inside E -------------------------
T   = linspace(-1, 1, nGrid)';
rt  = sqrt(max(1 - T.^2, 0));
fS  = (a1-b1)*T.^2 + b1 + q1*T - nct*rt;
okS = ((T-gamma).^2)/rho1^2 + (1-T.^2)/rho2^2 - 1 <= 1e-12;
if any(okS)
    Ts = T(okS);  Fs = fS(okS);
    [vs, is] = min(Fs);
    t = Ts(is);
    cand = [cand, [t; -sqrt(max(1-t^2,0))*dir]];  vals = [vals, vs]; %#ok<AGROW>
end
 
% ---- piece 2: boundary of the ellipsoid, inside the ball ---------------
U   = linspace(-1, 1, nGrid)';
x1  = gamma + rho1*U;
rt2 = rho2^2*(1 - U.^2);
fE  = a1*x1.^2 + b1*rt2 + q1*x1 - nct*rho2*sqrt(max(1-U.^2,0));
okE = x1.^2 + rt2 - 1 <= 1e-12;
if any(okE)
    Ue = U(okE);  Fe = fE(okE);
    [ve, ie] = min(Fe);
    u = Ue(ie);
    cand = [cand, [gamma + rho1*u; -rho2*sqrt(max(1-u^2,0))*dir]];  vals = [vals, ve]; %#ok<AGROW>
end
 
if isempty(cand)
    X0 = [];  fval = [];  return
end
[fval, ord] = sort(vals);
X0 = cand(:, ord);
end


% =========================================================================
