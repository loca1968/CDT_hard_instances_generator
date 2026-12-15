function [ok, val, wit] = c2_val(l, Q, c, H, h, Hh, ps, tol)
% Evaluates in closed form  Lag_min(lambda) = min{ L(x,lambda) : x in Sn cap E }
% and returns the outcome of (C2), the value and the point attaining it.
%
% A minimizer lies on dE, where h1 = 0 and L = f >= p* with equality at x*,
% or in int(E), and then it is a local minimizer of L(.,lambda) over the ball
% alone, hence by Martinez it coincides with x_g(lambda) or with z(lambda).
%   Lag_min(lambda) = min{ p*, L(x,lambda) : x in {x_g, z} cap E }.
% No CDT has to be solved, and hypothesis (C0) is not needed: x_g appears as
% an explicit candidate instead of being excluded beforehand.
if nargin < 8, tol = 1e-9; end
M  = Q + l*H;
g  = c - 2*l*Hh;
k0 = h'*H*h - 1;
val = ps;  wit = [];
cand = {trs_global(M, g), trs_locale_non_globale(M, g)};
for k = 1:numel(cand)
    x = cand{k};
    if isempty(x), continue; end
    if (x-h)'*H*(x-h) - 1 <= tol                    % x feasible for E
        v = x'*M*x + g'*x + l*k0;                   % = L(x,lambda)
        if v < val, val = v;  wit = x; end
    end
end
ok = (val >= ps - tol);
end

% =========================================================================
