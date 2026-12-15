function [kinf, info] = condizioni1(Q, c, H, h, xs, ps)
% CONDIZIONI1  Test of Condition 6 along Theorem 14: no grid at all.
%
% (C2) is antimonotone (Lemma 13), hence it holds exactly on an interval
% [0, lambda_c]; (C1) is confined to [lambda_min, mu1]. The admissible set is
% therefore always an interval, and
%     k* = infinite  <=>  (C2) fails at lambda_min,
%     k* < infinite  <=>  lambda_c > lambda_min,
% in the second case certified by any interior point of
% (lambda_min, min{mu1, lambda_c}), where the SUFFICIENT form of (C1) holds.
%
% The cost is one generalized eigenvalue problem for lambda_min plus a few
% evaluations of (C2), each a single secular equation: no CDT to solve and no
% grid of lambda values.
%
% OUTPUT
%   kinf   true if k* = infinite
%   info   struct: caso, mu0, mu1, resKKT, lamMin, lamC, lamCert, testimone,
%          margine (Lag_min(lambda) - p* at the point tested), nC2, ramo, tempo.
%          'testimone' is the feasible point violating (C2), that is the
%          second half of the certificate of k* = infinite.
t0 = tic;
tolAtt = 1e-6;    % activity of the spherical constraint at x*
tolIn  = 1e-7;    % inactivity of the dualized constraint at x*
tolVal = 1e-9;    % comparisons of values and of semidefiniteness
tolLam = 1e-9;    % final width of the bisection on lambda_c

n  = numel(c);
g  = 2*Q*xs + c;
gh = 2*H*(xs - h);
Hh = H*h;
attSfera = abs(norm(xs) - 1) < tolAtt;
if attSfera                                   % case A: both constraints active
    Amat = [2*xs, gh];
    mu   = Amat \ (-g);
    mu0  = mu(1);  mu1 = mu(2);
    res  = norm(Amat*mu + g);
    P = null(xs');                            % basis of T
    W = null([xs, gh]');                      % basis of C
else                                          % case B: spherical constraint inactive
    mu0 = 0;
    mu1 = -(g'*gh)/(gh'*gh);
    res = norm(g + mu1*gh);
    P = eye(n);
    W = null(gh');
end
info = struct('caso', ternary(attSfera,'A','B'), 'mu0', mu0, 'mu1', mu1, ...
              'resKKT', res, 'lamMin', NaN, 'lamC', NaN, 'lamCert', NaN, ...
              'testimone', [], 'margine', NaN, 'nC2', 0, 'ramo', '', 'tempo', NaN);

% ---- dualized constraint inactive at x*: Remark 14, 0 is the only candidate -
h1xs = (xs - h)'*H*(xs - h) - 1;
if (h1xs < -tolIn) || (mu1 < tolIn)
    info.ramo = 'Osservazione 14 (mu1 = 0)';
    xg0 = trs_global(Q, c);
    c0  = ((xg0-h)'*H*(xg0-h) - 1 > tolVal);
    c1  = (estremo_psd(P, Q, H, mu0) <= tolVal);
    [c2, val, wit] = c2_val(0, Q, c, H, h, Hh, ps, tolVal);
    info.nC2 = 1;  info.lamCert = 0;  info.margine = val - ps;
    if ~c2, info.testimone = wit; end
    kinf = ~(c0 && c1 && c2);
    info.tempo = toc(t0);
    return
end

lamMin = estremo_psd(W, Q, H, mu0);
info.lamMin = lamMin;

% ---- Lambda_b empty: (C1) can hold only at mu1, case (a) -------------------
if lamMin >= mu1 - tolVal
    info.ramo = 'Lambda_b empty (only lambda = mu1)';
    c1 = (estremo_psd(P, Q, H, mu0) <= mu1 + tolVal);
    [c2, val, wit] = c2_val(mu1, Q, c, H, h, Hh, ps, tolVal);
    info.nC2 = 1;  info.lamCert = mu1;  info.margine = val - ps;
    if ~c2, info.testimone = wit; end
    kinf = ~(c1 && c2);
    info.tempo = toc(t0);
    return
end

% ---- regular case: Theorem 14 ----------------------------------------------
[c2, val, wit] = c2_val(lamMin, Q, c, H, h, Hh, ps, tolVal);
info.nC2 = 1;  info.margine = val - ps;
if ~c2                              % (C2) fails at lambda_min: Theorem 14(i)
    info.ramo = 'Teorema 14(i)';
    info.testimone = wit;
    kinf = true;
    info.tempo = toc(t0);
    return
end

% (C2) holds at lambda_min: it remains to see whether it holds further right.
mid = 0.5*(lamMin + mu1);
c2m = c2_val(mid, Q, c, H, h, Hh, ps, tolVal);
info.nC2 = info.nC2 + 1;
if c2m
    lamCok = mid;                   % (C2) holds at least up to mid: lambda_c >= mid
else                                % lambda_c lies between lamMin and mid: bisection
    a = lamMin;  b = mid;
    while (b - a) > tolLam
        m  = 0.5*(a + b);
        ok = c2_val(m, Q, c, H, h, Hh, ps, tolVal);
        info.nC2 = info.nC2 + 1;
        if ok, a = m; else, b = m; end
    end
    lamCok = a;
end
info.lamC = lamCok;
if lamCok - lamMin <= tolLam
    % limit case lambda_c = lambda_min: Theorem 14 does not decide. We stay on
    % the safe side and declare k* = infinite, so the instance goes to the lifting.
    info.ramo = 'limit case lambda_c = lambda_min (undecided)';
    kinf = false;
else
    info.ramo = 'Teorema 14(ii)';
    info.lamCert = 0.5*(lamMin + lamCok);
    kinf = false;
end
info.tempo = toc(t0);
end

% =========================================================================
