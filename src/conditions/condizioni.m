function kinf=condizioni(Q, c, H, h, xs, ps, N)
% Sets of the lambda in (0, mu1] satisfying (C0), (C1), (C2).
if nargin < 7, N = 2000; end
n  = numel(c);
g  = 2*Q*xs + c;
gh = 2*H*(xs - h);
attSfera = abs(norm(xs) - 1) < 1e-6;

if attSfera                                   % case A: both constraints active
    Amat = [2*xs, gh];
    mu   = Amat \ (-g);
    mu0  = mu(1);  mu1 = mu(2);
    res  = norm(Amat*mu + g);
    P = null(xs');                            % basis of T, dimension n-1
    W = null([xs, gh]');                      % basis of C, dimension n-2
else                                          % case B: spherical constraint inactive
    mu0 = 0;
    mu1 = -(g'*gh)/(gh'*gh);
    res = norm(g + mu1*gh);
    P = eye(n);
    W = null(gh');                            % basis of C, dimension n-1
end
fprintf('\n  case %s:  mu0 = %.6f   mu1 = %.6f   KKT residual = %.1e\n', ...
        ternary(attSfera,'A','B'), mu0, mu1, res);

% ---- dualized constraint inactive at x* (mu1 = 0): Remark 14 ------------
% The admissible set reduces to at most {0}: case (b) of (C1) requires
% lambda < mu1 and is vacuous, so everything depends on case (a), that is on
% A_L(0) >= 0 on T. The grid below starts at 1e-5 and would not see
% lambda = 0, so this configuration has to be handled separately: without it
% the function would always return k* = INFINITE. It typically shows up in
% the exchanged version of a Case B instance.
h1xs = (xs - h)'*H*(xs - h) - 1;
if (h1xs < -1e-7) || (mu1 < 1e-7)
    mu1 = 0;
    xg0    = trs_global(Q, c);                       % minimum of f over the ball
    c0zero = ((xg0-h)'*H*(xg0-h) - 1 > 1e-9);        % (C0) at 0: x_g(0) does not lie in E
    c1zero = (estremo_psd(P, Q, H, mu0) <= 1e-9);    % (C1)(a) at 0: A_L(0) >= 0 on T
    c2zero = c2_in(0, Q, c, H, h, H*h, ps);          % (C2) at 0
    kinf   = ~(c0zero && c1zero && c2zero);
    fprintf(['  mu1 = 0: l''unico lambda candidato e'' 0 (Osservazione 14).\n' ...
             '  (C0) in 0: %s   (C1)(a) in 0: %s   (C2) in 0: %s   ->  k* %s\n'], ...
            ternary(c0zero,'SI','no'), ternary(c1zero,'SI','no'), ...
            ternary(c2zero,'SI','no'), ternary(~kinf,'finite','= INFINITE'));
    return
end

% ---- dual multiplier lambda* -------------------------------------------
% (C0) holds exactly on [0, lambda*), where lambda* maximizes the dual bound:
% beyond that point x_g(lambda) enters E. (C1) has instead mu1 as an
% INTRINSIC limit, because the multiplier of the cut is gamma = mu1-lambda
% and must stay nonnegative. (C2) has no connection with mu1 at all.
% Scanning only (0, mu1] hides the true right endpoints of (C0) and (C2):
% the grid is therefore extended beyond mu1.
lamStar = max(fminbnd(@(l) -duale(Q, c, H, h, max(l,0)), 0, 50*max(mu1,1e-3)), 0);
lamMax  = max(1.5*max(mu1, lamStar), mu1*1.0001);
lam = linspace(1e-5, lamMax, N)';
iMu = find(lam <= mu1, 1, 'last');            % last index with lambda <= mu1
% ---- scan ---------------------------------------------------------------
% Three of the four spectral decompositions per point can be avoided:
%   (C0) holds exactly on [0, lambda*), so a comparison suffices;
%   (C1) is A0 + lambda*B0 >= 0 with A0, B0 independent of lambda, so it
%        reduces to lambda >= lamMinC (or lambda >= lamMinT), the endpoints
%        being computed once from a generalized eigenvalue problem;
%   (C2) is the only one needing z(lambda), hence one eig per point.
m2  = false(N,1);
hzv = nan(N,1);          % h1(z(lambda)); NaN where z does not exist

% (C0): no decomposition
m0 = lam < lamStar;

% (C1): two generalized eigenvalue problems, once and for all
lamMinT = estremo_psd(P, Q, H, mu0);
if isempty(W)
    lamMinC = 0;                              % trivial critical cone
else
    lamMinC = estremo_psd(W, Q, H, mu0);
end
m1 = (lam >= lamMinC - 1e-12) | (lam >= lamMinT - 1e-12);
m1(lam > mu1) = false;                 % beyond mu1 the construction is not admissible
fprintf('  lambda_min (on C) = %.6f   (on T) = %.6f   mu1 = %.6f\n', ...
        lamMinC, lamMinT, mu1);

% (C2): coarse grid plus bisection refinement at the transitions.
% (C2) changes state at few points (typically one or two), so there is no
% need to evaluate it on the whole fine grid: it is evaluated on a coarse
% subset, the state changes are detected and located by bisection. The number
% of calls to TRS_LOCALE_NON_GLOBALE drops from N to about NRADO plus 20 per
% transition, and the accuracy on the endpoints IMPROVES, because bisection
% locates them better than the grid step does.
%
% NOTE: hzv is filled only at the coarse nodes. If the value of
% min |h1(z(lambda))| over the whole grid is needed, raise NRADO or compute
% it separately.
Hh    = H*h;
NRADO = min(N, 500);
idx   = unique(round(linspace(1, N, NRADO)));      % indices of the coarse grid
nid   = numel(idx);
val   = false(nid,1);
for j = 1:nid
    [val(j), hzv(idx(j))] = c2_in(lam(idx(j)), Q, c, H, h, Hh, ps);
end

for j = 1:nid-1
    k1 = idx(j);  k2 = idx(j+1);
    if val(j) == val(j+1)
        m2(k1:k2) = val(j);                        % no change over the stretch
        continue
    end
    a = lam(k1);  b = lam(k2);  va = val(j);
    for it = 1:20                                  % locate the transition
        mmid = (a+b)/2;
        if c2_in(mmid, Q, c, H, h, Hh, ps) == va, a = mmid; else, b = mmid; end
    end
    sw = (a+b)/2;
    if va
        m2(k1:k2) = lam(k1:k2) <= sw;              % true to the left of sw
    else
        m2(k1:k2) = lam(k1:k2) >  sw;              % true to the right of sw
    end
end
tutte = m0 & m1 & m2;
kinf  = ~any(tutte);

% TRUE endpoints of the three conditions (without truncating at mu1)
e0 = estremo(lam, m0);  e2 = estremo(lam, m2);
fprintf('  (C0): %s        [true right endpoint: %s]\n', intervalli(lam(1:iMu), m0(1:iMu)), fmt(e0));
fprintf('  (C1): %s        [intrinsic limit: mu1 = %.6f]\n', intervalli(lam(1:iMu), m1(1:iMu)), mu1);
fprintf('  (C2): %s        [true right endpoint: %s]\n', intervalli(lam(1:iMu), m2(1:iMu)), fmt(e2));
fprintf('  lambda* = %.6f   mu1/lambda* = %.4f   (1 - mu1/lambda* = %.4f)\n', ...
        lamStar, mu1/max(lamStar,1e-12), 1 - mu1/max(lamStar,1e-12));
fprintf('  intersection: %s   ->  k* %s\n', intervalli(lam, tutte), ...
        ternary(any(tutte), 'finite', '= INFINITE'));

end


% =========================================================================
