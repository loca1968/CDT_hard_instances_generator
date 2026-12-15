function [v, info] = sep_bound(Q, c, a, b, lazy, tol, maxit)
% SEP_BOUND  Anstreicher-Burer SEP bound for the TTRS, full or lazy version.
%
%   min x'Qx + c'x   s.t.  ||x||^2 <= 1,  ||diag(a)x + b||^2 <= 1
%
% The Shor relaxation is strengthened by imposing Z = G*U_x in SEP(n+1,n+1),
% the cone of matrices that are sums of products y*x' of Lorentz vectors. By
% Hildebrand's description this amounts to
%     Z = Wstar(T),   T >= 0,   <T, J> = 0  for every J in A(n) kron A(n),
% where A(n) are the n x n skew-symmetric matrices. The orthogonality
% constraints are (n(n-1)/2)^2, that is 1 for n=2, 9 for n=3, 100 for n=5
% and 2025 for n=10: hence the lazy version, which adds them only when violated.
%
% WARNING: being EQUALITIES, dropping them WEAKENS the relaxation. The lazy
% loop therefore produces an INCREASING sequence of values converging to the
% SEP bound from below: the value is a valid lower bound at every iteration,
% but it coincides with the SEP bound only once no constraint is violated.
%
% INPUT
%   Q, c, a, b   instance data (a, b are n x 1 vectors)
%   lazy         true (default) for the lazy version, false for the full one
%   tol          violation threshold (default 1e-8)
%   maxit        maximum iterations of the lazy loop (default 30)
%
% OUTPUT
%   v     value of the bound
%   info  struct with .iter, .nvinc (constraints imposed), .ntot (total),
%         .violMax (largest residual violation)
%
% Test case: instance (24)  a=[16/12;13/12], b=[11/20;-1/20],
%            Q=-(1/16)*[24 1;1 13], c=[-1;0]   ->  v = -0.632844508
%
% WARNING: code not executed while being written (Mosek unavailable).
 
if nargin < 5 || isempty(lazy),  lazy  = true;  end
if nargin < 6 || isempty(tol),   tol   = 1e-8;  end
if nargin < 7 || isempty(maxit), maxit = 30;    end
 
a = a(:);  b = b(:);  c = c(:);
n = numel(c);
N = n*n;
 
A = diag(a);
 
% ---- data of the Shor relaxation in homogeneous form --------------------
Cm = zeros(n+1);  Cm(1,2:end) = c'/2;  Cm(2:end,1) = c/2;  Cm(2:end,2:end) = Q;
Bm = zeros(n+1);  Bm(1,1) = b'*b;  Bm(1,2:end) = (b'*A);  Bm(2:end,1) = A'*b;
Bm(2:end,2:end) = A'*A;
G  = zeros(n+1);  G(1,1) = 1;  G(2:end,1) = b;  G(2:end,2:end) = A;
E00 = zeros(n+1);  E00(1,1) = 1;
 
% ---- basis of the map W: Wb{k} = W_{n+1}(e_{k-1}),  k = 1..n+1 ---------
Wb = cell(n+1,1);
Wb{1} = eye(n);
Wb{2} = diag([1, -ones(1,n-1)]);
for k = 3:n+1
    S = zeros(n);  S(1,k-1) = 1;  S(k-1,1) = 1;  Wb{k} = S;
end
% K{i,j} = Wb{i} kron Wb{j}, used both for Wstar and for the inner products
K = cell(n+1, n+1);
for i = 1:n+1
    for j = 1:n+1
        K{i,j} = kron(Wb{i}, Wb{j});
    end
end
 
% ---- basis of A(n) kron A(n) -------------------------------------------
sk = {};
for i = 1:n
    for j = i+1:n
        S = zeros(n);  S(i,j) = 1;  S(j,i) = -1;  sk{end+1} = S; %#ok<AGROW>
    end
end
JB = {};
for p = 1:numel(sk)
    for q = 1:numel(sk)
        JB{end+1} = kron(sk{p}, sk{q}); %#ok<AGROW>
    end
end
ntot = numel(JB);
 
% ---- initial active set ------------------------------------------------
if lazy
    att = false(ntot,1);          % no orthogonality constraint at the start
else
    att = true(ntot,1);
    maxit = 1;
end
 
v = NaN;  violMax = inf;  it = 0;
for it = 1:maxit
    Ux = sdpvar(n+1, n+1, 'symmetric');
    T  = sdpvar(N, N, 'symmetric');
 
    Wst = sdpvar(n+1, n+1, 'full');
    for i = 1:n+1
        for j = 1:n+1
            Wst(i,j) = sum(sum(K{i,j}.*T));
        end
    end
 
    Con = [ Ux >= 0, T >= 0, Ux(1,1) == 1, ...
            sum(sum((eye(n+1)-E00).*Ux)) <= 1, ...
            sum(sum(Bm.*Ux)) <= 1, ...
            G*Ux == Wst ];
    idx = find(att);
    for k = 1:numel(idx)
        Con = [ Con, sum(sum(JB{idx(k)}.*T)) == 0 ]; %#ok<AGROW>
    end
 
    obj = sum(sum(Cm.*Ux));
    sol = optimize(Con, obj, sdpsettings('solver','mosek','verbose',0));
    if sol.problem ~= 0
        warning('SEP (iter %d): %s', it, yalmiperror(sol.problem));  break
    end
    v = value(obj);
    if ~lazy, violMax = 0; break; end
 
    % ---- separation: which equalities are violated? --------------------
    Tv = value(T);
    viol = zeros(ntot,1);
    for k = 1:ntot
        viol(k) = abs(sum(sum(JB{k}.*Tv)));
    end
    viol(att) = 0;                                % already imposed
    violMax = max(viol);
    if violMax < tol, break; end
    [~, ord] = sort(viol, 'descend');
    nadd = min(max(5, ceil(0.1*ntot)), sum(viol > tol));
    att(ord(1:nadd)) = true;                      % adds the most violated ones
end
 
info = struct('iter', it, 'nvinc', sum(att), 'ntot', ntot, 'violMax', violMax);
if lazy
    fprintf('  SEP lazy: %d iterations, %d constraints out of %d, residual violation %.2e\n', ...
            info.iter, info.nvinc, info.ntot, info.violMax);
end
end
