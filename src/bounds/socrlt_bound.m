function v = socrlt_bound(Q, c, H, h, A0, maxit,tol)
% A0  (optional) cell array of initial directions, each an n x 1 vector of
%     unit norm. If omitted, +-e_i are used.
if nargin < 6, maxit = 60; end
if nargin < 7, tol = 1e-6; end
n  = numel(c);
Hs = chol(H);
A  = num2cell([eye(n), -eye(n)], 1);        % basic directions
if nargin >= 5 && ~isempty(A0)
    for k = 1:numel(A0)
        d = A0{k}(:);
        if norm(d) > 1e-12, A{end+1} = d/norm(d); end
    end
end

% function v = socrlt_bound(Q, c, H, h, maxit, tol)
% if nargin < 5, maxit = 40; end
% if nargin < 6, tol = 1e-8; end
% n  = numel(c);
% Hs = chol(H);

X = sdpvar(n, n, 'symmetric');          % variables created ONCE only
x = sdpvar(n, 1);
C = [ [X, x; x', 1] >= 0, trace(X) <= 1, ...
      sum(sum(H.*X)) - 2*(H*h)'*x + h'*H*h <= 1 ];
for k = 1:numel(A)                      % initial directions, zbar included
    aa = A{k};
    u  = 1 - aa'*x;
    C  = [ C, cone( Hs*(x - X*aa - u*h), u ) ];
end
obj = trace(Q*X) + c'*x;
ops = sdpsettings('solver','mosek','verbose',0);

v = NaN;
for it = 1:maxit
    sol = optimize(C, obj, ops);
    if sol.problem ~= 0
        warning('SOC-RLT (iter %d): %s', it, yalmiperror(sol.problem)); break
    end
    v = value(obj);
    [viol, aa] = separa(value(X), value(x), Hs, h);

       % fprintf('    iter %2d: v = %.10f   viol = %.2e\n', it, v, viol);   % <-- here

    if viol < tol, break; end
     A{end+1} = aa;
    u = 1 - aa'*x;
    C = [ C, cone( Hs*(x - X*aa - u*h), u ) ];   % only the new cut is added
end

% fprintf('  SOC-RLT: %d iterazioni, %d direzioni, violazione residua %.2e\n', ...
%         it, numel(A), viol);
end
