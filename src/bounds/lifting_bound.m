function v = lifting_bound(Q, c, a, b)
% LIFTING_BOUND  Burer's "beta" relaxation (Math. Prog. 2024) for the TTRS
%
%   min x'Qx + c'x   s.t.  ||x||^2 <= 1,  ||diag(a)x + b||^2 <= 1
%
% beta_j stands for x_j^2, so that both constraints become linear in beta.
% Shor, RLT, SOC-RLT and the pairwise Kronecker constraints are imposed.
%
% WARNING: with respect to the previous version every matrix block is
% declared semidefinite EXPLICITLY. When a matrix is built from expressions
% and YALMIP does not recognize the symmetry structurally, it reads
% "S >= 0" entrywise: the constraints are weakened and the bound drops
% below the correct value. Here every block is first symmetrized and then
% constrained through an auxiliary symmetric sdpvar, which removes the
% ambiguity.
%
% Test values:
%   instance (24): a=[16/12;13/12], b=[11/20;-1/20], Q=-(1/16)*[24 1;1 13], c=[-1;0]
%                  -> v = -0.550899217   (p* = -0.546797627, bound NOT exact)
%   instance n=5:  Q=diag(-2.963115936,-1.345156214*ones(1,4)),
%                  c=[2.747572841;0.006997281;0.003498640;0.002332427;0.001749320],
%                  a=sqrt(1.784170682)*ones(5,1), b=-a.*[0.939555347;0;0;0;0]
%                  -> v = -0.218837252   (p* = -0.218837314, bound EXACT)
% The second test is the one that matters: with two spherical constraints the
% bound is exact by theorem, so a visibly lower value signals a bug.

n = numel(c);
N = 2*n + 1;
M = sdpvar(N, N, 'symmetric');

x  = M(1, 2:n+1)';
be = M(1, n+2:N)';
X  = M(2:n+1, 2:n+1);
Z  = M(2:n+1, n+2:N);          % Z(i,j) = E[x_i beta_j]
B  = M(n+2:N, n+2:N);

a2 = a.^2;  ab = 2*a.*b;  k0 = 1 - b'*b;  e = ones(n,1);

% moments E[g_k * y], with  g1 = 1 - sum(beta),  g2 = k0 - ab'x - a2'beta
Eg1_0 = 1 - sum(be);
Eg1_x = x  - Z*e;
Eg1_b = be - B*e;
Eg2_0 = k0 - ab'*x - a2'*be;
Eg2_x = k0*x  - X*ab - Z*a2;
Eg2_b = k0*be - Z'*ab - B*a2;

C = [ psd(M), M(1,1) == 1 ];
C = [ C, Eg1_0 >= 0, Eg2_0 >= 0 ];
C = [ C, be - diag(X) >= 0 ];                                   % RSOC

% RLT between the two linear constraints
C = [ C, Eg1_0 - sum(Eg1_b) >= 0 ];
C = [ C, k0*Eg1_0 - ab'*Eg1_x - a2'*Eg1_b == 0 ];
%C = [ C, k0*Eg1_0 - ab'*Eg1_x - a2'*Eg1_b >= 0 ];
C = [ C, k0*Eg2_0 - ab'*Eg2_x - a2'*Eg2_b >= 0 ];

% SOC-RLT: g_k * (1/2, beta_j, x_j) in the RSOC cone
for j = 1:n
    C = [ C, psd([Eg1_0, Eg1_x(j); Eg1_x(j), Eg1_b(j)]) ];
    C = [ C, psd([Eg2_0, Eg2_x(j); Eg2_x(j), Eg2_b(j)]) ];
end

% Kronecker: E[ [1 x_i; x_i be_i] kron [1 x_j; x_j be_j] ] >= 0
for i = 1:n
    for j = (i+1):n
        K = [ 1,       x(j),    x(i),    X(i,j);
              x(j),    be(j),   X(i,j),  Z(i,j);
              x(i),    X(i,j),  be(i),   Z(j,i);
              X(i,j),  Z(i,j),  Z(j,i),  B(i,j) ];
        C = [ C, psd(K) ];
    end
end

obj = trace(Q*X) + c'*x;

sol = optimize(C, obj, sdpsettings('solver','mosek','verbose',0));
if sol.problem ~= 0
    warning('lifting: %s', yalmiperror(sol.problem));
end
v = value(obj);



end

% =========================================================================
