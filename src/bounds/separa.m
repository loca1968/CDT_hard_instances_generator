function [viol, aa] = separa(X, x, Hs, h)
% maximize  aa'*G*aa + 2*g0'*aa + k  on  ||aa|| = 1   (secular equation)
M  = X - h*x';
bb = Hs*(x - h);
N  = Hs*M;
G  = N'*N - x*x';
g0 = x - N'*bb;
k  = bb'*bb - 1;
[U, D] = eig((G+G')/2);  w = diag(D);  cc = U'*g0;
lm = max(w);  hi = lm + 1;
nrm = @(t) sqrt(sum((cc./(t-w)).^2));
while nrm(hi) > 1, hi = lm + 2*(hi-lm); end
lo = lm + 1e-13;
for i = 1:60
    m = (lo+hi)/2;
    if nrm(m) > 1, lo = m; else, hi = m; end
end
aa = U*(cc./(hi-w));
nn = norm(aa);
if nn > 1e-12, aa = aa/nn; else, [~,i] = max(w); aa = U(:,i); end
viol = aa'*G*aa + 2*g0'*aa + k;
end

% =========================================================================
