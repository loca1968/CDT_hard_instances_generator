function x = trs_globale(M, c)
% global minimizer of x'Mx + c'x over ||x|| <= 1 (secular equation)
[V, D] = eig((M+M')/2);  w = diag(D);  bb = V'*(-c/2);
if min(w) > 0
    x = V*(bb./w);
    if norm(x) <= 1, return, end
end
nrm = @(m) sqrt(sum((bb./(w+m)).^2));
lo = max(-min(w), 0) + 1e-13;   hi = lo + 1;
while nrm(hi) > 1, hi = lo + 2*(hi-lo); end
for i = 1:200
    m = (lo+hi)/2;
    if nrm(m) > 1, lo = m; else, hi = m; end
end
x = V*(bb./(w+hi));
if norm(x) > 1e-300, x = x/norm(x); end
end


% =========================================================================
