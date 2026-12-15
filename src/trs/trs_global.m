function x = trs_global(M, c)
% global minimizer of x'Mx + c'x over ||x|| <= 1
[V, w] = eig((M+M')/2, 'vector');  bb = V'*(-c/2);
if min(w) > 0
    x = V*(bb./w);
    if norm(x) <= 1, return; end
end
lo = max(-min(w), 0) + 1e-13;  hi = lo + 1;
nrm = @(m) sqrt(sum((bb./(w+m)).^2));
while nrm(hi) > 1, hi = 2*hi; end
for i = 1:60
    m = (lo+hi)/2;
    if nrm(m) > 1, lo = m; else, hi = m; end
end
x = V*(bb./(w+hi));
if norm(x) > 1, x = x/norm(x); end
end

% =========================================================================
