function z = trs_locale_non_globale(M, c)
% local nonglobal minimizer (Martinez): the LARGER root of the secular norm
% in the interval (-lambda_2, -lambda_1) of the eigenvalues of M
[V, w] = eig((M+M')/2, 'vector');  [w, idx] = sort(w);  V = V(:, idx);
bb = V'*(-c/2);
lo0 = -w(2);  hi0 = -w(1);
z = [];
if hi0 - lo0 < 1e-12, return; end
nrm = @(m) sqrt(sum((bb./(w+m)).^2));
lo = lo0 + 1e-11*(hi0-lo0);  hi = hi0 - 1e-11*(hi0-lo0);
for i = 1:60                                    % ternary search for the minimum
    ma = lo + (hi-lo)/3;  mb = hi - (hi-lo)/3;  % (60 steps are enough in double
    if nrm(ma) < nrm(mb), hi = mb; else, lo = ma; end   %  precision)
end
mm = (lo+hi)/2;
if nrm(mm) >= 1, return; end                    % no root: z does not exist
l2 = mm;  r2 = hi0 - 1e-14;                     % bisection on the right branch
for i = 1:60
    md = (l2+r2)/2;
    if nrm(md) < 1, l2 = md; else, r2 = md; end
end
z = V*(bb./(w+(l2+r2)/2));
nz = norm(z);
if nz > 1e-10, z = z/nz; else, z = []; end
end

% =========================================================================
