function lmin = estremo_psd(B, Q, H, mu0)
% The smallest lambda >= 0 for which  B'(2(Q+lambda H) + 2 mu0 I) B >= 0.
% Since A0 = B'(2Q+2mu0 I)B and B0 = 2 B'H B do not depend on lambda, the
% condition is A0 + lambda B0 >= 0, that is lambda >= max(-eig(A0,B0)).
% This avoids one spectral decomposition per grid point.
if isempty(B), lmin = 0; return, end
n  = size(B,1);
A0 = B'*(2*Q + 2*mu0*eye(n))*B;   A0 = (A0 + A0')/2;
B0 = B'*(2*H)*B;                  B0 = (B0 + B0')/2;
lmin = max([max(-eig(A0, B0)); 0]);
end

% =========================================================================
