function [ok, margin] = secondorder_strict(M, uz, tau)
%SECONDORDER_STRICT  Strict form of the second-order condition (17).
%
%   [ok, margin] = secondorder_strict(M, uz, tau)
%
% M is Lambda + mu*I, with Lambda = diag(lambda_1 < lambda_2 <= ... < 0) and
% mu in (-lambda_2, -lambda_1), so that M has exactly one negative eigenvalue;
% uz is a unit vector. For such an M, the restriction of M to uz^perp is
%
%   positive SEMIdefinite  iff  uz'*inv(M)*uz <= 0      (condition (17)),
%   positive DEFINITE      iff  uz'*inv(M)*uz <  0.
%
% Only the second one makes uz a local minimizer of u'*Lambda*u + c_u'*u on
% the unit sphere, hence the unique local nonglobal minimizer of the trust
% region subproblem on the unit ball. This routine therefore tests the strict
% inequality, with a scale-free margin: since uz'*inv(M)*uz has the dimensions
% of 1/norm(M), the quantity compared against tau is
%
%   margin = -uz'*inv(M)*uz * norm(M),
%
% which is invariant under a rescaling of the data. The test is passed when
% margin >= tau. On the twenty published instances with n = 2 the margin
% ranges from 2.0e-01 to 9.6e+00, so none of them is anywhere near the
% degenerate configuration.

if nargin < 3 || isempty(tau), tau = 1e-6; end
s      = uz.'*(M\uz);
margin = -s*norm(M);
ok     = (margin >= tau);
end
