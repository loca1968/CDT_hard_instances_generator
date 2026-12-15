function easy = prediction_rule(R, th0, tau)
%PREDICTION_RULE  The rule of Section 6 deciding which bound to compute.
%
%   easy = prediction_rule(R, th0, tau)
%
% An instance is predicted easy, that is, the two-cut bound is expected to be
% exact within the tolerance, when either of the two relative gaps is small:
%
%   (p* - Shor)/|p*|   <  th0        [th0 = 1e-2]
%   (p* - lb_1cut)/|p*| <  tau       [tau = 5e-4 at tolerance 1e-4,
%                                     tau = 1.5e-3 at tolerance 1e-3]
%
% On an instance predicted easy one computes lb_2cut; otherwise one goes
% straight to the lifted bound.
%
% R is the struct array returned by CDT_BOUNDS.

if nargin < 2 || isempty(th0), th0 = 1e-2;  end
if nargin < 3 || isempty(tau), tau = 5e-4;  end

p    = [R.pstar];
g0   = (p - [R.shor])  ./ abs(p);
g1   = (p - [R.lb1cut])./ abs(p);
easy = (g0 < th0) | (g1 < tau);
end
