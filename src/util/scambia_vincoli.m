function [Qs, cs, Hs, hs, cost, Hrad] = scambia_vincoli(Q, c, H, h)
% SCAMBIA_VINCOLI  Exchanges the roles of the two CDT constraints.
%
% Starting instance:   min x'Qx + c'x   s.t.  ||x||^2 <= 1,  (x-h)'H(x-h) <= 1
% Change of variables  u = H^(1/2)(x-h),  that is  x = H^(-1/2)u + h.
%
% The ellipsoid becomes the unit ball ||u||^2 <= 1 and the ball becomes the
% ellipsoid (u-hs)'Hs(u-hs) <= 1 with
%       Hs = inv(H),      hs = -H^(1/2) h
% (the radius stays exactly 1). The transformed instance is therefore still in
% standard form and the same routines apply: the resulting cut bounds have
% however the OTHER constraint dualized, and the cuts are tangent to the
% original ball.
%
% The objective transforms into
%       f(x) = u'Qs u + cs'u + cost,
%       Qs = H^(-1/2) Q H^(-1/2),   cs = H^(-1/2)(2Qh + c),   cost = h'Qh + c'h,
% so a bound L computed on the transformed instance corresponds to the bound
% L + cost on the starting instance (and the transformed p* is p* - cost).
%
% Hrad is H^(1/2): it is needed to map a point into the exchanged coordinates,
% u = Hrad*(x - h).
%
% Requires H symmetric positive definite.

Hsym = (H + H.')/2;
[V, d] = eig(Hsym, 'vector');
if min(d) <= 0
    error('scambia_vincoli: H must be positive definite (smallest eigenvalue %g).', min(d));
end
Hrad = V*diag(sqrt(d))*V.';          % H^(1/2)
Hinv = V*diag(1./sqrt(d))*V.';       % H^(-1/2)

Qs   = Hinv*Q*Hinv;   Qs = (Qs + Qs.')/2;
cs   = Hinv*(2*Q*h + c);
Hs   = Hinv*Hinv;     Hs = (Hs + Hs.')/2;    % = inv(H)
hs   = -Hrad*h;
cost = h.'*Q*h + c.'*h;
end
