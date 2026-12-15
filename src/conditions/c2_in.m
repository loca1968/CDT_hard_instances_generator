function [ok, hz] = c2_in(l, Q, c, H, h, Hh, ps)
% Condition (C2) at a single lambda, together with h1(z(lambda)).
hz = NaN;
z  = trs_locale_non_globale(Q + l*H, c - 2*l*Hh);
if isempty(z)
    ok = true;                                     % z does not exist: (C2) holds
else
    hz = (z-h)'*H*(z-h) - 1;
    ok = (hz > 1e-9) || (z'*Q*z + c'*z + l*hz >= ps - 1e-9);
end
end

% =========================================================================
