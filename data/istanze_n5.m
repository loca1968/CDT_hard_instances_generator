function [Q, c, H, h, X0, info] = istanze_n5(k)
% ISTANZE_N5  The three instances with n = 5 on which the lifted bound is not exact.
%
%   [Q, c, H, h, X0, info] = istanze_n5(k)    with k = 1, 2, 3
%
% Problem:  min x'Qx + c'x   s.t.  ||x||^2 <= 1,  (x-h)'H(x-h) <= 1
% Q and H are diagonal. In all three the spherical constraint is INACTIVE at
% the optimum (Case B) and k* = infinite.
%
% X0   starting point for the multistart: the known optimum. In Case B the
%      optimum is the local NONGLOBAL minimizer of the trust region over E,
%      which the multistart of the driver does not generate among its
%      candidates (it adds the TRS minimizers on the BALL alone, useless here).
%
% info reports, for each instance, the published values and those obtained by
%      rerunning the computation on the data below: see the note on rounding
%      at the end.
%
% NOTE ON ROUNDING. The data are those printed in the table of Section 7,
% that is rounded to four decimals: they are not the original instance, but a
% perturbation of it of order 5e-5 on every entry. Since the table now reports
% the values recomputed on these very data, the numbers below agree with the
%
% published ones, and the fields pstarArrotondato, liftArrotondato and
% gapArrotondato are the ones to compare against the paper:
%        k      p* in the table   p* of the original instance   published gap
%        1      -1.495008917      -1.495273213                  1.37e-03
%
%        2      -2.282890279      -2.283029972                  4.04e-04
%        3      -1.019540586      -1.019617637                  1.54e-02
% What is lost is only the link with the original full-precision instance,
% whose p* differed by up to 2.6e-04, about a fifth of the gap on instance 1
% and a third of it on instance 2. If the full-precision data are still
% recoverable, by rerunning the generator with the same seed, use those.

if nargin < 1, k = 1; end

switch k
    case 1
        dQ = [-6.6345; -2.1365; -1.4260; -2.1653; -2.1893];
        c  = [ 5.6119;  0.6629; -0.0123;  0.5863; -0.8084];
        dH = [ 2.4178;  0.8564;  0.6321;  1.1107;  2.2676];
        h  = [ 0.4390;  0.1319;  0.0228;  0.0128; -0.0190];
        xs = [-0.114853; -0.209752;  0.172551; -0.321469;  0.075121];
        info = struct('pstarPubblicato', -1.495273213, 'liftPubblicato', -1.497278031, ...
                      'gapPubblicato', 1.341e-03, ...
                      'pstarArrotondato', -1.495008917, 'liftArrotondato', -1.497050992, ...
                      'gapArrotondato', 1.366e-03);
    case 2
        dQ = [-4.5126; -0.9881; -2.4069; -1.4210; -0.2972];
        c  = [-2.3487; -0.1758; -0.4725; -0.1305; -0.2462];
        dH = [ 1.5680;  0.3789;  1.0373;  1.1290;  0.3953];
        h  = [-0.3176; -0.0837; -0.0639;  0.0442;  0.1861];
        xs = [ 0.433644;  0.188533;  0.171375;  0.125245;  0.422848];
        info = struct('pstarPubblicato', -2.283029972, 'liftPubblicato', -2.283918134, ...
                      'gapPubblicato', 3.890e-04, ...
                      'pstarArrotondato', -2.282890279, 'liftArrotondato', -2.283813703, ...
                      'gapArrotondato', 4.045e-04);
    case 3
        dQ = [-6.8677; -1.0605; -1.2320; -0.8648; -1.4256];
        c  = [ 6.2550;  0.3198;  1.5639;  0.2393; -0.8432];
        dH = [ 2.3105;  0.4328;  0.5852;  0.4685;  1.8444];
        h  = [ 0.4895;  0.1427;  0.3652;  0.1927; -0.1164];
        xs = [ 0.001348;  0.079740; -0.495175;  0.301877; -0.046807];
        info = struct('pstarPubblicato', -1.019617637, 'liftPubblicato', -1.035281011, ...
                      'gapPubblicato', 1.536e-02, ...
                      'pstarArrotondato', -1.019540586, 'liftArrotondato', -1.035254223, ...
                      'gapArrotondato', 1.541e-02);
    otherwise
        error('istanze_n5: k must be 1, 2 or 3 (received %d).', k);
end

Q = diag(dQ);
H = diag(dH);
c = c(:);  h = h(:);

% ---- starting points ---------------------------------------------------
% xs is the optimum computed on the data above. The local nonglobal minimizer
% of the trust region over E is added as well, which in Case B IS the
% optimum: it is obtained by mapping E onto the unit ball through the change
% of variables of SCAMBIA_VINCOLI and applying TRS_LOCALE_NON_GLOBALE. If one
% of the two routes fails the other remains; if both fail the driver starts alone.
X0 = xs;
try
    [Qs, cs] = scambia_vincoli(Q, c, H, h);
    u = trs_locale_non_globale(Qs, cs);
    if ~isempty(u)
        X0 = [X0, diag(1./sqrt(dH))*u + h];
    end
catch
    % scambia_vincoli / trs_locale_non_globale not on the path: only xs is used
end

PST = [-1.495008917, -2.282890279, -1.019540586];   % p* on the data below
ORG = [-1.495273213, -2.283029972, -1.019617637];   % p* of the original instance
GAP = [ 1.37e-03,     4.04e-04,     1.54e-02   ];   % published relative gap

info.n                = 5;
info.indice           = k;
info.caso             = 'B (spherical constraint inactive at the optimum)';
info.kstar            = Inf;
info.xstar            = xs;
info.pstarArrotondato = PST(k);   % value in the table, recomputed on these data
info.pstarOriginale   = ORG(k);   % value of the instance before rounding
info.gapArrotondato   = GAP(k);   % published relative gap
end
