function [Q, c, H, h, X0, info] = istanze_n2(k)
% ISTANZE_N2  The twenty instances with n = 2 on which the lifted bound is not exact.
%
%   [Q, c, H, h, X0, info] = istanze_n2(k)    with k = 1, ..., 20
%
% Problem:  min x'Qx + c'x   s.t.  ||x||^2 <= 1,  (x-h)'H(x-h) <= 1
% Q and H are diagonal. The numbering is that of the table of Section 7
% (instances ordered by decreasing relative gap), so that "instance 1",
% "instance 4+" and so on in the text and in the figures correspond to
% istanze_n2(1), istanze_n2(4), ...
%
% Eighteen instances are of Case B: the spherical constraint is INACTIVE at
% the optimum, x* = z^E lies on dE strictly inside the ball, and k* is
% infinite. The two instances 4 and 6 (those carrying the dagger in the
% table) are of Case A, both constraints active, and have k* finite.
%
% X0   starting point for the multistart: the known optimum. In Case B the
%      optimum is the local NONGLOBAL minimizer of the trust region over E,
%      which the multistart of the driver does not generate among its candidates.
%
% NOTE ON PRECISION. Unlike ISTANZE_N5, here the data printed in the table are
% the true data: they are exact four-decimal values, not roundings. The p*
% recomputed on these data agrees with the published one to every printed
% digit (discrepancy <= 5e-07, that is the sole rounding of the table to six
% decimals), and the gap of the lifted bound is reproduced to three
% significant digits. There is therefore none of the discrepancy that affects
% the instances with n = 5.
%
% The values of p* and x* below are computed in extended precision: in Case B
% as a zero of df/dt on the parametrization of dE, in Case A as the
% intersection of the two conics. The KKT residuals are at machine level.

if nargin < 1, k = 1; end
if k < 1 || k > 20 || k ~= fix(k)
    error('istanze_n2: k must be an integer between 1 and 20 (received %g).', k);
end

%        Q11         Q22         q1          q2          H11        H22        h1         h2
DATI = [ ...
     -3.7776     -6.6779     -0.3968      4.8514     1.5421     7.2498    -0.1685     0.6461    %  1 
     -1.9157     -3.4212     -0.7186     -3.4281     1.8528     7.7542    -0.3086    -0.6901    %  2 
     -2.6617     -3.1280      0.4270     -1.1906     1.3509     2.4485     0.1261    -0.3764    %  3 
     -1.1323     -1.3250     -0.4899     -0.6596     1.4249     2.3154    -0.2725    -0.3551    %  4+
     -5.5174    -15.8463     -2.2115     19.1062     2.0040    10.2186    -0.2825     0.6992    %  5 
     -3.4704     -8.7684      1.8088     -9.7579     1.3480     4.3569     0.3225    -0.6070    %  6+
     -2.7264     -3.6958      0.7171     -2.1307     1.2472     2.7805     0.2218    -0.4613    %  7 
     -1.9829     -3.0463     -0.6886      2.1938     1.5872     5.1156    -0.2678     0.5642    %  8 
     -4.6781     -7.6099     -0.9335      4.7156     1.6116     5.0273    -0.1450     0.5544    %  9 
     -0.7893     -1.0575     -0.1173     -0.5440     1.4570     3.2641    -0.1205    -0.4659    % 10 
     -1.0313     -0.7933      0.2305     -0.0486     1.3211     1.9598     0.2075    -0.3539    % 11 
     -4.3937    -11.9130     -1.2323    -13.6150     1.9841     6.8008    -0.1619    -0.6216    % 12 
     -4.1112     -1.8004      1.3164     -1.4395     2.0675     4.9295     0.2841     0.5946    % 13 
     -2.8673     -2.9901     -1.8049      1.7531     1.2711     1.7907    -0.4005     0.3779    % 14 
     -3.6516     -3.2226     -1.0992      1.1870     2.1196     4.3811    -0.2125     0.5593    % 15 
     -2.0459     -2.4919      0.3831     -1.2478     1.6821     8.0614     0.2217    -0.6586    % 16 
     -4.1903     -5.3041      1.5074      3.8949     1.6769     4.4056     0.2815     0.5844    % 17 
     -3.7162     -5.4098     -0.6825     -2.5974     1.2720     2.7528    -0.1312    -0.4227    % 18 
     -3.7016     -3.1001     -0.7224     -0.3560     1.4300     2.2152    -0.1633    -0.3778    % 19 
     -4.0849     -6.3500     -0.8826     -5.2174     1.7471     4.2056    -0.1531    -0.5635    % 20 
];

%        x1                 x2
XS = [ ...
  +0.433750741522150  +0.892643918603125    %  1
  +0.269171102061536  -0.911908605002364    %  2
  -0.507802338911477  -0.808502115092191    %  3
  -0.999588816855810  -0.028673981530323    %  4
  +0.286176504868762  +0.884778038253794    %  5
  -0.235817338520620  -0.971797398048097    %  6
  -0.418350439649569  -0.880625756536826    %  7
  +0.376944558142570  +0.822083758454016    %  8
  +0.399015075572608  +0.876953189696872    %  9
  +0.475095687681421  -0.850633735759044    % 10
  -0.381865590553339  -0.879358380655114    % 11
  +0.402464521690488  -0.854234004624596    % 12
  -0.191140609265310  +0.923437670650709    % 13
  +0.303109933077871  +0.832900458843267    % 14
  +0.213983711553152  +0.933805811384679    % 15
  -0.428949351795231  -0.847577294017804    % 16
  -0.318231355186890  +0.884533311114232    % 17
  +0.388564337426513  -0.910997698192246    % 18
  +0.376790520146113  -0.890756096307840    % 19
  +0.318995879233975  -0.944539573325275    % 20
];

%        p*                 lifted bound       relative gap
VAL = [ ...
  -1.873294777397867  -1.882336531184251  4.8267e-03    %  1
  -0.051103106699879  -0.051297450170273  3.8030e-03    %  2
  -1.985280997026709  -1.992561388072715  3.6672e-03    %  3
  -0.623846517808615  -0.625910045053685  3.3079e-03    %  4
  +3.415014824625217  +3.403725479591976  3.3058e-03    %  5
  +0.582376239741958  +0.581431875707247  1.6216e-03    %  6
  -1.766915664108023  -1.769639332723082  1.5415e-03    %  7
  -0.796577044874087  -0.797264748597473  8.6332e-04    %  8
  -2.834304570722406  -2.836184942984215  6.6343e-04    %  9
  -0.536325014786686  -0.536622956364213  5.5552e-04    % 10
  -0.809104750696636  -0.809457529610080  4.3601e-04    % 11
  +1.729654014004801  +1.728944627376960  4.1013e-04    % 12
  -3.266375548925834  -3.267697174949995  4.0462e-04    % 13
  -1.424661985699432  -1.425117899169431  3.2002e-04    % 14
  -2.104072202461285  -2.104624063053349  2.6228e-04    % 15
  -1.273313365843197  -1.273559621220951  1.9340e-04    % 16
  -1.608813324061912  -1.609094145577910  1.7455e-04    % 17
  -2.949733893052317  -2.950235079959852  1.6991e-04    % 18
  -2.940367766970012  -2.940782887140571  1.4118e-04    % 19
  -1.434362048129926  -1.434526763137485  1.1484e-04    % 20
];

CASO = 'BBBABABBBBBBBBBBBBBB';   % A = both constraints active, B = spherical inactive

dQ = DATI(k,1:2).';  c = DATI(k,3:4).';  dH = DATI(k,5:6).';  h = DATI(k,7:8).';
Q  = diag(dQ);       H  = diag(dH);
xs = XS(k,:).';

% ---- starting points ---------------------------------------------------
% The local nonglobal minimizer of the trust region over E is added when
% available: in Case B it IS the optimum, and it is obtained by mapping E onto
% the unit ball through the change of variables of SCAMBIA_VINCOLI.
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

info = struct( ...
    'n',        2, ...
    'indice',   k, ...
    'caso',     CASO(k), ...
    'kstar',    ternary(CASO(k) == 'A', 'finite', 'infinite'), ...
    'xstar',    xs, ...
    'pstar',    VAL(k,1), ...
    'lift',     VAL(k,2), ...
    'gapRel',   VAL(k,3), ...
    'dagger',   CASO(k) == 'A');
end

% =========================================================================
