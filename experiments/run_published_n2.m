%RUN_PUBLISHED_N2  The twenty published instances with n = 2.
%
% Recomputes p* and the lifted bound on the twenty two-dimensional instances
% of Section 7, the ones on which the lifted bound is not exact, and compares
% the relative gaps with the published ones.
%
% The instance data are shipped verbatim in data/istanze_n2.m, so this script
% is EXACTLY reproducible: it depends on no random draw.
%
% Expected: twenty rows whose relative gaps match the table of Section 7 to
% three significant digits, from 4.83e-03 down to 1.15e-04.

setup_path;

R = cdt_bounds(struct('mode','N2', 'numtest',20, ...
                      'lifting',1, 'oneCut',0, 'twoCut',0, ...
                      'log','results/published_n2.txt', ...
                      'save','results/published_n2.mat'));

fprintf('\n%4s  %-16s %-16s %-11s %-11s %-7s\n', ...
        'k','p* recomputed','lifting','gap','gap published','match');
for k = 1:numel(R)
    [~,~,~,~,~,info] = istanze_n2(k);
    gap = (R(k).pstar - R(k).lifting)/abs(R(k).pstar);
    ok  = abs(gap - info.gapRel)/info.gapRel < 5e-3;
    fprintf('%4d  %-16.9f %-16.9f %-11.4e %-11.4e %-7s\n', ...
            k, R(k).pstar, R(k).lifting, gap, info.gapRel, ternary(ok,'yes','NO'));
end
