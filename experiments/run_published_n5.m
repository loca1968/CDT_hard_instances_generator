%RUN_PUBLISHED_N5  The three published instances with n = 5.
%
% Same as RUN_PUBLISHED_N2 for the three five-dimensional instances of
% Section 7. Exactly reproducible: no random draw is involved.
%
% Note on precision. The data of these three instances are the four-decimal
% values printed in the paper, which are a perturbation of order 5e-5 of the
% instances originally generated. The table of the paper reports the values
% recomputed on the printed data, so they agree; see the header of
% data/istanze_n5.m.

setup_path;

R = cdt_bounds(struct('mode','N5', 'numtest',3, ...
                      'lifting',1, 'oneCut',0, 'twoCut',0, ...
                      'log','results/published_n5.txt', ...
                      'save','results/published_n5.mat'));

for k = 1:numel(R)
    [~,~,~,~,~,info] = istanze_n5(k);
    gap = (R(k).pstar - R(k).lifting)/abs(R(k).pstar);
    fprintf('%d:  p* = %.9f (table %.9f)   gap = %.4e (table %.4e)\n', ...
            k, R(k).pstar, info.pstarArrotondato, gap, info.gapArrotondato);
end
