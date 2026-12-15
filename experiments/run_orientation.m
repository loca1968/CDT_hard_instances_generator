%RUN_ORIENTATION  The remark on which constraint is dualized.
%
% Recomputes, on the same instances, the cut bounds and the finiteness of k*
% in the two orientations: the ellipsoid dualized (the convention of the
% paper, giving k1*) and the ball dualized (giving k2*).
%
% Reproduces the comparison reported in the remark on the orientation: the
% exchange changes the finiteness of k*, but not appreciably the bounds that
% are actually computed.

setup_path;

R = cdt_bounds(struct('mode','A', 'n',50, 'numtest',10, 'seed',123456, ...
                      'swap',1, 'lifting',1, ...
                      'log','results/orientation_n50.txt', ...
                      'save','results/orientation_n50.mat'));

fprintf('\n%4s  %-10s %-10s\n','iter','k1*','k2*');
for k = 1:numel(R)
    fprintf('%4d  %-10s\n', k, ternary(R(k).kinf,'infinite','finite'));
end
fprintf(['\nThe two orientations are compared line by line in the log:\n' ...
         '  "rel gap lb2cut : direct ...   swapped ..."\n']);
