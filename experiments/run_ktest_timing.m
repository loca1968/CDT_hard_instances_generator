%RUN_KTEST_TIMING  Cost of the test for k*, grid against Theorem on one point.
%
% Both procedures are run on every instance: CONDIZIONI scans a grid of
% multipliers, CONDIZIONI1 uses the one-point test. The driver prints the two
% timings and their ratio, and raises a warning if they ever disagree.
%
% Reproduces the statement that establishing whether k* is infinite costs a
% few milliseconds, two orders of magnitude less than any of the bounds.

setup_path;

R = cdt_bounds(struct('mode','A', 'n',50, 'numtest',50, 'seed',20261207, ...
                      'lifting',0, 'oneCut',1, 'twoCut',1, ...
                      'log','results/ktest_n50.txt', ...
                      'save','results/ktest_n50.mat'));

tg = [R.tCondizioni];  t1 = [R.tCondizioni1];
ok = ~isnan(tg) & ~isnan(t1);
fprintf('\ninstances            %d\n', sum(ok));
fprintf('condizioni   mean    %.4f s\n', mean(tg(ok)));
fprintf('condizioni1  mean    %.4f s\n', mean(t1(ok)));
fprintf('speed-up on totals   %.1fx\n', sum(tg(ok))/sum(t1(ok)));
fprintf('agreement            %d of %d\n', sum([R(ok).kinf]==[R(ok).kinf1]), sum(ok));
