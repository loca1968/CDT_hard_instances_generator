%CALIBRATION  The two robustness checks on the thresholds of the rule.
%
% 1. Sensitivity: how the accuracy moves when tau is changed by up to a
%    factor of three around the adopted value.
% 2. Leave-one-dimension-out: tau is recalibrated on three dimensions and
%    evaluated on the fourth. On each fold the optimum is not a single value
%    but an interval of equally accurate ones; what is reported is the worst
%    case over that interval, so that the figure does not depend on how ties
%    are broken.
%
% Requires the .mat files of experiments/run_generator_A.m.

setup_path;

NS = [20 30 40 50];
G  = cell(1, numel(NS));
for i = 1:numel(NS)
    S = load(sprintf('results/genA_n%d.mat', NS(i)));
    R = S.R;  G{i} = R(~isnan([R.lb2cut]) & ~isnan([R.shor]));
end
ALL = [G{:}];

for cfg = {{1e-4, 5e-4}, {1e-3, 1.5e-3}}
    tol = cfg{1}{1};  tau0 = cfg{1}{2};
    fprintf('\n=== tolerance %.0e,  adopted tau = %.1e ===\n', tol, tau0);

    grid = logspace(log10(tau0/3), log10(tau0*3), 400);
    a = arrayfun(@(t) acc(ALL, t, tol), grid);
    fprintf('  within a factor of three of tau: accuracy from %.1f%% to %.1f%%\n', ...
            100*min(a), 100*max(a));

    gridF = logspace(-6, -1, 4000);
    lo = inf;  hi = -inf;  worst = zeros(1, numel(NS));  w = zeros(1, numel(NS));
    for i = 1:numel(NS)
        tr = [G{setdiff(1:numel(NS), i)}];
        at = arrayfun(@(t) acc(tr, t, tol), gridF);
        opt = gridF(at >= max(at) - 1e-12);
        lo = min(lo, min(opt));  hi = max(hi, max(opt));
        ho = arrayfun(@(t) acc(G{i}, t, tol), opt);
        worst(i) = min(ho);  w(i) = numel(G{i});
    end
    fprintf('  leave-one-dimension-out, worst case over the optimal interval: %.1f%%\n', ...
            100*sum(worst.*w)/sum(w));
    fprintf('  recalibrated thresholds within [%.1e, %.1e]   (adopted %.1e: %s)\n', ...
            lo, hi, tau0, ternary(lo <= tau0 && tau0 <= hi, 'inside', 'OUTSIDE'));
end

function a = acc(R, tau, tol)
easy = prediction_rule(R, 1e-2, tau);
g2   = ([R.pstar] - [R.lb2cut])./abs([R.pstar]);
a    = mean(easy == (g2 < tol));
end
