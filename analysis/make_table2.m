%MAKE_TABLE2  Accuracy of the prediction rule, as in Table 2.
%
% Loads the .mat files produced by experiments/run_generator_A.m and reports,
% for each dimension and for the pooled sample, the accuracy of the rule
% against the base rate, at the two tolerance levels. It also lists the
% instances the rule misclassifies as easy, with the gap the two-cut bound
% leaves on them, which is the quantity that matters when the rule is wrong.
%
% The thresholds are the ones adopted in the paper. They were calibrated on
% these same instances, so the accuracies are in-sample; analysis/calibration.m
% runs the two robustness checks reported in the paper.

setup_path;

NS  = [20 30 40 50];
TOL = [1e-4 1e-3];
TAU = [5e-4 1.5e-3];
TH0 = 1e-2;

G = cell(1, numel(NS));
for i = 1:numel(NS)
    f = sprintf('results/genA_n%d.mat', NS(i));
    if ~exist(f, 'file')
        error('make_table2:missing', ...
              '%s not found: run experiments/run_generator_A.m first.', f);
    end
    S = load(f);
    R = S.R;
    G{i} = R(~isnan([R.lb2cut]) & ~isnan([R.shor]));   % fully evaluated only
end
ALL = [G{:}];

for t = 1:numel(TOL)
    fprintf('\n=== tolerance %.0e,  tau = %.1e,  th0 = %.0e ===\n', ...
            TOL(t), TAU(t), TH0);
    fprintf('%6s %10s %10s %8s\n', 'n', 'accuracy', 'base rate', 'count');
    for i = 1:numel(NS)
        [a, b] = tab_accuracy(G{i}, TH0, TAU(t), TOL(t));
        fprintf('%6d %9.1f%% %9.1f%% %8d\n', NS(i), 100*a, 100*b, numel(G{i}));
    end
    [a, b] = tab_accuracy(ALL, TH0, TAU(t), TOL(t));
    fprintf('%6s %9.1f%% %9.1f%% %8d\n', 'all', 100*a, 100*b, numel(ALL));

    easy = prediction_rule(ALL, TH0, TAU(t));
    g2   = ([ALL.pstar] - [ALL.lb2cut]) ./ abs([ALL.pstar]);
    bad  = find(easy & ~(g2 < TOL(t)));
    fprintf('  misclassified as easy: %d', numel(bad));
    if ~isempty(bad)
        fprintf('   gaps left by lb_2cut: %s', sprintf('%.1e ', sort(g2(bad))));
    end
    fprintf('\n');
end

function [acc, base] = tab_accuracy(R, th0, tau, tol)
easy      = prediction_rule(R, th0, tau);
g2        = ([R.pstar] - [R.lb2cut]) ./ abs([R.pstar]);
true_easy = g2 < tol;
acc       = mean(easy == true_easy);
base      = max(mean(true_easy), 1 - mean(true_easy));
end
