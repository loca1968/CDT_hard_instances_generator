%RUN_GENERATOR_A  Algorithm 1 across the four dimensions.
%
% Generates and evaluates instances with both constraints active at the
% optimum, for n = 20, 30, 40, 50, computing the Shor, one-cut, two-cut and
% lifted bounds and testing k* with both procedures.
%
% This is the run feeding Table 2 and the timings of Section 6. It is the
% expensive one: the lifted bound dominates the cost, about 18 seconds per
% instance at n = 50 on the machine used for the paper.
%
% With a fixed seed the whole run is reproducible. The instances are NOT the
% ones used in the paper, whose generators were seeded from the clock: what
% is reproduced is the statistics, not the individual instances. See
% docs/REPRODUCING.md.

setup_path;

NS      = [20 30 40 50];
numtest = 70;          % instances per dimension; the paper used about 65 each
seed    = 123456;

for n = NS
    fprintf('\n================ n = %d ================\n', n);
    cdt_bounds(struct('mode','A', 'n',n, 'numtest',numtest, 'seed',seed, ...
                      'lifting',1, 'oneCut',1, 'twoCut',1, ...
                      'log',  sprintf('results/genA_n%d.txt', n), ...
                      'save', sprintf('results/genA_n%d.mat', n)));
end

fprintf('\nnow run analysis/make_table2.m to build the prediction-rule table.\n');
