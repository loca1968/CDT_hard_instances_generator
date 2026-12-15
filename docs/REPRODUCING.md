# Reproducing the results

Each object of the paper is produced by one script. Run `setup_path` once per
MATLAB session, from the root of the repository, then run the script.

| Object in the paper | Script | Cost | Exact? |
|---|---|---|---|
| Table of the twenty instances with `n = 2` (Section 7) | `experiments/run_published_n2.m` | minutes | yes |
| Table of the three instances with `n = 5` (Section 7) | `experiments/run_published_n5.m` | minutes | yes |
| Dimension study and the data behind Table 2 (Section 6) | `experiments/run_generator_A.m` | hours | given a seed |
| Table 2, accuracy of the prediction rule | `analysis/make_table2.m` | seconds | from the above |
| The two robustness checks on the thresholds | `analysis/calibration.m` | seconds | from the above |
| Remark on which constraint is dualized | `experiments/run_orientation.m` | tens of minutes | given a seed |
| Cost of the test for `k*` (Section on the one-point test) | `experiments/run_ktest_timing.m` | minutes | given a seed |

## The two kinds of result

The paper reports two kinds of number, and they replicate differently.

**Numbers attached to a named instance.** The twenty two-dimensional and the
three five-dimensional instances are shipped as data. Their optima, bounds,
gaps, active sets and `k*` are deterministic functions of those data and come
back identically on any machine, up to the tolerances of the conic solver.

Two caveats are documented in the headers of the data files. The `n = 5` data
are the four-decimal values printed in the paper, a perturbation of order
`5e-5` of the instances originally generated; the table of the paper reports
the values recomputed on the printed data, so the two agree. The `n = 2` data
are exact four-decimal values, and there the recomputed `p*` matches the
published one to every printed digit.

**Numbers aggregated over a random sample.** Accuracies, counts of instances
with `k*` infinite, average gaps and average timings are statistics over
instances drawn at random. The generators used for the paper seeded
themselves from the clock, so that sample is gone. What this repository
guarantees is that a run is reproducible *from its seed*: two people running
`run_generator_A` with the same seed and the same MATLAB version obtain the
same instances and the same numbers. Comparing against the paper means
comparing statistics, not instances.

Expect agreement of the same order as the sampling error. With roughly
sixty-five instances per dimension, an accuracy near 96% carries a standard
error of about 2.5 points; a replication landing between 92% and 99% is
consistent with the published figure, one landing at 80% is not.

## Order of the runs

`run_generator_A` writes one `.mat` per dimension into `results/`;
`make_table2` and `calibration` read them. Run the generator first.

The generator is the expensive step. The lifted bound dominates: on the
machine used for the paper it took about 18 seconds per instance at `n = 50`,
against 0.6 for the one-cut bound, 0.9 for the two cuts together, 0.2 for the
multistart and 0.005 for the test on `k*`. Four dimensions at seventy
instances each is a few hours. Lower `numtest` for a quick check; the
statistics degrade gracefully.

## Checks the code performs on itself

The driver verifies, on every instance, three things that would signal a
problem rather than a result.

- **No bound may exceed `p*`.** If one does, the multistart has not found the
  optimum, and a warning says so. Raise `nStart` in `cdt_optimum` before
  reading the gaps.
- **The two tests for `k*` must agree.** `condizioni` scans a grid of
  multipliers, `condizioni1` uses the one-point test. They are run on every
  instance and a disagreement raises a warning and saves the instance to
  `discordanza_<iter>.mat` for inspection.
- **The multistart must find a feasible point.** If it does not, the instance
  is discarded with a warning instead of propagating an empty optimum.

A clean run prints none of these warnings.

## Known numerical sensitivities

The one-point test compares `lambda_c` with `lambda_min`. When the two nearly
coincide the admissible set of multipliers is a single point, where only the
necessary form of the conditions is available; the code reports the branch it
took in `R(k).ramo` and the paper discusses the convention adopted. On the
samples examined the case never occurred.

The bisection locating `lambda_c` falls back to a longer search when
`lambda_c` sits close to `lambda_min`; it showed up on about one instance in
ten and costs twenty-odd evaluations instead of two, which is still far below
the cost of any bound.
