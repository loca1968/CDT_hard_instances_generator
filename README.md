# Evaluating and generating hard instances for the CDT problem
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25243101.svg)](https://doi.org/10.5281/zenodo.25243101)
Replication code for

> L. Consolini and M. Locatelli,
> *Evaluating and generating hard instances for the CDT problem.*

The CDT problem minimises a nonconvex quadratic over the intersection of the
unit ball with an ellipsoid,

```
p* = min  x'Qx + q'x     s.t.   ||x||^2 <= 1,   (x-h)'H(x-h) <= 1
```

The paper proposes mechanisms to measure how hard an instance is, two
generators of hard instances, and a rule that predicts whether the cheap
two-cut bound will suffice or the expensive lifted bound is needed. This
repository contains the generators, the bounds, the hardness tests, the
published instances, and scripts that reproduce each table.

## Requirements

| | |
|---|---|
| MATLAB | R2019b or later (tested with the Optimization Toolbox for `fmincon`) |
| [YALMIP](https://yalmip.github.io/) | modelling layer for the conic bounds |
| [MOSEK](https://www.mosek.com/) | conic solver, called through YALMIP; a free academic licence is available |
| SNOPT | **optional**, see below |

SNOPT is used only by `opts.elleMode = 'snopt'`, the setting that reproduces
the runs of the paper. It computes a quantity that `opts.elleMode = 'trs'`
obtains exactly and with no external solver. Everything in the repository
runs without SNOPT; see `docs/CHANGES.md`.

## Quick start

```matlab
setup_path                    % once per session, from the repository root
run_published_n2              % the twenty published instances with n = 2
```

That script needs no random draw and no generator: it loads the twenty
two-dimensional instances on which the lifted bound is not exact, recomputes
`p*` and the lifted bound, and checks the relative gaps against the published
ones. It is the fastest way to verify that the installation is sound.

## What is exactly reproducible, and what is not

**Exactly reproducible.** The published instances are shipped as data, in
`data/istanze_n2.m` (twenty instances, `n = 2`) and `data/istanze_n5.m`
(three instances, `n = 5`), with their optima computed in extended
precision. Everything the paper says about them — values, gaps, active sets,
finiteness of `k*` — can be recomputed exactly.

**Reproducible given a seed.** The generated samples are random. The version
of the code used for the paper seeded every generator from the clock, so the
individual instances behind the aggregate tables cannot be recovered. In this
repository the driver builds one `RandStream` from `opts.seed` and hands it to
the generators, so a run is reproducible from its seed. What a reader
reproduces is therefore *a* sample with the same distribution, not the
authors' sample: the statistics should agree within sampling error, the
individual instances will differ. This is stated explicitly rather than
papered over; see `docs/REPRODUCING.md`.

**Machine dependent.** Timings depend on the machine and on the MOSEK
version. The ratios between the costs of the different bounds are stable; the
absolute seconds are not.

## Layout

```
src/cdt_bounds.m      driver: generates, bounds, tests k*, returns a table
src/bounds/           lifted bound, SEP, SOC-RLT, one-cut and two-cut bounds
src/conditions/       conditions (C0)-(C2), the grid test and the one-point test
src/generators/       Algorithm 1 and Algorithm 2, and their variants
src/trs/              trust region subproblems, multistart for the incumbent
src/util/             exchange of the two constraints, small helpers
data/                 the published instances
experiments/          one script per object of the paper
analysis/             prediction rule, Table 2, threshold calibration
results/              logs and .mat files produced by the scripts
docs/                 REPRODUCING.md, CHANGES.md
```

The entry point is `cdt_bounds`, called with a struct of options; `help
cdt_bounds` lists them. The scripts under `experiments/` are thin wrappers
that call it with the options of a given table.

## Licence and citation

MIT, see `LICENSE`. For the citation see `CITATION.cff`.
