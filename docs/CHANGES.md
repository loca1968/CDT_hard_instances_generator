# Differences from the code used for the paper

The numerical code is the one used for the paper. The changes below were made
to turn a working script into something a third party can run and reproduce.
They are listed so that any difference in the output can be traced.

## Changes that affect what is computed

**None**, with one exception that is off by default.

`opts.elleMode` selects how the quantity `elle` is obtained. `elle` is any
valid lower bound on the ellipsoidal functional over the ball, and it enters
only the initial `lambdamax` of `lb_optineq`.

- `'snopt'` (the default) reproduces the paper: a local solve through
  YALMIP/SNOPT. It also draws `n` random numbers per instance from the global
  stream.
- `'trs'` computes the same minimum exactly with `trs_global`, as the code
  already did in the swapped orientation, and needs no external solver.

Both give a valid bound and the same final bounds. They do **not** give the
same sequence of instances, because `'snopt'` consumes random numbers.

## Changes that make a run reproducible

The generators `genera_A`, `genera_n2`, `genera_casoB` and `genera_Bn_mirato`
accept a `RandStream`, but the driver never passed one, so each of them seeded
itself from the clock:

```matlab
if nargin < 3 || isempty(st), st = RandStream('twister','Seed',sum(100*clock)); end
```

The runs behind the aggregate tables were therefore not reproducible, not even
by the authors. The driver now builds one stream from `opts.seed` and hands it
to every generator. Passing `opts.seed = []` restores the clock-seeded
behaviour.

**`nStart`, the number of multistart rounds, became an option.** It was
hard-coded. The default, 10, is the value behind the multistart timings
reported in the paper, so the timings replicate out of the box.

One consequence is worth knowing. `cdt_optimum` draws its random starting
points from a private stream with a fixed seed, so the number of rounds does
not reshuffle the candidates, it truncates them: raising `nStart` only adds
starting points. At 10 the multistart occasionally returns no feasible point,
and the driver then discards the instance with a warning rather than
propagating an empty optimum. If that warning appears often, or if a bound
comes out above `p*`, raise `nStart`; the instances will be the same ones, the
optimum found on them possibly better.

## Changes to the structure

- The single file of about 3600 lines was split into one function per file,
  under `src/`. The bodies are byte-identical to the original: the split was
  done mechanically and checked by reassembling the pieces and comparing with
  the original file.
- The driver became a function taking a struct of options, instead of a script
  with the experiment hard-coded in its first sixty lines. `modo`, `n`,
  `numtest`, the `Comp*` flags, the seed and the name of the log file are now
  options.
- The driver returns a struct array with one entry per evaluated instance, and
  can save it to a `.mat`. Table 2 and the calibration checks are rebuilt from
  that table instead of by parsing the log.
- `clear all` was removed: inside a function it would clear the options.
- Quantities that depend on which branch is taken are reset to `NaN` at the
  top of each iteration. Before, a value could survive from the previous
  instance if a flag was turned off.
- The case of each instance, A or B, is recorded in the returned table.

## Things deliberately left alone

- `trs_global`, `trs_globale`, `trs_glob` and `trs_pallina` are four variants
  of the same computation and look like duplicates, but they are not
  interchangeable: the last three always normalise the solution to the unit
  sphere, the first does not. In every call site the objective is negative
  definite, so the minimiser is on the boundary and the difference does not
  bite, but consolidating them would be a change of behaviour and was not
  made.
- `lb_optineq`, `lb2opt_ineq` and `LBtwo` are verbatim extractions from an
  earlier code, as their headers state. They were not reformatted.
- `istanze_n5` gained three `info` fields carrying the published values
  (`pstarArrotondato`, `pstarOriginale`, `gapArrotondato`). They were already
  in the file, as a comment in the header; they are now readable from code so
  that `run_published_n5` can check against them. No computed quantity
  changed.
- `psd` shadows a function of the Signal Processing Toolbox of the same name.
  Since `setup_path` puts the repository first on the path, the local one
  wins. It was not renamed, to keep the bodies identical.
