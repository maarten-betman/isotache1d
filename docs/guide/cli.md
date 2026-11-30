# Command line

The program is `isotache`. It has four subcommands. Each takes a case file
in TOML, described in the [case file reference](case-file.md).

```
$ isotache --help
Quasi-2D abc-isotache settlement model

Usage: isotache <COMMAND>

Commands:
  run    Solve a case, print the settlement table and write the CSV files
  check  Read and validate a case file without solving it
  mc     Monte Carlo over the soils that have a `variation` table
  fit    Calibrate soil parameters on settlement plate readings
  help   Print this message or the help of the given subcommand(s)

Options:
  -h, --help     Print help
  -V, --version  Print version
```

| Command | Purpose | Writes |
|---|---|---|
| `isotache run <CASE>` | solve the case | table on stdout, CSV files in `out/` |
| `isotache check <CASE>` | validate the case | one line on stdout |
| `isotache mc <CASE>` | Monte Carlo | tables on stdout, `montecarlo.csv` on request |
| `isotache fit <CASE> <PLATES>` | calibrate on plates | report on stdout, `fit_residuals.csv` on request |
| `isotache darcy-from-cv <CASE>` | Darcy parameters for the `cv` of a Terzaghi case | table on stdout |
| `isotache levels <CASE>` | the loads that reach the levels of a case with `level` | `[[load]]` tables on stdout |
| `isotache residual <CASE>` | the residual settlement against the target of `[design]` | table on stdout |
| `isotache design <CASE> --vary <WHAT>` | the value of one variable that meets the residual settlement target | trials and table on stdout |

When working from the source tree, `cargo run --release --` replaces
`isotache`:

```
cargo run --release -- run examples/embankment.toml
```

## run

```
Usage: isotache run [OPTIONS] <CASE>

Arguments:
  <CASE>  Case file (TOML), see examples/embankment.toml

Options:
  -o, --out <OUT>  Directory for the CSV files [default: out]
      --no-files   Print the table only, write no files
  -h, --help       Print help
```

`run` solves every vertical in `output.xs` up to the end time and prints
the settlement table: one row per vertical, one column per output time,
settlement in m with three decimals. Then it writes the result files and
prints how many.

```
$ isotache run examples/embankment.toml
   x [m]       90 d      365 d     1000 d    10000 d
   -30.0      0.004      0.013      0.028      0.113
   ...
    30.0      0.003      0.011      0.023      0.092
66 files written to out
```

The output directory is relative to the current directory, not to the case
file. It is created if needed. Existing files with the same names are
overwritten; other files in the directory are left alone.

The verticals are solved in parallel on all available cores. The result
does not depend on the number of cores.

### Files written by run

| File | Content |
|---|---|
| `settlement.csv` | settlement per vertical and output time |
| `timeseries_x<x>.csv` | every time step of the vertical at `<x>` |
| `profile_x<x>_t<t>.csv` | all cells of the vertical at `<x>` at output time `<t>` |
| `state_t<t>.csv` | with `output.state = true`: all cells of all verticals at output time `<t>` |
| `state_step<t>_before.csv`, `state_step<t>_after.csv` | with `output.state = true`: the same just before and just after the load step at `<t>` |

`<x>` and `<t>` are the numbers of the case file in their shortest form:
`timeseries_x0.csv`, `timeseries_x-10.csv`, `profile_x2.5_t365.csv`.

**settlement.csv**

| Column | Unit | Meaning |
|---|---|---|
| `x_m` | m | x of the vertical |
| `s_<t>d_m` | m | settlement at output time `<t>` days, one column per time |

**timeseries_x&lt;x&gt;.csv**

| Column | Unit | Meaning |
|---|---|---|
| `t_day` | day | time at the end of the step; the first row is t = 0 |
| `settlement_m` | m | settlement of the surface |
| `u_avg_kPa` | kPa | excess pore pressure averaged over the original cell thickness |
| `u_max_kPa` | kPa | largest excess pore pressure in the vertical |

The rows are the time steps of the calculation, up to `settings.t_end`.

**profile_x&lt;x&gt;_t&lt;t&gt;.csv**

One row per cell, top to bottom.

| Column | Unit | Meaning |
|---|---|---|
| `z0_m` | m | depth of the cell centre below the original surface at t = 0 |
| `depth_m` | m | current depth of the cell centre below the original surface |
| `u_kPa` | kPa | excess pore pressure |
| `sig_eff_kPa` | kPa | vertical effective stress |
| `eps` | - | total strain in the strain measure of the case |
| `eps_vp` | - | creep part of the strain |
| `sig_yield_kPa` | kPa | yield stress, see `settings.yield_stress` |
| `su_kPa` | kPa | undrained shear strength; empty for a soil without `shansep` |

The last two columns are only written when a soil of the case has
`shansep`. See [Undrained shear strength](../theory/strength.md).

With `strain = "linear"` the geometry in the flow terms stays fixed, but
`depth_m` still follows the settlement.

Values at output times are interpolated linearly between the two time steps
around them. This holds for the table, `settlement.csv`, the profiles and
`state_t<t>.csv`.

**state_t&lt;t&gt;.csv, state_step&lt;t&gt;_before.csv, state_step&lt;t&gt;_after.csv**

Written with `output.state = true`. A state file holds what another
calculation needs to continue from this one, for example a slope stability
calculation on the settled geometry: where the soil is, what the pore
pressure is and how strong the soil is. One row per cell, the verticals in
the order of `output.xs`, the cells from top to bottom. Numbers are written
in full.

| Column | Unit | Meaning |
|---|---|---|
| `x_m` | m | x of the vertical |
| `surface_m` | m | elevation of the original surface at this x |
| `t_day` | day | time of the state |
| `load_kPa` | kPa | load on the surface at this x and time, as given in `[[load]]`: not spread and not reduced for submergence |
| `fill_m` | m | height of the fill in place, `q / gamma_unsat` of the loads with `fill` |
| `layer` | - | position of the layer of the cell in the case file, the first `[[layer]]` is 0 |
| `soil` | - | name of its soil |
| `z0_m` | m | depth of the cell centre below the original surface at t = 0 |
| `depth_m` | m | current depth of the cell centre below the original surface |
| `y_m` | m | current elevation of the cell centre, `surface_m - depth_m` |
| `u_hydro_kPa` | kPa | initial pore pressure; the pore pressure is `u_hydro_kPa + u_kPa` |
| `u_kPa` | kPa | excess pore pressure |
| `sig_tot_kPa` | kPa | total vertical stress: initial stress plus spread load, minus the relief by submergence |
| `sig_eff_kPa` | kPa | vertical effective stress, `sig_tot_kPa - u_hydro_kPa - u_kPa` |
| `eps` | - | total strain in the strain measure of the case |
| `eps_vp` | - | creep part of the strain |
| `sig_yield_kPa` | kPa | yield stress, see `settings.yield_stress` |
| `su_kPa` | kPa | undrained shear strength; empty for a soil without `shansep` |

A load step is the start or the end of a `[[load]]` before the end time.
The time loop has a time step that ends there, so the two files of a load
step are not interpolated:

- `before` is the state at the time of the load step. A load that starts
  at that time does not act yet.
- `after` is the state at the end of the first time step after it;
  `t_day` gives that time. A load placed at once is fully in place, and
  the pore pressure has had one time step (`settings.dt0`) to drain. For a
  ramp it is the first step of the ramp, with that part of the load.

An output time just after a load step gives an interpolated state between
these two: use the `after` file for the state right after loading.

## check

```
Usage: isotache check <CASE>

Arguments:
  <CASE>  Case file (TOML)
```

`check` reads the file, converts it and applies the validation rules of the
section and the Monte Carlo settings. It does not solve anything.

```
$ isotache check examples/embankment.toml
examples/embankment.toml: ok (2 layers, 2 loads, 13 verticals, 4 output times)
```

A case that is valid but rests on an assumption gets a line that starts
with `warning:` on stderr; the exit code stays 0. There is one such
warning: Terzaghi consolidation with more than one soil and no `kv`, see
the [case file reference](case-file.md). `run`, `mc` and `fit` print the
same warning.

Some rules are applied only when a case is solved, for example that the
output lists are not empty and that the time grid is valid. They are listed
in the [case file reference](case-file.md#what-check-does-and-does-not-find).

## mc

```
Usage: isotache mc [OPTIONS] <CASE>

Arguments:
  <CASE>  Case file (TOML)

Options:
  -n, --realisations <REALISATIONS>  Number of realisations (overrides the case file)
      --seed <SEED>                  Seed of the random generator (overrides the case file)
  -o, --out <OUT>                    Write montecarlo.csv into this directory
  -h, --help                         Print help
```

`mc` runs the case many times with soil parameters drawn at random and
prints the 5 %, 50 % and 95 % quantiles of settlement per vertical and
output time. At least one soil needs a `variation` table. Without the
options, the number of realisations and the seed come from the
`[monte_carlo]` table of the case, or are 200 and 0.

For each output time one block is printed:

```
settlement [m] at 10000 days
   x [m]        P5       P50       P95
   -30.0     0.050     0.109     0.243
   ...
```

With `residual = [t1, t2]` in the case a block
`residual settlement [m] between t1 and t2 days` follows. The last line
gives the number of realisations. A further line appears when b or POP had
to be held at its limit in some realisations.

`mc` writes no file unless `--out` is given.

**montecarlo.csv**

| Column | Unit | Meaning |
|---|---|---|
| `x_m` | m | x of the vertical |
| `t_day` | day | output time, or the word `residual` |
| `p5_m`, `p50_m`, `p95_m` | m | quantiles of settlement, or of the residual settlement |

```
x_m,t_day,p5_m,p50_m,p95_m
0,90,1.35176,1.63626,1.88577
0,365,2.27117,2.53190,2.80034
0,1000,2.40169,2.67524,2.90395
0,10000,2.56603,2.85164,3.07501
0,residual,0.23433,0.29404,0.45762
```

A worked example is in [Monte Carlo](monte-carlo.md).

## fit

```
Usage: isotache fit [OPTIONS] <CASE> <PLATES>

Arguments:
  <CASE>    Case file (TOML)
  <PLATES>  Plate readings (CSV): x_m, t_day, settlement_m[, weight]

Options:
  -s, --soil <SOILS>     Soil to fit; repeat for more. Default: every soil in the case
  -p, --params <PARAMS>  What to fit per soil [default: k,pop] [possible values: k, b, c, pop]
  -o, --out <OUT>        Write fit_residuals.csv into this directory
  -h, --help             Print help (see more with '--help')
```

Values for `--params`, separated by commas:

| Value | Fits |
|---|---|
| `k` | a multiplier on `kv` and `kh` together; with `consolidation = "terzaghi"` on `cv` and `ch` |
| `b` | a multiplier on `b` (or `cr`) |
| `c` | a multiplier on `c` (or `c_alpha`) |
| `pop` | a shift of POP in kPa |

The same set of parameters is fitted for each soil given with `--soil`.
Without `--soil` these are all soils used by a layer.

```
isotache fit case.toml plates.csv
isotache fit case.toml plates.csv --soil peat --params k,b
isotache fit case.toml plates.csv -s peat -s clay -p k,pop -o fit
```

`fit` prints the fitted values, the residual before and after, and the
correlation between the parameters. It writes no file unless `--out` is
given. The case file itself is never changed.

**fit_residuals.csv**

One row per reading, in the order of the plates file.

| Column | Unit | Meaning |
|---|---|---|
| `x_m` | m | x of the plate |
| `t_day` | day | time of the reading |
| `measured_m` | m | measured settlement |
| `computed_m` | m | computed settlement with the fitted values |
| `residual_m` | m | measured minus computed |
| `weight` | - | weight of the reading |

The plates file, the report and a worked example are in
[Fitting to settlement plates](fitting.md).

## darcy-from-cv

```
Usage: isotache darcy-from-cv [OPTIONS] <CASE>

Arguments:
  <CASE>  Case file (TOML) with consolidation = "terzaghi"

Options:
  -x, --x <X>  The vertical to take the stresses from. Default: the first of output.xs
  -h, --help   Print help
```

A site report or a D-Settlement input often gives a consolidation
coefficient, while the Darcy model needs a permeability. `darcy-from-cv`
reads a case with `consolidation = "terzaghi"` and prints, for each layer
of one vertical, the `kv`, `kh` and `ck` with which the Darcy model has
that `cv` and `ch` during virgin compression:

\[
k_v = \frac{b\,\gamma_w\,c_v}{\sigma'_p}\,\text{OCR}^{a/b},
\qquad
c_k = b \ln 10
\]

with \( \sigma'_p \) and OCR of the initial state, and `kh` in the ratio of
`ch` to `cv`. This is the rule of D-Settlement for "Darcy with a
consolidation coefficient" (its user manual, equation 17.8). It does not
solve anything and changes no file.

```
$ isotache darcy-from-cv examples/terzaghi.toml -x 0
vertical at x = 0 m: Darcy parameters for the cv and ch of each layer
soil               depth [m]  s' [kPa] s'p [kPa]    kv [m/d]    kh [m/d]      ck    kv top .. base [m/d]
peat               0.00-3.00      5.94     15.94    5.580e-3    1.116e-2  0.6908    1.033e-2 .. 5.201e-3
clay              3.00-10.00     25.14     35.14    9.485e-5    9.485e-5  0.2763    2.040e-4 .. 6.205e-5
kv, kh: for the middle of the layer. ck: permeability strain modulus.
With these keys and consolidation = "darcy" the layer has its cv during virgin compression.
```

To use the result, copy `kv`, `kh` and `ck` into the soils, remove `cv`
and `ch` and set `consolidation = "darcy"`. Three things to know:

- **One value per soil.** The formula depends on the stress, so on the
  depth. D-Settlement applies it at every depth; a case file has one `kv`
  per soil, and the command gives that of the middle of the layer. The
  last column shows the values for the top and the bottom cell. Where
  they differ much, split the layer into two or three soils.
- **The two models are still not the same.** Below the preconsolidation
  stress the Darcy model is stiffer and consolidates faster than `cv`
  says; the Terzaghi model uses `cv` everywhere.
- **`ck` at the surface.** `ck` is rejected for a soil with `ocr` or
  `t_age` in a layer at the surface. The command prints a note for such a
  layer. Give that soil a `pop`.

## levels

```
isotache levels examples/levels.toml
```

For a case with loads that give a `level`
([Fill placed to a level](case-file.md#fill-placed-to-a-level)). Every
command fits the thickness of the fill when it reads such a case, and
says so on stderr; `check` does too, so it takes as long as the fit.
`levels` prints what was found: per stage the largest thickness and the
largest settlement at the time the level holds, and the loads as
`[[load]]` tables with `points`.

```
# 10 runs of the settlement model; the settlement changed 0.0005 m in the last one
# stage 1: fill up to 6.108 m thick, on ground that has settled up to 2.608 m when the level holds
# stage 2: fill up to 6.073 m thick, on ground that has settled up to 2.815 m when the level holds

# stage 1, fill
[[load]]
time = 0.0
t_end = 60.0
points = [[-15.501, 0.0], [-15.5, 9.8667], [-13.4002, 37.6937], ...]
fill = { gamma_unsat = 18.0, gamma_sat = 20.0 }
```

In the example a surcharge of 3.5 m above ground level after one year
takes 6.1 m of fill, because the ground settles 2.6 m in that year. The thickness of stage 2 is the largest in the section after it: 6.07 m just beside the graded crest, 5.8 m on it. A load goes to zero 1 mm outside the two ends of its level.
Paste the tables in place of the loads with `level` to run the case
without the fit, or to change the loads by hand. A test holds that the
pasted case gives the same settlement.

`mc` and `fit` fit the levels once, on the case as it is in the file,
and keep those loads for every realisation and every trial.

## residual and design

For a case with a [`[design]` table](case-file.md#design).

```
isotache residual examples/levels.toml
```

```
settlement between day 375 and day 10000 (at most 0.200 m)
   x [m]  at start [m]    at end [m]  residual [m]
    -5.0         2.482         2.704         0.222  too much
     0.0         2.598         2.801         0.203  too much
     5.0         2.575         2.799         0.224  too much
largest: 0.224 m, above the target
```

The example does not meet its target of 0.20 m. `design` changes one
thing until it does:

```
isotache design examples/levels.toml --vary level --load 1 --min 3.2 --max 6.0
```

```
                     level of load 1 [m]  largest residual settlement [m]
                                  3.2000  0.2568
                                  6.0000  0.0640
                                  4.0245  0.1759
                                  3.7789  0.1974
                                  3.4895  0.2254
                                  3.7516  0.1999

the residual settlement is 0.200 m with: level of load 1 [m] = 3.7516
```

followed by the table of `residual` for that value. A surcharge to
+3.75 m in place of +3.5 m meets the target.

| `--vary` | Changes | Needs |
|---|---|---|
| `level` | the level of the highest points of `level` of one load; the other points stay | `--load` |
| `spacing` | `drains.spacing` | |
| `install` | `drains.t_install` | |
| `wait` | a delay: every time of the case at or after the start of one load moves by it | `--load` |

- `--load N` is the number of the `[[load]]` table in the file, 1 for
  the first.
- `--min` and `--max` are the lowest and the highest value to try. Both
  are tried first. When the target lies between their results the
  interval is narrowed until the residual settlement is within 1 mm of
  the target. When it does not, the command says on which side the
  residual settlement stays, and finds no value.
- `--table N` does not solve: it prints the residual settlement at N
  values from `--min` to `--max`.
- **`wait`** moves the start, the end and `level_at` of that load and of
  every later load, `level_at` of earlier loads when it is at or after
  that start, the two times of `[design]`, the output times,
  `settings.t_end` and the times of the drains, each when it is at or
  after that start. A load that starts earlier keeps its placement. So
  with a surcharge whose level holds when the next load starts, the
  delay is extra waiting with the surcharge on.
- Every trial reads the changed case anew, so loads with `level` are
  fitted again: a trial costs several runs. The command does not write
  a file; type the value into the case.

On the same example, each of these alone also meets 0.20 m: drains at
0.74 m in place of 1.0 m (`--vary spacing --min 0.7 --max 1.5`), or 80
days more of waiting before the crest is graded
(`--vary wait --load 2 --min 0 --max 400`). Later drains make it worse
(`--vary install --min 0 --max 60 --table 3`: 0.224, 0.226 and 0.236 m).

## Exit codes

| Code | Meaning |
|---|---|
| 0 | success |
| 1 | the case or plates file could not be read, the input is invalid, the calculation did not converge, or an output file could not be written |
| 2 | wrong command line: unknown subcommand or option, missing argument, bad option value |

Results go to standard output. Error messages go to standard error and
start with `error:`.

`fit` exits with 0 also when the fit did not converge. The report then says
`NOT converged`.

## Error messages

| Message starts with | Cause |
|---|---|
| `error: <path>: ...` | a file could not be read or written; the rest is the message of the operating system |
| `error: cannot read case file: TOML parse error ...` | the case file is not valid TOML, or a key is unknown, missing or of the wrong type |
| `error: cannot read case file: plates file ...` | the plates file has a bad line or no readings |
| `error: invalid input: ...` | a value breaks a validation rule; the message names the item and the rule |
| `error: no convergence at t = <t> days` | Newton did not converge in the step that starts at `<t>`, also after halving the step 30 times |

Examples, each from a run:

```
$ isotache check nofile.toml
error: nofile.toml: No such file or directory (os error 2)

$ isotache run case.toml
error: invalid input: output times must not lie beyond the end time 500

$ isotache run case.toml
error: invalid input: time step growth must be >= 1, got 0.9

$ isotache mc case.toml
error: invalid input: monte carlo: no soil has a variation table

$ isotache fit examples/embankment.toml plates.csv -s sand
error: invalid input: fit: no layer uses soil 'sand'

$ isotache fit examples/embankment.toml plates.csv
error: cannot read case file: plates file, line 2: expected x_m, t_day, settlement_m[, weight], got '0,10,abc'
```

The last message starts with `cannot read case file` although the problem
is in the plates file. The program uses one error type for both files.

If `no convergence` appears, first look at the input for extreme values:
a very large load step on very soft soil, or unit weights that make
submergence remove more load than the settlement adds. Then try a smaller
`dt0`. The time loop already halves a failed step; the model state is only
committed when a step converges. See
[Numerical method](../theory/numerics.md).

## References

This page cites no publications.
