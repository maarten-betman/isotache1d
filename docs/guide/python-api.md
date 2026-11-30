# Python API

The Python module is `isotache_settlement`. It has four functions and four
result classes.

```python
import isotache_settlement as iso
```

| Function | Returns | Purpose |
|---|---|---|
| [`run(case)`](#run) | [`SectionResult`](#sectionresult) | solve the verticals of a cross-section |
| [`column(case, x, t_end=None)`](#column) | [`ColumnResult`](#columnresult) | solve one vertical |
| [`fit(case, plates, soils=None, params=None)`](#fit) | [`FitResult`](#fitresult) | calibrate on settlement plates |
| [`monte_carlo(case, realisations=None, seed=None, residual=None)`](#monte_carlo) | [`MonteCarloResult`](#montecarloresult) | quantiles of settlement |

## Common rules

**The `case` argument** is either

- the path of a TOML case file (`str` or `pathlib.Path`), or
- a `dict` with the same layout as the file.

The layout is described in the [case file reference](case-file.md). A case with loads that give a `level` is fitted when it is read, as on the command line; [`loads`](#loads) returns the loads that were found.
`tomllib.load` turns a case file into such a dict. In a dict, a point of a
polyline may be a list or a tuple of two numbers. Arrays of the case must
be lists or tuples; a NumPy array inside the dict is rejected with a
`ValueError`. Unknown keys are errors, as in the file.

**Units**: m, day, kPa, kN/m3; permeability in m/day, coefficient of
consolidation in m2/day. Settlement and compression are positive.

The consolidation model is chosen in the dict as in the file:
`case["settings"]["consolidation"] = "terzaghi"`, with `cv` (and optionally
`ch`) in each soil dict in place of `kv` and `kh`. See
[`[settings]`](case-file.md#settings) and [`[[soil]]`](case-file.md#soil).

**Arrays** are new NumPy arrays of `float64` on every access. Changing one
does not change the result object. In the shapes below `nx` is the number
of verticals (`output.xs`) and `nt` the number of output times
(`output.times`).

**Result objects** are read-only.

**Errors**

| Exception | When |
|---|---|
| `ValueError` | the case or the plates break a rule; a key is unknown, missing or of the wrong type; `case` is neither a dict nor a path; an index is beyond the last vertical or output time |
| `TypeError`, `OverflowError` | raised by the argument conversion before the model is called: a string where a number is expected gives `TypeError`, a negative index, seed or number of realisations gives `OverflowError` |
| `OSError` | a case file or plates file cannot be read |
| `RuntimeError` | the calculation did not converge (`no convergence at t = ... days`) |

The message of a `ValueError` from the model starts with `invalid input:`
and names the item and the rule.

**Threads.** All four functions release the GIL while the solver runs.
Other Python threads continue during a calculation, and several
calculations can run at the same time from a thread pool. `run` and
`monte_carlo` also use all available cores themselves.

## run

```python
run(case) -> SectionResult
```

Solves every vertical in `output.xs` up to the end time of the case
(`settings.t_end`, or else the largest output time) and samples the result
at `output.times`.

```python
res = iso.run("examples/embankment.toml")
res.settlement[6, -1]      # 2.845 m at x = 0, 10 000 days
```

Raises `ValueError` when `output.xs` or `output.times` is empty, among the
other rules.

### SectionResult

| Attribute | Shape | Unit | Meaning |
|---|---|---|---|
| `xs` | `(nx,)` | m | x of the verticals |
| `times` | `(nt,)` | day | output times |
| `settlement` | `(nx, nt)` | m | settlement of the surface |
| `u_avg` | `(nx, nt)` | kPa | excess pore pressure, averaged over the original cell thickness |

Values at output times are interpolated linearly between time steps.

| Method | Returns |
|---|---|
| `timeseries(ix)` | every time step of vertical `ix`, as a dict of arrays |
| `profile(ix, it)` | all cells of vertical `ix` at output time `it`, as a dict of arrays |
| `state(it)` | all cells of all verticals at output time `it`, as a dict |
| `load_step_state(i, after=False)` | the same just before or just after load step `i` |

`load_step_times` is an array with the times of the load steps: the start
and the end of every load before the end time.

`ix` and `it` are zero-based positions in `xs` and `times`. An index
beyond the end raises `ValueError`. Negative indices are not accepted; they
raise `OverflowError`.

**`timeseries(ix)`** returns a dict with these arrays, all of the same
length (the number of time steps plus one):

| Key | Unit | Meaning |
|---|---|---|
| `t` | day | time; the first value is 0, the last is the end time |
| `settlement` | m | settlement of the surface |
| `u_avg` | kPa | excess pore pressure, averaged over the original cell thickness |
| `u_max` | kPa | largest excess pore pressure in the vertical |

**`profile(ix, it)`** returns a dict with these arrays, one value per cell,
from top to bottom:

| Key | Unit | Meaning |
|---|---|---|
| `z0` | m | depth of the cell centre below the original surface at t = 0 |
| `depth` | m | current depth of the cell centre below the original surface |
| `u` | kPa | excess pore pressure |
| `sig_eff` | kPa | vertical effective stress |
| `eps` | - | total strain in the strain measure of the case |
| `eps_vp` | - | creep part of the strain |
| `sig_yield` | kPa | yield stress, see `settings.yield_stress` |
| `su` | kPa | undrained shear strength; NaN for a soil without `shansep` |

`sig_yield` and `su` are only present when a soil of the case has
`shansep`. See [Undrained shear strength](../theory/strength.md).

**`state(it)`** returns what another calculation needs to continue from
this one, for example slope stability on the settled geometry. It is a
dict with one value per cell, the verticals after each other and the
cells from top to bottom. The keys are the columns of the
[state files](cli.md#files-written-by-run) without their unit: `x`,
`surface`, `t`, `load`, `fill_height` (the column `fill_m`), `layer`,
`soil`, `z0`, `depth`, `y`, `u_hydro`, `u`, `sig_tot`, `sig_eff`, `eps`,
`eps_vp`, `sig_yield` and `su`. `soil` is a list of names, `layer` an
integer array, `su` is NaN for a soil without `shansep`.

**`load_step_state(i, after=False)`** returns the same dict for load step
`i` of `load_step_times`: the state at that time, before the load acts, or
with `after=True` the state one time step later, with the load. These two
are states of the time grid and are not interpolated.

```python
res = iso.run("examples/embankment.toml")
res.load_step_times                               # array([ 0., 90.])
after = res.load_step_state(1, after=True)        # right after the second lift
after["u_hydro"] + after["u"]                     # pore pressure per cell
```

`repr(res)` gives `SectionResult(13 verticals, 4 output times)`.

## column

```python
column(case, x, t_end=None) -> ColumnResult
```

Solves the single vertical at `x` and returns every time step.

| Argument | Type | Meaning |
|---|---|---|
| `case` | path or dict | the case |
| `x` | float | position of the vertical [m]; finite, with soil present |
| `t_end` | float or `None` | end time [day]; default the end time of the case |

`column` ignores `output.xs` and `output.times`, but the `[output]` table
must still be present in the case.

```python
col = iso.column("examples/embankment.toml", x=0.0, t_end=365.0)
col.settlement[-1]         # 2.562 m
```

### ColumnResult

| Attribute | Shape | Unit | Meaning |
|---|---|---|---|
| `x` | float | m | position of the vertical |
| `t` | `(n,)` | day | time of every step, starting at 0 |
| `settlement` | `(n,)` | m | settlement of the surface |
| `u_avg` | `(n,)` | kPa | excess pore pressure, averaged over the original cell thickness |
| `u_max` | `(n,)` | kPa | largest excess pore pressure in the vertical |

`repr(col)` gives `ColumnResult(x=0, 113 time steps)`. The number counts
the records, including the one at t = 0.

## fit

```python
fit(case, plates, soils=None, params=None) -> FitResult
```

Fits soil parameters so that the computed settlement matches plate
readings in the least-squares sense. See
[Fitting to settlement plates](fitting.md) for the method and its pitfalls.

| Argument | Type | Meaning |
|---|---|---|
| `case` | path or dict | the case; its soil parameters are the start values |
| `plates` | rows or path | the readings, see below |
| `soils` | list of str or `None` | soils to fit; default every soil used by a layer |
| `params` | list of str or `None` | what to fit per soil: any of `"k"`, `"b"`, `"c"`, `"pop"`; default `["k", "pop"]` |

`plates` is either

- rows of `x, t, settlement` or `x, t, settlement, weight`: a list of
  lists or a 2D NumPy array with 3 or 4 columns (x in m, t in days > 0,
  settlement in m, weight >= 0, default 1), or
- the path of a CSV file with those columns, see
  [the plates file](fitting.md#the-plates-file).

| `params` value | Fits | Bounds |
|---|---|---|
| `"k"` | multiplier on `kv` and `kh` together; with Terzaghi consolidation on `cv` and `ch` | 0.01 to 100 |
| `"b"` | multiplier on `b` (or `cr`) | from just above a/b (at least 0.01) to 100 |
| `"c"` | multiplier on `c` (or `c_alpha`) | 0.01 to 100 |
| `"pop"` | shift added to POP [kPa] | minus the POP of the case to +100 |

The same `params` apply to every soil in `soils`. The bounds are fixed.
`output.xs`, `output.times` and `settings.t_end` of the case are not used:
the model is evaluated at the x and t of the readings.

Raises `ValueError` when, among other rules, a name in `params` is unknown,
a soil is not used by a layer, `"pop"` is asked for a soil defined with
`ocr`, or there are fewer readings than parameters.

```python
fit = iso.fit("examples/embankment.toml", "plates.csv", soils=["peat"], params=["k", "pop"])
for p in fit.parameters:
    print(p["soil"], p["parameter"], p["value"])
```

### FitResult

| Attribute | Type | Meaning |
|---|---|---|
| `parameters` | list of dict | one dict per fitted parameter, see below |
| `rms` | float | root mean square of measured minus computed settlement with the fitted values [m] |
| `rms_start` | float | the same with the start values [m] |
| `computed` | array `(n_readings,)` | computed settlement per reading with the fitted values [m] |
| `correlation` | array `(n_par, n_par)` or `None` | correlation between the fitted parameters; `None` when the readings cannot tell them apart |
| `no_effect` | list of bool | per parameter, `True` when it changes none of the readings (a soil under no plate); it keeps its start value |
| `converged` | bool | whether the search met its stopping rule |
| `iterations` | int | accepted steps of the search |
| `evaluations` | int | number of model runs |

`rms` and `rms_start` are not weighted and include readings with weight 0.

Keys of each dict in `parameters`:

| Key | Meaning |
|---|---|
| `soil` | name of the soil |
| `parameter` | `"k"`, `"b"`, `"c"` or `"pop"` |
| `start` | start value: 1.0 for a multiplier, 0.0 for the POP shift |
| `value` | fitted multiplier, or fitted POP shift in kPa |
| `lower`, `upper` | the bounds |

The order of `parameters`, and of the rows of `correlation`, is soil by
soil, and within a soil the order of `params`. In `correlation` the
multipliers are taken in log space.

To use the fitted values, apply them to the case dict yourself: multiply
`kv` and `kh` (or `b`, `c`) by the multiplier and add the shift to `pop`.
In a Terzaghi case multiply every one of `cv`, `ch`, `kv` and `kh` that the
soil has.

`repr(fit)` gives `FitResult(4 parameters, rms=0.0027 m, converged=True)`.

## monte_carlo

```python
monte_carlo(case, realisations=None, seed=None, residual=None) -> MonteCarloResult
```

Runs the case with randomly drawn soil parameters and returns quantiles of
settlement. See [Monte Carlo](monte-carlo.md).

| Argument | Type | Meaning |
|---|---|---|
| `case` | path or dict | the case; at least one soil needs a `variation` table |
| `realisations` | int or `None` | number of realisations, >= 1 |
| `seed` | int or `None` | seed of the random generator, not negative |
| `residual` | `(t1, t2)` or `None` | also report the settlement between these times [day], 0 <= t1 < t2 |

An argument that is given overrides the `[monte_carlo]` table of the case.
An argument left at `None` takes the value of the case, or else the
default: 200 realisations, seed 0, no residual period. `residual=None`
therefore cannot switch off a residual period that the case defines.

The same seed gives the same result on any number of threads.

Raises `ValueError` when no soil has a `variation` table, or when
`output.xs` or `output.times` is empty, among the other rules.

```python
mc = iso.monte_carlo("examples/embankment.toml", realisations=200, seed=1)
mc.p50[6, -1]              # 2.852 m at x = 0, 10 000 days
```

### MonteCarloResult

| Attribute | Shape | Unit | Meaning |
|---|---|---|---|
| `xs` | `(nx,)` | m | x of the verticals |
| `times` | `(nt,)` | day | output times |
| `p5` | `(nx, nt)` | m | 5 % quantile of settlement |
| `p50` | `(nx, nt)` | m | median of settlement |
| `p95` | `(nx, nt)` | m | 95 % quantile of settlement |
| `residual_p5` | `(nx,)` or `None` | m | 5 % quantile of the residual settlement |
| `residual_p50` | `(nx,)` or `None` | m | median of the residual settlement |
| `residual_p95` | `(nx,)` or `None` | m | 95 % quantile of the residual settlement |
| `realisations` | int | | number of realisations |
| `clamped` | int | | realisations in which b or POP was held at its limit |

The three `residual_*` attributes are `None` when no residual period was
asked for. The quantiles are taken per vertical and per time. A row of
`p95` is therefore not one realisation.

`repr(mc)` gives
`MonteCarloResult(200 realisations, 13 verticals, 4 output times)`.

## darcy_from_cv

```python
darcy_from_cv(case, x=None) -> list[dict]
```

For a case with `consolidation = "terzaghi"`: the Darcy parameters that
give each layer its `cv` and `ch` during virgin compression. `x` is the
vertical to take the stresses from, by default the first of `output.xs`.
One dict per layer of that vertical, from top to bottom:

| Key | Unit | Meaning |
|---|---|---|
| `soil` | | name of the soil |
| `z_top`, `z_base` | m | depth of the layer below the surface |
| `sig_eff`, `sigp` | kPa | initial effective stress and preconsolidation stress in the middle of the layer |
| `kv`, `kh` | m/day | permeabilities for the middle of the layer |
| `ck` | - | permeability strain modulus, `b ln 10` |
| `kv_top`, `kv_base` | m/day | `kv` for the top and the bottom cell |
| `ck_rejected` | bool | the layer lies at the surface and has `ocr` or `t_age`, so `ck` is not accepted there |

```python
rows = iso.darcy_from_cv("examples/terzaghi.toml", x=0.0)
for r in rows:
    print(r["soil"], r["kv"], r["kh"], r["ck"])
```

See [`darcy-from-cv`](cli.md#darcy-from-cv) for the formula and for what
to keep in mind when using the result.

## loads

```python
iso.loads(case)
```

The loads of a case as the model runs them, in order of their start: a
list of dicts with `time`, `t_end` (or `None`), `points` (a list of
`[x, q]`) and `fill` (a dict with `gamma_unsat` and `gamma_sat`, or
`None`). A load with `points` comes back as it is. A load with `level`
comes back as the loads the fit found for it
([Fill placed to a level](case-file.md#fill-placed-to-a-level)), so the
call takes as long as the fit. The thickness of the fill at an x and a
time follows from these loads.

## What is not in the Python API

- The result files of the CLI. Write the arrays yourself, for example with
  `numpy.savetxt`.
- A function that only validates a case. Use `isotache check`, or call
  `column` with a small `t_end`.
- Options of the fit: bounds, start values other than the case, and the
  settings of the search are fixed.
- The individual realisations of a Monte Carlo run. Only the quantiles are
  returned.
- The Rust types of the core.

## References

This page cites no publications.
