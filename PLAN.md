# Implementation plan

Read `CLAUDE.md` first. Do the work packages in order; each ends with
`cargo test --release` and `cargo clippy -- -D warnings` clean, and one commit.
Stop and ask the owner at the points marked **ASK**.

## Current state

Working and tested (135 Rust tests, 10 Python tests):

- Multilayer 1D consolidation with abc-isotache creep, natural or linear strain
- NEN-Bjerrum parameters (linear strain) through `trait Constitutive` (WP4)
- PVDs: Hansbo sink with smear, well resistance, vacuum, installation time
- Backward Euler with Newton, adaptive step halving, geometric time grid
- Load stages as instant steps or linear ramps (WP1)
- Submergence of fill and of soil above the water table (WP2, optional)
- Strip loads (piecewise linear) spread as an elastic half-space, closed form
- Cross-section from polylines, verticals solved in parallel threads
- TOML case files, CLI `isotache run|check`, CSV output, typed errors (WP3)
- Calibration on settlement plates, `isotache fit` (WP5)
- Python package `isotache-settlement` with `run`, `column`, `fit`,
  `monte_carlo` (WP6)
- Monte Carlo over soil parameters, `isotache mc` (WP7)
- Benchmarks from the MSettle 8.2 manual (WP8, see `benchmarks/README.md`)
- Terzaghi consolidation with `cv` and `ch` as a second consolidation model
  (WP10, issue 46)

Known gaps: no comparison of full settlement curves with D-Settlement on a
real case (needs files from the owner). No MSettle or D-Settlement result
with Terzaghi consolidation has been compared (see WP10). Not yet released
on PyPI (needs the PyPI trusted publisher and a first tag `v*`). Licence:
MIT.

## WP0 Baseline and guard rails (done)

1. `git init`, add `.gitignore` (`target/`, `*.csv`), commit the current state.
2. Add a regression test `tests/example_regression.rs` that builds the section
   from `main.rs` and checks settlement at 10,000 days:
   x = 0 m: 2.845 m, x = -10 m: 2.087 m, x = 10 m: 2.232 m (tolerance 1 mm).
   Move the example section into `pub fn example_section() -> Section` in a new
   `src/examples.rs` so `main.rs` and the test share it.
3. Run `cargo clippy` and fix warnings without changing results.

Done when: the regression test passes and the tree is clean.

## WP1 Ramp loading (done)

Fill is placed over days or weeks, not instantly.

Design:
- `Stage` gets `t_start` and `t_end` (replace `time`). Factor at time t:
  0 for `t <= t_start`, linear in between, 1 for `t >= t_end`. With
  `t_end == t_start` it behaves as now (active when `t_start < t_new`).
- `StripLoad` gets `t_end: Option<f64>`; `add_uniform_load` gets a ramp variant.
- `load_at(t_new)` evaluates the factor at `t_new` (backward Euler).
- `run()` adds both `t_start` and `t_end` as break points. During a ramp cap
  the step at `(t_end - t_start)/20`.

Tests:
- Olson (1977) ramp solution for Terzaghi consolidation, single drainage,
  using the same elastic setup as `terzaghi` (c = 0, uniform stress, load
  1 kPa). With `M = (2m+1)*pi/2`, `Tc = cv*tc/H^2`, average excess pore
  pressure over final load:
  - `T <= Tc`: `(1/Tc) * sum 2/M^4 * (1 - exp(-M^2 T))`
  - `T >  Tc`: `(1/Tc) * sum 2/M^4 * (exp(M^2 Tc) - 1) * exp(-M^2 T)`
  Check at T = 0.5 Tc, Tc and 2 Tc with Tc = 0.2, tolerance 0.01.
- A ramp of zero length gives results identical to the current step load.

## WP2 Submergence (done)

Fill and soil that settle below the water table lose weight, which reduces
the load. At settlements above a metre this is a first-order effect.

Design:
- `StripLoad` gets `fill: Option<Fill>` with `gamma_unsat`, `gamma_sat`. Fill
  height at x is `q(x)/gamma_unsat`.
- Per vertical, with surface settlement `s` and phreatic depth `dw` below the
  original surface: the submerged thickness of everything that started above
  the water table (stacked fills first, then soil cells above `dw`) is
  `clamp(s - distance_to_water, 0, thickness)` per item. Each submerged metre
  changes total stress by `-(gamma_unsat - gamma_sat + GAMMA_W)`.
- Apply the reduction to all cells below the item, without spreading (the
  correction is local to the vertical).
- Coupling: `s` depends on the solution. Inside the Newton loop, recompute `s`
  from the current iterate each iteration and treat the reduction as frozen in
  the Jacobian (same pattern as geometry and permeability). Convergence is
  still judged on `du`.
- Switch: `Model.submergence: bool`, default false so existing tests stand.

Tests:
- Elastic, drained, single layer (c = 0, high k), uniform fill, water table
  at the surface: final settlement satisfies a scalar fixed-point equation
  `s = f(q - (gamma_unsat - gamma_sat + GAMMA_W) * min(s, h_fill))`; solve it
  by bisection in the test and compare within 0.1%.
- With submergence on, settlement is strictly smaller than with it off.
- With the water table far below the settled surface, results are identical.

Confirmed by the owner before starting. As built:
- Soil cells above the water table use the settlement of their own base, not
  the surface settlement, so they submerge by what the soil below them
  compresses.
- A water table inside the column therefore always gives some relief, also
  far from the load. Only a water table below the column gives none.
- Newton also waits for the relief itself to stop changing (1e-7 kPa).
  Since WP8 the relief is solved together with the pore pressure instead of
  being frozen in the Jacobian.
- Removing fill (negative load with `fill`) takes it from the top of the stack.
- The example keeps `submergence: false` and loads without `fill`, so the WP0
  regression numbers stand. Switched on with fill 18/20 kN/m3 it gives 2.618 m
  instead of 2.845 m at x = 0 after 10,000 days.

## WP3 Input files, CLI, errors, output (done)

Design:
- Convert to a workspace: `crates/core` (current code, no dependencies),
  `crates/cli` (binary `isotache`).
- `Soil.name` becomes `String`.
- CLI crate: `serde` + `toml` for input, `clap` for arguments. Keep serde
  types in the CLI crate and convert to core types, so core stays
  dependency-free.
- Input schema (TOML): `[settings]` (strain, bottom, dz, t_end, time grid),
  `[[soil]]`, `[[layer]]` (soil name + base polyline), `surface`,
  `phreatic_level`, `[drains]`, `[[load]]`, `[output]` (xs, times).
  Ship `examples/embankment.toml` equal to the current example.
- Errors: a `core::Error` enum (`InvalidInput(String)`, `NoConvergence { t }`).
  `Model::new`, `Section::column`, `run` return `Result`. Validation:
  `0 < a < b`, `c >= 0`, `k > 0`, unit weights > 0, polylines with
  non-decreasing x, drains `0 < dw <= ds < De`, load times >= 0.
- Output: `settlement.csv` (x by time), `timeseries_x<..>.csv` per vertical
  (t, settlement, u_avg, u_max), and `profile_x<..>_t<..>.csv` per requested
  time (z0, current depth, u, sig_eff, eps, eps_vp). This needs a state
  snapshot hook in `run()`.

As built:
- Core package keeps the name `isotache1d`; the CLI package is `isotache-cli`.
  The example binary in the core is gone; `examples::example_section()` stays
  for the core regression test.
- Profiles are interpolated between time steps instead of adding break
  points, so output requests cannot change results.
- `Section::run_until` runs beyond the last output time (`settings.t_end`).
- `isotache check` validates a file without solving.
- Also validated: `kh`, `ck`, OCR/POP, drain details, fill weights, `dz`,
  the time grid and output times.

Tests:
- `examples/embankment.toml` reproduces the WP0 regression numbers.
- One test per validation rule returns `InvalidInput`, no panic.

## WP4 Constitutive models behind a trait (done)

Design:
- `trait Constitutive { fn increment(&self, state: &CellState, se: f64, dt: f64, tau0: f64) -> Increment; }`
  with `Increment { de, dde_dse, dvp }` as now. `Cell` holds
  `Box<dyn Constitutive + Send + Sync>` or an enum; prefer the enum for speed.
- `AbcIsotache` is the current code.
- `NenBjerrum` takes RR, CR, C_alpha (linear strain, log10) and maps to
  `a = RR/ln 10`, `b = CR/ln 10`, `c = C_alpha/ln 10`; only valid with
  `StrainType::Linear`, otherwise `InvalidInput`.
- Permeability-strain dependence (`ck`) stays on the cell.

As built:
- `material.rs` has the trait, `AbcIsotache`, `NenBjerrum` and the `Material`
  enum that the cells hold. The state a model sees is `MaterialState`
  (`sig_eff`, `sigp0`, `eps_vp`); `CellState` is the name of the output record.
- `Soil.a/b/c` became `Soil.model: Material`.
- In TOML a soil has either `a, b, c` or `rr, cr, c_alpha`.

Tests:
- NEN-Bjerrum with converted parameters gives the same result as abc with
  linear strain to round-off.
- Existing verification tests unchanged.

Out of scope here: non-linear isotaches and viscoplastic swelling. Note them
in `PLAN.md` as a later package if the owner wants them.

## WP5 Calibration on settlement plates (done)

Design:
- New crate `crates/fit`. Own Levenberg-Marquardt (few parameters, no need
  for a dependency), finite-difference Jacobian, parameters fitted in log
  space with bounds.
- Fit parameters are multipliers per soil: `kv`+`kh` together, `b`, `c`, and
  an additive POP shift. Default set: permeability and POP.
- Residuals: measured minus computed settlement at the plate's x, optionally
  weighted. Report fitted values, residual RMS and the parameter correlation
  matrix from `J^T J`.
- CLI: `isotache fit case.toml plates.csv`.

As built:
- Multipliers are fitted in log space; the POP shift is additive and fitted
  as it is. Default bounds: multipliers 0.01 to 100 (b no lower than keeps
  b > a), POP shift from minus the current POP to +100 kPa.
- Plates file: CSV with `x_m, t_day, settlement_m` and an optional `weight`.
- `isotache fit case.toml plates.csv [--soil NAME]... [--params k,b,c,pop]
  [--out DIR]`. Default: `k,pop` for every soil in the case.
- A model run that fails at a trial point only rejects that trial.
- Not included: standard errors of the fitted values, and writing the fitted
  case back to TOML.

Tests:
- Synthetic recovery: generate plate data with known multipliers (kv x 2,
  POP + 5 kPa), start from 1 and 0, recover within 2%.
- The same with 1 cm Gaussian noise converges and lands within 15%.

## WP6 Python bindings (done)

Design:
- New crate `crates/py` with PyO3 and maturin, module name `isotache`.
- API: `isotache.run(case: dict | path) -> Result` with NumPy arrays
  (`xs`, `times`, `settlement[x, t]`, `u_avg[x, t]`), plus
  `isotache.column(...)` for a single vertical with full time series, and
  `isotache.fit(...)`.
- Release the GIL around the solve.
- `python/tests/test_smoke.py` with pytest; a notebook in `examples/`.

Owner's answer: a name with "geotechnical" or "settlement" in it, published
to PyPI. As built:
- Distribution `isotache-settlement`, module `isotache_settlement` (the name
  was free on PyPI when checked).
- PyO3 0.30 with abi3 (Python >= 3.10): one wheel per platform.
- A case is a path or a dict with the TOML layout; the dict goes through the
  same serde types as the file (`Case::from_deserializer`).
- `SectionResult.timeseries(ix)` and `.profile(ix, it)` give the WP3 output
  as dicts of arrays.
- `.github/workflows/python.yml` tests on pull requests and publishes on a
  tag `v*` with PyPI trusted publishing. Nothing has been published yet.
- Licence is MIT (root `LICENSE`, copied into `crates/py`).
- Open before the first release: the trusted publisher on PyPI.

## WP7 Monte Carlo (done)

Design:
- Lognormal distributions on kv, kh, b, c and normal on POP, per soil, given
  as mean and coefficient of variation in the input file.
- Seeded generator (small xorshift in core, or `rand` in the CLI crate).
- Parallel over realisations with the existing thread pattern.
- Output: P5, P50, P95 of settlement at the requested x and times, and of
  residual settlement between two given times.

As built:
- `montecarlo.rs` in the core with its own xorshift64* generator.
- The value in the case is the mean. Lognormal parameters are the value times
  `exp(s z - s^2/2)`, `s^2 = ln(1 + cov^2)`; POP is normal with sd `cov * POP`.
- kv and kh share one random number per soil (fully correlated), each with
  its own coefficient of variation. The plan listed them separately; drawing
  them independently would give soils with an arbitrary kh/kv ratio.
- A soil has one set of parameters per realisation over the whole section;
  there is no spatial variability within a layer.
- b is held just above a and POP at 0 when a draw would cross them; the number
  of realisations where that happened is reported.
- TOML: `variation = { kv, kh, b, c, pop }` per soil and a `[monte_carlo]`
  table (`realisations`, `seed`, `residual = [t1, t2]`).
- `isotache mc case.toml [-n N] [--seed S] [--out DIR]`.

Tests:
- Zero variation reproduces the deterministic result.
- Fixed seed gives identical output across runs.
- The P50 of a mildly varied case lies within 5% of the deterministic result.

## WP8 Benchmark against D-Settlement (manual benchmarks done)

Done from the published manual instead of from the owner's files: the owner
pointed to the verification chapters of the MSettle 8.2 manual. Ten
benchmarks are reproduced in `crates/core/tests/msettle_benchmarks.rs`;
`benchmarks/README.md` has the results, the differences and the list of
benchmarks that could not be reproduced. Benchmark 3-4 led to solving the
submergence relief together with the pore pressure in Newton. Full curves of
a real D-Settlement case are still open, as originally planned below.

The agent cannot run D-Settlement. **ASK** the owner for input and output of
two or three D-Settlement cases (Isotache, Darcy, natural strain, with and
without drains). Then:

- Add them under `benchmarks/<name>/` with the equivalent TOML and the
  reference curves as CSV.
- Add a `cargo test --release -- --ignored` suite comparing settlement curves.
  Record the differences in `benchmarks/README.md`; do not tune the code to
  match without understanding the cause. Expected sources of difference: load
  spreading details, submergence variant, drain formulation (D-Settlement
  solves the drain as a leakage term with its own geometry factor), time
  discretisation.

## WP9 Documentation and literature validation (done)

Documentation site in `docs/`, built with Zensical (`zensical.toml`) and
published to GitHub Pages by `.github/workflows/docs.yml`: getting started,
theory with literature background, user guide, validation.

Validation against published cases, each reproducible from `validation/<id>/`:
Osaka Bay clay in three specimen thicknesses, Bloemendalerpolder (peat, with
and without drains), Ballina (soft clay with drains), Skå-Edeby (sand
drains), Väsby (55 years without drains). Result: with published parameters
one case out of five is predicted within a few centimetres; the others need
calibration, mostly of permeability. See `docs/validation/index.md`.

Findings that are not yet addressed in the code:

- Model
  - `tau0` cannot be set in the case file or from Python (MSettle benchmarks
    3-2 and 3-3 need 4 days).
  - No input for the age of a deposit: creep from t = 0 is large for nearly
    normally consolidated clay (0.36 m in 57 years at Väsby without load).
  - `ck` acts on natural strain when natural strain is chosen; the usual
    e-log k law and D-Settlement use linear strain.
  - No way to set the initial stress of a laboratory specimen; no circular or
    square load; no elastic material; `c = 0` switches off `b`.
  - Vacuum does not act on the top boundary; well resistance assumes
    discharge at the top only.
  - The default time grid (`growth = 1.15`) gives 87.3 % where Terzaghi gives
    88.7 %; 1.05 gives 0.5 percentage points.
  - No closed-form test yet for `ck`, `qw`, `vacuum` and the natural-strain
    drainage path.
- CLI, fit and Python
  - `isotache check` passes files that `run` rejects (empty output lists, bad
    time grid, `t_end` before an output time, output x without soil) and
    does not validate a soil that no layer uses.
  - `settings.t_end` is ignored by `mc` and `fit`.
  - `fit` cannot tie one multiplier to several soils, cannot fit `ck` or
    drain parameters, exits 0 when not converged, and its RMS includes
    readings with weight 0. With three or more parameters per soil it can
    run for minutes.
  - Python: a NumPy array inside a case dict is rejected; bad indices and
    seeds raise `OverflowError` instead of `ValueError`;
    `monte_carlo(residual=None)` cannot switch off a residual period.
  - A bad plates file is reported as "cannot read case file".

## WP10 Terzaghi consolidation (done)

GitHub issue 46. `cv` is what oedometer tests, dissipation tests and site
reports give; the Darcy model needs a permeability and has no constant `cv`.

Design:
- `Consolidation::{Darcy, Terzaghi}` on `Model` and `Section`, default Darcy;
  `cv` and `ch` on `Soil` (m2/day, `ch` defaults to `cv`), `kv` and `kh`
  optional with Terzaghi. Input: `settings.consolidation = "terzaghi"`,
  `soil.cv`, `soil.ch`; the Python dict has the same keys.
- Option B of the issue: the diffusion equation is solved on the existing
  cells (`step_terzaghi`), backward Euler, one Thomas solve per step; the
  constitutive model with implicit creep is integrated afterwards at the
  effective stress that results (`commit_terzaghi`). Strain does not feed
  back into `u`; the flow geometry is the initial one. Option A (a degree of
  consolidation applied to the load) is not built; it is described and
  compared in `docs/theory/consolidation.md`.
- Layer boundaries (`storage_from_kv`): no soil gives `kv` -> equal `mv`;
  every soil gives `kv` -> `mv = kv/(cv*GAMMA_W)`; a mix is rejected.
- `ck` rejected with Terzaghi, `cv`/`ch` rejected with Darcy; `qw` with
  Terzaghi needs `kh` on the soils the drain crosses.
- Submergence works: `u` and the relief are solved together with
  `newton_with_relief`, which now takes the storage and the constitutive
  volume change as separate arguments.
- Fit multiplier `k` and Monte Carlo permeability variation act on `cv`, `ch`.
- Darcy results are bit-for-bit unchanged (CLAUDE.md convention 11).

Tests (`crates/core/tests/terzaghi_model.rs`): instant load with single and
double drainage against the series (average and profile), Olson ramp, Hansbo,
Carrillo, superposition of two stages, settlement without creep, the Darcy
model with constant stiffness, the exact two-layer eigenfunction solution
for both boundary rules, well resistance, submergence (end state against a
fixed point and against Darcy, and the stress balance during
consolidation), stability with large steps. Validation rules in
`crates/core/tests/validation.rs`.

Docs: theory in `docs/theory/consolidation.md` and `numerics.md`, the
comparison of the hand method with the model in
`docs/scripts/consolidation_terzaghi.py`, the user guide, an example case
`examples/terzaghi.toml`, `docs/guide/limitations.md`.

Findings and open points:

- The degree of consolidation by hand (Terzaghi series, Hansbo, Carrillo)
  agrees with the model within 0.003 for one layer. The settlement agrees
  only when the pore pressure is uniform over the depth (drains only). With
  vertical flow and a non-linear soil the model is up to 0.11 m ahead on
  1.1 m, because cells near the drained boundary yield early.
- The Terzaghi model of MSettle 8.2 is not this model: according to the
  manual (sections 1.5.1 and 15.2) it multiplies the drained deformation by
  a degree of consolidation and uses an equivalent `cv` for layers. Its
  Terzaghi benchmarks (3-8, 3-11, 3-12, 3-14, 4-9, 4-10) are not rebuilt and
  would not be reproduced by option B as it is. The D-Settlement manual
  itself was not read. **ASK** the owner whether reproducing D-Settlement's
  Terzaghi results is wanted; that needs option A (U times the drained
  settlement) as a third consolidation model.
- No closed-form test of Terzaghi with vacuum or with a drain installation
  time on their own; both are covered only by the comparison with the Darcy
  model at constant stiffness.

## Order and dependencies

WP0 -> WP1 -> WP2 -> WP3 -> WP4 -> WP5 -> WP6 -> WP7. WP8 can start any time
after WP3 once reference data is available. WP10 was done after WP9. WP1 and WP2 change results of
real cases the most; WP3 is the largest refactor.

## Later, not planned in detail

- Non-linear isotaches and viscoplastic swelling for unloading
- Axisymmetric unit cell around one drain to check the equal-strain assumption
- Large-strain (Gibson) formulation with self-weight for dredged fills
- True 2D plane-strain coupled consolidation
