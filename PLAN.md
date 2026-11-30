# Implementation plan

Read `CLAUDE.md` first. Do the work packages in order; each ends with
`cargo test --release` and `cargo clippy -- -D warnings` clean, and one commit.
Stop and ask the owner at the points marked **ASK**.

## Current state

Working and tested (181 Rust tests, 12 Python tests):

- Multilayer 1D consolidation with abc-isotache creep, natural or linear strain
- NEN-Bjerrum parameters (linear strain) through `trait Constitutive` (WP4)
- PVDs: Hansbo sink (full expression for mu) with smear, well resistance,
  vacuum, installation time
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
- Benchmarks from the MSettle 8.2 manual (WP8) and the D-Settlement 23.2
  verification report (WP11 step 1), see `benchmarks/README.md`
- Terzaghi consolidation with `cv` and `ch` as a second consolidation model
  (WP10, issue 46)
- Undrained shear strength per cell from SHANSEP, as output (WP12, issue 53)
- State of a section for a calculation that continues from it: extra cell
  values, exact states at load steps, state files (WP13)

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
  itself was not read. Reproducing those results needs U times the drained
  settlement as a third consolidation model: issue 48, not started. Read
  the D-Settlement manual first.
- No closed-form test of Terzaghi with vacuum or with a drain installation
  time on their own; both are covered only by the comparison with the Darcy
  model at constant stiffness.

## WP11 D-Settlement 23.2: benchmarks and tutorial examples (planned)

Sources, both supplied by the owner as PDF (not in the repository, Deltares
copyright): *D-Settlement Verification Report*, version 23.2, 14 August
2023, and *D-Settlement User Manual*, version 23.2. WP8 used the
verification part of the MSettle 8.2 manual.

What reading them showed:

- **Same benchmark set.** The report has the same benchmarks, 1-1 to 5-1,
  with the same numbering as MSettle 8.2. The reference values that the
  existing tests use are unchanged. The gaps that WP8 listed as "not
  printed" (soil of 3-4, drain of 4-8, layer of 1-5 and 2-4) are still not
  printed. New compared with WP8 is that this model now has Terzaghi
  consolidation (WP10), and that the tutorials and theory chapters of the
  user manual were not used before.
- **The drain formulation is the same as ours for strip and column
  drains.** The leakage length of the manual (17.15) is
  `lambda^2 = (kv/kh) * De^2 * mu / 8` with the full
  `mu = n^2/(n^2-1) ln n - 3/4 + 1/(4 n^2)`. This model had Hansbo's short
  form `ln n - 3/4` (0.3 to 0.7 % shorter leakage length for n = 10.5 to
  15); in step 1 `Pvd::mu` was changed to the full expression of Hansbo
  (1981), with smear. Without smear,
  `De = 1.05 D` (triangular) or `1.13 D` (rectangular) and
  `dw = 2 (w + t) / pi` for a strip. Checked by hand: the seven values of
  Table 3.27 that were tried agree to 0.001 m. The statement in
  `benchmarks/README.md` that the drain formulation is the part most likely
  to differ is too pessimistic. What does differ: the head in the drain
  (a water level in the drain and an underpressure, with a schedule), the
  sand wall, and verticals outside the drain zone.
- **D-Settlement divides `cv` by the creep rate reference time.** Table
  3.22 (benchmark 3-8) is reproduced by the closed form with `cv/t0`,
  `t0 = 4`, not with `cv` (checked: 16.16, 51.47, 98.86 %; the first row
  of the spreadsheet, 5.37 %, is 5.24 % in the closed form and 5.25 % in
  D-Settlement). Table 3.48 (3-14, drained on one side) likewise.
- **Terzaghi in D-Settlement is still a degree of consolidation times the
  drained settlement** (equations 3.16, 3.17). Pore pressures and heads can
  be compared with this model, settlements during consolidation only where
  the soil is nearly linear.
- **Darcy with `cv` as input** is a strain dependent permeability
  (equation 17.8): `k0 = CR*gamma_w*cv/(ln10*sig_p) * OCR^(RR/CR)` and a
  loss of one decade per `CR` of strain, so `kv` and `ck` per depth.

### Step 1: benchmarks that need no new feature (done)

Done: five tests in `msettle_benchmarks.rs` (3-4 F, 3-8 b, 3-14 a, 3-9 A
with 4-1, 3-10), `benchmarks/README.md`, `docs/validation/msettle.md` with
its script, and the comparison of settlements in
`docs/theory/consolidation.md`. The settlement of 4-1 during consolidation
did not come out at the table's precision (1.5 % above, a difference of
method); it is recorded, not loosened.

Benchmark 3-10 showed that `Pvd::mu` was Hansbo's short form. On the
owner's decision it is now the full expression (convention 6), with a
numerical check against the radial flow solution. Every result with
drains moved: the example by 0.001 m at most, Ska-Edeby by up to 0.03 m,
Ballina (wide smear zone) by up to 0.03 m, with its calibration redone.
All scripts were rerun and the pages updated.

New tests in `crates/core/tests/msettle_benchmarks.rs`, rows in
`benchmarks/README.md` and `docs/validation/msettle.md`:

| Benchmark | Test | Reference | Expected |
|---|---|---|---|
| 3-10, Table 3.27 | leakage length from `Pvd` (`mu`, `De`) for the column and strip cases inside the drain zone | 0.974, 1.141, 1.038, 1.481, 1.351, 1.271 m | equal at 0.001 m |
| 3-8 b, Table 3.22 | Terzaghi model, 20 mm sample drained on both sides, degree of consolidation of the first load step, `cv/t0` | 16.16, 51.47, 98.86 % | equal at the table's precision; 0.1 day against the closed form |
| 3-14 a, Table 3.48 | same, `bottom = impervious` | 2.62, 8.08, 25.77, 72.08 % | equal |
| 3-9 A, Table 3.23 | Terzaghi model, head in mid-layer, `cv = 17.28 m2/day` | 18.40, 13.83, 11.75 m | within 1 %: the closed form without water compressibility gives 18.56, 13.90, 11.79 |
| 4-1, Table 4.1 | Terzaghi model, settlement of the 3-9 case | 0.0088, 0.0166, 0.0190, 0.0191 m | equal at the table's precision (soil nearly linear) |
| 3-4 F, Table 3.6 | abc, drained clay, Darcy, submergence on, soil and loads from `bm3-4f.sli` | 0.412, 0.641, 0.654 m at 100, 2000, 10000 days | within the 0.01 m stop criterion of the reference; D-Settlement extrapolates the settled surface from two earlier steps, this model solves it in the step |

The settlements of 3-8 b and 3-14 a (7.66 mm; 1.41, 3.21, 5.31 mm) are
not a test: the two Terzaghi models differ by design. Add them to the
comparison of option A and B in `docs/theory/consolidation.md`, with the
numbers from a script in `docs/scripts/`.

Tolerances are set from the table's precision before the test is run and
are not loosened afterwards. A benchmark that does not come out goes into
the README with the cause, as in WP8.

### Step 2: small input features that unlock more (done)

Each one gets a validation rule, a test in `validation.rs`, a closed-form
test and the user guide. In order of value for the effort:

1. **`settings.tau0`** (done) in the case file and the Python dict;
   `Section.tau0` and `Model::with_tau0` in the core. Makes the oedometer
   benchmarks 3-2, 3-3 and 4-12 runnable as case files.
2. **Preconsolidation by equivalent age** (done): `t_age` next to `pop`
   and `ocr`, `Precon::Age`, `OCR = (t_age/tau0)^(c/(b-a))`. Used by
   benchmarks 3-2 d, 4-12 and tutorial 1e. Closed-form tests in
   `crates/core/tests/reference_time.rs`; `validation_msettle.py` now uses
   both keys and its output did not change.
3. **Head in the drain** (done; cases E and H of 3-10 agree within
   0.004 m): a water level in the drain and an underpressure
   with begin and end time, `phi_drain = max(y, y_water) - p_air/gamma_w`
   (manual 17.14). Benchmark 3-10 gives the stationary head along the
   drain in closed form (constants C1 to C6 of 3.23) for cases E, F, H and
   I, with tables at four depths. Decided: `vacuum` keeps its meaning
   (below the water table it already equals the underpressure of the
   manual) and optional keys are added to `[drains]`: `water_level`,
   `t_vacuum_start`, `t_vacuum_end`. A case file without them gives
   bit-for-bit the same result.
4. **Piezometric head at the base of a layer** (done): `head_base` per
   `[[layer]]` (`SectionLayer.head_base`, `Model::with_heads`), linear
   over the layer, taken as a steady initial state. Needed for tutorial 1
   (0.5 m difference). Results without the key are bit-for-bit unchanged.
   Tests against hand calculations in `piezometric_head.rs`. Drains are
   at the pressure of the water table and take a higher level away, as in
   D-Settlement. Benchmarks 3-11 J and K stay out: they have `a = b`.
5. **Darcy from `cv`** by equation 17.8 (done, as a helper only):
   `isotache darcy-from-cv` and the Python function `darcy_from_cv` print
   `kv`, `kh` and `ck` per layer of one vertical of a Terzaghi case, for
   the middle of the layer, with the range over the layer. The case file
   stays explicit, `cv` stays rejected with Darcy and the rule on `ck`
   with OCR at the surface stays. Closed-form test: Davis and Raymond
   (1965). Needed to compare with a D-Settlement Darcy run that was
   entered with `cv` (3-9 A, 4-2, 4-12, tutorials 1 and 2). D-Settlement
   applies the formula per depth; for a comparison the layers may have to
   be split into several soils.

Not planned: NEN-Koppejan, Maintain Profile, sand walls, water loads,
FOSM, horizontal displacements, rectangular and circular loads, the
approximate submerging model. Benchmarks that need these stay in the
not-reproduced table.

### Step 3: tutorials of the user manual as example cases (tutorials 1 to 4 done)

Changed from the first plan to the convention of the other validation
cases: one folder `validation/dsettlement-tutorial-<n>/` per tutorial with
the case files (written by `make_cases.py`), the curves of D-Settlement as
CSV with their origin, and `plot.py`; one page
`docs/validation/dsettlement-tutorial-<n>.md`. The existing CLI test
checks the case files.

**Tutorial 1 (done).** Five variants against the full curves of
D-Settlement. Drained and Darcy: within 0.004 m at 10 000 days and
0.010 m from day 100 on; up to 0.02 m ahead in the first days (one `kv`
per soil of 0.5 m, no `ck` in the top 0.5 m, excess pore pressure above
the water table). Terzaghi: up to 0.09 m, a difference of method. Open:
0.002 m in the drained variant that the cell size does not explain.

**Tutorial 2 (done: 2c, 2d, 2e).** A2 embankment at Vinkeveen, against
the full curves of D-Settlement at seven verticals. From day 900 on the
centre agrees within 0.012 m on 3.6 to 3.8 m and the residual settlement
within 0.014 m. During construction this model is faster: +0.24 to
+0.29 m at day 140, and a quarter of the excess head of D-Settlement in
mid-peat (1.05 against 4.42 m at day 139). Tutorials 2a and 2b use
Maintain Profile, 2f horizontal displacements, 2g FOSM: not done.

Open finding from tutorial 2: the difference grows with strain. A `ck`
of 0.6 to 0.75 times CR reproduces D-Settlement. In a scratch copy of
the code (not in the repository), using natural strain `-ln(1 - eps)` in
`10^(-eps/ck)` while the calculation stays in linear strain gave 3.57 m
of head at day 139 (D-Settlement 4.42, the model 1.05) and 2.98 m of
settlement (2.91; 3.14). So D-Settlement probably evaluates the
permeability law with a strain that grows faster than linear strain. Not
established from its documentation. The option was added after tutorial
3, see below.

**Tutorial 3 (done: 3a, 3b; 3c not).** Fourteen stages of Table 10.1,
drains from day 20, underpressure from day 154 to 538. From day 1000 on
the centre agrees within 0.005 m and the residual settlement within
0.009 m, for 3a and for 3b (D-Settlement's fit factors applied to the
soils). During construction this model is up to 0.22 m (11 %) ahead and
the heads differ by metres, as in tutorial 2. The order of the five fit
factors in the `.sli` file is not documented; it was taken from their
default weights (ratios 10, CR 4, POP 3, cv 1) and confirmed by the end
value (3.487 against 3.484 m). 3c (reliability with a Bayesian update
after the fit) has no counterpart here.

Fit of this model on the 43 readings: `k` and `b` of the peat give
k × 0.47, CR × 0.87, imperfection 0.072 m (D-Settlement 0.038), 3.43 m
at 10 000 days (3.48). Four parameters reach 0.041 m with POP +71 kPa
and c × 2.8: no prior weights. A fit of `k`, `b`, `c`, `pop` of clay and
peat together (eight parameters, clay 0.3 m thick) ran more than ten
minutes and was stopped; not investigated. With `ck_natural_strain` on
(added later) the two-parameter fit gives k × 0.64, CR × 0.90,
imperfection 0.050 m and 3.50 m at 10 000 days; the residual settlement
after day 1000 is then 0.16 m, over the limit of the tutorial.

The scratch experiment of tutorial 2 (natural strain in the permeability
law) repeated on tutorial 3: the lead at day 288 falls from 0.22 to
0.06 m in 3a, and the imperfection of 3b from 0.140 to 0.072 m. Two
cases now point the same way. The owner chose to add the option:
`settings.ck_natural_strain` (off by default), with a closed-form test of
the late decay rate. The case files of the tutorials keep it off; the
pages give the numbers with it on. Still not established from
D-Settlement's documentation (equation 17.7 says "the strain").

Evidence against the hypothesis (tutorial 3, `creep_head` in plot.py):
with the option on, the model holds 0.4 m of excess head after the
underpressure stops. That is the creep rate against the lowered
permeability (`u = rate*gamma_w*mu*De^2/(8 kh)` gives the model's head
exactly). D-Settlement's head from day 2000 on (0.009, 0.005, 0.003 m)
equals that of the default law (0.012, 0.006, 0.003), not of the option
(0.129, 0.064, 0.037). So D-Settlement's permeability at large strain
is the default one, and its slow dissipation during construction has
another cause. The owner chose to keep the option.

Storage candidate, tested in a scratch copy and rejected. An extra
storage term `beta*h*(u - u_old)/dt` in the Darcy residual, as for
compressible water (equation 17.12 of the manual has such a term,
`n*gamma_w/Kw`):
- the physical value (4e-7 1/kPa) and 1e-4 change nothing;
- `(b - a)/sigma'` ("b instead of a") moves the head at day 288 from
  -2.77 to -2.57 m (D-Settlement +0.53) and the settlement by 0.01 m;
- 1e-2 1/kPa (25 000 times water) slows the decay but flattens the
  peaks: -1.26 m at day 245.9 where D-Settlement has +1.08.
D-Settlement's head jumps by 83 to 97 % of each stage load, so it has no
large extra storage. What the data ask for: the conductance of the
option between days 150 and 1200 (same recovery time after day 940,
about 125 days) and the default conductance from day 2000 on (creep
head). Not explained. Ideas not tested: a creep term that is only
partly in D-Settlement's storage equation; its time integration (two
sub-steps, Fourier interpolation along the vertical). Asking Deltares
or running D-Settlement with constant permeability (StorageType 1)
would settle more than further guessing.

**Tutorial 4 (done: method 2; method 1 as reference only).** 10 m
embankment on 15 m of peat with a sand replacement, abc with natural
strain, Darcy from cv, no drains. Settlement 2 to 4 % below
D-Settlement over 10 000 days (1.810 against 1.854 m), excess head
within 0.5 m at every depth on up to 21 m. The peat is split into
twenty soils of 1 m for `darcy_from_cv`; as one soil the settlement at
1000 days is 12 % low. Not explained: the 2 to 4 % (0.01 m of 0.044 m
is the weight of the submerged sand). Method 1 needs an initial load on
an imaginary surface, which the model does not have.

For the open question of tutorials 2 and 3: with vertical flow and
natural strain up to 22 % the two programs agree on the heads, with
`ck` = b ln 10. The disagreement there is at linear strain above 60 %
with drains.

**Next:** nothing planned. Tutorials 5 to 7 (sand screens, reliability,
horizontal displacements) need features the model does not have.

### Step 4: documentation

- `benchmarks/README.md`: name the 23.2 report as the source next to
  MSettle 8.2, add the new rows, correct the remark on the drain
  formulation, move benchmarks out of the not-reproduced table.
- `docs/validation/msettle.md` and `docs/scripts/validation_msettle.py`:
  the new rows. `docs/theory/consolidation.md`: the leakage length next to
  Hansbo's sink, and the `cv/t0` convention of D-Settlement.
- `docs/guide/limitations.md`, validation status: Terzaghi results of
  D-Settlement are now compared; what is still open.
- References of the pages, then `merge_references.py`.

### Input files of D-Settlement 23.2 (received)

The owner supplied the files that are installed with D-Settlement
23.2.1: 231 input files (`.sli`) of the benchmarks and tutorials, the
plate file `Tutorial-3.txt`, the measurement files of benchmark 4-4 and,
for the 24 tutorial variants only, the output dumps (`.sld`, 60 MB). All
are plain text. They are **not in the repository**: the repository is
public and the files carry no licence. **ASK** the owner whether the raw
input files may be committed; until then only what is derived from them
goes in (our own TOML case, and reference numbers as CSV that name the
file they come from, as in `validation/<id>/`).

An `.sld` holds the settlement per time step and vertical and, per time
step, a profile over depth of settlement, stresses and head. That is the
full D-Settlement curve that WP8 still had open, for every tutorial.

What the files settle:

- **Tutorials 1, 2 and 3 are all NEN-Bjerrum with linear strain and Darcy
  with `cv`** (1c and 1d: Terzaghi). Submerging is on in 1a and in all of 2
  and 3. So the helper of step 2.5 is needed for almost every tutorial
  comparison, and tutorial 1c is the one that runs without it.
- Tutorial 1: the load has unit weights 17 and 19 kN/m3; the bottom sandy
  clay and the sand have the second piezometric line (level 0) at top and
  bottom, the organic clay goes from line 1 to line 2.
- Tutorial 2c: strip drains 0.1 m by 0.003 m to RL -7.5 m between x = 0
  and 103 m, water level in the drain RL -2.2 m.
- Tutorial 4 is abc with natural strain and Darcy with `cv`; tutorials 5
  to 7 use sand walls, strain dependent permeability or water loads.
- Benchmark 3-4 F: a drained clay with abc, OCR 1.2, three loads 120 m
  wide. This is the only printed settlement result for the accurate
  submerging model (0.412, 0.641, 0.654 m), so it moves to step 1.
- Benchmark 4-12 is Darcy with `cv` and equivalent age, initial load
  1 kPa, then steps of 1, 2, 4 ... 128 kPa. It needs steps 2.2 and 2.5 and
  leaves step 1.
- Benchmark 4-8 a and b use a sand wall: stays not reproduced.
- Benchmarks 3-8, 3-11 and 3-14 have reference time 4 days, as 3-2.
- Still to read from the files when their turn comes: 3-11 J (heads and
  `a = b`, which this model rejects), 4-2 c, 1-5 and 2-4 (Koppejan soils
  made elastic), 2-1 and 2-2 (load position).

Order: step 1, then the documentation of step 1, then 2.1 and 2.2,
tutorial 1, then the rest of step 2 as decided, tutorials 2 and 3.

## WP12 Undrained shear strength (done)

GitHub issue 53. Staged construction is designed on strength gain; the
model has the effective stress per cell and time, so it can give the
strength that belongs to it. It still does not check stability.

Design:
- `Shansep { s, m }` on `Soil` (optional): `su = s * sig_eff^(1-m) *
  sig_yield^m`. Output only, in `CellState` (`sig_yield`, `su`); nothing in
  the solver reads it. Input: `soil.shansep = { s, m }`,
  `settings.yield_stress`; the Python dict has the same keys.
- Yield stress, decided by the owner on 2026-11-29: `YieldStress::MaxStress`
  (default) is the largest effective stress of the converged steps, at
  least `sigp0`; `YieldStress::Isotache` is the larger of that and
  `sigp0 * exp(eps_vp/(b-a))`. `Cell.sig_eff_max` is the one new state.
- Limits: `s > 0`, `0 < m <= 1` (`m = 1` is Mesri's `su = S * sigp`).
- Profile files and the Python `profile()` get `sig_yield` and `su` only
  when a soil has `shansep`; without it all output is byte for byte as
  before.
- Not in Monte Carlo or the fit (the draws of convention 10 stay).

Tests: `crates/core/tests/shear_strength.rs` (closed forms: after
consolidation, below the yield stress, during consolidation against the
Terzaghi series, unloading, ageing with the isotache yield stress, and no
change of the calculation), a validation rule, a CLI test and a Python
test. Docs: `docs/theory/strength.md` with `docs/scripts/strength_figures.py`.

Found while building: below the yield stress the gain per kPa is
`S (1-m) OCR^m`, which is more than `S` for an OCR above `(1/(1-m))^(1/m)`
(7.5 for m = 0.8). With `pop` the top cells are in that range. The page
says so.

Not done:
- A measured initial strength (`su0` profile plus the computed gain).
- Comparison with measured strength gain. Larsson and Mattsson (2003), SGI
  Report 63, is in the references as not opened; by its title it covers
  Lilla Mellösa and Skå-Edeby.
- `S` and `m` in Monte Carlo and the fit.

## WP13 State for a coupled calculation (done)

Asked for by slipplane2d (slope stability, `docs/requirements.md` section
4.5 there), which builds its stages from a settlement run: settled
geometry, pore pressure and undrained strength.

- `CellState` has the initial pore pressure (`u_hydro`), the total
  vertical stress (`sig_tot`) and the index of the layer (`layer`).
  `Cell.dsig` is now also stored by Darcy; Darcy does not read it. The
  yield stress was there already (WP12).
- `Model::run_load_steps` and `SectionResult.load_steps`: the state at
  every start and end of a load stage (`before`) and after the first time
  step from there (`after`), both states of the time grid.
- `SectionResult::state` and `load_step_state` give a `SectionState`:
  per vertical x, surface, time, load, fill height and the cells.
  `Section::surface_load` is the load and fill height at an x and time.
- Case file `output.state = true` writes `state_t<t>.csv` and
  `state_step<t>_before.csv`, `_after.csv`; Python has `state`,
  `load_step_state` and `load_step_times`.
- Without `output.state` the files of a run are as before; the Python
  `profile()` is unchanged.

Tests: `crates/core/tests/state.rs` (undrained response to a load step,
the interpolated profile next to it, a ramp, the relief by submergence in
the total stress, the layer where a layer pinches out, the state of the
example), a CLI test that reads the files back, a Python test.

Not done: JSON; the state at a drain installation or vacuum time (these
are break points of the time grid but no load steps); a fully undrained
state at a load step (see `docs/guide/limitations.md`).

## Order and dependencies

WP0 -> WP1 -> WP2 -> WP3 -> WP4 -> WP5 -> WP6 -> WP7. WP8 can start any time
after WP3 once reference data is available. WP10 was done after WP9. WP11 follows WP10 (it uses the Terzaghi model). WP12 is independent of WP11. WP13 follows WP12. WP1 and WP2 change results of
real cases the most; WP3 is the largest refactor.

## Later, not planned in detail

- Non-linear isotaches and viscoplastic swelling for unloading
- Axisymmetric unit cell around one drain to check the equal-strain assumption
- Large-strain (Gibson) formulation with self-weight for dredged fills
- True 2D plane-strain coupled consolidation
