# isotache1d

Quasi-2D settlement model in Rust: abc-isotache creep, prefabricated vertical
drains (PVD), natural or linear strain, backward Euler. Consolidation by
Darcy flow (default) or Terzaghi with `cv`/`ch`. Comparable in scope to
Deltares D-Settlement (Isotache + Darcy or Terzaghi + vertical drains).

The roadmap is in `PLAN.md`. Work through it one work package at a time.

## Commands

```
cargo test --release                              # must pass before and after every change
cargo run --release -- run examples/embankment.toml   # example case: settlement table + CSV files in out/
cargo run --release -- check <case.toml>          # validate a case file without solving
cargo run --release -- fit <case.toml> <plates.csv>   # calibrate on settlement plates
cargo run --release -- mc <case.toml>             # Monte Carlo: P5/P50/P95 of settlement
cargo run --release -- darcy-from-cv <case.toml>  # kv, kh, ck that give the cv of a Terzaghi case
cargo run --release -- levels examples/levels.toml   # the loads that bring fill to the levels of a case
cargo run --release -- residual examples/levels.toml # the residual settlement against the target of [design]
cargo run --release -- design examples/levels.toml --vary level --load 1 --min 3.2 --max 6   # the surcharge level that meets it
cargo clippy --workspace --all-targets -- -D warnings

# Python bindings (not part of plain `cargo test`; need Python and maturin)
cd crates/py && maturin develop --release && pytest python/tests

# Documentation site (Zensical; needs `pip install -r docs-requirements.txt`)
zensical build --clean --strict                   # must pass; CI runs this
zensical serve                                    # preview on localhost:8000
python3 docs/scripts/merge_references.py          # after changing a page's References section
```

## Layout

Cargo workspace.

- `crates/core` (`isotache1d`): the model, no third-party dependencies
  - `src/column.rs`   one vertical: soil cells, Newton solver, time loop; the
    consolidation model (`Consolidation::{Darcy, Terzaghi}`, `step_terzaghi`)
  - `src/material.rs` constitutive models behind `trait Constitutive`, held in the `Material` enum;
    `Shansep` (undrained shear strength, output only)
  - `src/load.rs`     strip loads and stress distribution with depth
  - `src/section.rs`  cross-section geometry, builds and runs the verticals;
    `darcy_from_cv` (kv, kh, ck for a given cv, D-Settlement's rule)
  - `src/levels.rs`   fill placed to a level: `LevelStage`, `fit_levels` (runs the section until
    the fill thickness fits the settlement)
  - `src/montecarlo.rs` seeded Monte Carlo over soil parameters (own xorshift generator)
  - `src/error.rs`    `Error::{InvalidInput, NoConvergence}` and the validation helpers
  - `src/examples.rs` example section shared by the tests
  - `tests/`          regression numbers, one test per validation rule, MSettle manual benchmarks,
    the Terzaghi consolidation model against closed forms (`terzaghi_model.rs`),
    the reference time and the equivalent age (`reference_time.rs`),
    the conversion from cv to Darcy parameters (`darcy_from_cv.rs`),
    the piezometric level per layer (`piezometric_head.rs`),
    the undrained shear strength (`shear_strength.rs`),
    the state for a coupled calculation (`state.rs`),
    fill placed to a level (`levels.rs`)
- `crates/fit` (`isotache-fit`): calibration on settlement plates, no third-party dependencies
  - `src/lm.rs`       Levenberg-Marquardt with bounds, finite-difference Jacobian
  - `src/lib.rs`      fit parameters per soil, residuals, `fit()`
- `crates/cli` (`isotache-cli`, binary `isotache`): serde/toml/clap live here
  - `src/input.rs`    TOML schema, converted to core types
  - `src/design.rs`   the residual settlement of a case (`[design]`) and `solve`: the value of one
    variable (level of a load, drain spacing, installation time, waiting period) that meets its target
  - `src/output.rs`   CSV files (with `output.state` also the state files), the settlement table and the fit report
  - `src/plates.rs`   plate readings (CSV: `x_m, t_day, settlement_m[, weight]`)
- `crates/py` (`isotache-settlement`, Python module `isotache_settlement`): PyO3 bindings
  - `src/lib.rs`      `run`, `column`, `fit`, `monte_carlo`, `loads`; the solve releases the GIL
  - `LICENSE`         copy of the root `LICENSE` (MIT), so that it ships in the wheel and sdist; keep them equal
  - `python/tests/`   pytest smoke tests
  - excluded from `default-members`, so `cargo test` works without Python
- `.github/workflows/python.yml`: tests on PRs; a tag `v*` builds wheels and publishes to PyPI
- `benchmarks/README.md`: the MSettle/D-Settlement manual benchmarks, results and differences
- `examples/embankment.ipynb`: notebook tour of the Python package
- `docs/`: the documentation site, configured in `zensical.toml`, published to
  GitHub Pages by `.github/workflows/docs.yml` on every push to main
  - `docs/scripts/`  scripts that make the figures in `docs/assets/figures/`
    and print the numbers quoted in the pages; they need the Python package
  - `docs/references.md` is generated by `docs/scripts/merge_references.py`;
    edit the References section of a page, not this file
- `validation/<id>/`: published cases (case files, measurements as CSV with
  their origin, `plot.py`), and `dsettlement-tutorial-<n>/`: tutorials of
  the D-Settlement manual against curves computed by D-Settlement (case
  files written by `make_cases.py`; the raw D-Settlement files are not in
  the repository); a CLI test checks that the case files stay valid.
  The pages are `docs/validation/<id>.md`
- `examples/embankment.toml`: the example case; must stay equal to
  `examples::example_section()` (a CLI test checks this)
- `examples/levels.toml`: example case with loads that give a `level` and a
  `[design]` table; CLI tests hold that it reaches its levels, that the loads
  `isotache levels` prints give the same run, and what `isotache design` finds
- `examples/terzaghi.toml`: example case with Terzaghi consolidation; the
  listing in `docs/guide/case-file.md` must stay equal to it (a CLI test
  checks this)

- `examples/reclamation/`: staged sand bund on soft marine clay with the
  seabed below water, submergence on; `make_case.py` writes `case.toml`, `plot.py` draws
  the deformed cross-section (`deformed.png`) from the files of
  `isotache run` and prints the numbers of its README
- `examples/surcharge-boxes/`: sand cap placed under water on soft clay,
  then a surcharge that moves over three work boxes, with slopes in the
  neighbouring boxes and submergence on; same set-up (`make_case.py`,
  `case.toml`, `plot.py`, figures `deformed.png` and `slope.png`, README)
  and `check_submergence.py` for the relief quoted in the README
- `docs/examples/`: the pages of the two examples above, written from
  their READMEs; keep page and README equal. `plot.py` also writes each
  figure to `docs/assets/figures/example_<name>_<figure>.png`

## Units

m, day, kPa, kN/m3. Permeability in m/day. `GAMMA_W = 9.81`. Depth `z` is
positive downwards from the original surface; elevation `y` is positive
upwards. Compression and settlement are positive.

## Numerical conventions that must not change silently

1. **Unknown** is excess pore pressure `u` per cell. Effective stress is
   `sig_tot0 + dsig(t) - u_hydro - u`, clamped at `SE_MIN`. `u_hydro` is
   the initial pore pressure: hydrostatic from the water table, or from a
   piezometric level per layer base (`SectionLayer.head_base`,
   `Model::with_heads`, linear in a layer, zero above the water table).
   That initial state is taken as steady; its flow is not computed and it
   needs a drained bottom. Without `head_base` nothing changes, bit for
   bit.
2. **Backward Euler everywhere.** The creep increment inside a cell is
   implicit too: `x = dt*(c/tau0)*(se/sigp0)^beta*exp(-(eps_vp+x)/c)`, solved
   as `y + ln y = l` in log space (`lambert_w_exp`). Do not replace this with
   an explicit rate or with `exp()` of large arguments; it overflows on big
   load steps.
3. **State is committed only when Newton converges.** `step()` works on local
   copies; a failed step leaves the model untouched so `advance()` can halve
   the step.
4. **Load timing.** A stage runs from `t_start` to `t_end` and its factor
   is 0 for `t <= t_start`, linear in between and 1 for `t >= t_end`,
   evaluated at `t_new`. An instant stage (`t_end == t_start`) is active in
   a step when `t_start < t_new`. The time loop puts a break point on every
   stage start and end, so a load applied at `T` first acts in the step
   that starts at `T`. During a ramp the step is capped at 1/20 of its
   duration.
5. **Natural strain** uses the exact volume change of the step
   (`h_old - h_old*exp(-de)`) and deformed thickness in the flow terms.
   **Linear strain** keeps the geometry fixed. a, b, c belong to the chosen
   strain measure and are never converted implicitly. NEN-Bjerrum (RR, CR,
   C_alpha on log10) is abc in linear strain divided by ln 10 and is
   rejected with natural strain. The permeability law of `ck` is
   `k0*10^(-eps/ck)` with the strain of the calculation. The one
   exception is `ck_natural_strain` (`Model`, `Section`, `settings`, off
   by default): with linear strain the law then uses `-ln(1 - eps)`, with
   `1 - eps` kept above 1e-9. It is not differentiated (see 7), changes
   nothing with natural strain, and is rejected with Terzaghi. Without it
   results are bit-for-bit as before.
6. **Drain sink** per cell is `8*kh/(gamma_w*mu*De^2) * h * (u - u_drain)`
   (Hansbo, equal strain), with `mu` including smear and optional well
   resistance. `mu` is the full expression of Hansbo (1981), not the short
   form `ln(n/s) + (kh/ks) ln s - 3/4`; without smear it is Barron's F(n),
   which is also the leakage length of D-Settlement. `u_drain` is
   `-vacuum`; with `water_depth` (case file `drains.water_level`) it is
   `gamma_w*max(0, z - z_drain_water) - u_hydro - vacuum`, between
   `t_vacuum_start` and `t_vacuum_end`, and 0 outside that period. With
   none of these given the results are bit-for-bit as before.
7. **Jacobian** is tridiagonal with positive diagonal and non-positive
   off-diagonals. Geometry and permeability are frozen within a Newton
   iteration and refreshed between iterations. With submergence on, a
   low-rank term is added for the partly submerged items (see 9); without
   it the plain Thomas solve is used and results are bit-for-bit as before.
8. **Creep starts at t = 0** from the initial OCR/POP state, so an unloaded
   column settles slightly. This is intended. The reference time `tau0`
   (`Section.tau0`, `settings.tau0`, default 1 day) and the
   preconsolidation stress act only as the product
   `tau0 * sigp0^((b-a)/c)`. An equivalent age (`Precon::Age`, `t_age`) is
   `OCR = (t_age/tau0)^(c/(b-a))`, fixed when the column is built
   (`Model::with_tau0`); its result does not depend on `tau0`.

9. **Submergence** (`Model.submergence`, off by default) reduces total
   stress by `gamma_unsat - gamma_sat + GAMMA_W` per metre of fill or soil
   that started above the water table and now lies below it. Fill height is
   `q(x)/gamma_unsat`; loads without `fill` never submerge. The relief acts
   on all cells below the submerged material, without spreading. The relief
   is an unknown next to `u`: `newton_with_relief` solves both together
   (Woodbury on the tridiagonal matrix), and a step converges when `du` and
   the gap between the relief in use and the relief of the iterate are both
   below tolerance. Do not go back to a relief that is frozen in the
   Jacobian: MSettle benchmark 3-4 does not converge that way.
10. **Monte Carlo** draws all random numbers up front, four per soil and
    realisation in a fixed order (permeability, b, c, POP), so a seed gives
    the same result on any number of threads and switching one variation
    on does not change the draws of the others. A coefficient of variation
    of 0 leaves a parameter bit-for-bit unchanged.

11. **Terzaghi consolidation** (`Consolidation::Terzaghi`, off by default;
    input `cv`, `ch` per soil in m2/day, `ch` defaults to `cv`). `u` per
    cell follows the linear equation
    `mv*h0*(u - u_old - dsig_step)/dt = -sum T*(u - u_j) - sink*(u - u_drain)`
    with `dsig_step` the change of total stress over the step, `T` as in
    Darcy with `cv*mv` in place of `k/gamma_w`, and
    `sink = 8*ch*mv/(mu*De^2)*h0`: backward Euler, one Thomas solve, no
    Newton. The flow geometry is the initial one, also with natural strain.
    - **Uncoupled.** The constitutive model, with the implicit creep
      increment of 2, is integrated afterwards at
      `sig_tot0 + dsig - u_hydro - u` (clamped at `SE_MIN` for the
      constitutive model only; `u` itself is not capped). Strain never
      feeds back into `u`. Do not add a creep or stiffness source to this
      equation; that is what Darcy is for.
    - **Layer boundaries** (`storage_from_kv`): no soil gives `kv` -> equal
      `mv` in all soils (the ratio of `cv` governs the flux); every soil
      gives `kv` -> `mv = kv/(cv*GAMMA_W)`; a mix is rejected. Only ratios
      of `mv` matter. Several soils without `kv` give a warning
      (`Section::warnings`, printed by the CLI on stderr), not an error.
    - `ck` is rejected with Terzaghi, `cv`/`ch` with Darcy. Well resistance
      (`qw`) with Terzaghi needs `kh` for the soils the drain crosses.
    - With submergence, `u` and the relief are solved together with
      `newton_with_relief` (see 9); its storage (`mv*h0`) and the
      constitutive volume change are separate arguments.
    - The fit multiplier `k` and the Monte Carlo permeability variation act
      on `cv` and `ch` (and on `kv`, `kh` when given, so `mv` stays).
    - Darcy results are bit-for-bit unchanged by the existence of this
      model.

12. **Undrained shear strength** (`Soil.shansep`, off by default) is
    output only: `su = s * sig_eff^(1-m) * sig_yield^m` in `CellState`.
    Nothing in the solver may read `su`, `sig_yield` or
    `Cell.sig_eff_max`. `sig_eff_max` is updated only when a step is
    committed (see 3). The yield stress is `max(sigp0, sig_eff_max)`
    (`YieldStress::MaxStress`, default) or the larger of that and
    `sigp0 * exp(eps_vp/(b-a))` (`YieldStress::Isotache`), so OCR is never
    below 1. `su` at an output time is interpolated like the other cell
    values. The profile files and the Python `profile()` get the two
    columns only when a soil has `shansep`; without it results and files
    are bit-for-bit as before. Not part of Monte Carlo (see 10) or the fit.

13. **State for a coupled calculation.** `CellState` carries `u_hydro`,
    `sig_tot` (`sig_tot0 + Cell.dsig`: load minus submergence relief at
    the last committed step) and `layer`; `sig_eff = sig_tot - u_hydro - u`
    unless clamped at `SE_MIN`. `layer` counts the layers of the column in
    a `Model` result and `Section::layers` in a `Section` result (they
    differ where a layer pinches out). Darcy stores `Cell.dsig` and never
    reads it. A load step is the start or end of a load stage before the
    end time: `before` is the snapshot at that break point, `after` the
    snapshot after the first time step from it, neither interpolated
    (`Model::run_load_steps`, `SectionResult.load_steps`). Asking for
    them changes no result. `Section::surface_load` weighs loads as
    `Stage::factor` does. State files are written only with
    `output.state = true`.

14. **Fill placed to a level** (`fit_levels`, case file `level` and
    `level_at`). Thickness at an x: `max(0, level - surface + settlement
    at level_at)`; outside the polyline the stage changes nothing. With
    `d` the depth of water above the original surface, the first `d`
    metres of fill are a load of `gamma_sat - GAMMA_W` per metre without
    `fill` and the rest `gamma_unsat` per metre with `fill`; all load in
    place at the start of a stage is read back as thickness that way.
    Placing, the part in water comes first; trimming, last; the time is
    split in proportion to the load. Fixed-point iteration from zero
    settlement until the settlement at the stations changes less than
    `LevelOptions::tolerance` (1 mm), at most 40 runs. Stations: the
    points of the levels, the kinks of surface, layer bases and loads,
    1e-3 m on both sides of the ends of the drains and outside the ends
    of every level (where the load of its stage goes to zero), at most
    `spacing` apart inside the surface. The case file is fitted when it is read
    (`Case::levels`), so every command and every user of `Case` sees
    plain loads. A case without `level` is untouched, bit for bit.

15. **Residual settlement target** (`[design]`, `crates/cli/src/design.rs`).
    The residual settlement is `settlement(residual_to) -
    settlement(residual_from)`, the largest over `xs`. `solve` tries
    both ends of the interval, then false position with a bisection
    every third step, until the largest residual settlement is within
    `RESIDUAL_TOLERANCE` (1 mm) of `residual_max`; no value when the
    target is not between the two ends. `apply` edits the case file as
    a TOML table and every trial reads it anew (levels are fitted
    again). `Vary::Level` moves the highest points of a `level` only;
    `Vary::Wait(n)` adds the delay to every time at or after the start
    of load `n`, except the placement of loads that start earlier.
    `run`, `mc` and `fit` never read `[design]`.

## Rules for changes

- Every new feature needs a test against a closed-form solution or an
  independent numerical check, not only a regression number.
- The verification tests (`terzaghi`, `terzaghi_profile`, `olson_ramp`, `submerged_fill`,
  `submerged_crust`, `hansbo`, `mu_is_the_mean_of_the_radial_solution`, `ck_on_natural_strain_sets_the_late_decay_rate`, `creep`, `nen_bjerrum_creep`, the `bm*` tests in `msettle_benchmarks.rs`, the `load` tests, `wide_load_matches_1d`,
  the tests in `terzaghi_model.rs`, `reference_time.rs`, `darcy_from_cv.rs`, `piezometric_head.rs`, `shear_strength.rs`, `state.rs` and `levels.rs`) keep their tolerances. If one fails, the change is
  wrong; do not loosen the tolerance.
- The solver core (`column.rs`, `load.rs`) stays free of third-party
  dependencies. Dependencies are allowed in I/O, CLI and binding crates.
- No `unwrap()`/`panic!` on user input. Core functions that take input
  return `Result<_, Error>`; a new input field gets a validation rule and a
  test in `crates/core/tests/validation.rs`.
- Output times never change the time grid: records and cell profiles are
  interpolated linearly between steps.
- Soil parameters in the examples and in tests are illustrative, not site data.
- Documentation: a number in a page comes from a script in `docs/scripts/` or
  `validation/<id>/plot.py`; rerun the script when the model changes and
  update the page. A value presented as measured or published names its
  source, and says so when it was read from a figure. A change in behaviour
  or input updates the user guide and `docs/guide/limitations.md`.
