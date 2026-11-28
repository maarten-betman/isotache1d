# isotache1d

Quasi-2D settlement model in Rust: abc-isotache creep, prefabricated vertical
drains (PVD), natural or linear strain, backward Euler. Comparable in scope to
Deltares D-Settlement (Isotache + Darcy + vertical drains).

The roadmap is in `PLAN.md`. Work through it one work package at a time.

## Commands

```
cargo test --release                              # must pass before and after every change
cargo run --release -- run examples/embankment.toml   # example case: settlement table + CSV files in out/
cargo run --release -- check <case.toml>          # validate a case file without solving
cargo run --release -- fit <case.toml> <plates.csv>   # calibrate on settlement plates
cargo run --release -- mc <case.toml>             # Monte Carlo: P5/P50/P95 of settlement
cargo clippy --workspace --all-targets -- -D warnings

# Python bindings (not part of plain `cargo test`; need Python and maturin)
cd crates/py && maturin develop --release && pytest python/tests
```

## Layout

Cargo workspace.

- `crates/core` (`isotache1d`): the model, no third-party dependencies
  - `src/column.rs`   one vertical: soil cells, Newton solver, time loop
  - `src/material.rs` constitutive models behind `trait Constitutive`, held in the `Material` enum
  - `src/load.rs`     strip loads and stress distribution with depth
  - `src/section.rs`  cross-section geometry, builds and runs the verticals
  - `src/montecarlo.rs` seeded Monte Carlo over soil parameters (own xorshift generator)
  - `src/error.rs`    `Error::{InvalidInput, NoConvergence}` and the validation helpers
  - `src/examples.rs` example section shared by the tests
  - `tests/`          regression numbers, one test per validation rule, MSettle manual benchmarks
- `crates/fit` (`isotache-fit`): calibration on settlement plates, no third-party dependencies
  - `src/lm.rs`       Levenberg-Marquardt with bounds, finite-difference Jacobian
  - `src/lib.rs`      fit parameters per soil, residuals, `fit()`
- `crates/cli` (`isotache-cli`, binary `isotache`): serde/toml/clap live here
  - `src/input.rs`    TOML schema, converted to core types
  - `src/output.rs`   CSV files, the settlement table and the fit report
  - `src/plates.rs`   plate readings (CSV: `x_m, t_day, settlement_m[, weight]`)
- `crates/py` (`isotache-settlement`, Python module `isotache_settlement`): PyO3 bindings
  - `src/lib.rs`      `run`, `column`, `fit`, `monte_carlo`; the solve releases the GIL
  - `LICENSE`         copy of the root `LICENSE` (MIT), so that it ships in the wheel and sdist; keep them equal
  - `python/tests/`   pytest smoke tests
  - excluded from `default-members`, so `cargo test` works without Python
- `.github/workflows/python.yml`: tests on PRs; a tag `v*` builds wheels and publishes to PyPI
- `benchmarks/README.md`: the MSettle/D-Settlement manual benchmarks, results and differences
- `examples/embankment.ipynb`: notebook tour of the Python package
- `examples/embankment.toml`: the example case; must stay equal to
  `examples::example_section()` (a CLI test checks this)

## Units

m, day, kPa, kN/m3. Permeability in m/day. `GAMMA_W = 9.81`. Depth `z` is
positive downwards from the original surface; elevation `y` is positive
upwards. Compression and settlement are positive.

## Numerical conventions that must not change silently

1. **Unknown** is excess pore pressure `u` per cell. Effective stress is
   `sig_tot0 + dsig(t) - u_hydro - u`, clamped at `SE_MIN`.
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
   rejected with natural strain.
6. **Drain sink** per cell is `8*kh/(gamma_w*mu*De^2) * h * (u - u_drain)`
   (Hansbo, equal strain), with `mu` including smear and optional well
   resistance.
7. **Jacobian** is tridiagonal with positive diagonal and non-positive
   off-diagonals. Geometry and permeability are frozen within a Newton
   iteration and refreshed between iterations. With submergence on, a
   low-rank term is added for the partly submerged items (see 9); without
   it the plain Thomas solve is used and results are bit-for-bit as before.
8. **Creep starts at t = 0** from the initial OCR/POP state, so an unloaded
   column settles slightly. This is intended.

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

## Rules for changes

- Every new feature needs a test against a closed-form solution or an
  independent numerical check, not only a regression number.
- The verification tests (`terzaghi`, `terzaghi_profile`, `olson_ramp`, `submerged_fill`,
  `submerged_crust`, `hansbo`, `creep`, `nen_bjerrum_creep`, the `bm*` tests in `msettle_benchmarks.rs`, the `load` tests, `wide_load_matches_1d`) keep their tolerances. If one fails, the change is
  wrong; do not loosen the tolerance.
- The solver core (`column.rs`, `load.rs`) stays free of third-party
  dependencies. Dependencies are allowed in I/O, CLI and binding crates.
- No `unwrap()`/`panic!` on user input. Core functions that take input
  return `Result<_, Error>`; a new input field gets a validation rule and a
  test in `crates/core/tests/validation.rs`.
- Output times never change the time grid: records and cell profiles are
  interpolated linearly between steps.
- Soil parameters in the examples and in tests are illustrative, not site data.
