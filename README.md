# isotache1d

Quasi-2D settlement model for soft soil under embankments, written in Rust.
A cross-section is solved as a row of independent verticals that share the
spread of the strip loads.

- abc-isotache creep in natural or linear strain, or NEN-Bjerrum parameters
  (RR, CR, C_alpha) in linear strain
- consolidation with Darcy flow or Terzaghi with `cv` and `ch`, backward Euler in time
- prefabricated vertical drains (PVD) with smear, well resistance and vacuum
- staged and ramped loads, optional submergence of fill
- calibration on settlement plates
- Monte Carlo over soil parameters
- undrained shear strength per cell (SHANSEP) as output, to follow strength gain
- command line program `isotache` and Python package `isotache_settlement`

Documentation: <https://maarten-betman.github.io/isotache1d/>

Units: m, day, kPa, kN/m3; permeability in m/day. Soil parameters in the
examples and tests are illustrative, not site data.

## Commands

```
cargo test --release                              # must pass before and after every change
cargo run --release -- run examples/embankment.toml   # example case: settlement table + CSV files in out/
cargo run --release -- check <case.toml>          # validate a case file without solving
cargo run --release -- fit <case.toml> <plates.csv>   # calibrate on settlement plates
cargo run --release -- mc <case.toml>             # Monte Carlo: P5/P50/P95 of settlement
cargo run --release -- darcy-from-cv <case.toml>  # kv, kh, ck that give the cv of a Terzaghi case
cargo run --release -- levels <case.toml>         # the loads that bring fill to the levels of a case
cargo run --release -- residual <case.toml>       # the residual settlement against the target of [design]
cargo run --release -- design <case.toml> --vary level --load 1 --min 3 --max 6   # the surcharge level that meets it
cargo clippy --workspace --all-targets -- -D warnings

# Python bindings (not part of plain `cargo test`; need Python and maturin)
cd crates/py && maturin develop --release && pytest python/tests

# Documentation site (needs `pip install -r docs-requirements.txt`)
zensical build --clean --strict
```

## Layout

- `crates/core`: the model, no third-party dependencies
- `crates/fit`: calibration on settlement plates
- `crates/cli`: the `isotache` binary and the TOML case file
- `crates/py`: Python bindings (PyO3)
- `examples/embankment.toml`: the example case; `examples/terzaghi.toml`: the same with Terzaghi consolidation
- `examples/reclamation/`, `examples/surcharge-boxes/`: two worked embankment cases with their figures
- `validation/`: published cases and the tutorials of the D-Settlement manual
- `benchmarks/README.md`: benchmarks from the MSettle manual
- `docs/`: source of the documentation site (Zensical)

## Licence

MIT, see [`LICENSE`](LICENSE).
