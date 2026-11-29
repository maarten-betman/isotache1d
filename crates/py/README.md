# isotache-settlement

Settlement of soft soil under embankments, as a quasi-2D model: a
cross-section is solved as a row of independent verticals that share the
spread of the strip loads.

- abc-isotache creep (Den Haan) in natural or linear strain, or NEN-Bjerrum
  parameters (RR, CR, C_alpha) in linear strain
- consolidation with Darcy flow, backward Euler in time
- prefabricated vertical drains (Hansbo) with smear, well resistance and vacuum
- staged and ramped loads, optional submergence of fill
- calibration on settlement plates
- Monte Carlo over soil parameters

The solver is written in Rust. Units: m, day, kPa, kN/m3; permeability in
m/day.

## Install

The package is not on PyPI yet. Once it is released:

```
pip install isotache-settlement
```

Until then, build it from source as described under Development below.

## Use

A case is a TOML file, or a dict with the same layout. See
[`examples/embankment.toml`](https://github.com/maarten-betman/isotache1d/blob/main/examples/embankment.toml)
for a commented example.

```python
import isotache_settlement as iso

res = iso.run("embankment.toml")
res.xs            # x of the verticals, shape (nx,)
res.times         # output times, shape (nt,)
res.settlement    # settlement in m, shape (nx, nt)
res.u_avg         # average excess pore pressure in kPa, shape (nx, nt)
res.timeseries(0)     # every time step of vertical 0: dict of arrays
res.profile(0, 3)     # all cells of vertical 0 at output time 3: dict of arrays

col = iso.column("embankment.toml", x=0.0)
col.t, col.settlement, col.u_avg, col.u_max

fit = iso.fit("embankment.toml", plates, soils=["peat"], params=["k", "pop"])
fit.parameters, fit.rms, fit.correlation

mc = iso.monte_carlo("embankment.toml", realisations=200, seed=1)
mc.p5, mc.p50, mc.p95     # quantiles of settlement, shape (nx, nt)
mc.residual_p50           # settlement between two times, when asked for
```

`plates` is a list or array of rows `x, t, settlement[, weight]`, or the
path of a CSV file with those columns.

Monte Carlo varies the soils that have a `variation` table in the case
(coefficients of variation for `kv`, `kh`, `b`, `c` and `pop`). The same
seed gives the same result.

Bad input raises `ValueError`, a missing file `OSError`, and a calculation
that does not converge `RuntimeError`. The calculation releases the GIL.

## Develop

```
pip install maturin pytest numpy
cd crates/py
maturin develop --release
pytest python/tests
```

## Licence

MIT, see `LICENSE`.
