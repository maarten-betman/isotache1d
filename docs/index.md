# isotache1d

isotache1d computes the settlement of soft soil under embankments. It is a
quasi-2D model: a cross-section is solved as a row of independent verticals.
Each vertical is a 1D column with consolidation and creep. The verticals
share only the spread of the strip loads with depth.

The solver is written in Rust. It is used through the command line program
`isotache` or through the Python package `isotache_settlement`. A case is
one TOML file.

## What the model does

- **Compression and creep.** The abc-isotache model (Den Haan, 1996) in
  natural or linear strain. NEN-Bjerrum parameters (RR, CR, C_alpha) are
  accepted in linear strain.
- **Consolidation.** Vertical Darcy flow with excess pore pressure as the
  unknown, optionally with strain dependent permeability. The surface is
  drained; the bottom is drained or impervious.
- **Vertical drains.** Prefabricated vertical drains (PVD) as a sink term
  per cell (Hansbo, 1981), with smear, optional well resistance, an
  installation time and an optional vacuum.
- **Loads.** Strip loads as polylines of surface pressure, placed instantly
  or over a period. The stress increase with depth follows from Flamant's
  solution for an elastic half-space.
- **Submergence.** Optional loss of weight of fill and soil that settle
  below the water table.
- **Geometry.** Surface and layer bases are polylines, so layers may change
  thickness and pinch out across the section.
- **Calibration.** Least-squares fit of permeability, b, c and POP per soil
  on settlement plate readings.
- **Monte Carlo.** P5, P50 and P95 of settlement for random permeability,
  b, c and POP per soil.
- **Undrained shear strength.** Optional output per cell from the effective
  stress and the yield stress (SHANSEP), to follow the strength gain under
  a staged load.

Time integration is backward Euler with a Newton solve per step. The theory
pages give the equations as they are in the code:
[theory overview](theory/index.md).

## What the model does not do

- No horizontal flow between verticals and no lateral deformation.
- No stability or bearing capacity check. The undrained shear strength is
  output for such a check, made elsewhere.
- No horizontal displacements.
- Only two constitutive models: abc-isotache and NEN-Bjerrum.
- Not validated as a predictive tool without calibration: of five
  published cases computed with published parameters, one was predicted
  within a few centimetres. The
  [validation pages](validation/index.md) give the numbers.

Read [Limitations](guide/limitations.md) before using results.

## Example result

The repository ships one example case, `examples/embankment.toml`: an
embankment on peat over soft clay, with the peat base dipping from 2 m depth
on the left to 4 m on the right. The fill is placed in two stages, 54 kPa at
day 0 and 36 kPa more at day 90. Drains at 1 m spacing reach the base of the
clay at 10 m depth.

![Settlement against time at x = -10, 0 and 10 m in the example case](assets/figures/index_settlement_time.png)

The figure shows the three verticals at x = -10, 0 and 10 m. The settlement
at 10 000 days is 2.087 m, 2.845 m and 2.232 m. The right slope settles more
than the left one because the peat is thicker there.

![Settlement trough of the example case at 90, 365, 1000 and 10000 days](assets/figures/index_trough.png)

The second figure shows the settlement trough at the four output times of
the case, at its 13 output verticals. Both figures are made by
`docs/scripts/index_example.py`.

!!! note "Illustrative parameters"
    The soil parameters in the examples and in the tests are illustrative.
    They are not site data and the results are not a prediction for any
    site.

## Where to go next

| You want to | Page |
|---|---|
| Build the program | [Installation](getting-started/installation.md) |
| Run the example from the command line | [First run with the CLI](getting-started/quickstart.md) |
| Run the example from Python | [First run with Python](getting-started/python.md) |
| Write your own case | [Case file reference](guide/case-file.md) |
| Look up a command or an output column | [Command line](guide/cli.md), [Python API](guide/python-api.md) |
| See worked cases: a reclamation bund, a surcharge on work boxes | [Examples](examples/index.md) |
| Calibrate on settlement plates | [Fitting to settlement plates](guide/fitting.md) |
| Get a range instead of one number | [Monte Carlo](guide/monte-carlo.md) |
| Know the equations | [Theory](theory/index.md) |
| Know how the model was checked | [Validation](validation/index.md) |

## Licence

isotache1d is released under the MIT licence. The licence text is in the
file `LICENSE` in the repository.

## References

- Den Haan, E.J. (1996). A compression model for non-brittle soft clays and
  peat. *Géotechnique* 46(1), 1-16.
- Hansbo, S. (1981). Consolidation of fine-grained soils by prefabricated
  drains. *Proceedings of the 10th International Conference on Soil
  Mechanics and Foundation Engineering*, Stockholm, Vol. 3, 677-682.
