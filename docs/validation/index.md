# Validation overview

This part of the documentation shows how far the model can be trusted, in
three steps of decreasing strictness:

1. **Closed-form solutions.** The model must reproduce them within a fixed
   tolerance. These are automated tests; a change that breaks one is wrong.
2. **Benchmarks of another program.** The verification chapters of the
   MSettle 8.2 manual, the predecessor of D-Settlement.
3. **Published cases.** One laboratory series and four field cases from the
   literature, with measured settlements.

The first two steps check that the equations are solved correctly. The third
checks whether the equations describe real soil, and there the result is
mixed. This page gives the numbers; each case page gives the inputs, the
sources and the reasons.

## Closed-form solutions

Every test below runs with `cargo test --release`. The page
[Closed-form solutions](analytical.md) derives the reference solutions and
plots the model against them.

| Test | Checks | Tolerance in the test | Largest difference found |
|---|---|---|---|
| `terzaghi` | Average excess pore pressure, one-way drainage | 0.01 of the load | 0.0020 |
| `terzaghi_profile` | Pore pressure profile with depth | 0.01 of the load | 0.0008 |
| `olson_ramp` | Consolidation during and after a ramp load | 0.01 of the load | 0.0021 |
| `hansbo` | Radial consolidation to a vertical drain | 0.01 of the load | 0.0025 |
| `creep`, `nen_bjerrum_creep` | Creep strain at constant effective stress | 2 % | 0.35 % |
| `submerged_fill`, `submerged_crust` | Stress relief when fill or soil sinks below the water table | 0.1 % | below 1e-8 |
| load tests | Stress under strip and trapezoidal loads | 1e-10 and 1e-4 kPa | below 1e-9 kPa |

Three further checks were made for this documentation and are not automated
tests: combined vertical and radial flow against Carrillo's product rule
(largest difference 0.0023), double against single drainage (time ratio
3.999 and 4.000 against 4), and the water balance of a column (closes to
1e-14 m).

These differences belong to the fine time grid of the tests. With the default
time grid the error is larger; see
[Numerical method](../theory/numerics.md) for the convergence study.

## How the figures are drawn

In the figures of these pages the line type says where a curve comes
from:

- a solid line is this model;
- a dashed line is a closed form, a hand method or another program
  (D-Settlement, PLAXIS);
- markers are measurements or values from a table;
- a dash-dot line is this model after a calibration or with an option
  changed, in the colour of the run it belongs to;
- a thin dotted line is a guide, not a result.

Several curves of one kind differ in colour.

## MSettle and D-Settlement

**Manual benchmarks.** Ten benchmarks from the MSettle manual were
rebuilt: four on stress distribution, two on the isotache and NEN-Bjerrum
models in an oedometer test with unloading, one on submerging, two on
Darcy consolidation and one on final settlement. All agree with the
manual's tables to the precision printed there, except the hydraulic heads
of benchmark 3-9, which differ by at most 0.8 %. Seven more were added
from the verification report of D-Settlement 23.2: settlement with
submergence, Terzaghi consolidation, and the leakage length and the head
along a drain with dewatering. See
[MSettle manual benchmarks](msettle.md).

**Tutorial 1 of D-Settlement.** A clay site with loading and partial
unloading, in five variants, against the curves that D-Settlement 23.2
computes for it. With drained layers or Darcy consolidation the settlement
agrees within 0.002 m at 10 000 days and within 0.008 m from day 100 on;
in the first days this model is up to 0.025 m ahead. The Terzaghi variant
differs by up to 0.09 m, because the two programs use different methods
under that name: D-Settlement's method applied to the drained result of
this model gives its curve within 0.001 m. See
[D-Settlement tutorial 1](dsettlement-tutorial-1.md).

**Tutorial 2 of D-Settlement.** An embankment of almost 12 m on peat with
strip drains, built in eight stages, with a preload and with an
underpressure in the drains. From day 900 on the settlement under the
centre agrees within 0.012 m on 3.6 to 3.8 m, and the residual settlement
within 0.014 m. During construction this model consolidates faster: it is
8 to 10 % ahead in settlement at day 140, and its excess pore pressure in
the peat is a quarter of that of D-Settlement. The difference grows with
strain and is not resolved. See
[D-Settlement tutorial 2](dsettlement-tutorial-2.md).

**Tutorial 3 of D-Settlement.** The same embankment with fourteen load
stages, removal of fill and an underpressure, and a fit on 43 settlement
plate readings. From day 1000 on the two programs agree within 0.005 m
under the centre, also with the fit factors of D-Settlement applied.
During construction this model is again faster, by up to 11 %; the
setting `ck_natural_strain` takes away most of that. A fit of
this model on the readings (permeability and CR of the peat) predicts
3.43 m at 10 000 days, against 3.48 m from the fit of D-Settlement;
with `ck_natural_strain` it predicts 3.50 m. See
[D-Settlement tutorial 3](dsettlement-tutorial-3.md).

**Tutorial 4 of D-Settlement.** An embankment of 10 m on 15 m of peat
with a sand replacement, a/b/c model with natural strain, no drains. The
settlement is 2 to 4 % below that of D-Settlement over 10 000 days, and
the excess head agrees within 0.5 m at every depth on heads of up to
21 m. Here this model is not faster than D-Settlement: the flow is
vertical and the strain stays below 22 %. See
[D-Settlement tutorial 4](dsettlement-tutorial-4.md).

## Published cases

Each case has a first run with parameters taken from the publication and
nothing adjusted to the measurements. The pages call this the blind run. A
second, separately labelled run shows what calibration achieves and which
parameters had to change.

"Blind" has a limit here: where the published parameters come from a
back-analysis, their authors knew the measurements. The case pages say where
that applies.

| Case | What it tests | Blind run | After calibration | Quality of the source data |
|---|---|---|---|---|
| [Osaka Bay clay](osaka-thickness.md), laboratory | Creep during consolidation: specimens of 20, 100 and 200 mm | RMS 0.29, 0.86 and 0.62 % strain on a total of 9 to 10 %; the thick specimens are too slow | Fitting on the thin specimen does not repair the thick ones | Curves read from figures, about 0.1 % strain |
| [Bloemendalerpolder](bloemendalerpolder.md), embankment 2 | Peat with wick drains, natural strain, laboratory a, b, c | RMS 0.04 to 0.05 m on 2.2 m; within 0.04 m from day 93 | Not needed | Vector figures, 0.002 m |
| [Bloemendalerpolder](bloemendalerpolder.md), embankment 1 | Peat without drains | Settlement after 3 years within 0.02 m, but consolidation far too slow: 0.93 m against 1.32 m at day 183 | RMS 0.026 m, with a peat permeability 63 times higher, which is not plausible | Vector figures, 0.002 m |
| [Ballina](ballina.md) | Soft structured clay with prefabricated drains, staged filling | 0.99 m against 1.52 m after 3 years, 35 % low | RMS 0.037 m, with permeability times 1.75 and a lower overconsolidation ratio | Read from figures in a later paper, about 0.01 m |
| [Skå-Edeby](ska-edeby.md) | Sand drains at three spacings and an area without drains | Area without drains within 0.02 m for 2000 days; drained areas 28 to 62 % too high at 1000 days | RMS 0.05 m at 1.5 and 2.2 m spacing after fitting soil on the undrained area and one smear ratio; the 0.9 m sector stays 0.20 m short | Read by eye from one figure, about 0.015 m; soil data second hand |
| [Väsby](vasby.md) | 55 years of settlement without drains | 1.54 m against 1.96 m; follows the record for 2 years, then about 0.4 m behind | RMS 0.05 m with permeability times 2.4, but pore pressures then come out too low | Traced from a figure in a thesis, about 0.03 m; original reports not opened |

### What the cases show

- **The model with laboratory parameters predicted one case out of five.**
  That case, Bloemendalerpolder embankment 2, is peat with closely spaced
  drains, where the rate of consolidation matters least. Its good match is
  with uncorrected readings; the original author reduces them by 10 % for
  lateral deformation.
- **The rate of consolidation is the weak point.** In four cases the blind
  run is too slow or too fast, and calibration mostly changes permeability.
  Three of the fitted permeabilities are within a factor of 2.4 of the
  published value, which is inside the usual uncertainty of permeability.
  The factor of 63 for peat is not.
- **Strain-dependent permeability (`ck`) has a large effect and an uncertain
  definition.** At Väsby the blind run gives 1.54 m with the published
  permeability change index and 2.01 m without it. In natural strain the
  model applies `ck` to natural strain, where D-Settlement and the usual
  e-log k law use linear strain; at 35 to 40 % strain that difference is
  large. See [Limitations](../guide/limitations.md).
- **Final settlement is not predicted either.** Ballina is 35 % low and the
  drained areas at Skå-Edeby 28 to 62 % high with published parameters.
- **A one-dimensional model misses settlement from lateral deformation.** At
  Ballina 0.27 m is already missing just after filling.
- **Creep from t = 0 matters for aged, nearly normally consolidated clay.**
  With the published preconsolidation, the column at Väsby settles 0.36 m in
  57 years without any load. The model has no input for the age of a
  deposit.
- **Every field comparison except Bloemendalerpolder rests on second-hand
  data**, read from figures in later publications. The original reports
  could not be opened while these pages were written.

In short: the numerical solution is verified. As a predictive tool without
calibration the model is not validated by these cases. With settlement
plates to calibrate on, it reproduces the measured curves to a few
centimetres in most cases, and the page
[Fitting to settlement plates](../guide/fitting.md) describes how.

## Reproducing the results

Each published case has a directory under `validation/` in the repository
with the case files, the measurements as CSV with their origin in the header,
and a script that runs the model, prints the numbers of the page and writes
its figures:

```
python3 validation/bloemendalerpolder/plot.py
python3 docs/scripts/validation_analytical.py
python3 docs/scripts/validation_msettle.py
```

The scripts need the Python package; see
[Installation](../getting-started/installation.md).

## References

The publications are listed on the page of each case and together in
[References](../references.md).
