# D-Settlement tutorial 1: building site preparation

This page compares the model with D-Settlement 23.2 on the first tutorial
of its user manual: a soft clay site that is raised with 1 m of sand and
preloaded with 1 m more for 200 days. It is a comparison between two
programs, not with measurements.

Summary of the result, settlement of the surface:

| Variant | D-Settlement, 200 days | this model | D-Settlement, 10 000 days | this model |
|---|---|---|---|---|
| 1d, all layers drained | 0.414 m | 0.411 m | 0.416 m | 0.413 m |
| 1b, Darcy consolidation | 0.264 m | 0.255 m | 0.381 m | 0.379 m |
| 1a, Darcy with submergence | 0.258 m | 0.249 m | 0.352 m | 0.350 m |
| 1e, Darcy, equivalent age 200 days | 0.345 m | 0.334 m | 0.562 m | 0.561 m |
| 1c, Terzaghi consolidation | 0.178 m | 0.237 m | 0.416 m | 0.387 m |

The drained and the Darcy variants agree within 0.004 m at the end and
within 0.010 m from day 100 on. In the first days this model settles
faster, by up to 0.02 m. The Terzaghi variant differs by up to 0.09 m:
the two programs mean different things by "Terzaghi".

## The case

The tutorial is chapter 8 of the D-Settlement user manual (Deltares,
2023). A site has to be raised by 1 m of sand. The subsoil is 6 m of
overconsolidated clay on sand. A temporary load of 1 m more sand lies on
it from the start until day 200, to reduce the settlement that remains
after day 600. The calculation runs to 10 000 days.

| Layer | Depth [m] | Unit weight [kN/m3] | RR | CR | \(C_\alpha\) | OCR | \(c_v\) [m2/s] |
|---|---|---|---|---|---|---|---|
| Clay, sandy | 0 to 1.5 | 16 | 0.0125 | 0.15 | 0.007 | 1.66 | 1e-6 |
| Clay, organic | 1.5 to 5.5 | 14 | 0.03 | 0.23 | 0.02 | 2.69 | 4e-8 |
| Clay, sandy | 5.5 to 6 | 16 | 0.0125 | 0.15 | 0.007 | 1.66 | 1e-6 |
| Sand | 6 to 11 | 18 above, 20 below the water table | 0.0001 | 0.0023 | 0 | 1 | drained |

The soil model is NEN-Bjerrum with linear strain. The water table lies
0.5 m below the surface. The sand has a piezometric level at the surface,
0.5 m higher; over the organic clay the level rises linearly from the one
to the other. The loads are 100 m wide and the vertical is in the middle,
so spreading of the load with depth plays no part.

The table is Table 8.1 of the manual. Two things that the manual shows
only in screenshots were read from the input files that are installed
with D-Settlement 23.2.1 (`Tutorial-1a.sli` to `1e.sli`): the unit weight
of the load, 17 kN/m3 above and 19 kN/m3 below the water table, and which
piezometric line belongs to which layer. Those files are not in this
repository.

The five variants of the tutorial:

| Variant | Consolidation | Other |
|---|---|---|
| 1a | Darcy | submerging on |
| 1b | Darcy | |
| 1c | Terzaghi | |
| 1d | all layers drained | |
| 1e | Darcy | equivalent age of 200 days for both clays in place of the OCR |

## The reference curves

The curves of D-Settlement come from its output files of the tutorial
(`Tutorial-1a.sld` to `1e.sld`), which are installed with the program and
hold the settlement at every time step. They were not read from figures.
The values agree with the ones quoted in the manual (for example 0.352 m
and 0.262 m for variant 1a at 10 000 and 600 days). The curves are in
`validation/dsettlement-tutorial-1/dsettlement_1*.csv` with their origin
in the header.

The output files list the hydraulic head per time step at a number of
nodes, without their depth. The node at 3.5 m depth, in the middle of the
organic clay, was found from its initial effective stress.

## How the case is built here

The case files are `validation/dsettlement-tutorial-1/case_1a.toml` to
`case_1e.toml`, written by `make_cases.py` in that folder.

- **Piezometric level.** `head_base = 0.0` at the base of the organic
  clay.
- **Loads.** Two loads of 17 kPa at t = 0 and one of -17 kPa at day 200,
  each made very wide so that there is no spreading, with a `fill` table of
  17 and 19 kN/m3 for the submergence of variant 1a.
- **Drained (1d).** All soils have a permeability of 10 m/day.
- **Terzaghi (1c).** `cv` of the table, in m2/day.
- **Darcy (1a, 1b, 1e).** D-Settlement's Darcy model takes the
  consolidation coefficient and turns it into a permeability that falls
  with strain, at every depth (user manual, equation 17.8). Here
  `darcy_from_cv` does that conversion, which gives one `kv` and `ck` per
  soil. The clay is therefore split into soils of 0.5 m, twelve in all.
  `ck` is not accepted for a soil with an OCR at the surface, so the top
  0.5 m has a constant permeability.
- **Equivalent age (1e).** `t_age = 200.0` for both clays.

Cell size 0.05 m, default time grid.

## Results

![Settlement against time for the five variants, this model as solid lines and D-Settlement as dashed lines](../assets/figures/dsettlement_tutorial1_settlement.png)

| Variant | t [day] | D-Settlement [m] | this model [m] | difference [m] | |
|---|---|---|---|---|---|
| 1d | 1 | 0.224 | 0.221 | -0.003 | -1 % |
| 1d | 10 | 0.296 | 0.293 | -0.003 | -1 % |
| 1d | 100 | 0.386 | 0.383 | -0.004 | -1 % |
| 1d | 200 | 0.414 | 0.411 | -0.004 | -1 % |
| 1d | 300 | 0.390 | 0.386 | -0.004 | -1 % |
| 1d | 600 | 0.391 | 0.387 | -0.003 | -1 % |
| 1d | 1500 | 0.394 | 0.391 | -0.003 | -1 % |
| 1d | 10 000 | 0.416 | 0.413 | -0.003 | -1 % |
| 1c | 1 | 0.009 | 0.052 | +0.042 | +459 % |
| 1c | 10 | 0.031 | 0.116 | +0.085 | +278 % |
| 1c | 100 | 0.118 | 0.201 | +0.083 | +70 % |
| 1c | 200 | 0.178 | 0.237 | +0.059 | +33 % |
| 1c | 300 | 0.213 | 0.243 | +0.029 | +14 % |
| 1c | 600 | 0.290 | 0.268 | -0.022 | -7 % |
| 1c | 1500 | 0.374 | 0.311 | -0.063 | -17 % |
| 1c | 10 000 | 0.416 | 0.387 | -0.029 | -7 % |
| 1b | 1 | 0.066 | 0.079 | +0.012 | +19 % |
| 1b | 10 | 0.131 | 0.143 | +0.011 | +9 % |
| 1b | 100 | 0.225 | 0.220 | -0.005 | -2 % |
| 1b | 200 | 0.264 | 0.255 | -0.009 | -4 % |
| 1b | 300 | 0.259 | 0.252 | -0.007 | -3 % |
| 1b | 600 | 0.273 | 0.267 | -0.007 | -2 % |
| 1b | 1500 | 0.303 | 0.297 | -0.005 | -2 % |
| 1b | 10 000 | 0.381 | 0.379 | -0.002 | 0 % |
| 1a | 1 | 0.066 | 0.079 | +0.012 | +19 % |
| 1a | 10 | 0.130 | 0.142 | +0.011 | +9 % |
| 1a | 100 | 0.220 | 0.216 | -0.005 | -2 % |
| 1a | 200 | 0.258 | 0.249 | -0.009 | -3 % |
| 1a | 300 | 0.250 | 0.244 | -0.007 | -3 % |
| 1a | 600 | 0.262 | 0.256 | -0.006 | -2 % |
| 1a | 1500 | 0.286 | 0.281 | -0.004 | -2 % |
| 1a | 10 000 | 0.352 | 0.350 | -0.001 | 0 % |
| 1e | 1 | 0.076 | 0.094 | +0.019 | +25 % |
| 1e | 10 | 0.150 | 0.173 | +0.023 | +15 % |
| 1e | 100 | 0.284 | 0.282 | -0.002 | -1 % |
| 1e | 200 | 0.345 | 0.334 | -0.010 | -3 % |
| 1e | 300 | 0.349 | 0.341 | -0.008 | -2 % |
| 1e | 600 | 0.385 | 0.377 | -0.008 | -2 % |
| 1e | 1500 | 0.448 | 0.442 | -0.007 | -2 % |
| 1e | 10 000 | 0.562 | 0.561 | -0.001 | 0 % |

The tutorial asks for the settlement that remains between day 600 and day
10 000, with a limit of 0.10 m:

| Variant | D-Settlement [m] | this model [m] | difference [m] |
|---|---|---|---|
| 1d | 0.025 | 0.026 | +0.001 |
| 1c | 0.126 | 0.119 | -0.007 |
| 1b | 0.107 | 0.113 | +0.005 |
| 1a | 0.090 | 0.094 | +0.005 |
| 1e | 0.177 | 0.184 | +0.008 |

Both programs put variant 1a just under the limit and the others, except
the drained one, over it.

### Excess pore pressure

![Excess head at 3.5 m depth against time for variants 1b and 1e, this model and D-Settlement](../assets/figures/dsettlement_tutorial1_head.png)

Excess hydraulic head in the middle of the organic clay, 3.5 m below the
surface. The load of 34 kPa is 3.47 m of head.

| Variant | t [day] | D-Settlement [m] | this model [m] | difference [m] |
|---|---|---|---|---|
| 1b | 1 | 3.47 | 3.47 | 0.00 |
| 1b | 10 | 3.44 | 3.47 | +0.03 |
| 1b | 100 | 2.53 | 2.58 | +0.05 |
| 1b | 200 | 2.29 | 2.23 | -0.06 |
| 1b | 300 | 0.60 | 0.59 | -0.01 |
| 1b | 1000 | 0.40 | 0.42 | +0.02 |
| 1e | 1 | 3.48 | 3.47 | 0.00 |
| 1e | 10 | 3.57 | 3.52 | -0.04 |
| 1e | 100 | 3.55 | 3.36 | -0.19 |
| 1e | 200 | 3.32 | 3.15 | -0.17 |
| 1e | 300 | 1.41 | 1.35 | -0.06 |
| 1e | 1000 | 0.80 | 0.82 | +0.02 |

In variant 1b the two agree within 0.06 m of head, also through the
unloading at day 200. In variant 1e the creep of the young clay raises the
pore pressure above the load in both programs. D-Settlement reaches
3.79 m, this model 3.54 m, and between day 100 and 200 this model is
about 0.2 m lower.

## Discussion

**Drained (1d).** This variant has no consolidation. It tests the
NEN-Bjerrum model with loading and unloading, the initial stress with the
piezometric level, and the load. The difference is 0.003 to 0.004 m (1 %)
at all times. Part of it is the cell size: with cells of 0.005 m the
model gives 0.2225 m at day 1 and 0.4140 m at the end, against 0.2243 and
0.4155 m. The rest, 0.002 m, is not explained.

| Cell size | 1 day [m] | 10 000 days [m] |
|---|---|---|
| D-Settlement | 0.2243 | 0.4155 |
| 0.1 m | 0.2204 | 0.4119 |
| 0.05 m | 0.2215 | 0.4130 |
| 0.02 m | 0.2222 | 0.4137 |
| 0.005 m | 0.2225 | 0.4140 |

**Darcy (1a, 1b, 1e).** From day 100 on the difference is at most
0.010 m (4 %), and at the end 0.002 m. In the first ten days this model
is 0.011 to 0.023 m ahead. Three things differ in how the permeability
enters, and each acts mainly early:

- D-Settlement applies the conversion from \(c_v\) at every depth. Here
  each soil of 0.5 m has one value.
- The top 0.5 m has no `ck` here.
- According to the user manual (section 17.3.1) D-Settlement computes an
  excess head only below the water table. Here the 0.5 m above it
  consolidates as well.

The table shows what these choices do in variant 1b:

| Case | 10 days [m] | 200 days [m] | 10 000 days [m] |
|---|---|---|---|
| D-Settlement 1b | 0.131 | 0.264 | 0.381 |
| Clay split into soils of 4 m | 0.141 | 0.255 | 0.380 |
| Soils of 1 m | 0.145 | 0.256 | 0.380 |
| Soils of 0.5 m (the case file) | 0.143 | 0.255 | 0.379 |
| Soils of 0.25 m | 0.135 | 0.253 | 0.378 |
| Soils of 0.5 m, constant permeability (no `ck`) | 0.153 | 0.273 | 0.385 |
| Soils of 0.5 m, hydrostatic (no `head_base`) | 0.140 | 0.248 | 0.361 |

Finer soils bring day 10 closer and leave the later times almost as they
are. Without `ck` the model is faster at all times. Without the
piezometric level the final settlement is 0.018 m lower: the higher level
under the clay lowers the effective stress, so the load passes the
preconsolidation stress over a larger depth.

**Submergence (1a against 1b).** Submergence lowers the final settlement
by 0.029 m in both programs (0.381 to 0.352 m in D-Settlement, 0.379 to
0.350 m here).

**Equivalent age (1e).** With an age of 200 days in place of the OCR the
final settlement rises from 0.381 to 0.562 m in D-Settlement and from
0.379 to 0.561 m here.

**Terzaghi (1c).** The curves differ by up to 0.09 m, and they should.
D-Settlement's Terzaghi model multiplies the settlement of the drained
calculation by a degree of consolidation. This model solves the pore
pressure with the same \(c_v\) and computes the strain of every depth
from it, see
[Consolidation and vertical drains](../theory/consolidation.md#msettle-and-d-settlement).
Three differences follow:

- Early on this model is far ahead, because the sandy clay at the top
  consolidates in days and yields, while D-Settlement gives every layer
  the same small share of its final settlement.
- D-Settlement ends at the drained settlement by construction (0.416 m
  in 1c and in 1d). This model ends at 0.387 m: the soil has spent a long
  time at a lower effective stress and has crept less.
- At day 100 this model's Terzaghi result (0.201 m) lies closer to
  D-Settlement's Darcy result (0.225 m) than to D-Settlement's own
  Terzaghi result (0.118 m). The manual itself calls its Darcy model the
  more accurate one for the settlement in time.

## What this comparison does and does not show

- The two programs give the same settlement for this case when the
  consolidation is modelled in the same way: drained, or Darcy with the
  permeability from \(c_v\). That covers the NEN-Bjerrum model with
  unloading, the equivalent age, the piezometric level, submergence, and
  the conversion of \(c_v\).
- It is a comparison with another program, on a tutorial case with
  illustrative parameters. It says nothing about how either program
  performs on a real site.
- There are no vertical drains in this tutorial, and load spreading plays
  no part in it.
- The early difference in the Darcy variants is described, not resolved.

## Reproduce

```
python3 validation/dsettlement-tutorial-1/make_cases.py   # writes the case files
python3 validation/dsettlement-tutorial-1/plot.py         # figures and the numbers of this page
```

## References

- Deltares (2023). *D-Settlement. Embankment design and soil settlement
  prediction. User Manual*, version 23.2. Deltares, Delft.
