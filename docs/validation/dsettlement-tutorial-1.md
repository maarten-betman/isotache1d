# D-Settlement tutorial 1: building site preparation

This page compares the model with D-Settlement 23.2 on the first tutorial
of its user manual: a soft clay site that is raised with 1 m of sand and
preloaded with 1 m more for 200 days. It is a comparison between two
programs, not with measurements.

Summary of the result, settlement of the surface:

| Variant | D-Settlement, 200 days | this model | D-Settlement, 10 000 days | this model |
|---|---|---|---|---|
| 1d, all layers drained | 0.414 m | 0.413 m | 0.416 m | 0.416 m |
| 1b, Darcy consolidation | 0.264 m | 0.258 m | 0.381 m | 0.382 m |
| 1a, Darcy with submergence | 0.258 m | 0.251 m | 0.352 m | 0.352 m |
| 1e, Darcy, equivalent age 200 days | 0.345 m | 0.337 m | 0.562 m | 0.564 m |
| 1c, Terzaghi consolidation | 0.178 m | 0.240 m | 0.416 m | 0.389 m |

The drained variant agrees within 0.001 m at all times. The Darcy
variants agree within 0.002 m at the end and within 0.008 m from day 100
on; in the first days this model settles faster, by up to 0.025 m. The
Terzaghi variant differs by up to 0.09 m: the two programs mean different
things by "Terzaghi". D-Settlement's method, applied to the drained
calculation of this model, gives D-Settlement's Terzaghi curve within
0.001 m.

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
- **Sand.** The tutorial gives the sand \(C_\alpha = 0\). Here it has
  `c_alpha = 1e-5`. In this model all strain on the virgin line comes
  from the creep term, so with 0 only RR would act, see
  [Limitations](../guide/limitations.md). With a very small value the
  strain of CR comes at once, which is what D-Settlement computes. It is
  0.0025 m of settlement, see the discussion of variant 1d.

Cell size 0.05 m, default time grid.

## Results

![Settlement against time for the five variants, this model as solid lines and D-Settlement as dashed lines](../assets/figures/dsettlement_tutorial1_settlement.png)

| Variant | t [day] | D-Settlement [m] | this model [m] | difference [m] | |
|---|---|---|---|---|---|
| 1d | 1 | 0.224 | 0.224 | 0.000 | 0 % |
| 1d | 10 | 0.296 | 0.295 | -0.001 | 0 % |
| 1d | 100 | 0.386 | 0.385 | -0.001 | 0 % |
| 1d | 200 | 0.414 | 0.413 | -0.001 | 0 % |
| 1d | 300 | 0.390 | 0.389 | -0.001 | 0 % |
| 1d | 600 | 0.391 | 0.390 | -0.001 | 0 % |
| 1d | 1500 | 0.394 | 0.393 | -0.001 | 0 % |
| 1d | 10 000 | 0.416 | 0.416 | 0.000 | 0 % |
| 1c | 1 | 0.009 | 0.054 | +0.045 | +486 % |
| 1c | 10 | 0.031 | 0.118 | +0.087 | +286 % |
| 1c | 100 | 0.118 | 0.204 | +0.086 | +73 % |
| 1c | 200 | 0.178 | 0.240 | +0.061 | +35 % |
| 1c | 300 | 0.213 | 0.245 | +0.032 | +15 % |
| 1c | 600 | 0.290 | 0.271 | -0.019 | -7 % |
| 1c | 1500 | 0.374 | 0.314 | -0.061 | -16 % |
| 1c | 10 000 | 0.416 | 0.389 | -0.026 | -6 % |
| 1b | 1 | 0.066 | 0.081 | +0.015 | +22 % |
| 1b | 10 | 0.131 | 0.145 | +0.014 | +11 % |
| 1b | 100 | 0.225 | 0.222 | -0.002 | -1 % |
| 1b | 200 | 0.264 | 0.258 | -0.007 | -3 % |
| 1b | 300 | 0.259 | 0.254 | -0.005 | -2 % |
| 1b | 600 | 0.273 | 0.269 | -0.004 | -2 % |
| 1b | 1500 | 0.303 | 0.300 | -0.003 | -1 % |
| 1b | 10 000 | 0.381 | 0.382 | +0.001 | 0 % |
| 1a | 1 | 0.066 | 0.081 | +0.015 | +22 % |
| 1a | 10 | 0.130 | 0.144 | +0.014 | +10 % |
| 1a | 100 | 0.220 | 0.218 | -0.002 | -1 % |
| 1a | 200 | 0.258 | 0.251 | -0.007 | -3 % |
| 1a | 300 | 0.250 | 0.246 | -0.004 | -2 % |
| 1a | 600 | 0.262 | 0.258 | -0.004 | -1 % |
| 1a | 1500 | 0.286 | 0.284 | -0.002 | -1 % |
| 1a | 10 000 | 0.352 | 0.352 | +0.001 | 0 % |
| 1e | 1 | 0.076 | 0.097 | +0.021 | +28 % |
| 1e | 10 | 0.150 | 0.176 | +0.025 | +17 % |
| 1e | 100 | 0.284 | 0.284 | 0.000 | 0 % |
| 1e | 200 | 0.345 | 0.337 | -0.008 | -2 % |
| 1e | 300 | 0.349 | 0.343 | -0.006 | -2 % |
| 1e | 600 | 0.385 | 0.379 | -0.006 | -1 % |
| 1e | 1500 | 0.448 | 0.444 | -0.004 | -1 % |
| 1e | 10 000 | 0.562 | 0.564 | +0.002 | 0 % |

The tutorial asks for the settlement that remains between day 600 and day
10 000, with a limit of 0.10 m:

| Variant | D-Settlement [m] | this model [m] | difference [m] |
|---|---|---|---|
| 1d | 0.025 | 0.026 | +0.001 |
| 1c | 0.126 | 0.119 | -0.007 |
| 1b | 0.107 | 0.113 | +0.005 |
| 1a | 0.090 | 0.094 | +0.004 |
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
piezometric level, and the load. The difference is at most 0.001 m at all
times. At that level the cell size and the sand both count:

| Case | 1 day [m] | 10 000 days [m] |
|---|---|---|
| D-Settlement | 0.2243 | 0.4155 |
| Cells of 0.1 m | 0.2228 | 0.4145 |
| Cells of 0.05 m (the case file) | 0.2239 | 0.4155 |
| Cells of 0.02 m | 0.2246 | 0.4162 |
| Cells of 0.005 m | 0.2249 | 0.4166 |
| Cells of 0.05 m, sand with \(C_\alpha = 0\) | 0.2215 | 0.4130 |

With the \(C_\alpha = 0\) of the tutorial this model gives about 0.0025 m less
at all times, because the sand then only follows RR. The same 0.0025 m
can be read from the curves of D-Settlement itself: it is the part of its
Terzaghi curve that is there from the first time step (see variant 1c
below). With finer cells the result rises by 0.001 m and ends 0.001 m
above D-Settlement.

**Darcy (1a, 1b, 1e).** From day 100 on the difference is at most
0.008 m (3 %), and at the end 0.002 m. In the first ten days this model
is 0.014 to 0.025 m ahead. Three things differ in how the permeability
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
| Clay split into soils of 4 m | 0.144 | 0.258 | 0.383 |
| Soils of 1 m | 0.148 | 0.258 | 0.382 |
| Soils of 0.5 m (the case file) | 0.145 | 0.258 | 0.382 |
| Soils of 0.25 m | 0.137 | 0.256 | 0.381 |
| Soils of 0.5 m, constant permeability (no `ck`) | 0.155 | 0.276 | 0.388 |
| Soils of 0.5 m, hydrostatic (no `head_base`) | 0.142 | 0.251 | 0.363 |

Finer soils bring day 10 closer and leave the later times almost as they
are. Without `ck` the model is faster at all times. Without the
piezometric level the final settlement is 0.019 m lower: the higher level
under the clay lowers the effective stress, so the load passes the
preconsolidation stress over a larger depth.

**Submergence (1a against 1b).** Submergence lowers the final settlement
in both programs: from 0.381 to 0.352 m in D-Settlement and from 0.382
to 0.352 m here.

**Equivalent age (1e).** With an age of 200 days in place of the OCR the
final settlement rises from 0.381 to 0.562 m in D-Settlement and from
0.382 to 0.564 m here.

**Terzaghi (1c).** The curves differ by up to 0.09 m, and they should:
the two programs compute different things. This model solves the pore
pressure at every depth with the \(c_v\) of that depth and computes the
strain from the effective stress, see
[Consolidation and vertical drains](../theory/consolidation.md#msettle-and-d-settlement).
D-Settlement multiplies a drained settlement by a degree of
consolidation. Its curve of variant 1c follows from its own curve of
variant 1d in three steps:

- The 6 m of clay between the surface and the sand is one layer, drained
  on both sides, so the drainage length is 3 m. Its coefficient is the
  equivalent one of the three clay layers,
  \( \sum h_i / \sqrt{c_{v,eq}} = \sum h_i/\sqrt{c_{v,i}} \), which gives
  0.00643 m2/day. \(U(t)\) is Terzaghi's average degree of consolidation
  of that layer.
- Each load has its own degree of consolidation, counted from the time it
  is placed. D-Settlement reports the drained settlement with and without
  the unloading at day 200. The first is the settlement without unloading
  times \(U(t)\), plus the difference between the two times
  \(U(t - 200)\).
- The sand is not multiplied: its 0.0025 m is there from the first step.

That rule gives the curve of variant 1c within 0.0001 m at every time
step. The rule and the equivalent coefficient are those of the MSettle
manual; that D-Settlement 23.2 applies them in this way was found from
its output, not read in its manual. Applied to the drained calculation of
this model, the same rule gives D-Settlement's curve within 0.001 m:

![Settlement against time for variant 1c: this model, D-Settlement, and D-Settlement's rule applied to the drained run of this model, which lies on the curve of D-Settlement](../assets/figures/dsettlement_tutorial1_terzaghi.png)

| t [day] | \(U\) | D-Settlement 1c [m] | rule on D-Settlement 1d [m] | rule on this model 1d [m] | this model 1c [m] |
|---|---|---|---|---|---|
| 1 | 0.030 | 0.009 | 0.009 | 0.009 | 0.054 |
| 10 | 0.095 | 0.031 | 0.031 | 0.031 | 0.118 |
| 100 | 0.302 | 0.118 | 0.118 | 0.118 | 0.204 |
| 200 | 0.426 | 0.178 | 0.178 | 0.178 | 0.240 |
| 300 | 0.521 | 0.213 | 0.213 | 0.213 | 0.245 |
| 600 | 0.718 | 0.290 | 0.290 | 0.289 | 0.271 |
| 1500 | 0.942 | 0.374 | 0.374 | 0.373 | 0.314 |
| 10 000 | 1.000 | 0.416 | 0.416 | 0.416 | 0.389 |

So the whole difference in this variant is the method, not the soil
model, the stresses or the loads. What the two methods do differently:

- Early on this model is far ahead. The sandy clay at the top has a
  \(c_v\) 25 times that of the organic clay; it consolidates in days and
  yields. D-Settlement gives every layer the same small share of its
  final settlement, set mostly by the organic clay.
- D-Settlement ends at the drained settlement by construction (0.416 m
  in 1c and in 1d). This model ends at 0.389 m: the soil has spent a long
  time at a lower effective stress and has crept less.
- At day 100 this model's Terzaghi result (0.204 m) lies closer to
  D-Settlement's Darcy result (0.225 m) than to D-Settlement's own
  Terzaghi result (0.118 m). The manual itself calls its Darcy model the
  more accurate one for the settlement in time.

## What this comparison does and does not show

- The two programs give the same settlement for this case when the
  consolidation is modelled in the same way: drained, or Darcy with the
  permeability from \(c_v\). That covers the NEN-Bjerrum model with
  unloading, the equivalent age, the piezometric level, submergence, and
  the conversion of \(c_v\).
- The Terzaghi variant cannot be compared directly. It does show that
  D-Settlement's Terzaghi settlement is its drained settlement times one
  degree of consolidation per load, and that this model gives the same
  curve when that rule is applied to its drained result.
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
