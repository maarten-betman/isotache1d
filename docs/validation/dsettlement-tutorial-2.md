# D-Settlement tutorial 2: embankment with vertical drains

This page compares the model with D-Settlement 23.2 on the second tutorial
of its user manual: an embankment of almost 12 m on peat, built in eight
stages on strip drains. It is a comparison between two programs, not with
measurements.

Summary of the result, settlement under the centre of the embankment:

| Variant | D-Settlement, 140 days | this model | D-Settlement, 900 days | this model | D-Settlement, 10 000 days | this model |
|---|---|---|---|---|---|---|
| 2c, drains | 2.91 m | 3.15 m | 3.57 m | 3.58 m | 3.77 m | 3.78 m |
| 2d, drains and a preload of 1 m | 2.91 m | 3.15 m | 3.63 m | 3.62 m | 3.78 m | 3.78 m |
| 2e, drains, a preload of 0.5 m and underpressure | 3.02 m | 3.30 m | 3.64 m | 3.64 m | 3.78 m | 3.79 m |

From day 900 on the two programs agree within 0.012 m on 3.6 to 3.8 m,
and the settlement that remains after day 900 agrees within 0.014 m.
During construction this model consolidates faster: it is 0.24 to 0.29 m
(8 to 10 %) ahead at day 140, and its excess pore pressure in the peat is
then a quarter of that of D-Settlement. The cause is how the permeability
falls with strain; it is not resolved.

## The case

The tutorial is chapter 9 of the D-Settlement user manual (Deltares,
2023): an embankment for a viaduct of the A2 motorway near Vinkeveen. The
ground lies at about -1.85 m. The top of the finished embankment is 32 m
wide and its base 103 m.

| Layer | Elevation [m] | Unit weight [kN/m3] | RR | CR | \(C_\alpha\) | POP [kPa] | \(c_v\) [m2/s] |
|---|---|---|---|---|---|---|---|
| Clay | -1.86 to -2.15 | 13.94 | 0.132 | 0.237 | 0.0262 | 5.12 | 2.47e-8 |
| Peat | -2.15 to -7.6 | 10.15 | 0.186 | 0.409 | 0.0312 | 7.88 | 3.05e-7 |
| Sand | -7.6 to -15 | 17 above, 20 below the water table | 0.0001 | 0.0023 | 0 | 0 | drained |

The soil model is NEN-Bjerrum with linear strain, the consolidation model
Darcy, and submerging is on. The water table lies at -2.2 m. The fill
weighs 18 kN/m3 above and 20 kN/m3 below the water table.

The tables are Tables 9.1 to 9.3 of the manual. The rest was read from the
input files that are installed with D-Settlement 23.2.1
(`Tutorial-2c.sli` to `2e.sli`), because the manual shows it only in
screenshots: the shape of the eight stages, the drains and the preloads.
Those files are not in this repository.

- **Stages.** Eight lifts at days 0, 14, 35, 56, 77, 98, 119 and 140, to
  levels -0.9, 0.6, 2.1, 3.6, 5.4, 7.1, 8.5 and 9.75 m.
- **Drains.** Strips of 100 by 3 mm between x = 0 and 103 m, to -7.5 m,
  in a triangular grid of 1 m. The manual text speaks of a drain distance
  of 2 m for variant 2c; the input and output files of all three variants
  have 1 m.
- **2d.** A preload of 1 m on the crest from day 161 to day 840.
- **2e.** A preload of 0.5 m, a rectangular grid, and an underpressure of
  35 kPa in the drains from day 54 to day 438.

Variants 2a and 2b of the tutorial use the Maintain Profile option, which
this model does not have. Variant 2f adds horizontal displacements and 2g
a reliability analysis.

## The reference curves

The curves of D-Settlement come from its output files of the tutorial
(`Tutorial-2c.sld` to `2e.sld`), which hold the settlement and the
hydraulic head at every time step for seven verticals. They are in
`validation/dsettlement-tutorial-2/dsettlement_2*.csv` with their origin
in the header. The manual quotes a residual settlement of 0.301 m after
900 days for variant 2c, with its drain distance of 2 m; the output file,
with 1 m, has 0.203 m.

## How the case is built here

The case files are `validation/dsettlement-tutorial-2/case_2c.toml`,
`case_2d.toml` and `case_2e.toml`, written by `make_cases.py` in that
folder.

- **Loads.** Each stage is a load of 18 kPa per metre of fill with a
  `fill` table for submergence. The preloads are a load and its removal.
- **Permeability.** `darcy_from_cv` gives `kv` and `ck` for the clay and
  the peat from their \(c_v\), with the stresses at x = 50 m.
- **Drains.** `dw` = 0.0656 m, which is \(2 (w + t)/\pi\) for the strip,
  no smear, `length = 5.64` m (to -7.5 m at x = 50 m). Variant 2e has
  `vacuum = 35.0`, `t_vacuum_start = 54.0` and `t_vacuum_end = 438.0`.
- **Sand.** A permeability of 10 m/day, for the drained layer of the
  tutorial.

Cell size 0.05 m, default time grid.

## Results

![Settlement at x = 50 m against time for the three variants, this model as solid lines and D-Settlement as dashed lines](../assets/figures/dsettlement_tutorial2_settlement.png)

| Variant | t [day] | D-Settlement [m] | this model [m] | difference [m] | |
|---|---|---|---|---|---|
| 2c | 14 | 0.709 | 0.679 | -0.030 | -4 % |
| 2c | 56 | 1.935 | 2.037 | +0.102 | +5 % |
| 2c | 98 | 2.522 | 2.719 | +0.197 | +8 % |
| 2c | 140 | 2.911 | 3.147 | +0.235 | +8 % |
| 2c | 200 | 3.205 | 3.375 | +0.169 | +5 % |
| 2c | 438 | 3.471 | 3.507 | +0.036 | +1 % |
| 2c | 900 | 3.569 | 3.581 | +0.012 | 0 % |
| 2c | 1000 | 3.579 | 3.590 | +0.011 | 0 % |
| 2c | 10 000 | 3.772 | 3.777 | +0.006 | 0 % |
| 2d | 14 | 0.709 | 0.679 | -0.030 | -4 % |
| 2d | 56 | 1.935 | 2.037 | +0.102 | +5 % |
| 2d | 98 | 2.522 | 2.719 | +0.197 | +8 % |
| 2d | 140 | 2.911 | 3.147 | +0.235 | +8 % |
| 2d | 200 | 3.233 | 3.440 | +0.207 | +6 % |
| 2d | 438 | 3.540 | 3.591 | +0.052 | +1 % |
| 2d | 900 | 3.630 | 3.624 | -0.005 | 0 % |
| 2d | 1000 | 3.626 | 3.630 | +0.004 | 0 % |
| 2d | 10 000 | 3.776 | 3.782 | +0.006 | 0 % |
| 2e | 14 | 0.688 | 0.651 | -0.036 | -5 % |
| 2e | 56 | 1.925 | 2.074 | +0.150 | +8 % |
| 2e | 98 | 2.653 | 2.920 | +0.267 | +10 % |
| 2e | 140 | 3.015 | 3.303 | +0.288 | +10 % |
| 2e | 200 | 3.307 | 3.545 | +0.237 | +7 % |
| 2e | 438 | 3.628 | 3.689 | +0.060 | +2 % |
| 2e | 900 | 3.636 | 3.643 | +0.007 | 0 % |
| 2e | 1000 | 3.636 | 3.648 | +0.012 | 0 % |
| 2e | 10 000 | 3.777 | 3.785 | +0.008 | 0 % |

The tutorial asks for the settlement that remains after day 900, with a
limit of 0.15 m:

| Variant | x [m] | D-Settlement [m] | this model [m] | difference [m] |
|---|---|---|---|---|
| 2c | 35 | 0.200 | 0.195 | -0.005 |
| 2c | 50 | 0.203 | 0.196 | -0.006 |
| 2c | 67 | 0.202 | 0.197 | -0.005 |
| 2d | 35 | 0.171 | 0.185 | +0.014 |
| 2d | 50 | 0.146 | 0.158 | +0.012 |
| 2d | 67 | 0.173 | 0.187 | +0.014 |
| 2e | 35 | 0.148 | 0.151 | +0.003 |
| 2e | 50 | 0.141 | 0.141 | +0.001 |
| 2e | 67 | 0.149 | 0.152 | +0.003 |

Both programs find that variant 2c does not meet the limit at the centre
and that variant 2e does. For variant 2d D-Settlement has 0.146 m at the
centre, just under the limit, and this model 0.158 m, just over it.

### Across the embankment

![Settlement against x for variant 2c at 140 and 10 000 days, this model as lines and D-Settlement as points](../assets/figures/dsettlement_tutorial2_trough.png)

| Variant | t [day] | x [m] | D-Settlement [m] | this model [m] | difference [m] |
|---|---|---|---|---|---|
| 2c | 140 | -25 | 0.005 | 0.006 | +0.002 |
| 2c | 140 | 0 | 0.303 | 0.280 | -0.023 |
| 2c | 140 | 35 | 2.948 | 3.189 | +0.241 |
| 2c | 140 | 50 | 2.911 | 3.147 | +0.235 |
| 2c | 140 | 67 | 2.865 | 3.109 | +0.244 |
| 2c | 140 | 103 | 0.301 | 0.281 | -0.020 |
| 2c | 140 | 128 | 0.007 | 0.011 | +0.004 |
| 2c | 10 000 | -25 | 0.084 | 0.079 | -0.004 |
| 2c | 10 000 | 0 | 0.518 | 0.492 | -0.026 |
| 2c | 10 000 | 35 | 3.751 | 3.799 | +0.048 |
| 2c | 10 000 | 50 | 3.772 | 3.777 | +0.006 |
| 2c | 10 000 | 67 | 3.667 | 3.716 | +0.049 |
| 2c | 10 000 | 103 | 0.449 | 0.422 | -0.027 |
| 2c | 10 000 | 128 | 0.114 | 0.111 | -0.004 |
| 2e | 140 | -25 | 0.005 | 0.006 | +0.001 |
| 2e | 140 | 0 | 1.696 | 1.761 | +0.065 |
| 2e | 140 | 35 | 3.052 | 3.345 | +0.293 |
| 2e | 140 | 50 | 3.015 | 3.303 | +0.288 |
| 2e | 140 | 67 | 2.972 | 3.267 | +0.295 |
| 2e | 140 | 103 | 1.592 | 1.669 | +0.077 |
| 2e | 140 | 128 | 0.008 | 0.011 | +0.003 |
| 2e | 900 | -25 | 0.028 | 0.027 | -0.000 |
| 2e | 900 | 0 | 1.119 | 1.155 | +0.036 |
| 2e | 900 | 35 | 3.607 | 3.654 | +0.047 |
| 2e | 900 | 50 | 3.636 | 3.643 | +0.007 |
| 2e | 900 | 67 | 3.521 | 3.569 | +0.048 |
| 2e | 900 | 103 | 1.014 | 1.067 | +0.053 |
| 2e | 900 | 128 | 0.044 | 0.045 | +0.000 |
| 2e | 10 000 | -25 | 0.083 | 0.079 | -0.003 |
| 2e | 10 000 | 0 | 1.126 | 1.160 | +0.034 |
| 2e | 10 000 | 35 | 3.755 | 3.805 | +0.050 |
| 2e | 10 000 | 50 | 3.777 | 3.785 | +0.008 |
| 2e | 10 000 | 67 | 3.670 | 3.721 | +0.051 |
| 2e | 10 000 | 103 | 1.021 | 1.072 | +0.051 |
| 2e | 10 000 | 128 | 0.114 | 0.111 | -0.003 |

At the end the centre agrees within 0.008 m. Under the edges of the crest
(x = 35 and 67 m) this model gives 0.05 m more, and at the toes (x = 0
and 103 m) 0.03 m less in variant 2c. The two programs spread the load in
the subsoil in different ways: D-Settlement according to Buisman, this
model as an elastic half-space.

In variant 2e the underpressure makes the toes settle 1.6 to 1.8 m during
pumping, where there is almost no fill, and they come up by 0.6 m when
the pumping stops. Both programs show this, within 0.08 m.

### Excess pore pressure

![Excess head in the middle of the peat against time for variants 2c and 2e, this model and D-Settlement](../assets/figures/dsettlement_tutorial2_head.png)

Excess hydraulic head at x = 50 m, at the point that the tutorial uses
(original elevation -4.875 m, in the middle of the peat):

| Variant | t [day] | D-Settlement [m] | this model [m] | difference [m] |
|---|---|---|---|---|
| 2c | 13.9 | 0.21 | 0.28 | +0.07 |
| 2c | 34.9 | 0.62 | 0.51 | -0.11 |
| 2c | 76 | 1.96 | 0.84 | -1.12 |
| 2c | 139 | 4.42 | 1.05 | -3.37 |
| 2c | 150 | 5.54 | 1.48 | -4.06 |
| 2c | 200 | 2.80 | 0.42 | -2.39 |
| 2c | 400 | 0.37 | 0.10 | -0.26 |
| 2c | 900 | 0.03 | 0.04 | +0.01 |
| 2e | 13.9 | 0.27 | 0.34 | +0.08 |
| 2e | 34.9 | 0.77 | 0.65 | -0.12 |
| 2e | 76 | 0.77 | -1.65 | -2.41 |
| 2e | 139 | 2.82 | -2.09 | -4.91 |
| 2e | 150 | 3.94 | -1.63 | -5.57 |
| 2e | 200 | 1.51 | -2.85 | -4.36 |
| 2e | 400 | -2.43 | -3.37 | -0.95 |
| 2e | 900 | -0.58 | 0.01 | +0.59 |

In the first two stages the two programs agree within 0.12 m of head.
After that D-Settlement dissipates the pore pressure more and more
slowly, and this model does not: at day 139 D-Settlement has 4.42 m of
excess head left in variant 2c and this model 1.05 m. The largest excess
head is 6.48 m at day 140 in D-Settlement and 4.10 m at day 98 here.

## Discussion

**End values.** The settlement at 900 days and later, and the residual
settlement, agree within 0.014 m on 3.6 to 3.8 m. This covers the
NEN-Bjerrum model at a strain of more than 60 %, submergence of 3.8 m of
fill, and the preload and the underpressure as far as their effect on the
end state goes.

**Rate of consolidation.** This model is faster during construction. The
difference grows with the strain, so it lies in how the permeability
falls with strain, not in the drains: at small strain, in the first two
stages, the pore pressures agree.

Both programs take the permeability from \(c_v\) with the same formula
(D-Settlement user manual, equation 17.8), which makes it fall by a
factor of ten per `ck` of strain, with `ck` equal to CR. In this model
the strain in that law is the linear strain of the calculation. The table
shows what `ck` does:

| Case | 140 days [m] | 200 days [m] | 900 days [m] | 10 000 days [m] | excess head at day 139 [m] |
|---|---|---|---|---|---|
| D-Settlement 2c | 2.911 | 3.205 | 3.569 | 3.772 | 4.42 |
| the case file | 3.147 | 3.375 | 3.581 | 3.777 | 1.05 |
| ck times 0.75 | 3.006 | 3.284 | 3.568 | 3.776 | 3.20 |
| ck times 0.6 | 2.782 | 3.082 | 3.524 | 3.771 | 6.20 |
| `ck_natural_strain = true` | 2.987 | 3.241 | 3.552 | 3.773 | 3.58 |
| constant permeability (no ck) | 3.223 | 3.411 | 3.586 | 3.778 | 0.03 |
| submergence off | 3.283 | 3.501 | 3.713 | 3.917 | 1.17 |
| cell size 0.02 m | 3.147 | 3.375 | 3.581 | 3.778 | 1.05 |

A `ck` between 0.6 and 0.75 times CR would bring this model to
D-Settlement, in settlement and in pore pressure. That is not a parameter
of the tutorial, so the case file keeps `ck` = CR. One reading is that
D-Settlement evaluates the law with a strain measure that grows faster
than the linear strain at large compression. This has not been
established from its documentation, and the case is not tuned to it.

The setting `ck_natural_strain = true` does this: the permeability law
then uses natural strain while the calculation stays in linear strain.
With it the lead at day 140 falls from 0.24 m to 0.08 m and the excess
head at day 139 rises from 1.05 m to 3.58 m, against 4.42 m in
D-Settlement. At day 900 the settlement is 0.017 m below D-Settlement
instead of 0.012 m above it. The case files do not use the setting; see
[Consolidation and vertical drains](../theory/consolidation.md#strain-dependent-permeability).

A later check on tutorial 3 speaks against this reading: long after
construction the excess head of D-Settlement is the one that creep
gives with the default permeability law, not with the setting. See
[tutorial 3](dsettlement-tutorial-3.md#where-the-positive-head-comes-from).

Splitting the peat into thinner soils for the conversion does not matter
here: the stress in the peat hardly changes with depth, and the drains
govern the flow.

**What follows for use.** For a case with strains of some tens of
percent and a permeability derived from \(c_v\), the two programs can
differ by 10 % in settlement during construction and by a factor of four
in excess pore pressure, with this model the more optimistic one. The
end values are not affected. For tutorial 1, with strains of a few
percent, the same conversion agreed within 4 % from day 100 on.

**Submergence.** Without submergence the final settlement would be
0.14 m larger (3.917 against 3.777 m).

## What this comparison does and does not show

- With drains, staged loading, a preload and an underpressure, the two
  programs agree on the settlement after construction and on the residual
  settlement.
- They do not agree on the pore pressure during construction at large
  strain. Which of the two is closer to a real peat is not something this
  comparison can tell.
- It is a comparison with another program on a tutorial case. No
  measurements are part of this page.

## Reproduce

```
python3 validation/dsettlement-tutorial-2/make_cases.py   # writes the case files
python3 validation/dsettlement-tutorial-2/plot.py         # figures and the numbers of this page
```

## References

- Deltares (2023). *D-Settlement. Embankment design and soil settlement
  prediction. User Manual*, version 23.2. Deltares, Delft.
