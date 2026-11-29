# D-Settlement tutorial 4: ground improvement

This page compares the model with D-Settlement 23.2 on the fourth
tutorial of its user manual: an embankment of 10 m on 15 m of peat, after
the top 5 m of peat has been replaced by sand. The soil model is the
a/b/c isotache model with natural strain, the consolidation model is
Darcy, and there are no drains. It is a comparison between two programs,
not with measurements.

Summary of the result under the centre of the embankment (x = 0 m):

| | 1000 days | 2000 days | 5000 days | 10 000 days |
|---|---|---|---|---|
| Settlement, D-Settlement | 0.495 m | 0.870 m | 1.419 m | 1.854 m |
| Settlement, this model | 0.480 m | 0.839 m | 1.368 m | 1.810 m |
| Excess head in mid-peat, D-Settlement | 14.2 m | 20.1 m | 15.7 m | 9.1 m |
| Excess head in mid-peat, this model | 13.9 m | 19.8 m | 15.3 m | 8.6 m |

- The settlement is 2 to 4 % below that of D-Settlement from day 300 on.
- The excess head agrees within 0.5 m at every depth in the peat, at five
  times between day 500 and day 10 000, on heads of up to 21 m.
- The peat is far from consolidated at 10 000 days in both programs.
- Unlike in tutorials 2 and 3, this model is not faster than
  D-Settlement here. The flow is vertical only and the natural strain
  stays below 22 %.

## The case

The tutorial is chapter 11 of the D-Settlement user manual (Deltares,
2023). The ground lies at 0 m and the water table at -1 m. Peat reaches
from the surface to -20 m. Between x = -60 and 60 m the peat is dug out
to -5 m, with slopes of 1:2, and replaced by sand. Then the embankment
is built in three lifts.

| | Peat | Sand |
|---|---|---|
| Unit weight above / below the water table [kN/m3] | 15 / 15 | 17.5 / 20 |
| OCR | 1.1 | 1.1 |
| a | 0.01 | 1e-6 |
| b | 0.1 | 2e-6 |
| c | 0.005 | 1e-6 |
| \(c_v\) [m2/s] | 5e-8 | drained |

This is Table 11.1 of the manual. The table has the two unit weights of
the sand in swapped rows; the values above are those of the input
files. The co-ordinates of the loads were read from the input file
`Tutorial-4b.sli` that is installed with D-Settlement 23.2.1. That file
is not in this repository.

- **Embankment.** Lifts at days 100, 500 and 1000, to 3, 6 and 10 m,
  with slopes of 1:2. The crest is 80 m wide. The fill weighs 17.5 kN/m3
  above and 20 kN/m3 below the water table.
- **Boundaries.** The top and the bottom of the peat are drained.
- **Submerging** is on.

The tutorial models the replacement in two ways:

- **Method 1 (4a).** The surface of the model is the bottom of the
  excavation. The peat that will be dug out is an initial load. At t = 0
  it is taken off and the sand is put on as a load.
- **Method 2 (4b).** The sand is a layer in the geometry with the unit
  weight of the peat, so that the initial stresses are right. At t = 0
  its extra weight is a load: 2.5 kN/m3 above and 5 kN/m3 below the
  water table.

This model has no initial load on a surface, so the case here follows
method 2. D-Settlement gives almost the same result for both methods
under the embankment (within 0.001 m at x = 0 m), so both are shown.

## The reference curves

The curves of D-Settlement come from its output files of the tutorial
(`Tutorial-4a.sld` and `Tutorial-4b.sld`). They are in
`validation/dsettlement-tutorial-4/` with their origin in the header:

- `dsettlement_4a.csv`, `dsettlement_4b.csv`: settlement at seven
  verticals at every time step.
- `dsettlement_4a_head.csv`, `dsettlement_4b_head.csv`: hydraulic head
  at x = 0 m, elevation -12.5 m.
- `dsettlement_4b_profile.csv`: settlement, effective stress and head
  along the vertical x = 0 m at five time steps.

The manual gives no numbers to check for this tutorial.

## How the case is built here

The case file is `validation/dsettlement-tutorial-4/case_4b.toml`,
written by `make_cases.py` in that folder.

- **Sand.** A layer between the surface and the bottom of the
  excavation, with the unit weight of the peat (15 kN/m3) and a
  permeability of 10 m/day. Its extra weight is a load at t = 0 of
  22.5 kPa in the middle (1 m at 2.5 and 4 m at 5 kN/m3).
- **Embankment.** Three loads of 17.5 kPa per metre with a `fill` table
  for submergence.
- **Permeability of the peat.** `darcy_from_cv` gives `kv` and `ck` from
  \(c_v\) with the initial stress. The initial effective stress grows
  from 36 kPa at -5 m to 114 kPa at -20 m, and the permeability from
  the formula falls with it. The peat is therefore split into twenty
  soils of 1 m, each with its own `kv`: 1.2e-4 m/day just below the
  sand, 3.5e-5 m/day at the base. `ck` is 0.2303 (b ln 10) for all.
- **The peat at the surface.** Outside the excavation the top metre of
  peat lies at the surface. `ck` is not accepted there together with
  OCR, so that soil has a constant permeability. It does not lie under
  the embankment.

Natural strain, cell size 0.1 m, default time grid.

One thing differs from the tutorial. When the top metre of the sand
sinks below the water table, D-Settlement lets the sand gain 2.5 kN/m3
(its extra weight goes from 2.5 to 5 kN/m3). Here the extra weight is a
fixed load, so the stress under the sand is up to 2.5 kPa lower. The
table under [Discussion](#discussion) shows what that is worth.

## Results

![Settlement at x = 0 and x = 50 m against time, this model and D-Settlement](../assets/figures/dsettlement_tutorial4_settlement.png)

Settlement at x = 0 m:

| t [day] | D-Settlement 4a [m] | D-Settlement 4b [m] | this model [m] | difference with 4b [m] | |
|---|---|---|---|---|---|
| 50 | 0.035 | 0.036 | 0.039 | +0.003 | +7.4 % |
| 100 | 0.055 | 0.055 | 0.058 | +0.003 | +5.3 % |
| 300 | 0.197 | 0.198 | 0.195 | -0.003 | -1.6 % |
| 500 | 0.271 | 0.272 | 0.266 | -0.006 | -2.3 % |
| 1000 | 0.495 | 0.495 | 0.480 | -0.015 | -3.1 % |
| 2000 | 0.870 | 0.870 | 0.839 | -0.031 | -3.6 % |
| 5000 | 1.419 | 1.419 | 1.368 | -0.051 | -3.6 % |
| 10 000 | 1.854 | 1.854 | 1.810 | -0.044 | -2.4 % |

Across the embankment:

| t [day] | x [m] | D-Settlement 4a [m] | D-Settlement 4b [m] | this model [m] | difference with 4b [m] |
|---|---|---|---|---|---|
| 1000 | 0 | 0.495 | 0.495 | 0.480 | -0.015 |
| 1000 | 10 | 0.494 | 0.495 | 0.480 | -0.015 |
| 1000 | 20 | 0.494 | 0.494 | 0.478 | -0.016 |
| 1000 | 30 | 0.492 | 0.492 | 0.475 | -0.017 |
| 1000 | 40 | 0.483 | 0.482 | 0.463 | -0.019 |
| 1000 | 50 | 0.425 | 0.426 | 0.403 | -0.023 |
| 1000 | 60 | 0.217 | 0.236 | 0.226 | -0.010 |
| 10 000 | 0 | 1.854 | 1.854 | 1.810 | -0.044 |
| 10 000 | 10 | 1.853 | 1.853 | 1.808 | -0.044 |
| 10 000 | 20 | 1.845 | 1.845 | 1.802 | -0.044 |
| 10 000 | 30 | 1.818 | 1.817 | 1.777 | -0.041 |
| 10 000 | 40 | 1.715 | 1.713 | 1.668 | -0.045 |
| 10 000 | 50 | 1.429 | 1.409 | 1.325 | -0.083 |
| 10 000 | 60 | 0.779 | 0.839 | 0.817 | -0.022 |

Under the crest (x = 0 to 40 m) the difference is the same 0.04 m at
10 000 days. Under the slope at x = 50 m it is 0.08 m (6 %). The two
methods of D-Settlement differ from each other there by 0.02 m and at
the toe (x = 60 m) by 0.06 m.

### Excess pore pressure

![Excess head in the middle of the peat at x = 0 m against time, this model and both methods of D-Settlement](../assets/figures/dsettlement_tutorial4_head.png)

Excess head at x = 0 m, original elevation -12.5 m:

| t [day] | D-Settlement 4a [m] | D-Settlement 4b [m] | this model [m] | difference with 4b [m] | |
|---|---|---|---|---|---|
| 50 | 3.89 | 3.89 | 3.75 | -0.14 | -3 % |
| 99.9 | 4.07 | 4.08 | 3.93 | -0.14 | -4 % |
| 300 | 9.46 | 9.47 | 9.31 | -0.16 | -2 % |
| 499.9 | 9.32 | 9.33 | 9.16 | -0.16 | -2 % |
| 600 | 14.53 | 14.53 | 14.36 | -0.17 | -1 % |
| 999.9 | 14.18 | 14.19 | 13.95 | -0.24 | -2 % |
| 1100 | 21.10 | 21.10 | 20.88 | -0.22 | -1 % |
| 2000 | 20.13 | 20.14 | 19.77 | -0.37 | -2 % |
| 5000 | 15.73 | 15.74 | 15.34 | -0.40 | -3 % |
| 10 000 | 9.12 | 9.13 | 8.65 | -0.47 | -5 % |

The head of this model is 1 to 5 % below that of D-Settlement
throughout. Just before each lift the head is hardly lower than just
after the lift before it (9.47 m at day 300, 9.33 m at day 500): in the
middle of 15 m of peat little drains away in a few hundred days, and
creep adds pore pressure.

![Excess head and vertical effective stress against elevation at x = 0 m at five times, this model as lines and D-Settlement as points](../assets/figures/dsettlement_tutorial4_profiles.png)

Along the vertical x = 0 m, at the time steps of D-Settlement nearest to
500, 1000, 2000, 5000 and 10 000 days:

| t [day] | Elevation [m] | Head, D-Settlement 4b [m] | Head, this model [m] | Stress, D-Settlement 4b [kPa] | Stress, this model [kPa] |
|---|---|---|---|---|---|
| 500 | -6.2 | 5.07 | 5.00 | 65.4 | 65.3 |
| 500 | -8.2 | 8.02 | 7.84 | 46.9 | 47.7 |
| 500 | -12.5 | 9.33 | 9.16 | 56.4 | 56.9 |
| 500 | -16.7 | 8.95 | 8.69 | 81.7 | 82.9 |
| 500 | -18.7 | 6.02 | 5.80 | 120.8 | 121.3 |
| 1000 | -6.2 | 7.07 | 7.09 | 96.8 | 95.1 |
| 1000 | -8.2 | 12.08 | 11.88 | 57.9 | 58.5 |
| 1000 | -12.5 | 14.19 | 13.95 | 59.5 | 60.0 |
| 1000 | -16.7 | 12.95 | 12.61 | 93.1 | 94.1 |
| 1000 | -18.7 | 8.03 | 7.80 | 151.5 | 151.1 |
| 1915 | -6.2 | 8.69 | 8.94 | 148.3 | 143.6 |
| 1915 | -8.2 | 16.34 | 16.19 | 83.5 | 82.7 |
| 1915 | -12.5 | 20.24 | 19.88 | 67.0 | 67.9 |
| 1915 | -16.7 | 17.28 | 16.89 | 116.9 | 117.4 |
| 1915 | -18.7 | 9.86 | 9.67 | 199.4 | 197.6 |
| 4607 | -6.2 | 5.17 | 5.32 | 179.4 | 175.0 |
| 4607 | -8.2 | 11.32 | 11.24 | 129.3 | 127.1 |
| 4607 | -12.5 | 16.35 | 15.94 | 101.8 | 102.4 |
| 4607 | -16.7 | 12.60 | 12.19 | 159.5 | 159.4 |
| 4607 | -18.7 | 6.38 | 6.17 | 230.3 | 227.9 |
| 10 000 | -6.2 | 2.42 | 2.38 | 202.9 | 200.3 |
| 10 000 | -8.2 | 5.74 | 5.52 | 180.6 | 179.6 |
| 10 000 | -12.5 | 9.13 | 8.65 | 169.1 | 170.3 |
| 10 000 | -16.7 | 6.71 | 6.27 | 213.7 | 213.9 |
| 10 000 | -18.7 | 3.20 | 2.96 | 258.0 | 255.7 |

Between -5.5 and -19.5 m the largest difference over the five times is
0.50 m of head and 5.5 kPa of effective stress. The shape of the
profiles is the same: the pore pressure leaves at the top and the base,
and the effective stress in the middle of the peat has hardly risen
after 2000 days.

## Discussion

Sensitivity at x = 0 m:

| Case | 1000 days [m] | 2000 days [m] | 5000 days [m] | 10 000 days [m] | Head at -12.5 m, 10 000 days [m] |
|---|---|---|---|---|---|
| D-Settlement 4b | 0.495 | 0.870 | 1.419 | 1.854 | 9.13 |
| the case file | 0.480 | 0.839 | 1.368 | 1.810 | 8.65 |
| peat in soils of 0.5 m | 0.481 | 0.840 | 1.369 | 1.811 | 8.65 |
| peat as one soil of 15 m below -5 m | 0.437 | 0.775 | 1.290 | 1.746 | 9.60 |
| cell size 0.05 m | 0.480 | 0.839 | 1.368 | 1.810 | 8.66 |
| submergence off | 0.488 | 0.854 | 1.403 | 1.868 | 9.53 |
| 2.5 kPa more from day 1000 | 0.480 | 0.843 | 1.376 | 1.820 | 8.77 |
| constant permeability (no ck) | 0.696 | 1.321 | 1.984 | 2.185 | 0.56 |

**The permeability per depth matters.** With one `kv` for the whole
peat, taken at its middle, the settlement at 1000 days is 12 % below
D-Settlement instead of 3 %. D-Settlement applies the formula per depth,
and the soft top of the peat, where most of the early settlement comes
from, is then twice as permeable as the middle. Soils of 1 m
are enough: 0.5 m changes 0.001 m.

**The permeability law.** Without `ck` the peat would be almost
consolidated at 10 000 days (0.56 m of head left) where both programs
have about 9 m. So the fall of the permeability with strain governs
this case, and with `ck` = b ln 10 on natural strain the two programs
agree on the heads within 5 %. The natural strain in the peat is 10 to
22 % at the end. In [tutorial 2](dsettlement-tutorial-2.md) and
[tutorial 3](dsettlement-tutorial-3.md), where this model is faster than
D-Settlement, the strain is linear and reaches more than 60 %, and the
water flows to drains. This tutorial narrows the open question of those
pages down: the two programs agree for vertical flow at strains up to
about 20 %.

**The remaining 2 to 4 %.** This model has less settlement and less
excess head at the same time, so it is not a matter of the rate of
consolidation alone: the peat is compressed a little less. The
difference in the weight of the submerged sand, described above,
explains 0.01 m of the 0.044 m at 10 000 days (the row "2.5 kPa more"
is its upper bound). The rest is not explained. Candidates are the way
the loads are spread in the subsoil and the time integration of
D-Settlement, which uses 134 time steps over the 10 000 days.

**Submergence** takes 0.06 m off the settlement at 10 000 days.

## What this comparison does and does not show

- The a/b/c model with natural strain, Darcy consolidation with a
  permeability from \(c_v\) per depth, three load stages and
  submergence give the settlement of D-Settlement within 4 % and its
  pore pressures within 5 % over 10 000 days, for vertical flow.
- It does not cover drains, strains above about 20 %, or the initial
  load of method 1.
- It is a comparison with another program on a tutorial case. No
  measurements are part of this page.

## Reproduce

```
python3 validation/dsettlement-tutorial-4/make_cases.py   # writes the case file
python3 validation/dsettlement-tutorial-4/plot.py         # figures and the numbers of this page
```

## References

- Deltares (2023). *D-Settlement. Embankment design and soil settlement
  prediction. User Manual*, version 23.2. Deltares, Delft.
