# D-Settlement tutorial 3: settlement plate fit

This page compares the model with D-Settlement 23.2 on the third tutorial
of its user manual: the embankment of
[tutorial 2](dsettlement-tutorial-2.md) with the load stages as they were
built, and a fit on settlement plate readings. The page has two parts: a
comparison between the two programs, and a fit of this model on the same
readings.

Summary of the result, settlement under the centre of the embankment:

| Variant | D-Settlement, 288 days | this model | D-Settlement, 1000 days | this model | D-Settlement, 10 000 days | this model |
|---|---|---|---|---|---|---|
| 3a, initial prediction | 3.02 m | 3.25 m | 3.61 m | 3.62 m | 3.75 m | 3.77 m |
| 3b, with the fit factors of D-Settlement | 2.85 m | 3.04 m | 3.36 m | 3.36 m | 3.48 m | 3.50 m |

- From day 1000 on the two programs agree within 0.018 m, and the
  settlement that remains after day 1000 within 0.009 m.
- During construction this model consolidates faster, as in tutorial 2:
  it is up to 0.23 m (11 %) ahead, and the pore pressures in the peat
  differ by metres of head.
- A fit of this model on the readings halves the permeability of the
  peat and lowers its CR by 14 %. It predicts 3.43 m at 10 000 days,
  against 3.48 m from the fit of D-Settlement. With
  `ck_natural_strain = true` the fit changes less and predicts 3.50 m.

## The case

The tutorial is chapter 10 of the D-Settlement user manual (Deltares,
2023). The site, the soils and the drains are those of tutorial 2. The
differences:

- **Stages.** Fourteen stages, given as the level of the top of the fill
  at x = 35, 50 and 67 m (Table 10.1 of the manual). The top runs in
  straight lines to the ground at x = 0 and x = 103 m. The first stage
  is at day 15, the highest level (10.5 m) is reached at day 379, and at
  days 512 and 940 fill is taken off, down to 9.4 m.
- **Drains.** Strips in a rectangular grid of 1 m, working from day 20.
  An underpressure of 35 kPa from day 154 to day 538.
- **Requirement.** The settlement after day 1000 may not exceed 0.15 m.

The stages are Table 10.1 of the manual. The drain times were read from
the input file `Tutorial-3a.sli` that is installed with D-Settlement
23.2.1, because the manual shows them in a screenshot. That file is not
in this repository.

Variant 3c of the tutorial is a reliability analysis that updates the
spread of the parameters with the fit. This model has no such update, so
3c is not part of this page.

## The reference curves and the readings

- `validation/dsettlement-tutorial-3/dsettlement_3a.csv` and
  `dsettlement_3b.csv`: settlement at seven verticals at every time step,
  from the output files `Tutorial-3a.sld` and `Tutorial-3b.sld`.
  Computed by D-Settlement.
- `dsettlement_3a_head.csv` and `dsettlement_3b_head.csv`: the hydraulic
  head in the middle of the peat at x = 50 m, from the same files.
- `plates.csv`: the 43 readings of the tutorial at x = 50 m, between day
  24 and day 877, from its measurement file `Tutorial-3.txt`. The manual
  does not say where the readings were taken.

The manual checks a final settlement of 3.747 m for 3a and 3.484 m for
3b at x = 50 m; the output files have the same values.

## How the case is built here

The case files are `validation/dsettlement-tutorial-3/case_3a.toml` and
`case_3b.toml`, written by `make_cases.py` in that folder. Soils, drains
and the conversion of \(c_v\) to a permeability are as in tutorial 2.

- **Loads.** Each stage is the layer between its top and the top of the
  stage before it, as a load of 18 kPa per metre with a `fill` table for
  submergence. The last two stages are negative loads.
- **Drains.** `t_install = 20.0`, `vacuum = 35.0`,
  `t_vacuum_start = 154.0`, `t_vacuum_end = 538.0`.
- **3b.** D-Settlement's fit has five factors, the same for all soils.
  Its input file `Tutorial-3b.sli` gives them after the fit as factor 0
  to 4, without names: 1.073, 0.906, 1.029, 0.887 and 1.355. Here they
  are taken as RR/CR × 1.073, CR × 0.906, \(C_\alpha\)/CR × 1.029, POP ×
  0.887 and \(c_v\) × 1.355. This order is not documented. It follows
  from the default weights in the file (10, 4, 10, 3, 1): the manual
  says the two ratios have the largest weights. With this order the
  factors lower the final settlement by 0.263 m in D-Settlement and by
  0.266 m here, see below. The factors are applied to the soil
  parameters before the permeability is derived.
- **Sand.** `c_alpha = 1e-5` in place of the 0 of the tutorial, as in
  [tutorial 2](dsettlement-tutorial-2.md#discussion): it adds 0.012 to
  0.013 m of settlement at x = 50 m once the load is on.

Cell size 0.05 m, default time grid.

## Results: the two programs

![Settlement at x = 50 m against time for 3a and 3b, this model as solid lines, D-Settlement as dashed lines, and the plate readings as points](../assets/figures/dsettlement_tutorial3_settlement.png)

| Variant | t [day] | D-Settlement [m] | this model [m] | difference [m] | |
|---|---|---|---|---|---|
| 3a | 115 | 1.077 | 1.086 | +0.009 | +1 % |
| 3a | 154 | 1.417 | 1.496 | +0.079 | +6 % |
| 3a | 176 | 1.996 | 2.217 | +0.220 | +11 % |
| 3a | 225 | 2.573 | 2.762 | +0.189 | +7 % |
| 3a | 288 | 3.017 | 3.245 | +0.228 | +8 % |
| 3a | 379 | 3.312 | 3.462 | +0.149 | +5 % |
| 3a | 538 | 3.570 | 3.670 | +0.100 | +3 % |
| 3a | 940 | 3.617 | 3.651 | +0.034 | +1 % |
| 3a | 1000 | 3.610 | 3.623 | +0.013 | 0 % |
| 3a | 10 000 | 3.747 | 3.765 | +0.018 | 0 % |
| 3b | 115 | 1.057 | 1.068 | +0.011 | +1 % |
| 3b | 154 | 1.391 | 1.471 | +0.080 | +6 % |
| 3b | 176 | 1.932 | 2.145 | +0.213 | +11 % |
| 3b | 225 | 2.447 | 2.607 | +0.159 | +7 % |
| 3b | 288 | 2.846 | 3.036 | +0.190 | +7 % |
| 3b | 379 | 3.107 | 3.224 | +0.117 | +4 % |
| 3b | 538 | 3.333 | 3.409 | +0.076 | +2 % |
| 3b | 940 | 3.363 | 3.390 | +0.027 | +1 % |
| 3b | 1000 | 3.355 | 3.363 | +0.008 | 0 % |
| 3b | 10 000 | 3.484 | 3.499 | +0.016 | 0 % |

Until day 115 the load is the first 1.2 m of fill, and the two
programs agree within 0.011 m on 1.08 m. From the third stage on this
model runs ahead, by up to 0.23 m. After the last change of load the
curves come together again.

Settlement between day 1000 and day 10 000, with the limit of 0.15 m:

| Variant | x [m] | D-Settlement [m] | this model [m] | difference [m] |
|---|---|---|---|---|
| 3a | 35 | 0.134 | 0.138 | +0.004 |
| 3a | 50 | 0.136 | 0.142 | +0.005 |
| 3a | 67 | 0.134 | 0.140 | +0.006 |
| 3b | 35 | 0.127 | 0.134 | +0.007 |
| 3b | 50 | 0.129 | 0.137 | +0.008 |
| 3b | 67 | 0.126 | 0.135 | +0.009 |

Both programs stay under the limit in both variants.

### Across the embankment

Variant 3a:

| t [day] | x [m] | D-Settlement [m] | this model [m] | difference [m] |
|---|---|---|---|---|
| 176 | -25 | 0.004 | 0.007 | +0.002 |
| 176 | 0 | 1.207 | 1.292 | +0.085 |
| 176 | 35 | 1.954 | 2.095 | +0.141 |
| 176 | 50 | 1.996 | 2.217 | +0.220 |
| 176 | 67 | 1.983 | 2.222 | +0.239 |
| 176 | 103 | 1.133 | 1.247 | +0.114 |
| 176 | 128 | 0.007 | 0.012 | +0.005 |
| 538 | -25 | 0.020 | 0.020 | -0.001 |
| 538 | 0 | 1.881 | 1.926 | +0.045 |
| 538 | 35 | 3.570 | 3.696 | +0.126 |
| 538 | 50 | 3.570 | 3.670 | +0.100 |
| 538 | 67 | 3.487 | 3.617 | +0.130 |
| 538 | 103 | 1.772 | 1.828 | +0.056 |
| 538 | 128 | 0.032 | 0.033 | +0.001 |
| 1000 | -25 | 0.029 | 0.030 | 0.000 |
| 1000 | 0 | 1.062 | 1.143 | +0.080 |
| 1000 | 35 | 3.597 | 3.645 | +0.048 |
| 1000 | 50 | 3.610 | 3.623 | +0.013 |
| 1000 | 67 | 3.522 | 3.568 | +0.046 |
| 1000 | 103 | 0.963 | 1.056 | +0.093 |
| 1000 | 128 | 0.046 | 0.048 | +0.001 |
| 10 000 | -25 | 0.082 | 0.080 | -0.003 |
| 10 000 | 0 | 1.068 | 1.146 | +0.077 |
| 10 000 | 35 | 3.731 | 3.784 | +0.053 |
| 10 000 | 50 | 3.747 | 3.765 | +0.018 |
| 10 000 | 67 | 3.656 | 3.708 | +0.052 |
| 10 000 | 103 | 0.970 | 1.060 | +0.089 |
| 10 000 | 128 | 0.113 | 0.111 | -0.002 |

At the end the centre agrees within 0.018 m, the edges of the crest
within 0.06 m and the toes (x = 0 and 103 m) within 0.09 m. At the toes
there is no fill: their settlement of about 1 m comes from the
underpressure and from the load next to them. The differences away from
the centre are of the same size as in tutorial 2.

### Excess pore pressure

![Excess head in the middle of the peat against time for variant 3a, this model and D-Settlement](../assets/figures/dsettlement_tutorial3_head.png)

Excess hydraulic head at x = 50 m, original elevation -4.875 m (the
middle of the peat), variant 3a:

| t [day] | D-Settlement [m] | this model [m] | difference [m] |
|---|---|---|---|
| 19.9 | 2.10 | 2.12 | +0.02 |
| 100 | 0.03 | 0.04 | +0.01 |
| 153.9 | 0.96 | 0.71 | -0.25 |
| 168.9 | -1.10 | -2.08 | -0.97 |
| 189.9 | -0.71 | -2.34 | -1.62 |
| 224.9 | -0.98 | -2.80 | -1.82 |
| 245.9 | 1.08 | -2.26 | -3.34 |
| 287.9 | 0.53 | -2.77 | -3.30 |
| 378.9 | -1.02 | -3.20 | -2.18 |
| 500 | -1.28 | -3.27 | -1.99 |
| 600 | -1.31 | 0.04 | +1.35 |
| 900 | -0.07 | 0.03 | +0.11 |

- Before the drains work (day 19.9) and at the end of the waiting period
  (day 100) the two programs agree within 0.02 m of head. The strain of
  the peat is then below 20 %.
- From day 154 on, with the underpressure and the higher stages, this
  model follows the underpressure quickly and D-Settlement does not. The
  largest excess head in D-Settlement is 3.65 m at day 246; here it is
  the 2.20 m of the first stage.
- When the underpressure stops at day 538, the head in this model is
  back within weeks. In D-Settlement it takes more than a year.

This is the pattern of tutorial 2: the difference grows with the strain,
so it lies in how the permeability falls with strain. See the discussion
on [that page](dsettlement-tutorial-2.md#discussion).

### With the permeability law on natural strain

The case files use the default permeability law. With
`ck_natural_strain = true` the law uses natural strain while the
calculation stays in linear strain. Settlement at x = 50 m, and the
excess head in the middle of the peat at day 287.9:

| Variant | Curve | 176 days [m] | 288 days [m] | 538 days [m] | 1000 days [m] | 10 000 days [m] | Head [m] |
|---|---|---|---|---|---|---|---|
| 3a | D-Settlement | 1.996 | 3.017 | 3.570 | 3.610 | 3.747 | 0.53 |
| 3a | this model, the case file | 2.217 | 3.245 | 3.670 | 3.623 | 3.765 | -2.77 |
| 3a | this model, `ck_natural_strain = true` | 2.113 | 3.090 | 3.571 | 3.597 | 3.758 | -0.17 |
| 3b | D-Settlement | 1.932 | 2.846 | 3.333 | 3.355 | 3.484 | -0.01 |
| 3b | this model, the case file | 2.145 | 3.036 | 3.409 | 3.363 | 3.499 | -3.02 |
| 3b | this model, `ck_natural_strain = true` | 2.059 | 2.934 | 3.356 | 3.351 | 3.496 | -1.15 |

- The lead at day 288 falls from 0.23 m to 0.07 m in 3a and from 0.19 m
  to 0.09 m in 3b. At day 176 about half of the lead remains.
- At day 1000 the setting gives 0.004 to 0.013 m less than D-Settlement,
  where the case file gives 0.008 to 0.013 m more.
- The head moves towards D-Settlement but stays 0.7 to 1.1 m below it.

The setting was not fitted to this case: it has no parameter. It is
described in
[Consolidation and vertical drains](../theory/consolidation.md#strain-dependent-permeability).

### Against the plate readings

The tutorial measures a fit by the root of the sum of squared
differences with the readings divided by n − 1, which it calls the
imperfection:

| Variant | D-Settlement [m] | this model [m] | this model, `ck_natural_strain = true` [m] |
|---|---|---|---|
| 3a, initial prediction | 0.191 | 0.332 | 0.223 |
| 3b, with the fit factors of D-Settlement | 0.038 | 0.148 | 0.079 |

The manual quotes 0.19 m and 0.04 m for D-Settlement. The readings lie
on the side of D-Settlement during construction. The factors of 3b were
found by D-Settlement for its own model, so its 0.038 m is the result of
a fit, and the 0.148 m of this model is not.

## Results: a fit of this model

`fit` was run on the same 43 readings, starting from the case of 3a.
The clay is 0.3 m thick at x = 50 m, so only the peat was fitted.

![Settlement at x = 50 m on a logarithmic time axis: this model before and after its fit, with and without ck_natural_strain, D-Settlement after its fit, and the plate readings](../assets/figures/dsettlement_tutorial3_fit.png)

| Fit of this model | k | b (CR) | c (\(C_\alpha\)) | POP shift | Runs |
|---|---|---|---|---|---|
| `k` and `b` of the peat | × 0.468 | × 0.864 | | | 35 |
| `k`, `b`, `c` and `pop` of the peat | × 1.431 | × 0.860 | × 2.767 | +72.6 kPa | 74 |
| `k` and `b`, with `ck_natural_strain = true` | × 0.634 | × 0.892 | | | 29 |
| `k`, `b`, `c` and `pop`, with `ck_natural_strain = true` | × 1.376 | × 0.871 | × 2.405 | +41.8 kPa | 105 |

| Curve at x = 50 m | Imperfection [m] | 877 days [m] | 1000 days [m] | 10 000 days [m] | After day 1000 [m] |
|---|---|---|---|---|---|
| D-Settlement, initial (3a) | 0.191 | 3.611 | 3.610 | 3.747 | 0.136 |
| D-Settlement, after its fit (3b) | 0.038 | 3.358 | 3.355 | 3.484 | 0.129 |
| this model, initial (3a) | 0.332 | 3.646 | 3.623 | 3.765 | 0.142 |
| this model, fit of `k` and `b` | 0.072 | 3.292 | 3.272 | 3.430 | 0.158 |
| this model, fit of `k`, `b`, `c` and `pop` | 0.041 | 3.397 | 3.397 | 3.871 | 0.475 |
| this model, initial, `ck_natural_strain = true` | 0.223 | 3.600 | 3.597 | 3.758 | 0.161 |
| this model, fit of `k` and `b`, `ck_natural_strain = true` | 0.050 | 3.340 | 3.333 | 3.496 | 0.163 |
| this model, fit of `k`, `b`, `c` and `pop`, `ck_natural_strain = true` | 0.038 | 3.392 | 3.395 | 3.810 | 0.415 |

**Two parameters.** The fit lowers the permeability of the peat to 0.47
times its value and CR to 0.86 times. D-Settlement lowers CR to 0.906
times. The correlation between the two fitted values is -0.44. The
prediction for 10 000 days is 3.43 m, 0.05 m below that of D-Settlement
after its fit, and the settlement after day 1000 is 0.157 m, just over
the limit, where D-Settlement has 0.129 m. The fitted curve lies above
the first reading (day 24): 0.33 m against 0.59 m measured. With half
the permeability the first stage consolidates too slowly.

That the fit asks for half the permeability agrees with the comparison
above: with the permeability law of this model the peat drains too
quickly at large strain to follow these readings.

**Two parameters with the permeability law on natural strain.** The
fit starts closer to the readings (0.223 m) and ends closer (0.050 m).
It changes the parameters less: the permeability to 0.63 times and CR
to 0.89 times, where D-Settlement has CR × 0.906. The prediction for
10 000 days is 3.50 m, 0.014 m from that of D-Settlement after its fit.
The correlation between the two fitted values is -0.66.

The settlement after day 1000 is 0.16 m with this setting, before and
after the fit, so over the limit of 0.15 m. D-Settlement has 0.13 to
0.14 m and passes. With the slower consolidation more of the settlement
comes after day 1000.

### Pore pressure with and without the setting

![Excess head in the middle of the peat against time, two panels: the initial prediction and after the fit, each with D-Settlement, this model with the case file and this model with ck_natural_strain](../assets/figures/dsettlement_tutorial3_head_option.png)

Excess head at x = 50 m, original elevation -4.875 m. "After the fit"
is 3b for D-Settlement and the fit of `k` and `b` of the peat for this
model, each program with its own fitted values.

| | t [day] | D-Settlement [m] | this model, the case file [m] | this model, `ck_natural_strain = true` [m] |
|---|---|---|---|---|
| initial prediction | 100 | 0.03 | 0.04 | 0.05 |
| initial prediction | 153.9 | 0.96 | 0.71 | 0.83 |
| initial prediction | 189.9 | -0.71 | -2.34 | -1.35 |
| initial prediction | 245.9 | 1.08 | -2.26 | -0.09 |
| initial prediction | 287.9 | 0.53 | -2.77 | -0.17 |
| initial prediction | 378.9 | -1.02 | -3.20 | -1.03 |
| initial prediction | 500 | -1.28 | -3.27 | -0.85 |
| initial prediction | 537.9 | -2.21 | -3.38 | -1.59 |
| initial prediction | 600 | -1.31 | 0.04 | -0.04 |
| initial prediction | 700 | -0.55 | 0.04 | 0.39 |
| initial prediction | 900 | -0.07 | 0.03 | 0.39 |
| after the fit | 100 | 0.02 | 0.13 | 0.09 |
| after the fit | 153.9 | 0.85 | 1.12 | 1.03 |
| after the fit | 189.9 | -1.07 | -1.48 | -1.08 |
| after the fit | 245.9 | 0.63 | -1.58 | -0.09 |
| after the fit | 287.9 | -0.01 | -2.34 | -0.43 |
| after the fit | 378.9 | -1.49 | -3.03 | -1.47 |
| after the fit | 500 | -1.71 | -3.16 | -1.54 |
| after the fit | 537.9 | -2.58 | -3.33 | -2.20 |
| after the fit | 600 | -1.45 | 0.04 | -0.20 |
| after the fit | 700 | -0.55 | 0.08 | 0.29 |
| after the fit | 900 | -0.06 | 0.06 | 0.30 |

- **During the underpressure (day 154 to 538).** With the setting the
  head follows D-Settlement: the peaks after each stage and the decay
  between them. From day 379 to 538 the two are within 0.6 m. The
  largest excess head after day 100 is 2.8 m at day 246 with the
  setting, against 3.7 m (3a) and 3.2 m (3b) in D-Settlement. With the
  case file the peaks are gone within days and the head sits near the
  underpressure.
- **After the underpressure stops.** D-Settlement comes back from below
  over more than a year. This model is back within two months, also with
  the setting, and with the setting it then holds a positive excess head
  of 0.3 to 0.4 m until the fill is taken off at day 940. D-Settlement
  shows no such positive head. The cause is creep, see below.
- **After the fit.** Each fit lowers the permeability, so the case-file
  curve moves up, but it keeps its shape. The curve with the setting
  changes little.

### Where the positive head comes from

The peat keeps creeping after construction. The water that the creep
presses out has to reach the drains, and that needs a head. For one
cell, without vertical flow, the balance of the drain term is

\[
u = \dot{\varepsilon}\,\frac{\gamma_w\,\mu\,D_e^2}{8\,k_h}
\]

with \( \dot{\varepsilon} \) the strain rate. At day 800, in the middle
of the peat at x = 50 m:

| Case | Strain | Permeability factor | Strain rate [1/day] | Head from the balance [m] | Head of the model [m] |
|---|---|---|---|---|---|
| the case file | 0.639 | 0.0274 | 1.53e-05 | 0.04 | 0.04 |
| `ck_natural_strain = true` | 0.630 | 0.0037 | 2.37e-05 | 0.42 | 0.42 |

The balance gives the head of the model in both cases. So the positive
head is the creep rate at 63 % strain against a permeability that the
setting has lowered to 0.4 % of its start value, seven times lower than
with the default law. It is not a numerical effect.

The same balance can be read from D-Settlement long after construction,
when nothing else drives the pore pressure:

| Curve | 1500 days [m] | 2000 days [m] | 5000 days [m] | 10 000 days [m] |
|---|---|---|---|---|
| D-Settlement | -0.001 | 0.009 | 0.005 | 0.003 |
| this model, the case file | 0.014 | 0.012 | 0.006 | 0.003 |
| this model, `ck_natural_strain = true` | 0.155 | 0.128 | 0.064 | 0.037 |

From day 2000 on D-Settlement has the head of the case file, not that
of the setting, which is ten times higher. With about the same creep
rate in both programs, this means the permeability of D-Settlement at
the end of the calculation is that of the default law.

**What this says about the setting.** D-Settlement dissipates pore
pressure slowly during construction, but its permeability at large
strain is not lower than that of the default law here. A lower
permeability, which is what `ck_natural_strain` gives, is therefore
probably not what makes D-Settlement slow. The setting reproduces the
settlement curve and the heads during construction, but for a reason
that this check does not support, and it gives a creep head afterwards
that D-Settlement does not have. What does make D-Settlement slower at
large strain is still open.

A larger storage in the pore pressure equation of D-Settlement was
tried as an explanation, in a scratch copy of the code, and does not
hold. Extra storage makes the head jump less when a stage is placed.
In D-Settlement the head jumps by 83 to 97 % of the load of the stage
(days 246, 288 and 379 in `dsettlement_3a_head.csv`), which is nearly
the undrained response, so there is no room for a large extra storage.
The two observations together ask for a low conductance between days
150 and 1200 and the default one from day 2000 on. No single change
tried so far gives both.

**Four parameters.** Without the setting the fit reaches the readings
as closely as D-Settlement does (0.041 m), but with a POP of 80 kPa and
a creep parameter of 2.8 times the start value, and its prediction for
10 000 days is 0.4 m higher. With the setting the same happens (POP
+42 kPa, creep parameter × 2.4, 3.81 m at 10 000 days). The readings stop at day 877 and do not fix the
creep. D-Settlement holds its factors near 1 with weights; the fit of
this model has bounds only. A fit of this kind needs a choice of few
parameters, or readings that go on long enough, see
[Fitting to settlement plates](../guide/fitting.md).

## What this comparison does and does not show

- With fourteen stages, removal of fill, drains that start later and an
  underpressure, the two programs agree on the settlement after
  construction and on the residual settlement, for two sets of soil
  parameters.
- During construction they differ in the same way as in tutorial 2. A
  second case with other loading gives the same picture.
- The fit of this model works on the readings of the tutorial and gives
  a prediction within 0.05 m of that of D-Settlement when two parameters
  are fitted. With four parameters it shows the lack of prior weights.
- The origin of the readings is not known, so this page says nothing
  about which program is closer to a real embankment.

## Reproduce

```
python3 validation/dsettlement-tutorial-3/make_cases.py   # writes the case files
python3 validation/dsettlement-tutorial-3/plot.py         # figures and the numbers of this page
```

The script takes about a minute; most of it is the four fits.

## References

- Deltares (2023). *D-Settlement. Embankment design and soil settlement
  prediction. User Manual*, version 23.2. Deltares, Delft.
