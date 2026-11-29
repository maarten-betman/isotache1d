# Bloemendalerpolder test embankments

Two test fills on Dutch peat, analysed in the literature with the a,b,c-isotache
model in D-Settlement. This is the soil and the constitutive law the model was
written for: natural strain, strains of 35 to 40 %.

Summary of the result. With the laboratory parameters of the publication and no
adjustment (blind run):

- Embankment 2 (drains): from day 93 to day 1171 the computed settlement
  stays within 0.04 m of the two centre gauges, on a settlement of 2.2 m.
  During the first stages it is up to 0.19 m too large. RMS difference over
  all 22 readings: 0.05 m and 0.04 m.
- Embankment 1 (no drains): the settlement after three years is right
  (1.52 m computed, 1.53 m measured at day 1171, gauge T1-8), but the
  computed consolidation is far too slow (0.93 m against 1.32 m at day 183;
  RMS 0.31 m). The publication reports the same for its own blind
  predictions and needed a 20 times higher permeability to fit.

## The case

The Bloemendalerpolder lies near Weesp, the Netherlands. For an urban
development, two test embankments were built from October 2010 and monitored
for five years in the Geo-Impuls programme (Hoefsloot 2015a). The work was
done by Fugro, Deltares and the contractor Maurik Groot-Ammers.

- Each embankment is a sand fill of 3.0 m, ground area 36 m x 26 m, slopes 1:2.
- The fill was placed in stages: 1.0 m, then four times 0.5 m at intervals of
  about three weeks.
- Embankment 1 lies on 4.0 m of soft soil (0.3 m clay crust, 3.7 m peat) and
  has no drains. Embankment 2 lies on 5.7 m (0.2 m clay, 5.5 m peat) and has
  wick drains in a triangular grid of 1.0 m, installed after the first stage.
- Below the peat lies loose to medium dense sand. The water table is 0.3 to
  0.4 m below the surface.
- At day 416, 0.5 m of fill was removed over half of the top of each
  embankment, at gauge 7. Gauge 8 kept the full fill.
- Measured: settlement gauges (six per embankment; T-7 and T-8 at the centre),
  settlement tubes, extensometers, piezometers and inclinometers.

Hoefsloot (2015b) derived parameters from 5 incremental loading tests and 10
K0-CRS tests, predicted the settlement with D-Settlement (Koppejan,
NEN-Bjerrum and a,b,c-isotache, each with three consolidation models) and
afterwards fitted the parameters to the measurements.

### Why this case, and what was not used

It is the only candidate for which the loading history, the layer profile,
the a, b, c values, the permeability and the gauge readings were all found in
an open publication. The two papers are open access.

Other candidates:

- Papadaki (2013), TU Delft MSc thesis on Embankment 1. Opened. It gives the
  stage dates and extensometer readings, and analyses the case with PLAXIS and
  D-Settlement. It is used here for the stage dates only, because its
  time-settlement curves are raster figures.
- Den Haan (1996), Géotechnique. Not opened (paywall). Not used.
- Other TU Delft theses that the search returned (Houkes 2016 on three Dutch
  case studies; a thesis on the A2 near Vinkeveen), the IJkdijk and
  Leendert de Boerspolder tests, and the CUR cases were not examined, because
  the first candidate was complete. They are not rejected for lack of data;
  their data were not assessed.

## Sources

Opened in this work:

- Hoefsloot (2015a), *Long Term Monitoring Test Embankments
  Bloemendalerpolder*, [doi:10.3233/978-1-61499-580-7-621](https://doi.org/10.3233/978-1-61499-580-7-621).
  Geometry, stages (Table 1), stratification (Tables 3 and 4).
- Hoefsloot (2015b), *Evaluation Settlement Models Test Embankments
  Bloemendalerpolder*, [doi:10.3233/978-1-61499-580-7-628](https://doi.org/10.3233/978-1-61499-580-7-628).
  Parameters (Tables 3 to 7 and 8 to 10), gauge readings and D-Settlement
  postdiction (Figures 7 to 9).
- Papadaki (2013), *Modelling of Peat Compressed under Sand Bodies*,
  [TU Delft repository](https://repository.tudelft.nl/record/uuid:faf79020-4c07-4931-9bf6-dcdbe491bca8).
  Stage dates (Table 3.7).
- Deltares (2009), MSettle 8.2 manual, for the definition of the strain
  dependent permeability (equations 25 and 123) and the submerging option.

Not available: the Fugro and Deltares factual reports with the tabulated
readings. Hoefsloot (2015a) names two websites for them; they were not tried.

### How the measurements were obtained

The paper gives the readings only as graphs. Figures 8 and 9 of Hoefsloot
(2015b) are vector graphics. The centre of every marker was read from the
drawing commands in the PDF and scaled with the axis lines. The drawing grid
is 0.06 pt, which is 0.002 m in settlement and 0.3 % in time. There are 22
readings per gauge, from day 9 to day 1171.

The paper plots T1-7 multiplied by 1.08, and T2-7 and T2-8 multiplied by 0.9
(its correction for lateral deformation). `observed.csv` holds both the
plotted value and the reading itself (plotted value divided by the factor).
As a check, the reading equals the strain curve of Figure 7 times the layer
thickness (3.95 m and 5.7 m) to within 0.01 m. **All comparisons on this page
use the readings, not the factored values.**

The D-Settlement postdiction curves in the same figures (NEN-Bjerrum model,
strain dependent permeability, best-fit parameters) were read in the same
way and are in `dsettlement_postdiction.csv`.

## Model set-up

The section is taken along the long axis of the embankment: base 36 m, crest
24 m, x = 0 at the centre. Gauge 7 is at x = -6 m and gauge 8 at x = +6 m.
The files are in `validation/bloemendalerpolder/`.

| Input | Value | Origin |
|---|---|---|
| Strain measure | natural | a, b, c of D-Settlement are natural strain parameters (Deltares 2009) |
| Layers, Embankment 1 | clay 0.3 m, peat 3.7 m | Hoefsloot (2015a), Table 3 (NAP -1.7, -2.0, -5.7 m) |
| Layers, Embankment 2 | clay 0.2 m, peat 5.5 m | Hoefsloot (2015a), Table 4 (NAP -1.8, -2.0, -7.5 m) |
| Water table | 0.4 m (E1), 0.3 m (E2) below surface | NAP -2.1 m, Hoefsloot (2015a) |
| Bottom | drained | sand below the peat |
| Unit weight clay | 14.0 / 14.0 kN/m3 | Hoefsloot (2015b), Table 6 |
| Unit weight peat | 10.3 kN/m3 | Table 6 (saturated); the same value assumed above the water table |
| Clay a, b, c, POP | 0.013, 0.16, 0.008, 7 kPa | Table 5 |
| Peat a, b, c, POP | 0.04, 0.327, 0.014, 7 kPa | Table 5 (laboratory) |
| Peat `kv` | 4.32e-3 m/day | k0 = 5.0e-8 m/s (section 4), times 86400 |
| Peat `ck` | 0.30 | Ck/(1+e0) = 0.25 (section 4), converted, see below |
| Peat `kh` (E2 only) | 2 `kv` | ch/cv = 2.0 (section 4) |
| Clay `kv` | 3.9e-4 m/day | derived from cv = 7.9e-8 m2/s (section 4), see below |
| Fill | 17.0 / 19.0 kN/m3 | Table 6 |
| Stages | 1.0 m at day 0; 0.5 m at days 25, 47, 89, 112 | Hoefsloot (2015a) Table 1 gives days 0, 25, 47, 92, 112; Papadaki (2013) Table 3.7 gives the dates, which are days 0, 25, 47, 89, 112. Day 89 is used; the published D-Settlement curve also steps at day 89 |
| Placing time of a stage | 1 day | assumed; Papadaki (2013) uses the same |
| Removal | 0.5 m at day 416 for x < 0 | Hoefsloot (2015b), section 6; which half and the position of the cut are assumed |
| Gauge positions | x = -6 and +6 m | assumed from Papadaki (2013), who gives about 12 m between the two instrument lines on the long axis |
| Submergence | on | assumed; it is the default in D-Settlement (Deltares 2009) and 1.1 m of the fill ends below the water table |
| Drains (E2) | triangular 1.0 m, from day 5, to the sand (5.7 m) | Hoefsloot (2015a), Table 1 |
| Drain diameter `dw` | 0.066 m | assumed (band drain 100 mm x 4 mm); not in the papers |
| Smear, well resistance | none (`ds = dw`, `kh_ks = 1`, no `qw`) | assumed; not in the papers |
| `dz` | 0.05 m | numerical; 0.10 m gives the same settlement to 0.01 m |

Conversions:

- **a, b, c.** No conversion. D-Settlement's a,b,c-isotache model and this
  model use the same rate equation in natural strain with a reference time of
  1 day ([constitutive model](../theory/constitutive.md)).
- **Strain dependent permeability.** D-Settlement uses (Hoefsloot 2015b,
  equation 1; Deltares 2009, equations 25 and 123)

\[
k = k_0 \, 10^{-\varepsilon_C (1+e_0)/C_k}
\]

  with \( \varepsilon_C \) the linear strain. This model uses
  \( k = k_0 \, 10^{-\varepsilon/c_k} \) with \( \varepsilon \) the strain of
  the chosen measure, here the natural strain
  \( \varepsilon_H = -\ln(1-\varepsilon_C) \). The two laws cannot be made
  equal. They are matched at \( \varepsilon_C = 0.30 \), a value in the range
  the peat goes through:
  \( c_k = 0.25 \cdot 0.357 / 0.30 = 0.297 \approx 0.30 \). The same rule
  turns 0.11 into 0.131.
- **Clay permeability.** \( k = c_v \gamma_w m_v \). \( m_v \) is the secant
  value for the centre of the clay from 2.1 kPa to 2.1 + 51 kPa: strain
  \( 0.013 \ln(9.1/2.1) + 0.16 \ln(53.1/9.1) = 0.30 \), so
  \( m_v = 0.0059 \) 1/kPa and
  \( k = 6.83\cdot10^{-3} \cdot 9.81 \cdot 0.0059 = 3.9\cdot10^{-4} \) m/day.

Three sets of peat parameters are run:

| Run | b | c | `kv` [m/day] | `ck` | `kh`/`kv` | File |
|---|---|---|---|---|---|---|
| Blind (laboratory) | 0.327 | 0.014 | 4.32e-3 | 0.30 | 2 (E2) | `case.toml`, `case_e2_blind.toml` |
| Published fit, E1 | 0.22 | 0.029 | 8.64e-2 | 0.131 | - | `case_e1_published.toml` |
| Published fit, E2 | 0.22 | 0.029 | 8.64e-3 | 0.30 | 1 | `case_e2_published.toml` |
| Calibrated here, E1 | 0.327 | 0.014 | 0.272 | 0.15 | - | `case_e1_calibrated.toml` |

The published fit is the best-fit set of Hoefsloot (2015b): Table 10, and in
section 8 k0 = 1.0e-6 m/s with Ck/(1+e0) = 0.11 without drains, k0 = 1.0e-7
m/s with 0.25 and ch/cv = 1.0 with drains. The author fitted it to the
factored data.

What the quasi-2D model means here:

- The strip load is infinitely long in the third direction. The real fill is
  26 m wide. The soft layer is 4.0 to 5.7 m thick under a crest of 14 m x
  24 m, so the stress under the centre is close to the fill weight either
  way.
- There is no lateral displacement in the model. The paper judges that
  lateral deformation added to the settlement of Embankment 2 and removes it
  with the factor 0.9. That correction is not applied here.
- There is no horizontal flow other than to the drains.

## Results

Rerun with `python3 validation/bloemendalerpolder/plot.py --fit`.

### Embankment 1, no drains

![Embankment 1: measured and computed settlement against time](../assets/figures/bloemendalerpolder_emb1.png)

Gauge T1-8 (full fill). Settlement in m; in brackets the difference with the
measurement.

| Day | Measured | Blind | Published fit | Calibrated |
|---|---|---|---|---|
| 9 | 0.33 | 0.11 (-0.22) | 0.26 (-0.07) | 0.37 (+0.05) |
| 44 | 0.72 | 0.31 (-0.40) | 0.55 (-0.17) | 0.71 (0.00) |
| 93 | 1.02 | 0.57 (-0.45) | 0.81 (-0.22) | 1.00 (-0.02) |
| 183 | 1.32 | 0.93 (-0.39) | 1.06 (-0.26) | 1.30 (-0.02) |
| 308 | 1.41 | 1.15 (-0.26) | 1.18 (-0.23) | 1.41 (0.00) |
| 453 | 1.46 | 1.29 (-0.17) | 1.25 (-0.21) | 1.47 (+0.01) |
| 822 | 1.51 | 1.46 (-0.05) | 1.35 (-0.16) | 1.54 (+0.03) |
| 1171 | 1.53 | 1.52 (-0.02) | 1.40 (-0.14) | 1.57 (+0.03) |
| RMS, 22 readings | | 0.306 | 0.203 | 0.026 |
| 10000 (computed) | | 1.66 | 1.64 | 1.66 |

Gauge T1-7 (0.5 m removed at day 416):

| Day | Measured | Blind | Published fit | Calibrated |
|---|---|---|---|---|
| 9 | 0.30 | 0.11 (-0.19) | 0.26 (-0.04) | 0.37 (+0.07) |
| 93 | 0.91 | 0.57 (-0.34) | 0.81 (-0.10) | 1.00 (+0.09) |
| 183 | 1.21 | 0.93 (-0.28) | 1.06 (-0.15) | 1.30 (+0.09) |
| 453 | 1.34 | 1.28 (-0.06) | 1.24 (-0.10) | 1.46 (+0.12) |
| 1171 | 1.37 | 1.42 (+0.05) | 1.35 (-0.02) | 1.48 (+0.11) |
| RMS, 22 readings | | 0.225 | 0.102 | 0.101 |

The two gauges are 12 m apart under the same fill and differ by 0.10 m
(8 %) before the removal. The model gives one value for both until day 416.
That difference is the scatter of the site and a floor for any fit to both
gauges.

Sensitivity of the blind run at T1-8:

| Variant | Day 183 | Day 1171 | Day 10000 | RMS [m] |
|---|---|---|---|---|
| Blind (`ck` = 0.30) | 0.93 | 1.52 | 1.66 | 0.306 |
| `ck` = 0.25, not converted | 0.82 | 1.42 | 1.65 | 0.383 |
| Constant permeability (no `ck`) | 1.46 | 1.60 | 1.67 | 0.130 |
| Peat `kv` times 10 | 1.41 | 1.60 | 1.67 | 0.078 |
| Submergence off | 0.97 | 1.65 | 1.83 | 0.276 |
| Clay `kv` = 6.98e-3 m/day (value of Papadaki 2013) | 0.99 | 1.53 | 1.66 | 0.239 |

**Calibrated run.** Fitted to T1-8 only. The laboratory a, b, c and POP are
kept. `ck` was tried at 0.12, 0.15, 0.20 and 0.30, and for each the peat
permeability multiplier was fitted with `isotache_settlement.fit`
([fitting](../guide/fitting.md)):

| `ck` | `kv` multiplier | RMS [m] |
|---|---|---|
| 0.12 | 100 (upper bound of the fit) | 0.096 |
| 0.15 | 62.9 | 0.026 |
| 0.20 | 22.1 | 0.048 |
| 0.30 | 8.8 | 0.077 |

The chosen set is `ck` = 0.15 with `kv` = 62.9 x 4.32e-3 = 0.272 m/day
(3.1e-6 m/s). Changed: `kv` from 4.32e-3 to 0.272 m/day and `ck` from 0.30 to
0.15. This is not plausible against the laboratory: the five tests of Table 7
give k0 between 2.0e-8 and 1.6e-7 m/s and Ck/(1+e0) between 0.20 and 0.28.
It is in line with the published fit, which also needed a much higher initial
permeability and a stronger strain dependence (1.0e-6 m/s and 0.11).

### Embankment 2, drains

![Embankment 2: measured and computed settlement against time](../assets/figures/bloemendalerpolder_emb2.png)

Gauge T2-8 (full fill):

| Day | Measured | Blind | Published fit |
|---|---|---|---|
| 9 | 0.36 | 0.43 (+0.07) | 0.47 (+0.10) |
| 44 | 0.98 | 1.09 (+0.10) | 1.10 (+0.12) |
| 93 | 1.52 | 1.55 (+0.02) | 1.51 (-0.01) |
| 183 | 2.03 | 2.01 (-0.02) | 1.90 (-0.13) |
| 308 | 2.12 | 2.12 (0.00) | 2.01 (-0.11) |
| 453 | 2.16 | 2.17 (0.00) | 2.07 (-0.09) |
| 822 | 2.21 | 2.21 (+0.01) | 2.15 (-0.06) |
| 1171 | 2.23 | 2.23 (0.00) | 2.19 (-0.05) |
| RMS, 22 readings | | 0.052 | 0.105 |
| 10000 (computed) | | 2.33 | 2.38 |

Gauge T2-7 (0.5 m removed at day 416): measured 2.14 m at day 453 and 2.16 m
at day 1171; blind 2.13 m at both; RMS over 22 readings 0.042 m (blind) and
0.103 m (published fit).

No calibration was made for Embankment 2.

### The published D-Settlement curve

The dashed curve is the D-Settlement postdiction of Hoefsloot (2015b) with the
NEN-Bjerrum model. Against the data as plotted in the paper its RMS
difference is 0.02 m (T1-7 x 1.08), 0.03 m (T1-8), 0.08 m (T2-7 x 0.9) and
0.09 m (T2-8 x 0.9). For Embankment 2 it lies about 10 % below the readings,
because it was fitted to the readings times 0.9.

## Discussion

**Compression.** With the laboratory a, b, c and POP the model gives the
measured settlement of Embankment 2 from day 93 on (within 0.04 m) and of
Embankment 1 at day 1171 (-0.02 m at T1-8, +0.05 m at T1-7). The readings
are used as measured. Hoefsloot (2015b) concludes that b had to be 30 % lower
and c 2.1 times higher. That conclusion rests on the factor 0.9 for
Embankment 2. In this model the lower b and higher c make Embankment 2 worse
(RMS 0.105 m against 0.052 m) and leave Embankment 1 too low at day 1171
(1.40 m against 1.53 m). This does not show that the factor 0.9 is wrong: a
1D model that fits uncorrected settlement of a fill with lateral spreading
may do so for the wrong reason.

**Creep rate at the end of the record.** From day 822 to day 1171 gauge T2-8
settles 0.027 m and the blind run 0.021 m; gauge T1-8 settles 0.026 m, the
blind run 0.06 m (still consolidating) and the calibrated run 0.03 m. The
record is too short to test c separately from the consolidation.

**Consolidation without drains.** The blind run of Embankment 1 is too slow
by a factor of about 3 to 5 in time. The permeability measured in the
laboratory with its strain dependence cannot produce the observed rate; with
a constant permeability the RMS drops from 0.31 m to 0.13 m. The paper finds
the same and suggests gas in the peat as one possible cause of unexpected
behaviour. Flow along a more permeable peat structure than the small samples
show is another candidate. Neither is established. With drains, the drainage
path is 0.5 m instead of 1.85 m, the layer consolidates within a stage
interval even with the laboratory permeability, and the result is not
sensitive to it.

**Strain measure in `ck`.** At strains of 35 to 40 % it matters whether the
permeability law uses linear or natural strain. Using Ck/(1+e0) = 0.25
unconverted changes the settlement at day 183 from 0.93 m to 0.82 m. The
conversion used here matches the two laws at one strain only. For the
published fit of Embankment 1 (Ck/(1+e0) = 0.11, where the exponent reaches
about 3) this is a poor approximation, and it is the likely reason why that
set does not reproduce the measurements in this model (RMS 0.20 m) although
the author obtained a fit with it in D-Settlement. This could not be checked,
because the paper shows the D-Settlement postdiction only for the
NEN-Bjerrum model.

**Comparison with the published a,b,c prediction.** Figure 4 of Hoefsloot
(2015b) shows the D-Settlement prediction for Embankment 1 with the
a,b,c-isotache model and strain dependent permeability. It is a raster
figure with overlapping curves. Read by eye, with a precision of about
0.05 m, it gives 1.3 m at day 180 and 1.5 m between day 350 and day 1000.
The blind run here gives 0.93 m and 1.52 m. The values after day 350 agree;
the consolidation in the published prediction is faster. The run with
constant permeability (1.46 m at day 183) is closer to it. The inputs of
that prediction (planned stages, clay permeability, the day and place of the
removal) are not given in the paper, so the cause could not be found.

**Submergence.** About 1.1 m of fill and the clay crust end below the water
table. Without submergence the computed settlement at day 1171 is 0.13 m
larger and at day 10000 0.17 m larger.

**Unloading.** After the removal at gauge 7 the reading of T1-7 rises by
0.03 m in 750 days. The blind run still consolidates there and rises by
0.14 m; the calibrated run rises by 0.02 m.

**Not represented.** Lateral displacement and three-dimensional load
spreading; gas; the change of permeability with void ratio as a function of
linear strain; decomposition of peat above the water table; the settlement
difference between two gauges under the same fill.

## References

- Deltares (2009). *MSettle Version 8.2. Embankment Design and Soil
  Settlement Prediction. User Manual.* M.A.T. Visschedijk and V. Trompille
  (eds.). Deltares, Delft.
- Den Haan, E.J. (1996). A compression model for non-brittle soft clays and
  peat. *Géotechnique* 46(1), 1-16. (Cited as the origin of the a,b,c model;
  not opened for this page.)
- Hoefsloot, F.J.M. (2015a). Long Term Monitoring Test Embankments
  Bloemendalerpolder - Geo-Impuls Program. In: T. Schweckendiek et al.
  (eds.), *Geotechnical Safety and Risk V*, IOS Press, 621-627.
  doi:10.3233/978-1-61499-580-7-621.
- Hoefsloot, F.J.M. (2015b). Evaluation Settlement Models Test Embankments
  Bloemendalerpolder - Geo-Impuls Program. In: T. Schweckendiek et al.
  (eds.), *Geotechnical Safety and Risk V*, IOS Press, 628-633.
  doi:10.3233/978-1-61499-580-7-628.
- Papadaki, E. (2013). *Modelling of Peat Compressed under Sand Bodies:
  Experimental and Numerical Approach.* MSc thesis, Delft University of
  Technology.
