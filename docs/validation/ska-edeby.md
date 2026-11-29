# Skå-Edeby test field: sand drains at three spacings

This page compares the model with the settlement of four test fills on soft
clay, three with vertical sand drains at different spacings and one without
drains. The purpose is to test the drain formulation
([Consolidation](../theory/consolidation.md)): one set of soil parameters is
used for all areas, and only the drain spacing, the presence of drains and
the width of the load differ between the runs.

The blind run overpredicts the settlement of the drained areas by 28 to 62 %
at 1000 days. A calibration on the area without drains removes most of the
error in magnitude, and then shows that the drains in the model work faster
than the sand drains in the field unless a smear zone is added. The numbers
are in the [results](#results).

## The case

The Swedish Geotechnical Institute (SGI) built the Skå-Edeby test field in
1957, on an island about 25 km west of Stockholm, to study the consolidation
of soft clay with and without vertical sand drains (Mesri and Huvaj-Sarihan
2009; Gündüz 2008). The original report is Hansbo (1960). The field was
still observed in 2002.

The ground is about 12 m of soft clay over rock or till: a thin dry crust,
grey-green slightly organic clay to about 3 m, and grey and grey-brown varved
clay below, with occasional sand and silt seams near the base. The natural
water content falls from about 100 % near the top to about 60 % at the base.

The test fills are circular and made of gravel, 1.5 m high:

| Area | Diameter | Drains | Spacing |
|---|---|---|---|
| I | 70 m | sand drains, three sectors | 0.9 m, 1.5 m, 2.2 m |
| II | 35 m | sand drains | 1.5 m |
| III | 35 m | sand drains, 0.7 m extra fill removed later | 1.5 m |
| IV | 35 m (30 m in one source) | none | |

The sand drains have a diameter of 0.18 m, were installed by displacement in
a triangular pattern and reach the base of the clay. Area III has an
unloading stage and is not used here.

SGI measured settlement and pore pressure. This page uses the surface
settlement of areas I (three sectors), II and IV over the first 9000 days
(about 25 years).

## Sources

Opened in this session:

- **Mesri and Huvaj-Sarihan (2009)**, open copy in the
  [ISSMGE online library](https://www.issmge.org/uploads/publications/1/21/STAL9781607500315-0131.pdf).
  Fig. 1 shows the observed settlement of areas I, II and IV against time,
  with the load history above it. It is reproduced there from Mesri, Lo and
  Feng (1994). The text gives the fill diameters, the drain diameter and
  pattern, the clay thickness, and the coefficients of consolidation and
  end-of-primary settlements that the authors interpret from the
  observations (their Table 1).
- **Gündüz (2008)**, a master's dissertation at Lund University,
  [open in the Lund repository](https://lup.lub.lu.se/student-papers/record/3566927).
  Section 3.2 describes the test field after Larsson (2007) and reproduces a
  soil profile with water content, undrained shear strength, in-situ
  effective stress and preconsolidation pressure (its Fig. 3.5). Section
  5.3.2 gives the compression index, void ratio, unit weight and
  permeability that Gündüz used in a finite element analysis. These are his
  estimates, not laboratory values from SGI.

Not accessible in this session:

- Hansbo (1960), Holtz and Broms (1972), Larsson (1986) and Larsson and
  Mattsson (2003). The download addresses of the SGI report series returned
  "not found", and the DiVA portal and the web archive could not be reached.
- Hansbo (2005) and Mesri, Lo and Feng (1994): no open copy found.

!!! note "Consequence"
    No measured value on this page comes from an SGI table. The settlements
    are read from a small published figure, and the soil parameters come from
    a secondary source. The primary reports contain oedometer and
    permeability data that would allow a better blind run.

### How the observations were read

Fig. 1 of Mesri and Huvaj-Sarihan (2009) is an image of 655 by 455 pixels
with a log time axis from 10 to 10 000 days and a settlement axis from 0 to
160 cm. The axis ticks were located in the image, the image was enlarged
eight times with a calibrated grid drawn over it, and the markers were read
by eye. The precision is about ±1.5 cm in settlement and ±5 % in time for a
separate marker, and about ±3 cm where markers of several series overlap
(areas I at 1.5 m and 2.2 m and area II after about 2500 days). Only a
selection of markers was read: 18 to 29 per series, 121 in total. The file is
`validation/ska-edeby/observed.csv`.

Two text values in Gündüz (2008, section 3.2.3, after Larsson 2007) serve as
a check for area IV: a total settlement of 0.95 m in 1982 and 1.10 m in
2002. The reading from the figure gives 0.92 m at 8700 days (1981).

## Model set-up

The case file is `validation/ska-edeby/case.toml`. It describes area I with
drains at 0.9 m. The script `validation/ska-edeby/plot.py` derives the other
areas from it.

### Load

The fills are circular, the model has strip loads. Under the centre of a
uniform circular load of radius \(R\) on an elastic half-space the vertical
stress increase at depth \(z\) is

\[
\frac{\Delta\sigma_z}{q} = 1 - \left[1 + (R/z)^2\right]^{-3/2}
\]

and under the centre of a strip of half-width \(B\) it is
\(\frac{2}{\pi}(\alpha + \sin\alpha\cos\alpha)\) with \(\alpha = \arctan(B/z)\)
([Loads](../theory/loads.md)). Each fill is replaced by the strip whose
centre-line stress increase is closest to that of the circle over the 12 m of
clay (least squares on 24 depths). The model is run on the vertical at the
centre of that strip.

| Area | Radius | Strip half-width | \(\Delta\sigma_z/q\) at 12 m: circle | equivalent strip | strip as wide as the fill |
|---|---|---|---|---|---|
| I | 35 m | 25.83 m | 0.966 | 0.966 | 0.985 |
| II, IV | 17.5 m | 12.35 m | 0.819 | 0.827 | 0.914 |

Consequences:

- The stress on the centre line is that of the circular fill to within 0.01
  of \(q\). A strip as wide as the fill would give up to 0.1 of \(q\) too
  much at the base of the clay under areas II and IV.
- The three sectors of area I are not at the centre of the fill. The
  positions of the settlement gauges are not in the sources that were
  opened. Near the edge of the fill the stress increase is lower than on the
  centre line, so the computed settlement of the sectors is an upper bound
  in this respect.
- With 30 m instead of 35 m for area IV (Mesri and Huvaj-Sarihan 2009) the
  stress increase at 12 m would be 0.756 instead of 0.819 of \(q\).

The load history is read from the diagram above Fig. 1 of Mesri and
Huvaj-Sarihan (2009), which shows a final load of 27 kPa (±1 kPa), reached
in three stages. The diagram contains several slightly different histories
without saying which belongs to which area. One history in the middle of the
band is used for all areas: 7 kPa at day 0, 14 kPa reached by a ramp from
day 25 to day 40, 27 kPa reached by a ramp from day 45 to day 65. The times
of the ramps are uncertain by about ±10 days. 27 kPa agrees with 1.5 m of
gravel at 18 kN/m3.

### Inputs of the blind run

Linear strain is chosen, because \(C_c/(1+e_0)\) is a linear-strain
parameter and the final strain is about 10 %. The conversions are

\[
b = \frac{C_c}{(1+e_0)\ln 10}, \qquad a = \frac{b}{10}, \qquad c = 0.04\,b .
\]

| Input | Value | Origin |
|---|---|---|
| Clay thickness | 12 m | Mesri and Huvaj-Sarihan (2009), text |
| Bottom boundary | drained | derived: the same paper uses a drainage distance of 6 m for area IV |
| Layers | 0–3 m organic clay, 3–6 m varved clay, 6–12 m varved clay | Gündüz (2008), Fig. 3.5 (description column) and the three clay layers of section 5.3.2; the assignment of his three parameter sets to these depths is assumed |
| Phreatic level | 1.0 m below surface | derived from the in-situ effective stress of about 14 kPa at 1 m depth in Gündüz (2008), Fig. 3.5; the text gives 0 to 1 m |
| Unit weight | 14.0, 15.5, 16.5 kN/m3 | derived: chosen so that the in-situ effective stress follows Fig. 3.5 of Gündüz (2008), read as 23 kPa at 3 m and 78 kPa at 12 m (±2 kPa); the model gives 22.4 and 79.6 kPa. The text gives 13 to 18 kN/m3 |
| \(C_c\), \(e_0\) | 1.5, 2.8; 1.3, 2.3; 1.1, 1.5 | Gündüz (2008), section 5.3.2, table "Area 1, 2, 5"; his estimates |
| b | 0.171, 0.171, 0.191 | derived from \(C_c\) and \(e_0\) |
| a | b / 10 | assumed; the sources give no recompression index. Gündüz assumes the same ratio for his model |
| c | 0.04 b | assumed; a commonly quoted ratio \(C_\alpha/C_c\) for inorganic soft clay, not taken from a source opened in this session |
| kv | 8.1e-5, 7.0e-5, 5.4e-5 m/day | derived: Gündüz (2008), section 5.3.2, gives 8.64e-5 m/day at the top and 4.32e-5 m/day at the bottom; interpolated linearly to the middle of each layer |
| kh | equal to kv | Mesri and Huvaj-Sarihan (2009) use \(k_h/k_v = 1\) |
| Permeability change with strain (`ck`) | none | assumed; no data |
| POP | 30 kPa (0–1 m), 8 kPa (1–2 m), 2.5 kPa (2–3 m), 1.5 kPa (below 3 m) | derived: difference between the preconsolidation pressure and the in-situ effective stress in Gündüz (2008), Fig. 3.5, read at ±2 kPa. Below 3 m the two lines are about 1 to 2 kPa apart, which is less than the reading precision |
| Drain diameter `dw` | 0.18 m | Mesri and Huvaj-Sarihan (2009), text |
| Pattern, spacing | triangular; 0.9, 1.5, 2.2 m | same |
| Drain length | 12 m | same ("fully penetrating") |
| Smear | `ds` = 0.36 m, `kh_ks` = 1 | Mesri and Huvaj-Sarihan (2009) use \(r_s/r_w = 2\) and \(k_s = k_h\), which is no smear effect |
| Well resistance | none | Mesri and Huvaj-Sarihan (2009): the drains worked without well resistance |
| Drain installation time | day 0 | assumed |
| Load | 27 kPa in three stages | see above |
| Cell size, time grid | 0.1 m, defaults | numerical settings |

With these inputs the coefficient of consolidation at mid-depth is about
\(k_v \sigma'/(\gamma_w b)\) = 6.2e-5 × 53 / (9.81 × 0.171) = 2.0e-3 m2/day
or 0.7 m2/year. Mesri and Huvaj-Sarihan (2009, Table 1) interpret 0.93 to
1.04 m2/year from area IV and 1.14 to 1.35 m2/year from the sectors of
area I.

### What the quasi-2D model leaves out here

- The fills are axisymmetric. The equivalent strip reproduces the stress on
  the centre line only.
- No lateral displacement. Settlement from shear deformation under the edge
  of a 1.5 m fill on clay with an undrained shear strength of about 10 kPa
  is not computed. Gündüz (2008) quotes an initial settlement of about
  0.06 m during construction of area IV.
- No horizontal flow between verticals. For a fill of 35 m on 12 m of clay
  with \(k_h = k_v\) this is a small effect.
- The drain is a sink per cell after Hansbo (equal strain, with the full
  expression of Hansbo (1981) for \(\mu\), see
  [Vertical drains](../theory/consolidation.md#vertical-drains)). The radial
  distribution of pore pressure between drains is not resolved.

## Results

All numbers below are printed by `python3 validation/ska-edeby/plot.py`.
"Observed" is interpolated between the readings (linear in log time).
Differences are model minus observed.

### Blind run

![Blind run against observed settlement, five panels](../assets/figures/ska-edeby_blind.png)

Settlement in m:

| Series | Time [day] | Observed | Model | Difference | Difference [%] |
|---|---|---|---|---|---|
| I, 0.9 m | 100 | 0.43 | 0.82 | +0.39 | +92 |
| | 500 | 1.03 | 1.43 | +0.40 | +39 |
| | 1000 | 1.19 | 1.52 | +0.33 | +28 |
| | 9000 | 1.35 | 1.75 | +0.40 | +29 |
| I, 1.5 m | 100 | 0.15 | 0.35 | +0.20 | +136 |
| | 500 | 0.62 | 1.17 | +0.55 | +89 |
| | 1000 | 0.87 | 1.41 | +0.54 | +62 |
| | 9000 | 1.15 | 1.74 | +0.59 | +51 |
| I, 2.2 m | 100 | 0.12 | 0.19 | +0.06 | +51 |
| | 500 | 0.44 | 0.77 | +0.33 | +75 |
| | 1000 | 0.71 | 1.14 | +0.44 | +62 |
| | 5000 | 1.12 | 1.63 | +0.51 | +46 |
| II, 1.5 m | 100 | 0.24 | 0.34 | +0.10 | +44 |
| | 500 | 0.72 | 1.14 | +0.41 | +57 |
| | 2000 | 1.08 | 1.52 | +0.44 | +41 |
| IV, no drains | 100 | 0.06 | 0.06 | +0.00 | +6 |
| | 500 | 0.18 | 0.19 | +0.01 | +6 |
| | 1000 | 0.28 | 0.30 | +0.02 | +8 |
| | 2000 | 0.45 | 0.47 | +0.02 | +5 |
| | 5000 | 0.71 | 0.83 | +0.12 | +17 |

Root mean square difference over all readings of a series: 0.37 m (I,
0.9 m), 0.52 m (I, 1.5 m), 0.39 m (I, 2.2 m), 0.39 m (II), 0.10 m (IV).

The blind run settles too much and, in the drained areas, too fast. Area IV
agrees within 0.02 m up to 2000 days, but this is not evidence for the
parameters: the model then overtakes the observations. For area IV it gives
1.15 m in 1982 and 1.47 m in 2002, against 0.95 m and 1.10 m quoted by
Gündüz (2008).

The same parameters without any load give a settlement of 0.08 m after 1000
days and 0.32 m after 9000 days. This is creep from the initial state
(creep starts at t = 0 in this model, see
[Constitutive model](../theory/constitutive.md)). With POP = 1.5 kPa below
3 m the overconsolidation ratio is 1.02 to 1.07, and with a reference time
of 1 day the model then creeps at a rate that a deposit of this age does
not have.

### Calibrated run

The calibration has two steps, so that the drained areas stay a test of the
drain formulation.

**Step A, area IV only (no drains).** Two numbers were fitted to the 29
readings of area IV by a grid search in `plot.py`: a multiplier on \(k_v\)
and \(k_h\) of all soils, and a shift added to POP of all soils.

| Parameter | Blind | Calibrated |
|---|---|---|
| \(k_v = k_h\) | 8.1e-5, 7.0e-5, 5.4e-5 m/day | × 1.76: 1.43e-4, 1.23e-4, 9.5e-5 m/day |
| POP | 30, 8, 2.5, 1.5, 1.5 kPa | + 14.4 kPa: 44.4, 22.4, 16.9, 15.9, 15.9 kPa |
| a, b, c | | unchanged |

The root mean square difference for area IV falls from 0.096 m to 0.011 m.
The model gives 0.92 m in 1982 and 1.07 m in 2002 (quoted: 0.95 m and
1.10 m; the second value was not used in the fit). Without load these
parameters give 0.04 m after 1000 days and 0.14 m after 9000 days.

**Step A applied to the drained areas, without smear** (`kh_ks` = 1 as in
the blind run). This is a prediction of the drained areas from the undrained
area:

| Series | Time [day] | Observed | Model | Difference | Difference [%] |
|---|---|---|---|---|---|
| I, 0.9 m | 100 | 0.43 | 0.55 | +0.12 | +28 |
| | 500 | 1.03 | 0.89 | −0.14 | −14 |
| | 1000 | 1.19 | 0.96 | −0.23 | −19 |
| | 9000 | 1.35 | 1.16 | −0.19 | −14 |
| I, 1.5 m | 100 | 0.15 | 0.31 | +0.16 | +106 |
| | 500 | 0.62 | 0.80 | +0.19 | +30 |
| | 1000 | 0.87 | 0.92 | +0.05 | +5 |
| | 9000 | 1.15 | 1.15 | +0.01 | +1 |
| I, 2.2 m | 100 | 0.12 | 0.19 | +0.06 | +49 |
| | 500 | 0.44 | 0.64 | +0.20 | +45 |
| | 1000 | 0.71 | 0.83 | +0.12 | +18 |
| | 5000 | 1.12 | 1.08 | −0.04 | −3 |
| II, 1.5 m | 100 | 0.24 | 0.29 | +0.05 | +23 |
| | 500 | 0.72 | 0.77 | +0.05 | +6 |
| | 2000 | 1.08 | 0.97 | −0.11 | −10 |

Root mean square difference: 0.19 m (I, 0.9 m), 0.11 m (I, 1.5 m), 0.12 m
(I, 2.2 m), 0.08 m (II).

The settlement after 2000 days is now within 3 % for the sectors at 1.5 m
and 2.2 m. During consolidation the model is ahead of the observations at
these two spacings, by 0.19 m and 0.20 m at 500 days.

**Step B, smear.** One more number was fitted to the three sectors of area I
together: the ratio `kh_ks`, with the smear zone diameter kept at
`ds` = 2 `dw` = 0.36 m. The result is `kh_ks` = 3.2. In the Hansbo factor
this raises \(\mu\) from 0.98, 1.45 and 1.82 (spacing 0.9, 1.5 and 2.2 m) to
2.33, 2.92 and 3.32.

![Calibrated run against observed settlement, five panels](../assets/figures/ska-edeby_calibrated.png)

| Series | Time [day] | Observed | Model | Difference | Difference [%] |
|---|---|---|---|---|---|
| I, 0.9 m | 100 | 0.43 | 0.40 | −0.03 | −7 |
| | 500 | 1.03 | 0.85 | −0.18 | −17 |
| | 1000 | 1.19 | 0.94 | −0.25 | −21 |
| | 9000 | 1.35 | 1.16 | −0.20 | −14 |
| I, 1.5 m | 100 | 0.15 | 0.21 | +0.07 | +44 |
| | 500 | 0.62 | 0.70 | +0.08 | +13 |
| | 1000 | 0.87 | 0.87 | −0.01 | −1 |
| | 9000 | 1.15 | 1.15 | +0.00 | +0 |
| I, 2.2 m | 100 | 0.12 | 0.14 | +0.02 | +13 |
| | 500 | 0.44 | 0.51 | +0.07 | +16 |
| | 1000 | 0.71 | 0.73 | +0.02 | +3 |
| | 5000 | 1.12 | 1.06 | −0.06 | −5 |
| II, 1.5 m | 100 | 0.24 | 0.20 | −0.03 | −14 |
| | 500 | 0.72 | 0.67 | −0.06 | −8 |
| | 2000 | 1.08 | 0.95 | −0.13 | −12 |
| IV, no drains | 1000 | 0.28 | 0.28 | +0.00 | +1 |
| | 5000 | 0.71 | 0.72 | +0.01 | +2 |

Root mean square difference: 0.20 m (I, 0.9 m), 0.05 m (I, 1.5 m), 0.05 m
(I, 2.2 m), 0.10 m (II), 0.01 m (IV). Area II was not used in either step.

## Discussion

**Magnitude in the blind run.** The blind parameters give 1.7 m where 1.15
to 1.35 m was observed after 25 years. Three inputs can explain this, and
the sources that were opened cannot separate them:

- POP below 3 m. The value of 1.5 kPa is read from a figure with a precision
  of ±2 kPa. The calibration asks for about 16 kPa, an overconsolidation
  ratio of about 1.4 at 6 m depth instead of 1.04. That is not what the
  published profile shows. In an isotache model the preconsolidation
  pressure belongs to the reference time of 1 day. The type of test behind
  the published profile is not known here, so the two need not be the same
  quantity. The shift also absorbs this difference and any error in b.
- b. The compression indices are the estimates of a secondary source. The
  fit of two numbers on one curve is not unique: a, b and c multiplied by
  0.7, with POP and permeability as in the blind run, give a root mean
  square difference of 0.025 m for area IV (1.11 m in 2002) and 0.08 to
  0.16 m for the drained areas without smear.
- c. The ratio c/b = 0.04 is assumed. Between 1460 and 9040 days the sector
  at 0.9 m settled 0.13 m; the calibrated model gives 0.17 m over the same
  interval (0.98 m to 1.16 m), so c is of the right order and somewhat
  high.

The calibrated POP is therefore a fitting number, not an estimate of the
preconsolidation pressure at Skå-Edeby.

**Permeability.** The multiplier of 1.76 gives \(k_v\) between 9.5e-5 and
1.4e-4 m/day. This is within a factor of two of the values quoted by
Gündüz (2008). The multiplier depends on the POP shift, because a higher
POP makes the clay stiffer during the first part of the loading; it is not
an independent estimate of the permeability.

**The drain formulation.** With soil parameters from the undrained area and
no smear, the model reaches the observed settlement at 2000 days and later
for the spacings 1.5 m and 2.2 m, but consolidates too fast: +0.19 m
(+30 %) and +0.20 m (+45 %) at 500 days. One smear ratio of 3.2 for all spacings brings both
sectors within 0.08 m at all tabulated times and the root mean square
difference to 0.05 m. The order of the three spacings and the ratio of their
consolidation times are reproduced with one set of parameters. A smear zone
is plausible for displacement-type sand drains. Mesri and Huvaj-Sarihan
(2009) reach agreement between spacings in another way, with \(k_s = k_h\)
and an empirical factor \(n/30\) on the rate; the two approaches cannot be
compared term by term.

**The sector at 0.9 m.** This sector settled 1.35 m in 25 years, 0.20 m more
than the sector at 1.5 m under the same fill. The model has the same soil
and the same load for both and gives the same settlement at the end
(1.16 m and 1.15 m), so it is 0.20 m short at 0.9 m. The model cannot
produce a difference of this kind. Possible causes are a different soil
profile under that sector, or disturbance of the clay by displacement
drains at a spacing of five drain diameters; the sources opened here do not
decide this. Mesri and Huvaj-Sarihan (2009, Table 1) also find the largest
end-of-primary settlement for this sector (114 cm against 100 and 108 cm).

**Area II against area I at 1.5 m.** Same spacing, same fill height. The
observed curves differ by up to 0.10 m at 500 days (0.72 m against 0.62 m).
The model differs by 0.03 m, from the load width only. A scatter of 0.1 m
between nominally equal areas is the floor for any comparison on this site.

**The first 100 days.** The differences at 100 days are large in per cent
but depend on the load history, which is uncertain by about ±10 days, and
on the origin of the time axis of the published figure.

**What this case shows.** It supports the Hansbo sink of the model for the
effect of drain spacing, given a smear ratio. It does not validate the
blind prediction of magnitude: that failed by 0.4 to 0.6 m, and the
calibration needed a POP that the published profile does not support.

## References

Gündüz, B. (2008). *Analysis of settlements of test embankments during 50
years: a comparison between field measurements and numerical analysis.*
Master's dissertation, Division of Structural Mechanics, Lund University.

Hansbo, S. (1960). *Consolidation of clay, with special reference to
influence of vertical sand drains.* Swedish Geotechnical Institute,
Proceedings No. 18, Stockholm. (Not accessible in this session.)

Hansbo, S. (1981). Consolidation of fine-grained soils by prefabricated
drains. *Proceedings of the 10th International Conference on Soil Mechanics
and Foundation Engineering*, Stockholm, Vol. 3, 677-682.

Hansbo, S. (2005). Experience of consolidation process from test areas with
and without vertical drains. In: Indraratna, B. and Chu, J. (eds), *Ground
Improvement: Case Histories*, Elsevier. (Not accessible in this session.)

Holtz, R.D. and Broms, B. (1972). Long-term loading tests at Skå-Edeby,
Sweden. *Proceedings of the ASCE Specialty Conference on Performance of
Earth and Earth-Supported Structures*, Purdue University. (Not accessible in
this session.)

Larsson, R. (1986). *Consolidation of soft soils.* Swedish Geotechnical
Institute, Report No. 29, Linköping. (Not accessible in this session.)

Larsson, R. (2007). Cited by Gündüz (2008) as the source of the site
description and the soil profile; not seen, full reference not verified.

Larsson, R. and Mattsson, H. (2003). *Settlements and shear strength
increase below embankments.* Swedish Geotechnical Institute, Report No. 63,
Linköping. (Not accessible in this session.)

Mesri, G. and Huvaj-Sarihan, N. (2009). The Asaoka method revisited.
*Proceedings of the 17th International Conference on Soil Mechanics and
Geotechnical Engineering*, Alexandria, 131–134. IOS Press.

Mesri, G., Lo, D.O.K. and Feng, T.W. (1994). Settlement of embankments on
soft clays. *Settlement '94*, ASCE Geotechnical Special Publication 40,
Vol. 1, 8–56. (Source of the figure reproduced by Mesri and Huvaj-Sarihan
2009; not seen.)
