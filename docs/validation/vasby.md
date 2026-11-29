# Väsby test fill (Lilla Mellösa), 57 years without drains

This page compares the model with the settlement and pore pressure record of
the undrained test fill at Lilla Mellösa near Upplands Väsby, Sweden. The
fill was built in 1947 and followed until 2002.

The primary reports of the Swedish Geotechnical Institute (SGI) could not be
opened in this work. All numbers come from two theses that reproduce them.
Read the section [Sources](#sources) before using any number on this page.

Summary of the result:

| Run | Settlement at 21 years | at 57 years | RMS difference over 36 readings |
|---|---|---|---|
| Measured (read from a figure, ± 0.03 m) | 1.41 m | 1.96 m | |
| Blind run | 0.97 m | 1.54 m | 0.41 m |
| Calibrated run, permeability of the clay × 2.4 | 1.42 m | 2.00 m | 0.05 m |

The blind run is 0.4 m too low from year 10 onwards. One factor on the
permeability removes the difference in settlement, but then the computed
pore pressures of 1968 are 6 kPa too low. The discussion explains why.

## The case

SGI built test fills at the farm Lilla Mellösa in 1945 to 1947, when the
site was investigated for a new airport for Stockholm. One fill had vertical
drains, the others had none. This page is about the fill without drains
that was built in October and November 1947.

The following description is taken from Gustafsson & Tian (2011, section
6.1), who cite Chang (1981) and Larsson (1986), and from Le (2015, section
6.2), who cites Chang (1969) and Larsson & Mattsson (2003).

- The fill is gravel, 2.5 m high, with a density of 1.7 t/m³. The base is
  30 m × 30 m and the slopes are 1:1.5. It was placed in 25 days and not
  changed afterwards.
- 0.3 m of organic topsoil was removed first. The net load is given as
  40.6 kPa.
- The soil is a dry crust of 0.5 m on soft clay down to 14 m, on a thin sand
  layer on rock. The clay is organic in the upper part. The water content
  falls from about 130 % under the crust to about 70 % at the base.
- The water table is about 0.8 m below the ground surface. The pore pressure
  outside the fill is hydrostatic.
- The fill settled below the water table. Gustafsson & Tian quote Chang
  (1981): after about 20 years the uplift had reduced the load to about
  27 kPa.

Measured, according to the same two theses:

- Settlement of the ground surface under the centre, from 1947 to 2002. The
  settlement was 0.065 m at the end of construction, 1.40 m after 21 years,
  1.65 m in 1979 and about 2 m in 2002.
- Excess pore pressure profiles under the centre in 1968, 1979 and 2002. The
  largest values were about 30, 20 to 22 and 10 to 12 kPa.
- Settlement at depth from markers and from the change of water content
  (1967, 1979, 2002). These are not used here, see
  [Not compared](#not-compared).

## Sources

Opened in this work:

1. Gustafsson & Tian (2011), Master's thesis, Chalmers.
   <https://publications.lib.chalmers.se/records/fulltext/143846.pdf>.
   Chapter 6 treats this fill. Used: Table 6.1 (soil parameters, taken by the
   authors from Larsson 1986), Table 6.2 (their parameters for the Soft Soil
   Creep model), Figure 6.5 (settlement against time, reproduced from
   Claesson 2003), Figure 6.6 (pore pressure profiles, reproduced from
   Claesson 2003), and the text of sections 6.1 and 6.2.
2. Le (2015), PhD thesis, University of Technology Sydney.
   <https://opus.lib.uts.edu.au/bitstream/10453/34461/2/02whole.pdf>.
   Section 6.2 treats this fill. Used for the description of the site and
   the instruments, and as a check on the load, the geometry and the water
   table.
3. Gündüz (2008), Master's dissertation, Lund University.
   <https://lup.lub.lu.se/student-papers/search/publication/3566927>.
   Used only as a check on the site description. Its soil parameters are
   estimates from general correlations and are not used.

Not opened:

- Chang (1981), SGI Report 13; Larsson (1986), SGI Report 29; Larsson &
  Mattsson (2003), SGI Report 63; Larsson (2007), SGI Report 70. The old
  addresses on `sgi.se` returned "page not found". The report series now
  seems to be on the DiVA portal (`diva-portal.org`), which could not be
  reached from the machine this work was done on.
- Claesson (2003), PhD thesis, Chalmers, from which the two figures
  originate.

!!! note "What this means"
    Every measured value on this page is second hand. The soil parameters are
    those of Larsson (1986) as tabulated by Gustafsson & Tian. The measured
    points are read from scanned figures in their thesis. Nothing was
    checked against the SGI reports.

## Measurements used

`validation/vasby/observed.csv` holds the settlement record. The first row
(0.065 m at 25 days) is stated in the text of Gustafsson & Tian. The other
35 rows were read from their Figure 6.5 by tracing the curve in the image
that is embedded in the PDF. The scale is 135 pixels per metre and 6.7
pixels per year. The reading precision is about ± 0.03 m. The time is
uncertain by about ± 0.3 year, which matters before year 10, where the curve
is steep.

The figure counts time from the start of filling. Its last point is drawn at
57 years, although the last survey was in 2002, 55 years after construction.
The figure times are kept. The times after year 50 may be up to 2 years too
late.

`validation/vasby/observed_pore_pressure.csv` holds the three pore pressure
profiles, read by eye from Figure 6.6, with a precision of about ± 1 kPa and
± 0.2 m. For 2002 the figure shows three readings per depth; the file gives
their mean, lowest and highest. The figure does not say whether depth is
measured from the original or from the settled surface. Here it is taken as
initial depth below the original surface.

## Model set-up

The case file is `validation/vasby/case.toml`. Depth is measured from the
original ground surface. Time zero is the start of filling.

### Conversion of the soil parameters

Table 6.1 of Gustafsson & Tian gives, per layer, the Swedish oedometer
parameters evaluated by Larsson (1986): the modulus \(M_0\) below the
preconsolidation pressure \(\sigma'_c\), the modulus \(M_L\) above it, the
coefficient of secondary compression \(\alpha_s\), the permeability \(k\)
and a permeability change index. These parameters are defined in linear
(engineering) strain, so the calculation uses linear strain and no
conversion to natural strain is made.

The model needs a, b and c (see
[Constitutive model](../theory/constitutive.md)).

**a.** Below \(\sigma'_c\) the Swedish model has a constant modulus,
\(d\varepsilon = d\sigma'/M_0\). The isotache model has
\(d\varepsilon = a\,d\sigma'/\sigma'\). Equal stiffness at the initial
stress gives

\[
a = \frac{\sigma'_{v0}}{M_0}
\]

with \(\sigma'_{v0}\) at mid-layer, computed from the unit weights in the
table below and a water table at 0.8 m.

**b.** Above \(\sigma'_c\) the Swedish model has a constant modulus \(M_L\)
up to a stress \(\sigma'_L\) and a modulus that grows with stress beyond it.
\(\sigma'_L\) and the growth rate are not in the opened sources. Gustafsson
& Tian converted Larsson's values to the modified compression index
\(\lambda^*\) of the Soft Soil Creep model (their Table 6.2).
\(\lambda^*\) is the slope of strain against the natural logarithm of
stress in virgin compression, which is the definition of b:

\[
b = \lambda^*
\]

**c.** \(\alpha_s\) is the strain per tenfold increase of time:

\[
c = \frac{\alpha_s}{\ln 10}
\]

This equals \(\mu^*\) in Table 6.2 of Gustafsson & Tian. The table gives the
largest value of \(\alpha_s\) of each layer (the figure of Larsson that they
reproduce labels it \(\alpha_{s,max}\)).

**Permeability.** \(k_v = k \cdot 86400\) m/day. The model reduces
permeability with strain as \(k = k_0 \cdot 10^{-\varepsilon/c_k}\).
Table 6.1 has a column "ck" with the value 3 for all layers. The figure of
Larsson (1986) that Gustafsson & Tian reproduce as Figure 6.4 shows a
parameter \(\beta_k\) of about 3 over the whole depth. In Larsson's work
\(\beta_k\) is the decrease of \(\log_{10} k\) per unit strain. The value 3
is read here as \(\beta_k\), so

\[
c_k = \frac{1}{\beta_k} = 0.333
\]

This reading is an interpretation. The other possible reading is tested in
the [variants](#variants-of-the-blind-run).

**Preconsolidation.** Table 6.2 of Gustafsson & Tian gives a
pre-overburden pressure for the layers down to 7 m and an overconsolidation
ratio of 1.2 below. These are used as given. With the unit weights below
they reproduce the ranges of \(\sigma'_c\) in Table 6.1 to within 4 kPa,
except at 7 m (44 to 48 kPa computed, 40 kPa in the table).

### Soil layers

| Depth [m] | \(\gamma\) [kN/m³] | \(M_0\) [kPa] | \(\sigma'_{v0}\) mid [kPa] | a | b | \(\alpha_s\) | c | \(k\) [m/s] | \(k_v\) [m/day] | POP [kPa] or OCR |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.8 to 2 | 14 | 6000 | 14.5 | 0.0024 | 0.18 | 0.035 | 0.0152 | 7e-10 | 6.048e-5 | POP 16 |
| 2 to 3 | 14 | 5000 | 19.1 | 0.0038 | 0.23 | 0.038 | 0.0165 | 7e-10 | 6.048e-5 | POP 2 |
| 3 to 5 | 14 | 5000 | 25.4 | 0.0051 | 0.25 | 0.035 | 0.0152 | 7e-10 | 6.048e-5 | POP 3 |
| 5 to 7 | 15 | 6000 | 34.8 | 0.0058 | 0.25 | 0.030 | 0.0130 | 7e-10 | 6.048e-5 | POP 4 |
| 7 to 9 | 15 | 7000 | 45.2 | 0.0065 | 0.27 | 0.025 | 0.0109 | 7e-10 | 6.048e-5 | OCR 1.2 |
| 9 to 11 | 16 | 8400 | 56.6 | 0.0067 | 0.27 | 0.020 | 0.0087 | 1e-9 | 8.64e-5 | OCR 1.2 |
| 11 to 13 | 17 | 9500 | 69.9 | 0.0074 | 0.29 | 0.020 | 0.0087 | 1e-9 | 8.64e-5 | OCR 1.2 |
| 13 to 14 | 18 | 10800 | 81.2 | 0.0075 | 0.29 | 0.010 | 0.0043 | 1e-9 | 8.64e-5 | OCR 1.2 |

\(\gamma\), \(M_0\), \(\alpha_s\) and \(k\) are from Table 6.1 of Gustafsson &
Tian (2011); b and the preconsolidation are from their Table 6.2; a, c and
\(k_v\) are derived as written above. \(c_k\) = 0.333 in all clay layers.

### All inputs and their origin

| Input | Value | Origin |
|---|---|---|
| Strain measure | linear | chosen, because the Swedish parameters are defined in linear strain |
| Surface | level, at the original ground surface | assumed; the removed 0.3 m of topsoil is not modelled, the net load is used instead |
| Water table | 0.8 m below the surface | Gustafsson & Tian (2011) section 6.1.1; Le (2015) section 6.2.2 |
| Clay layers, 0.8 to 14 m | table above | Gustafsson & Tian (2011) Tables 6.1 and 6.2, converted as above |
| \(c_k\) of the clay | 0.333 | derived from "ck = 3" in Table 6.1, read as \(\beta_k\) (interpretation) |
| \(k_h\) | equal to \(k_v\) | not used: there are no drains |
| Crust, 0 to 0.8 m: thickness | 0.8 m | assumed: the tabulated clay starts at 0.8 m. The sources give a crust of 0.5 m |
| Crust: \(\gamma\) | 15 kN/m³, above and below water | assumed. Gündüz (2008) assumes 15 unsaturated. With 15 the computed \(\sigma'_c\) match Table 6.1; with the 20 kN/m³ that Gustafsson & Tian report for their crust they do not |
| Crust: a, b, c, POP | 0.004, 0.18, 0, 1000 kPa | assumed: stiff and without creep. Gustafsson & Tian model the crust as linear elastic with E = 11 MPa; a = 0.004 is about 46 kPa / 11 MPa |
| Crust: \(k_v\) | 6.048e-3 m/day | assumed, 100 times the clay below, so that the top of the clay drains freely |
| Bottom boundary | drained | sand layer on rock under the clay (both theses); Gustafsson & Tian also use an open bottom |
| Load: shape | strip, base 30 m, crest 22.5 m | base and slopes from both theses; crest = 30 − 2 × 1.5 × 2.5 m. The fill is square; the model takes it as an infinitely long strip |
| Load: intensity | 40.6 kPa | net load, both theses |
| Load: timing | linear from day 0 to day 25 | construction time of 25 days, both theses |
| Fill: \(\gamma\) unsaturated | 16.68 kN/m³ | 1.7 t/m³ × 9.81 |
| Fill: \(\gamma\) saturated | 20 kN/m³ | assumed |
| Submergence | on | the fill settles below the water table (Chang 1981, quoted by Gustafsson & Tian) |
| Cell size, time grid | 0.1 m, defaults | chosen |
| Reference time \(\tau_0\) | 1 day | fixed in the model. The same reference time is the default of the Soft Soil Creep model for which Table 6.2 was made |

### What the quasi-2D model means here

- The stress under the centre is that of a strip. A square of the same width
  spreads its load faster with depth. For a uniform load with a half width
  of 13.1 m, elastic theory gives under the centre:

    | Depth [m] | 2 | 5 | 7 | 10 | 14 |
    |---|---|---|---|---|---|
    | Strip, share of the surface load | 1.00 | 0.98 | 0.95 | 0.89 | 0.80 |
    | Square, share of the surface load | 1.00 | 0.96 | 0.92 | 0.82 | 0.67 |

    The model therefore loads the lower half of the clay by 4 to 19 % too
    much. This acts towards more settlement.

- Water flows only vertically. The clay is 14 m thick under a fill of 30 m,
  so the drainage path sideways is about as long as the path up or down for
  the middle of the clay, and horizontal flow is not negligible in reality.
  This acts towards slower consolidation in the model.
- There is no lateral displacement. The settlement during construction
  (0.065 m measured) is partly undrained shear deformation, which the model
  does not have.
- With submergence on, the model reduces the load by
  \(\gamma_{unsat} - \gamma_{sat} + \gamma_w\) per metre of crust or fill
  that moves below the water table: 9.81 kPa per metre for the crust and
  6.49 kPa per metre for the fill. Fill height is taken as
  \(q/\gamma_{unsat}\) = 2.43 m. See [Loads](../theory/loads.md).

## Results

All numbers in this section are printed by

```
python3 validation/vasby/plot.py
```

### Blind run

![Settlement at the centre of the Väsby test fill against time, on a linear and a logarithmic time axis: measured points, blind run and calibrated run](../assets/figures/vasby_settlement.png)

| Time [year] | Measured [m] | Blind [m] | Difference [m] | Calibrated [m] | Difference [m] |
|---|---|---|---|---|---|
| 0.07 (25 days) | 0.065 | 0.03 | −0.04 | 0.04 | −0.02 |
| 1 | 0.20 | 0.18 | −0.02 | 0.29 | +0.09 |
| 2 | 0.30 | 0.27 | −0.03 | 0.43 | +0.13 |
| 5 | 0.71 | 0.45 | −0.26 | 0.71 | 0.00 |
| 10 | 1.11 | 0.66 | −0.45 | 1.01 | −0.10 |
| 16 | 1.33 | 0.85 | −0.48 | 1.26 | −0.07 |
| 21 | 1.41 | 0.97 | −0.44 | 1.42 | +0.01 |
| 32 | 1.67 | 1.20 | −0.47 | 1.68 | +0.01 |
| 40 | 1.80 | 1.33 | −0.47 | 1.81 | +0.01 |
| 50 | 1.92 | 1.46 | −0.46 | 1.93 | +0.01 |
| 57 | 1.96 | 1.54 | −0.42 | 2.00 | +0.04 |

The blind run follows the record for two years. From year 3 to year 10 the
measured settlement is faster. After year 10 the difference stays between
0.42 and 0.48 m: the computed rate over the last 25 years (0.34 m from year
32 to 57) is close to the measured rate (0.29 m). The RMS difference over
the 36 readings is 0.41 m.

For comparison, Gustafsson & Tian (2011, section 6.2.3.2) report for their
axisymmetric finite element calculation with the Soft Soil Creep model
0.057 m at the end of construction, 1.4 m after 21 years and 1.9 m after 57
years.

### Pore pressure

![Excess pore pressure against depth under the centre in 1968, 1979 and 2002: measured points, blind run and calibrated run](../assets/figures/vasby_pore_pressure.png)

Largest excess pore pressure in the profile:

| Survey | Measured [kPa] | Blind [kPa] | Calibrated [kPa] |
|---|---|---|---|
| 1968 (21 years) | 29.5 | 34.3 | 23.4 |
| 1979 (32 years) | 23.0 | 30.3 | 17.4 |
| 2002 (55 years) | 12.4 | 23.5 | 10.0 |

The model profile is taken at 55 years for the survey of 2002. Its depth
axis is the initial depth of the cells (`z0` of `SectionResult.profile`).

In 1968 the blind run is within 6 kPa of every measured point between 1.7
and 12 m. In 1979 it is 2 to 15 kPa too high, and in 2002 up to 14 kPa too
high in the upper half. The measured pore pressure fell by 17 kPa between
1968 and 2002. The blind run gives 11 kPa.

Gustafsson & Tian doubt part of the measured profiles: the uppermost points
lie at depths that the settled fill had already reached. Le (2015) writes,
citing Larsson & Mattsson (2003), that the readings of 2002 scatter.

### Variants of the blind run

Each variant changes one thing in `case.toml`.

| Variant | 21 years [m] | 32 years [m] | 57 years [m] | RMS [m] |
|---|---|---|---|---|
| Measured | 1.41 | 1.67 | 1.96 | |
| Blind run | 0.97 | 1.20 | 1.54 | 0.41 |
| Permeability constant (no \(c_k\)) | 1.34 | 1.63 | 2.01 | 0.09 |
| \(c_k = 3/(1+e_0)\), 0.71 to 1.06 | 1.15 | 1.42 | 1.80 | 0.23 |
| Submergence off | 1.09 | 1.36 | 1.80 | 0.28 |
| No load | 0.20 | 0.27 | 0.36 | |

The third row is the other reading of "ck = 3" in Table 6.1: a change of
void ratio per tenfold change of permeability, converted to strain with the
initial void ratio \(e_0\) of the same table.

The last row is the same soil column without the fill. It settles 0.36 m in
57 years and builds up an excess pore pressure of 7.6 kPa, because creep
starts at time zero from the initial state (see the discussion).

Two further checks, not in the script output: multiplying b by 2 in all clay
layers changes the settlement at 57 years by −0.06 m, and natural instead of
linear strain changes it by +0.01 m.

### Calibrated run

The permeability \(k_v\) of all eight clay layers was multiplied by one
common factor. The factor was varied from 1.0 to 4.0 in steps of 0.1. The
RMS difference with the 36 settlement readings is smallest at a factor of
2.4:

| Factor on \(k_v\) | 1.0 | 1.5 | 2.0 | 2.4 | 3.0 | 4.0 |
|---|---|---|---|---|---|---|
| RMS difference [m] | 0.41 | 0.23 | 0.10 | 0.05 | 0.11 | 0.23 |

Nothing else was changed. The permeability becomes 1.7e-9 m/s above 9 m and
2.4e-9 m/s below, against 7e-10 and 1e-9 m/s in Table 6.1.

The calibrated settlement is within 0.04 m of the record from year 21 on.
It is too fast in the first two years (+0.13 m at year 2) and 0.10 m too low
at year 10. The pore pressures are 6 kPa too low in 1968 and 1979 and 2 kPa
too low in 2002.

A fit with `isotache_settlement.fit` and one permeability factor per clay
layer (eight parameters) was tried as well. It did not converge in 50
iterations and three factors ran into the upper bound of 100. The settlement
of one point cannot separate eight layers. That result is not used.

## Discussion

**The settlement is controlled by drainage, not by compressibility.** After
57 years the blind run still has an excess pore pressure of 13 kPa on
average over the depth and 23 kPa at most. Doubling b changes the settlement by 0.06 m; doubling the
permeability changes it by 0.38 m. The comparison is therefore a test of the
consolidation rate. It says little about b.

**The blind run is too slow between year 3 and year 10.** Possible causes,
with their size where it could be computed:

- The reduction of permeability with strain. This is the largest single
  effect: 0.47 m at 57 years between \(c_k\) = 0.333 and constant
  permeability. The value of \(c_k\) rests on an interpretation of one table
  column. With the other reading the blind run gives 1.80 m at 57 years.
  The primary source would settle this.
- The model reduces permeability with total strain in each cell, and the
  strain just below the crust reaches 19 % within two years in the blind
  run. With \(c_k\) = 0.333 the permeability there is then about a quarter
  of its initial value, and this thin zone throttles the flow from the
  layers below.
- Horizontal flow, which the model does not have. Its size was not computed.
- The factor of 2.4 is the sum of all this. A permeability 2.4 times the
  laboratory value is not implausible for a field case, but the factor
  should not be read as a property of the clay.

**Settlement and pore pressure cannot both be matched by the permeability.**
The blind run has about the right pore pressure in 1968 and 0.44 m too
little settlement. The calibrated run has the right settlement and 6 kPa too
little pore pressure. In the model a given settlement goes with a given
dissipation. In the field the same dissipation gave more settlement, or the
same settlement left more pore pressure. Things that work in this direction
and are not in the model or not in the input:

- Lateral displacement under the fill, which adds settlement without
  dissipation.
- A larger load reduction by submergence than computed. Chang (1981) is
  quoted with a load of about 27 kPa after 20 years, a reduction of 13.6
  kPa. By the rule of the model the reduction is about 11.7 kPa at a settlement of 1.4 m (0.8 m of
  crust at 9.81 kPa per metre and 0.6 m of fill at 6.49 kPa per metre). The
  saturated unit weight of the fill is an assumption.
- The pore pressure readings themselves, which both theses call uncertain.

**Creep from time zero.** The preconsolidation pressures are those of
24-hour or constant-rate-of-strain oedometer tests, and the model takes them
as the state on the 1-day isotache. With a POP of 2 to 4 kPa the clay
between 2 and 7 m then has an overconsolidation ratio of about 1.1 and
creeps at once: the column without load settles 0.36 m in 57 years. The
measured settlement is that of the fill plates, presumably relative to
fixed points, so a regional settlement of this size would be part of the
record only if it were real. Whether the ground beside the fill settles is
not stated in the opened sources. The Soft Soil Creep calculation of
Gustafsson & Tian uses the same preconsolidation and the same reference
time, so it has the same property. A consequence in the blind run is an
excess pore pressure of 47 kPa at the end of construction, 6 kPa more than
the load.

**Constant c.** The model uses the largest \(\alpha_s\) of each layer at all
stresses and strains. In Larsson's model \(\alpha_s\) is lower below the
preconsolidation pressure and decreases at large strain. This acts towards
too much creep in the model. It does not show in the settlement, because
the settlement is controlled by drainage.

**Strip instead of square.** The model loads the lower half of the clay 4 to
19 % too much. This would give too much settlement. It is hidden by the
slow drainage.

### Not compared

- Settlement at depth (markers at 2.5, 5 and 7.5 m, and the distribution
  from water contents). The figures are in both theses, but the points were
  not read. This comparison would show where in the profile the model
  compresses too little.
- The neighbouring fill with drains.

## Conclusion

With parameters taken from the literature and no adjustment, the model gives
1.54 m after 57 years against 1.96 m measured, and the right order of pore
pressure in 1968 (34 against 30 kPa). The difference in settlement arises
between year 3 and year 10 and is constant afterwards. One factor of 2.4 on
the permeability brings the RMS difference in settlement from 0.41 m to 0.05
m, at the cost of pore pressures that are 2 to 6 kPa too low. The comparison
depends on the permeability change index, whose value could not be checked
against the primary source.

## References

- Chang, Y.C.E. (1969). Long term consolidation beneath the test fills at
  Väsby, Sweden. PhD thesis, University of Illinois, Urbana. Not opened;
  cited through Gustafsson & Tian (2011) and Le (2015).
- Chang, Y.C.E. (1981). Long term consolidation beneath the test fills at
  Väsby, Sweden. Swedish Geotechnical Institute, Report 13, Linköping. Not
  opened.
- Claesson, P. (2003). Long term settlements in soft clays. PhD thesis,
  Department of Geotechnical Engineering, Chalmers University of Technology,
  Gothenburg. Not opened; source of the two figures that were read.
- Gündüz, B. (2008). Analysis of settlements of test embankments during 50
  years. A comparison between field measurements and numerical analysis.
  Master's dissertation, Structural Mechanics, Lund University, report
  TVSM-5161.
- Gustafsson, P. & Tian, T. (2011). Numerical study of different creep
  models used for soft soils. Master's thesis 2011:41, Department of Civil
  and Environmental Engineering, Chalmers University of Technology,
  Gothenburg.
- Larsson, R. (1986). Consolidation of soft soils. Swedish Geotechnical
  Institute, Report 29, Linköping. Not opened.
- Larsson, R. (2007). Långtidsobservationer av konsolideringsprocesser.
  Resultat från mer än 50 års uppföljningar av provbankar på lös lera i
  Sverige. Swedish Geotechnical Institute, Report 70, Linköping. Not opened.
- Larsson, R. & Mattsson, H. (2003). Settlements and shear strength increase
  below embankments. Long-term observations and measurement of shear
  strength increase by seismic cross-hole tomography. Swedish Geotechnical
  Institute, Report 63, Linköping. Not opened.
- Le, T.M. (2015). Analysing consolidation data to optimise elastic
  visco-plastic model parameters for soft clay. PhD thesis, University of
  Technology Sydney.
