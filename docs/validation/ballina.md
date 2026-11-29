# Ballina trial embankment

This page compares the model with the measured behaviour of the Ballina
trial embankment: 3 m of fill on about 9 m of soft estuarine clay with
prefabricated vertical drains (PVD). The case uses the full chain of the
model: staged ramp loading, a layered profile, drains, creep and
submergence.

The blind run, with parameters taken from publications only, gives 1.00 m
of settlement at the centre line after 1089 days. The measured value is
1.52 m. The blind run is 34 % low, and it is low from the end of filling
onwards. A calibrated run that changes two numbers follows the settlement
plate with a root-mean-square difference of 0.04 m. The reasons for the
difference are discussed below.

## The case

The National Soft Soil Field Testing Facility lies north-west of Ballina,
New South Wales, Australia. It was set up by the ARC Centre of Excellence
for Geotechnical Science and Engineering (CGSE, University of Newcastle)
after the nearby Ballina Bypass embankments had settled much more than
predicted (Pineda et al. 2019).

In 2013 a trial embankment was built on ground improved with vertical
drains. It is 3 m high and 80 m long, with a crest about 15 to 16 m wide.
It stands on a working platform 0.6 m thick. A sand drainage layer 0.4 m
thick lies between platform and fill. Drains were placed on a nominal 1.2 m
square grid (Pineda et al. 2019, section 7). One half of the embankment has
conventional band drains, the other half jute drains; this page is about
the half with conventional drains.

The soil profile at the embankment is (Barron et al. 2022, section 2.1;
Sundström 2023, section 3.3):

- 0 to 1.5 m: alluvial crust of sandy clayey silt;
- 1.5 to about 10.5 m: soft Ballina clay, with void ratio rising from about
  2.1 above 4 m to about 3.0 below;
- about 10.5 to 14 m: transition layer of clayey silty sand;
- 14 to about 19 m: sand, then stiff Pleistocene clay.

Settlement plates SP1 to SP4 on the centre line, magnetic extensometers,
hydrostatic profile gauges, inclinometers at the toes and vibrating wire
piezometers at nominal depths of 2, 6 and 10 m were read for about three
years. In 2016 the CGSE held a prediction symposium in Newcastle. It
received 28 Class A predictions. Predicted settlement after three years
ranged from 0.45 m to 1.40 m, and in general the predictions were lower than
the measurements (Pineda et al. 2019, section 7; Kelly et al. 2018).

## Sources

Opened and read in this work:

- Pineda et al. (2019), open access,
  <https://aimspress.com/aimspress-data/aimsgeo/2019/3/PDF/geosci-05-03-509.pdf>.
  Site, embankment geometry, drain grid, ranges of the secondary compression
  index and of the permeability change index, symposium outcome.
- Barron, Rouainia & Charlton (2022), ISSMGE online library,
  <https://www.issmge.org/uploads/publications/1/120/ICSMGE_2022-627.pdf>.
  A finite element back-analysis made after the symposium. Layering,
  compression parameters, overconsolidation ratio, permeability, drain
  parameters, and figures with the field data of SP2 and of piezometers
  VWP6a and VWP6c.
- Sundström (2023), MSc thesis, Chalmers open repository,
  <https://odr.chalmers.se/bitstreams/08e3b068-0e44-491f-b40f-811ad9c0cb6d/download>.
  Unit weights, fill thickness against time (Figure A.1), drain and mandrel
  dimensions, a second parameter set (Creep-SCLAY1S).
- Rezania et al. (2018), accepted manuscript in the Warwick repository,
  <https://wrap.warwick.ac.uk/id/eprint/90068>. Read for comparison of
  geometry, water table and drain assumptions.

Not accessible in this work:

- Kelly et al. (2018), the symposium paper with the reference data set.
  The publisher's page returned HTTP 403.
- Pineda et al. (2016), the laboratory characterisation of Ballina clay.
  Not opened.
- Lim et al. (2018) and Indraratna et al. (2018), predictor papers. The
  repository pages asked for a human check or returned HTTP 403.
- The symposium data set itself (the "Datamap" web application named by
  Barron et al. 2022) was not found.

For this reason no measurement on this page comes from the original data
set. The measured values were read from figures in Barron et al. (2022).
The parameters are the ones chosen by the authors of a back-analysis, not
laboratory values read from Pineda et al. (2016).

## Measurements used

`validation/ballina/observed.csv` holds 21 readings of settlement plate SP2.
They were read from Figure 4 of Barron et al. (2022) by locating the circle
markers in the figure image. The reading precision is about ±3 days and
±0.01 m. The last marker reads 1.520 m at 1089 days; the paper states
1.52 m at 1091 days. Markers before day 45 overlap in the figure and were
not read.

`validation/ballina/observed_pore_pressure.csv` holds excess pore pressure
at piezometers VWP6a (z = 2.0 m) and VWP6c (z = 10.0 m). The values were
read from Figure 6 of Barron et al. (2022) by extracting the coloured
curves. Those authors had already corrected the readings for settlement of
the piezometer and for changes of the groundwater level. The reading
precision is about ±5 % in time and ±1.5 kPa; the field curves are noisy,
about ±3 kPa after day 350.

Time zero is the start of the working platform works, 2 August 2013
(Sundström 2023, Figure A.1).

## Model set-up

The case file is `validation/ballina/case.toml`. The model has five soils
on a flat surface, a drained base at 14 m, and four load stages. Only the
vertical at the centre line is reported.

### Strain measure and conversion of parameters

Barron et al. (2022) give \(\lambda^*\) and \(\kappa^*\) as slopes in
\(\ln(1+e)\) against \(\ln p'\). A slope in \(\ln(1+e)\) is a slope in
natural strain, so the case uses natural strain and

\[
b = \lambda^*, \qquad a = \kappa^* .
\]

For \(b\) this assumes a constant stress ratio \(K_0\) during virgin
compression, so that \(\ln p'\) and \(\ln \sigma'_v\) differ by a constant.
For \(a\) it is an approximation: during unloading and reloading \(K_0\)
changes, and the one-dimensional slope is not equal to \(\kappa^*\). The
settlement is not sensitive to \(a\) here.

The source model is rate independent and has no creep parameter. The creep
parameter comes from the secondary compression index
\(C_\alpha = \Delta e / \Delta \log_{10} t\) of Pineda et al. (2019,
section 5): 0.04 to 0.08 for stresses around yield. The middle of the range
is used:

\[
c = \frac{C_\alpha}{\ln 10 \,(1+e_0)} = \frac{0.06}{2.303 \,(1+e_0)} .
\]

This is 0.0084 for \(e_0\) = 2.1 and 0.0065 for \(e_0\) = 3.0. The division
by \(1+e_0\) gives a linear-strain value. It is used in natural strain
without correction; at 10 to 15 % strain the difference is of that order.

The permeability change index \(C_k\) of the source is defined on void
ratio, \(\log_{10}(k/k_0) = \Delta e / C_k\). The model uses strain,
\(k = k_0 \, 10^{-\varepsilon/c_k}\), so

\[
c_k = \frac{C_k}{1+e_0} .
\]

The source gives an overconsolidation ratio (OCR) per layer. It is used as
it is. The model applies it to the initial vertical effective stress of
each cell and treats the result as the preconsolidation stress of the
1 day isotache.

The crust and the transition layer are linear elastic in the source. The
model has no elastic material. They are entered as isotache soils without
creep (\(c = 0\)) and with a high OCR, so that only the \(a\) branch acts.
\(a\) is the stress divided by the oedometer modulus
\(E_{oed} = E'(1-\nu')/((1+\nu')(1-2\nu'))\) at a representative stress.

### Inputs

| Input | Value | Origin |
|---|---|---|
| Layer boundaries | 1.5, 4.0, 6.0, 10.7, 14.0 m | Barron et al. (2022), section 2.1 |
| Phreatic level | 0.9 m below the surface | Barron et al. (2022), section 4.1. Sundström (2023) uses 0.5 m, Rezania et al. (2018) 1.2 m |
| Base of the model | 14.0 m, drained | assumed: the sand below 14 m has \(k\) = 0.862 m/day in Barron et al. (2022), Table 4, and the deepest magnet in the clay moved 0.01 m |
| Clay 1.5–4.0 m: \(a\), \(b\), OCR | 0.013, 0.189, 2.07 | Barron et al. (2022), Table 1, layer 2 |
| Clay 4.0–6.0 m: \(a\), \(b\), OCR | 0.016, 0.334, 1.68 | same, layer 3 |
| Clay 6.0–10.7 m: \(a\), \(b\), OCR | 0.017, 0.297, 1.44 | same, layer 4 |
| Clay: \(c\) | 0.0084, 0.0065, 0.0065 | derived from \(C_\alpha\) = 0.06 (Pineda et al. 2019) and \(e_0\) = 2.1, 3.0, 3.0 (Barron et al. 2022, section 2.1) |
| Clay: \(k_v\) | 2.35e-3, 1.15e-4, 8.74e-5 m/day | Barron et al. (2022), Table 4 |
| Clay: \(k_h\) | 2.59e-3, 1.26e-4, 9.61e-5 m/day | same (\(k_h/k_v\) = 1.1) |
| Clay: \(c_k\) | 0.161, 0.281, 0.281 | derived from \(C_k\) = 0.5, 1.125, 1.125 (Barron et al. 2022, section 4.3) |
| Clay: unit weight | 15.2, 14.1, 13.9 kN/m3 | derived from the densities in Sundström (2023), Table 4.2, averaged over the layers used here |
| Crust: \(a\), \(b\), \(c\), OCR | 0.0010, 0.0020, 0, 20 | derived from \(E'\) = 29.7 MPa, \(\nu'\) = 0.3 (Barron et al. 2022, Table 3) at 40 kPa; \(b\) and OCR are placeholders |
| Crust: \(k_v\), \(k_h\) | 1.53e-3, 1.68e-3 m/day | Barron et al. (2022), Table 4 |
| Transition layer: \(a\), \(b\), \(c\), OCR | 0.0015, 0.0030, 0, 20 | derived from \(E'\) = 50.4 MPa, \(\nu'\) = 0.3 at 100 kPa; \(b\) and OCR are placeholders |
| Transition layer: \(k\) | 4.75e-2 m/day | Barron et al. (2022), Table 4 |
| Crust and transition layer: unit weight | 18 kN/m3 | Sundström (2023), Table 4.3 |
| Drain grid | 1.2 m, square | Pineda et al. (2019), section 7 |
| Drain diameter `dw` | 0.14 m | Barron et al. (2022), section 4.3; the value includes disturbance by the mandrel |
| Smear zone `ds` | 1.092 m | derived: 7.8 × `dw` (Barron et al. 2022) |
| `kh_ks` | 2 | Barron et al. (2022), section 4.3 |
| Discharge capacity `qw` | 0.274 m3/day | 100 m3/year, Barron et al. (2022) |
| Drain tip | 14 m | assumed equal to the base of the model. Barron et al. (2022) give an improved zone of 15 m that reaches the sand |
| Drain zone | x from −20 to 20 m | assumed: the full width of the platform, after Figure 22 of Pineda et al. (2019) |
| `t_install` | day 35 | read from Sundström (2023), Figure A.1: the drains were installed between about day 28 and day 45 |
| Fill thickness at SP2 | 0.6 m at day 10; 1.05 m from day 25 to 47; 1.6 m at day 54; 2.95 m at day 59 | read from Sundström (2023), Figure A.1, ±0.05 m and ±1 day. The figure is credited there to Pineda et al. |
| Unit weight of fill and platform | 20 kN/m3; sand drainage layer 18 kN/m3 | Sundström (2023), Table 4.3 (values chosen for that model). Barron et al. (2022) quote an applied total pressure of about 60 kPa |
| Saturated unit weight of fill | 20 kN/m3 | assumed |
| Platform load | 12 kPa, full between x = ±20 m, zero at ±21.2 m | widths from Barron et al. (2022), Figures 3 and 7 |
| Embankment loads | 8.1, 11.0 and 27.0 kPa, each a trapezoid between the slope positions at its bottom and top | crest half-width 8 m and toe at 14 m from the same figures, so the slope is 2.5 horizontal to 1 vertical |
| Submergence | on | the source models account for it |
| `dz`, time grid | 0.1 m; `dt_max` = 20 days | chosen |

The load at the centre line adds up to 58.1 kPa.

Pineda et al. (2019) state a slope of 1.5 horizontal to 1 vertical. The
cross-sections in Pineda et al. (2019, Figure 22) and Barron et al. (2022)
show 6 m of slope for 2.4 m of height. The second is used. The difference
does not matter at the centre line.

## Results

Run with

```
python3 validation/ballina/plot.py
```

### Blind run

![Settlement at the centre line of the Ballina trial embankment: blind run, calibrated run and readings of plate SP2](../assets/figures/ballina_settlement.png)

| Time [day] | Measured SP2 [m] | Blind run [m] | Difference [m] |
|---:|---:|---:|---:|
| 63 | 0.446 | 0.186 | −0.260 |
| 98 | 0.676 | 0.393 | −0.283 |
| 197 | 0.932 | 0.612 | −0.320 |
| 322 | 1.169 | 0.747 | −0.422 |
| 500 | 1.272 | 0.855 | −0.417 |
| 801 | 1.366 | 0.949 | −0.417 |
| 1089 | 1.520 | 0.998 | −0.522 |

The root-mean-square difference over the 21 readings is 0.37 m. At the last
reading the blind run is 34 % low. A difference of 0.26 m is already there
four days after the end of filling. Between day 500 and day 1089 the plate
settled 0.25 m and the blind run 0.14 m.

The blind run lies inside the range of the 28 Class A predictions of the
symposium, 0.45 to 1.40 m after three years (Pineda et al. 2019).

### Calibrated run

`validation/ballina/case_calibrated.toml` differs from the blind case in two
numbers, each applied to the three clay soils together:

| Change | Factor | From | To |
|---|---:|---|---|
| Permeability \(k_v\) and \(k_h\) | 1.5 | \(k_v\) = 2.35e-3, 1.15e-4, 8.74e-5 m/day | 3.53e-3, 1.73e-4, 1.31e-4 m/day |
| OCR − 1 | 0.3 | OCR = 2.07, 1.68, 1.44 | 1.32, 1.20, 1.13 |

The two factors come from a grid search on the root-mean-square difference
with the SP2 readings (`plot.py --calibrate`). `isotache_settlement.fit`
was tried first with permeability and POP free for each clay soil
separately. With six parameters on one plate it did not converge and ran to
its bounds (permeability of the upper clay times 100), so that result is
not used.

| Time [day] | Measured SP2 [m] | Calibrated run [m] | Difference [m] |
|---:|---:|---:|---:|
| 63 | 0.446 | 0.359 | −0.087 |
| 98 | 0.676 | 0.657 | −0.019 |
| 197 | 0.932 | 0.975 | +0.043 |
| 322 | 1.169 | 1.159 | −0.010 |
| 500 | 1.272 | 1.297 | +0.025 |
| 801 | 1.366 | 1.415 | +0.049 |
| 1089 | 1.520 | 1.474 | −0.046 |

The root-mean-square difference is 0.038 m. The largest difference is at
the end of filling (−0.09 m). Between day 200 and day 800 the run is up to
0.05 m high, and at the last reading it is 0.05 m low (3 %).
After day 900 the computed rate is lower than the measured rate.

Are the calibrated values plausible? The permeability factor of 1.5 is
well inside the scatter of permeability from oedometer tests. The lower OCR
corresponds to a preconsolidation stress 22 to 36 % below the one of
Barron et al. (2022). Sundström (2023, Tables 4.2 and B.1) reports the same
split in the laboratory data: a pre-overburden pressure of 15 to 27 kPa
from constant-rate-of-strain tests after rate correction, and 3 to 17 kPa
from incremental loading tests with five-day steps. The calibrated OCR
corresponds to a pre-overburden pressure of about 7 to 9 kPa at mid-layer.
That is inside the second range. It is a fitted value, and it also absorbs
effects that the model does not have (see the discussion).

The minimum of the grid search is a valley, not a point: a permeability
factor of 1.25 with an OCR factor of 0.25 gives 0.038 m. One settlement
plate cannot separate the two parameters.

### Pore pressure

![Excess pore pressure at piezometers VWP6a and VWP6c: blind run, calibrated run and values read from the published figure](../assets/figures/ballina_pore_pressure.png)

The model value is the excess pore pressure of the cell that started at the
depth of the piezometer.

| Piezometer | Time [day] | Measured [kPa] | Blind run [kPa] | Calibrated run [kPa] |
|---|---:|---:|---:|---:|
| VWP6a, 2 m | 60 | 22.0 | 21.2 | 28.3 |
| | 80 | 9.4 | 7.6 | 12.7 |
| | 100 | 6.1 | 4.1 | 7.6 |
| | 150 | 2.5 | 1.7 | 3.3 |
| VWP6c, 10 m | 60 | 42.1 | 27.6 | 38.9 |
| | 100 | 39.7 | 20.2 | 28.1 |
| | 200 | 33.4 | 11.8 | 15.9 |
| | 300 | 23.5 | 7.9 | 10.4 |
| | 500 | 16.5 | 4.2 | 5.4 |
| | 1000 | 3.4 | 1.5 | 1.8 |

At 2 m the blind run is within about 3 kPa of the readings from day 60 on. Before
the main fill the model shows 6 to 7 kPa where 1 to 4 kPa was measured. At
10 m both runs dissipate much faster than measured: at day 200 the
piezometer still showed 33 kPa and the runs give 12 and 16 kPa. The
calibration on settlement does not improve the pore pressure at depth.

## Discussion

**The blind run is too stiff, not too slow.** After 100 years the blind run
reaches 1.24 m, still less than the 1.52 m measured after three years.
Faster drainage alone cannot close the gap: with the clay permeability
times 3 the blind run gives 1.05 m at 1089 days.

**Sensitivity of the blind run.** Settlement at 1089 days, with one input
changed at a time:

| Variant | Settlement [m] |
|---|---:|
| Blind run | 0.998 |
| Submergence off | 1.176 |
| Phreatic level at 0.5 m depth | 1.079 |
| \(C_\alpha\) = 0.04 instead of 0.06 | 0.910 |
| \(C_\alpha\) = 0.08 | 1.084 |
| Constant permeability (no \(c_k\)) | 1.045 |
| Drain parameters of Sundström (2023): `dw` 0.0515 m, `ds` 0.4 m, `kh_ks` 10 | 0.792 |
| Drains active from t = 0 | 0.998 |

None of these reaches the measurement. The published drain assumptions
differ by a factor of about 7 in the Hansbo factor \(\mu\) (3.1 here, 20
with the values of Sundström 2023), and Rezania et al. (2018) state that no
smear data were provided to the predictors. The drain parameters are a
large source of uncertainty in the rate.

**Parameters taken out of their model.** The parameters of Barron et al.
(2022) belong to a kinematic hardening model with initial structure and
destructuration, in a plane-strain finite element analysis. In that model
loss of structure adds compression beyond what \(\lambda^*\) gives, and OCR
may not have the meaning of a 1 day preconsolidation ratio on the vertical
stress. The abc-isotache model has one constant \(b\) and no structure.
Pineda et al. (2019) report a compression index that peaks at up to 3.4
between 1.2 and 1.5 times the yield stress and then falls towards 0.9 to
1.2. A constant \(b\) cannot follow that. Lowering OCR in the calibrated
run is a substitute for it. A cleaner blind run would take the yield
stress, compression index and \(C_\alpha\) profiles from the laboratory
paper (Pineda et al. 2016), which was not accessible here.

**No lateral displacement.** The model is quasi-2D: one-dimensional
compression per vertical under an elastic stress distribution. The clay is
about 9 m thick under a crest of 16 m, and the fill was placed in about 12
days. Inclinometers at the toes recorded lateral movement (Pineda et al.
2019, Figure 24), and Barron et al. (2022) report a shear mechanism in
their analysis at the end of filling. Settlement from undrained shear
distortion during filling is not in the model. This fits the pattern of the
blind run: 0.26 m is missing at day 63, when the model has had little time
to consolidate. How much of that 0.26 m is shear distortion and how much is
stiffness or drainage cannot be told from one plate.

**Pore pressure at depth.** Three things work in the same direction at
VWP6c. First, the model gives the average pore pressure of the drain unit
cell at that depth (Hansbo, equal strain), while a piezometer placed
between drains reads more than the average. Second, the drained base at
14 m and the permeable transition layer drain the lower clay in the model;
the measured 42 kPa at 10 m shows that the lower boundary was less
effective. Third, the measured pore pressure stays nearly constant from
day 60 to day 200 while the plate settles 0.5 m. This is the known
behaviour of structured clay passing its yield stress. An isotache model
gives some of it, but not a plateau of this length. The symposium found the
same: predictions overestimated the rate of dissipation at 6 m and 10 m
(Pineda et al. 2019, section 7).

**Submergence.** With 1.5 m of settlement and the water table at 0.9 m, the
crust and the base of the platform go below water. In the blind run this
lowers the settlement at 1089 days by 0.18 m. Barron et al. (2022) quote a
stress reduction of around 10 kPa for 1.5 m of settlement, about one sixth
of the load.

**Late rate.** The calibrated run settles 0.18 m between day 500 and day
1089, the plate 0.25 m. The computed rate falls off as pore pressure
dissipates and as submergence takes load away. A higher \(c\) or a lower
\(c_k\) would raise it. They were not fitted, because one plate does not
constrain four parameters.

**What the case shows about the model.** A soil with \(c = 0\) has no
virgin compression in this model: all plastic strain comes from the creep
term, so \(b\) has no effect when \(c = 0\). With \(c = 0\) in the clays the
case gives 0.12 m. This is why the stiff layers could be entered with
\(c = 0\), and it means that a rate-independent parameter set cannot be
used without choosing \(c\).

**Limits of this comparison.** The measurements were read from figures of a
secondary publication, for one plate and two piezometers. The parameter
set is from a back-analysis whose authors knew the measurements, so "blind"
here means only that no input was adjusted to this model. The fill unit
weight is a model value from a thesis, not a field density.

## References

Barron, J., Rouainia, M. & Charlton, T. (2022). Numerical prediction of the
Ballina test embankment using an advanced constitutive model. *Proceedings
of the 20th International Conference on Soil Mechanics and Geotechnical
Engineering*, Sydney, 3667–3671.

Kelly, R.B., Sloan, S.W., Pineda, J.A., Kouretzis, G. & Huang, J. (2018).
Outcomes of the Newcastle symposium for the prediction of embankment
behaviour on soft soil. *Computers and Geotechnics* 93, 9–41. (Not
accessible in this work; cited through Pineda et al. 2019 and Barron et al.
2022.)

Pineda, J.A., Suwal, L., Kelly, R.B. et al. (2016). Characterization of
the Ballina clay. *Géotechnique* 66(7), 556–577. (Not
accessible in this work; cited through the publications above.)

Pineda, J.A., Kelly, R.B., Suwal, L., Bates, L. & Sloan, S.W. (2019). The
Ballina soft soil Field Testing Facility. *AIMS Geosciences* 5(3), 509–534.

Rezania, M., Nguyen, H., Zanganeh, H. & Taiebat, M. (2018). Numerical
analysis of Ballina test embankment on a soft structured clay foundation.
*Computers and Geotechnics* 93, 61–74.

Sundström, S. (2023). *Numerical analysis of a PVD-improved embankment on
soft clay: Class A and class C prediction of the Ballina test embankments*.
Master's thesis, Department of Architecture and Civil Engineering, Chalmers
University of Technology, Gothenburg.
