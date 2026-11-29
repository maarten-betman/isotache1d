# Creep during consolidation: Osaka Bay clay in three thicknesses

This page compares the model with a laboratory test in which the same clay
was consolidated under the same load in specimens of 20, 100 and 200 mm.
A thick specimen takes longer to drain, so it creeps longer before the
excess pore pressure is gone. An isotache model then predicts more strain at
the end of primary consolidation for the thick specimen ("hypothesis B").
The closed-form checks in [Analytical solutions](analytical.md) do not cover
this coupling of creep and consolidation.

Summary of the result, with the numbers in the sections below:

- Blind run against the measurements: root mean square difference of 0.29 %
  strain for the 20 mm specimen, 0.86 % for 100 mm and 0.62 % for 200 mm, on
  a total strain of 9 to 10 %. The model is too slow for the thick
  specimens, by a factor 1.7 to 1.8 in the time to 5 % strain.
- Against a published Soft Soil Creep computation of the same case: 0.65 to
  0.87 % strain too little with the published input. One change of two
  inputs (permeability times 1.3, preconsolidation stress minus 40 kPa)
  brings all three thicknesses within 0.07 % strain. The effect of
  thickness itself is therefore the same in both computations.

## The case

Watabe et al. (2008) tested Pleistocene clay from the seabed at Kansai
International Airport in an inter-connected consolidometer: thin elements
of 10 or 20 mm, each in its own ring, are connected in series so that the
water of one element drains through the next. This gives a long drainage
path with little wall friction. Wu et al. (2025) re-analysed the tests on
the intact clay Ma11 and give the input and the curves used here. From
their text:

- Ma11 comes from 85 m below Chart Datum. Overburden effective stress
  489 kPa, consolidation yield stress 701 kPa, OCR 1.43, specific gravity
  2.67, liquid limit 85.9 %, plastic limit 25.6 %, natural water content
  51.5 %.
- Specimens: H2 = two elements of 10 mm, H5 = five of 10 mm, H10 = five of
  20 mm, H20 = ten of 20 mm. The axis of their Fig. 4 calls the total
  height the "maximum drainage distance", so each specimen drains to one
  side.
- Each specimen was first consolidated at 489 kPa for 7 days. Then the
  stress was raised to 1078 kPa in one step and held for 14.7 days (H2),
  15.7 days (H5), 31.7 days (H10) and 52.5 days (H20).
- Settlement of each specimen and pore pressure of each element were
  measured. Wu et al. plot the average strain against time (their Fig. 3)
  and the void ratio against time (their Fig. 7). They do not plot the
  measured pore pressures.
- H5 strained more than all other specimens. Wu et al. attribute this to a
  higher initial void ratio and bedding error, and leave H5 out. It is left
  out here as well; its curve is in `observed.csv`.

## Sources

Opened in this session:

- Wu et al. (2025), accepted manuscript in the repository of The Hong Kong
  Polytechnic University:
  <https://ira.lib.polyu.edu.hk/bitstream/10397/116555/1/Wu_Re-examination_Analysis_Test.pdf>.
  Table 2 (parameters), Table 3 (void ratio and preconsolidation stress of
  each element), Fig. 3(a) (measured strain), Fig. 7(b) (Soft Soil Creep
  computation with one void ratio for all specimens).
- Chen et al. (2024), open access, same repository:
  <https://ira.lib.polyu.edu.hk/bitstream/10397/110062/1/s11440-024-02405-w.pdf>.
  Used for the reference void ratio of the permeability law and as a check
  on the parameters.

Not opened: Watabe et al. (2008), the original test report. Everything
about the tests on this page is second hand, from Wu et al. (2025), one of
whose authors is Watabe.

The measured curves are published as lines in a figure, not as a table. The
values in `observed.csv` and `reference_ssc.csv` were read from the figure
images by the pixel position of the line centre. Precision: 0.1 % strain
for the measured curves, 0.003 in void ratio (0.13 % strain) for the
computed curves, 3 % in time.

!!! note "Why not the Drammen clay tests of Berre and Iversen (1972)"
    The first choice for this page was the oedometer tests on Drammen clay
    with specimen heights of 19 to 450 mm (Berre and Iversen, 1972), as
    re-analysed by Degago et al. (2011) and in Degago's doctoral thesis
    (NTNU, 2011). Neither the two Géotechnique papers nor the thesis could
    be opened: the papers are behind a paywall, and the national research
    archive that now holds the NTNU repository lists the thesis file but
    does not serve it. No parameters or curves of that case were available,
    so it was not used.

## Conversion of the parameters

Wu et al. give slopes in a plot of ln e against ln σ' and ln t
(the formulation of Yuan and Whittle, 2018):

\[
\rho_c = 0.30, \qquad \rho_r = 0.022, \qquad \rho_\alpha = 0.009
\]

A slope ρ in ln e against ln σ' means \( \mathrm{d}e/e = -\rho\,\mathrm{d}\ln\sigma' \).
With strain \( \mathrm{d}\varepsilon = -\mathrm{d}e/(1+e_0) \) and the void
ratio frozen at its initial value this is
\( \mathrm{d}\varepsilon = \rho\, e_0/(1+e_0)\,\mathrm{d}\ln\sigma' \).
Note 3 of their Table 2 gives the Soft Soil Creep parameters in the same
way:

\[
\lambda^* = \rho_c \frac{e_0}{1+e_0}, \qquad
\kappa^* = 2\rho_r \frac{e_0}{1+e_0}, \qquad
\mu^* = \rho_\alpha \frac{e_0}{1+e_0}, \qquad \tau = 1\ \text{day}
\]

The abc parameters of this model follow as

\[
a = \rho_r \frac{e_0}{1+e_0} = \frac{\kappa^*}{2}, \qquad
b = \lambda^*, \qquad c = \mu^*
\]

For \( e_0 = 1.275 \): a = 0.01233, b = 0.16813, c = 0.005044.

Caveats:

1. **a is not κ\*.** κ\* is defined for isotropic unloading. In
   one-dimensional reloading the horizontal stress changes less than the
   vertical stress, and the usual rule is κ\* ≈ 2 × the one-dimensional
   slope. Wu et al. apply exactly this factor 2 to the measured ρr, so
   a = κ\*/2 returns to the measured one-dimensional slope. What PLAXIS
   then computes in one dimension depends on Poisson's ratio and on K0,
   which the paper does not give. For ν = 0.15 and K0 between 0.5 and 0.6
   the one-dimensional slope of the Soft Soil Creep model is 0.61 to 0.68
   κ\*, not 0.5 κ\*.
2. **Strain measure.** The run uses linear strain. Soft Soil Creep in
   PLAXIS without updated mesh also relates λ\*, κ\* and μ\* to engineering
   strain. The reference height is that at 489 kPa. With natural strain
   the same a, b, c would give a smaller change of height:
   \( 1-\exp(-0.09) = 0.086 \) instead of 0.09.
3. **Frozen void ratio.** The original slopes are in ln e, so the clay gets
   stiffer in ε against ln σ' as e drops from 1.28 to 1.06. Constant a, b,
   c do not follow this. The published Soft Soil Creep computation has the
   same simplification.
4. **Reference time.** τ = 1 day in Soft Soil Creep and `tau0` = 1 day in
   this model (fixed in the case file and the Python package) have the same
   meaning: at the preconsolidation stress the creep rate is c/τ. The
   preconsolidation stress of 720 kPa is therefore a 1-day value. No
   conversion is needed. With another reference time the preconsolidation
   stress would have to be shifted by the factor
   \( (\tau/\tau_0)^{c/(b-a)} \).
5. **Creep law.** This model's creep rate is
   \( (c/\tau_0)(\sigma'/\sigma'_{p0})^{(b-a)/c}\exp(-\varepsilon_{vp}/c) \),
   see [Constitutive model](../theory/constitutive.md). The exponent is
   (b − a)/c = 30.9. In Soft Soil Creep it is (λ\* − κ\*)/μ\* = 28.4,
   because κ\* is twice a.

Permeability: \( k_{v0} = 2.55\times10^{-10} \) m/s = \( 2.203\times10^{-5} \) m/day,
with \( k = k_{v0}\,10^{(e-e_0)/C_k} \) and \( C_k = 1.15 \). This model has
\( k = k_0\,10^{-\varepsilon/c_k} \) with ε the linear strain, so
\( c_k = C_k/(1+e_0) = 0.5055 \).

## Model set-up

One vertical, linear strain, top drained, base impervious. The files are
written by `validation/osaka-thickness/make_cases.py`.

| Input | Value | Origin |
|---|---|---|
| Height of the clay | 0.02, 0.10, 0.20 m | Wu et al. (2025), table in Fig. 3(a) |
| Drainage | top only | Wu et al. (2025), Fig. 4 ("maximum drainage distance" equals the height) |
| Stress before loading | 489 kPa | Wu et al. (2025), text and Table 2 |
| Load step | +589 kPa at t = 0, instant | Wu et al. (2025): target 1078 kPa. Instant loading is assumed |
| a, b, c | ρr, ρc, ρα times e0/(1+e0) | derived from Wu et al. (2025), Table 2, see above |
| e0, uniform runs | 1.275 | read from Wu et al. (2025), Fig. 7(b), ± 0.002. The mean of the 17 values of their Table 3 is 1.273 |
| e0 and preconsolidation stress, element runs | 1.2146 to 1.3165, 607 to 814 kPa | Wu et al. (2025), Table 3, one soil per element |
| Preconsolidation stress, uniform runs | 720 kPa | Wu et al. (2025), Table 2 |
| `pop` | preconsolidation stress − 489 kPa | derived; this model defines POP relative to the initial stress |
| `kv` | 2.203e-5 m/day at e0 of each soil | Wu et al. (2025), Table 2, note 3. Chen et al. (2024) quote the same value at e = 1.3; taking it at e0 changes k by at most 19 % |
| `ck` | 1.15/(1+e0) | derived from Ck = 1.15, Wu et al. (2025), Table 2 |
| Order of the elements | No. 1 at the drained top | assumed; the paper does not say |
| Unit weight of the clay | 16.9 to 17.2 kN/m3 | derived from Gs = 2.67 and e0, saturated. It adds at most 1.4 kPa at the base of H20. In the test the elements sit in separate rings |
| Ballast layer | 0.1 m, 4899.81 kN/m3, a = 1e-9, c = 0, kv = 100 m/day | device, see below |
| Width of the load | 2000 m | device: makes the stress increase uniform with depth |
| `dz`, `dt0`, `growth`, `dt_max` | 0.5 mm, 1e-7 day, 1.05, 1 day | chosen. Halving `dz` and setting `growth` = 1.02 changes the strain by at most 0.02 % |

**The ballast layer.** This model takes the initial effective stress from
the weight of the soil above a cell. A specimen of 20 mm weighs almost
nothing, so something has to bring it to 489 kPa. Here a layer of 0.1 m
with a buoyant unit weight of 4890 kN/m3 lies on the clay. It is 10⁷ times
stiffer than the clay, does not creep and is 4 × 10⁶ times more permeable,
so it only sets the initial stress: its largest strain in the runs is
6 × 10⁻⁹. The alternative, a first load stage from zero to 489 kPa, was not
used. It would compress the clay by about 10 % before the test starts, and
this model's permeability law counts that strain, while the published
permeability belongs to the state at 489 kPa.

The 7 days at 489 kPa before loading are not modelled. At 489 kPa and a
preconsolidation stress of 720 kPa the creep rate of the model is
\( c\,(489/720)^{30.9} = 3\times10^{-8} \) per day, which is negligible.

Two sets of case files:

- `case_elements_h2.toml`, `_h10`, `_h20`: every element has the void ratio
  and preconsolidation stress of Table 3 of Wu et al. This is the blind
  run against the measurements.
- `case_uniform_h2.toml`, `_h10`, `_h20`: one void ratio (1.275) and one
  preconsolidation stress (720 kPa). These are compared with the published
  Soft Soil Creep computation that makes the same assumption.

## Results

### Blind run against the measurements

![Measured and computed average strain of specimens of 20, 100 and 200 mm, blind run on the left and calibrated on the thin specimen on the right](../assets/figures/osaka-thickness_strain.png)

Average strain of the load stage in %, measured (Wu et al. 2025,
Fig. 3(a), read from the figure) and computed with the element runs:

| Specimen | Time (min) | Measured | Computed | Difference |
|---|---|---|---|---|
| H2, 20 mm | 1 | 0.77 | 0.69 | −0.08 |
| | 10 | 2.55 | 2.31 | −0.24 |
| | 100 | 5.59 | 5.31 | −0.28 |
| | 1000 | 7.33 | 6.89 | −0.44 |
| | 10 000 | 8.42 | 8.09 | −0.33 |
| | 20 146 (end) | 8.66 | 8.44 | −0.22 |
| H10, 100 mm | 1 | 0.24 | 0.20 | −0.04 |
| | 10 | 0.79 | 0.69 | −0.10 |
| | 100 | 2.55 | 2.14 | −0.41 |
| | 1000 | 6.86 | 5.47 | −1.39 |
| | 10 000 | 9.31 | 7.97 | −1.34 |
| | 44 298 (end) | 9.92 | 8.84 | −1.08 |
| H20, 200 mm | 1 | 0.10 | 0.07 | −0.03 |
| | 10 | 0.34 | 0.25 | −0.09 |
| | 100 | 1.21 | 0.91 | −0.30 |
| | 1000 | 4.11 | 3.24 | −0.87 |
| | 10 000 | 8.62 | 7.54 | −1.08 |
| | 76 901 (end) | 9.75 | 9.19 | −0.56 |

Root mean square difference over all readings: 0.29 % strain (H2), 0.86 %
(H10), 0.62 % (H20). Time to reach 5 % strain, measured and computed:
60 and 74 min (H2), 421 and 768 min (H10), 1517 and 2496 min (H20). The
model is slow by a factor 1.2, 1.8 and 1.7.

### Calibrated on the thin specimen

A second run asks what an engineer would get who fits the model on the
20 mm specimen and then predicts the thick ones. Two numbers were changed,
the same for every element: a factor on `kv` and a shift of the
preconsolidation stress. A grid search on the H2 readings (factor 1.0 to
2.6 in steps of 0.1, shift −60 to +20 kPa in steps of 5 kPa, in `plot.py`)
gives a factor of 1.1 and a shift of −15 kPa. Both are small against what
is known: the yield stress reported for the clay is 701 kPa against the
720 kPa of Table 2, and 10 % in permeability is within any measurement.

| Specimen | RMS blind (% strain) | RMS calibrated on H2 (% strain) | Difference at the end, calibrated |
|---|---|---|---|
| H2 (fitted) | 0.29 | 0.07 | +0.10 |
| H10 (predicted) | 0.86 | 0.63 | −0.75 |
| H20 (predicted) | 0.62 | 0.40 | −0.22 |

The fit removes the misfit of H2. It does not remove that of the thick
specimens: at 1000 min H10 is still 1.0 % strain behind and H20 0.6 %.

### Against the published Soft Soil Creep computation

![Computed strain of the three specimens with one initial void ratio, this model against the Soft Soil Creep computation of Wu et al.](../assets/figures/osaka-thickness_reference.png)

Wu et al. (2025), Fig. 7(b), show a PLAXIS computation with the Soft Soil
Creep model in which all specimens have the same initial void ratio. Their
void ratio e was converted to strain with (1.275 − e)/2.275. Strain in %:

| Specimen | Time (min) | Published SSC | This model | Difference |
|---|---|---|---|---|
| H2 | 10 | 3.05 | 2.36 | −0.69 |
| | 100 | 6.38 | 5.38 | −1.00 |
| | 1000 | 7.96 | 7.00 | −0.96 |
| | 10 000 | 9.15 | 8.22 | −0.93 |
| H10 | 10 | 0.68 | 0.52 | −0.16 |
| | 100 | 2.36 | 1.85 | −0.51 |
| | 1000 | 6.46 | 5.48 | −0.98 |
| | 10 000 | 8.85 | 8.06 | −0.80 |
| H20 | 10 | 0.36 | 0.26 | −0.10 |
| | 100 | 1.20 | 0.94 | −0.26 |
| | 1000 | 4.01 | 3.22 | −0.79 |
| | 10 000 | 8.44 | 7.51 | −0.93 |

Root mean square difference: 0.87 % (H2), 0.68 % (H10), 0.65 % (H20). With
the published input this model gives about 0.9 % less strain and is slower.

The same grid search, now on the published H2 curve, gives a factor of 1.3
on `kv` and a shift of −40 kPa on the preconsolidation stress (680 kPa).
With this one change the root mean square difference is 0.05 % for H2,
0.07 % for H10 and 0.07 % for H20, which is below the reading precision of
the figure. H10 and H20 were not used in the search. So the two
computations differ by a constant offset in two inputs, and the way strain
and time change with thickness is the same.

### Effect of thickness in the model

![Computed excess pore pressure at the base and strain with the end of primary consolidation marked](../assets/figures/osaka-thickness_pore_pressure.png)

Uniform runs. End of primary (EOP) is taken as the time at which the excess
pore pressure at the impervious base has dropped to 2 % of the load step,
the definition that Wu et al. quote from Watabe et al.

| Specimen | t at EOP (min) | Strain at EOP (%) | Strain at 20 000 min (%) |
|---|---|---|---|
| H2, 20 mm | 139 | 5.69 | 8.57 |
| H10, 100 mm | 3972 | 7.35 | 8.48 |
| H20, 200 mm | 16 737 | 8.06 | 8.22 |

The strain at EOP grows by 2.4 % strain from 20 to 200 mm. At equal time
the thick specimen has less strain, and the three curves approach each
other from one side. This is hypothesis B as described by Degago et al.
(2011) and by Wu et al. (2025).

The excess pore pressure at the base stays at the full 589 kPa for 0.4 min
(H2), 10 min (H10) and 39 min (H20). It then drops fast while the clay at
the base is on the recompression line, and stalls when the base reaches
its preconsolidation stress: the curves have a knee at about 220 kPa (H2),
310 kPa (H10) and 340 kPa (H20). An effective stress of 720 kPa corresponds
to 358 kPa. The thin specimen strains faster and therefore yields at a
higher stress, which is the rate effect of the isotache model. The pore
pressure does not rise above the load step in these runs; the largest
value is 589.0 kPa. No measured pore pressures were available to compare
with.

## Discussion

**What agrees.** The 20 mm specimen is reproduced within 0.44 % strain at
all times with input from the paper only. The dependence on thickness is
the same as in an independent finite element computation with the Soft
Soil Creep model, once a constant offset in two inputs is removed.

**The offset from the Soft Soil Creep computation.** The paper does not
list Poisson's ratio, K0, the K0 of normal consolidation or the friction
angle used in PLAXIS, so the cause cannot be settled here. Two things are
known to work in this direction. First, Soft Soil Creep is a
three-dimensional model with a cap in mean and deviatoric stress. On a
one-dimensional reloading path the stress ratio moves away from the
normally consolidated one, and the cap can be reached at a vertical stress
below the vertical preconsolidation stress. A lower yield stress of 680
instead of 720 kPa is of that kind. Second, the exponent of the creep law
differs (28.4 against 30.9, caveat 5). The factor 1.3 on permeability is
not explained. A one-dimensional elasto-viscoplastic computation in the
same paper (MIT-SR model, their Fig. 7(b)) uses a preconsolidation stress
of 700 kPa and lies between this model and the Soft Soil Creep curves.

**The misfit of the thick specimens.** Measured H10 and H20 strain faster
than computed. At 20 000 min they have 1.0 and 0.5 % more strain than H2,
and at the end of their own tests 1.3 and 1.1 % more than H2 at its end.
In an isotache model with equal soil in all specimens the thick specimen
is always behind the thin one, so no choice of a, b, c, k can give this.
The difference has to come from the specimens. Table 3 of Wu et al. gives
H20 a mean void ratio of 1.292 and H2 of 1.230, and the element runs
include this, but it moves the computed end strain of H20 by only
+0.04 % against the uniform run. Wu et al. show their own Soft Soil Creep
computation with the element values in their Fig. 7(a) and call the
agreement good; that figure was not digitised here because the curves
overlap. Their computation is faster than this model in the same way as
in the uniform case above.

**What the model cannot represent here.**

- Each element in the test has its own ring and its own drainage
  connection. The model is one continuous column.
- Stiffness that grows as the void ratio drops (slopes in ln e), caveat 3.
- Sample-to-sample variation of intact clay. Watabe et al. report
  heterogeneity in grain size (quoted by Wu et al.).
- Wall friction, bedding error and the compliance of the connections
  between elements.
- The quasi-2D parts of the model (spread of strip loads, drains) play no
  role. The load is made so wide that the stress increase is uniform, and
  there are no drains.

**Strain-rate dependence of the preconsolidation stress.** A comparison
with constant rate of strain tests (Leroueil et al., 1985) was considered.
The model accepts loads as stress against time only, so a test with a
prescribed strain rate cannot be run through the case file or the Python
package. It was left out.

## References

- Berre, T. and Iversen, K. (1972). Oedometer tests with different specimen
  heights on a clay exhibiting large secondary compression. Géotechnique
  22(1), 53–70. (Not opened.)
- Chen, Z.-J., Li, P.-L., Wu, P.-C., Yin, J.-H. and Song, D.-B. (2024).
  Study of the one-dimensional consolidation and creep of clays with
  different thicknesses using different hypotheses and three elastic
  visco-plastic models. Acta Geotechnica 19, 7329–7347.
- Degago, S. A., Grimstad, G., Jostad, H. P., Nordal, S. and Olsson, M.
  (2011). Use and misuse of the isotache concept with respect to creep
  hypotheses A and B. Géotechnique 61(10), 897–908. (Not opened.)
- Leroueil, S., Kabbaj, M., Tavenas, F. and Bouchard, R. (1985).
  Stress-strain-strain rate relation for the compressibility of sensitive
  natural clays. Géotechnique 35(2). (Not opened.)
- Vermeer, P. A. and Neher, H. P. (1999). A soft soil model that accounts
  for creep. In: Beyond 2000 in Computational Geotechnics: 10 Years of
  Plaxis International (ed. R. B. J. Brinkgreve), 249–261. Balkema,
  Rotterdam. (Not opened.)
- Watabe, Y., Udaka, K., Kobayashi, M., Tabata, T. and Emura, T. (2008).
  Effects of friction and thickness on long-term consolidation behavior of
  Osaka Bay clays. Soils and Foundations 48(4), 547–561. (Not opened.)
- Wu, P., Chen, Z., Yin, J., Watabe, Y., Song, D. and Li, P. (2025).
  Re-examination and analysis of test data on consolidation of soft soils
  with different thicknesses. Géotechnique 75(8), 1010–1020.
- Yuan, Y. and Whittle, A. J. (2018). A novel elasto-viscoplastic
  formulation for compression behaviour of clays. Géotechnique 68(12),
  1044–1055. (Not opened.)
