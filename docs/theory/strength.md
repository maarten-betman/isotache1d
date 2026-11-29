# Undrained shear strength

This page states how the undrained shear strength of a cell is computed.
It is an output only: the strength never acts on the settlement
calculation. The code is `Shansep` in `crates/core/src/material.rs` and
`Cell::sig_yield` in `crates/core/src/column.rs`.

Symbols follow the [theory overview](index.md). Stress is in kPa.

## Summary

A soil with a `shansep` table gets an undrained shear strength in every
cell, by the SHANSEP relation of Ladd and Foott (1974):

\[
s_u = S\,\sigma'\,\text{OCR}^{m}
\qquad
\text{OCR} = \frac{\sigma'_y}{\sigma'}
\qquad\text{so}\qquad
s_u = S\,\sigma'^{\,1-m}\,\sigma'^{\,m}_y
\]

- \( \sigma' \) (`sig_eff`) is the vertical effective stress of the cell.
- \( \sigma'_y \) (`sig_yield`) is the yield stress of the cell, see
  [The yield stress](#the-yield-stress).
- \( S \) (`s`) is the strength ratio \( s_u/\sigma' \) of the normally
  consolidated soil.
- \( m \) (`m`) is the strength increase exponent, above 0 and at most 1.

The strength follows the consolidation: it grows as the excess pore
pressure goes down and the effective stress goes up. It is written in the
cell profiles, per vertical, depth and output time.

The model does not check stability. The strength is input for a stability
calculation that is made elsewhere.

## What the relation gives

| State | Strength |
|---|---|
| Normally consolidated, \( \sigma'_y = \sigma' \) | \( s_u = S\,\sigma' \). A load \( \Delta\sigma \) at a degree of consolidation \( U \) has given \( S\,U\,\Delta\sigma \) |
| \( m = 1 \) | \( s_u = S\,\sigma'_y \), the form of Mesri (1975), who gives \( S = 0.22 \) |
| Below the yield stress | \( \sigma'_y \) stays and \( s_u \) follows \( \sigma'^{\,1-m} \) |
| After unloading | \( \sigma'_y \) stays at the largest stress and \( s_u \) goes down with \( \sigma'^{\,1-m} \) |

Below the yield stress the gain per kPa of effective stress is
\( S\,(1-m)\,\text{OCR}^m \). With \( m = 0.8 \) that is less than \( S \)
for an OCR below 7.5 and more than \( S \) above it. Near the surface,
where a `pop` gives a very high OCR, the relation therefore gives a larger
gain than for a normally consolidated soil. SHANSEP was not derived for
such a state; see [Limits of the method](#limits-of-the-method).

## The yield stress

The isotache model has no single yield stress: the stress at which the soil
yields depends on the rate of loading. The strength needs one value, so
there is a setting, `settings.yield_stress`.

**`"max-stress"` (default).** The largest vertical effective stress the
cell has had, and at least its preconsolidation stress at the start:

\[
\sigma'_y = \max\left( \sigma'_{p0},\ \max_{t' \le t} \sigma'(t') \right)
\]

This is the usual reading of SHANSEP in staged construction (Ladd 1991):
after consolidation under a load beyond the old yield stress the soil is
normally consolidated. It does not depend on time or on the reference time.
Creep at constant stress gives no strength.

**`"isotache"`.** The larger of the value above and the preconsolidation
stress on the reference isotache,
\( \sigma'_p = \sigma'_{p0} \exp( \varepsilon_{vp}/(b-a) ) \) (see
[Compression and creep](constitutive.md#isotaches-intrinsic-time-and-preconsolidation-stress)):

\[
\sigma'_y = \max\left( \sigma'_{p0},\ \max_{t' \le t} \sigma'(t'),\ \sigma'_p \right)
\]

\( \sigma'_p \) is the yield stress that an oedometer test with a load step
per reference time (1 day) would find on the soil in its present state. It
grows with creep, so ageing gives strength, as Bjerrum (1967) describes.
At constant effective stress

\[
\text{OCR}(t) = \left( \frac{t + t_{eq}}{\tau_0} \right)^{c/(b-a)}
\qquad
t_{eq} = \tau_0\,\text{OCR}_0^{(b-a)/c}
\]

which is the relation of the equivalent age. During fast loading
\( \sigma'_p \) lies below the effective stress; the largest stress then
governs, so the OCR in the strength is never below 1.

The difference between the two is not small. In the example below the
`"isotache"` strength is 25 % higher after 30 000 days. Use it only when
\( S \) was derived with a yield stress of the same kind, that is from
oedometer tests with the reference time of the calculation. Otherwise the
default is the cautious choice.

Both settings give the same strength at \( t = 0 \):
\( S\,\sigma'^{\,1-m}_0\,\sigma'^{\,m}_{p0} \), with \( \sigma'_{p0} \) from
`pop`, `ocr` or `t_age`.

## Example

8 m of clay with the water table at the surface, drained at both ends:
\( \gamma = 15 \) kN/m3, \( a = 0.02 \), \( b = 0.2 \), \( c = 0.008 \),
`pop` = 10 kPa, \( k = 5 \cdot 10^{-3} \) m/day, natural strain,
\( S = 0.25 \), \( m = 0.8 \). A wide load of 30 kPa is placed in days 0 to
20 and a second 30 kPa in days 300 to 320. In days 1000 to 1010, 20 kPa is
taken away. The parameters are illustrative, not site data.

![Undrained shear strength with depth at five times, and at mid-depth against time for both yield stress settings](../assets/figures/strength_profiles.png)

*Left: strength with depth for the default yield stress, and at the end for
`yield_stress = "isotache"`. The profile at day 3000 is that of day 30 000.
Right: strength of the cell at 4.05 m depth against time. Script:
`docs/scripts/strength_figures.py`.*

The cell at 4.05 m depth, with \( \sigma'_0 = 21.02 \) kPa:

| Time [day] | \( u \) [kPa] | \( \sigma' \) [kPa] | \( \sigma'_y \) [kPa] | \( s_u \) [kPa] | \( \sigma'_y \) isotache [kPa] | \( s_u \) isotache [kPa] |
|---|---|---|---|---|---|---|
| 0 | 0.00 | 21.02 | 31.02 | 7.17 | 31.02 | 7.17 |
| 300 | 0.88 | 50.14 | 50.14 | 12.54 | 61.46 | 14.75 |
| 1000 | 0.14 | 80.88 | 80.88 | 20.22 | 106.79 | 25.25 |
| 3000 | 0.00 | 61.02 | 80.88 | 19.11 | 106.85 | 23.88 |
| 30 000 | 0.00 | 61.02 | 80.88 | 19.11 | 107.27 | 23.96 |

Hand calculation for the default setting:

- Start: \( 0.25 \cdot 21.02^{0.2} \cdot 31.02^{0.8} = 7.17 \) kPa.
- Both lifts fully consolidated: \( 0.25 \cdot (21.02 + 60) = 20.25 \) kPa.
  The model gives 20.22 kPa at day 1000, with 0.14 kPa of excess pore
  pressure left.
- After unloading: \( 0.25 \cdot 61.02^{0.2} \cdot 81.02^{0.8} = 19.14 \)
  kPa, against 19.11 kPa. The 20 kPa that was taken away costs about 1 kPa
  of strength; a normally consolidated soil at 61 kPa would have 15.3 kPa.

## Verification

`crates/core/tests/shear_strength.rs` compares the strength with closed
forms:

| Test | Closed form |
|---|---|
| Normally consolidated, after consolidation under \( q \) | \( S\,(\sigma'_0 + q) \) |
| Load below the yield stress | \( S\,(\sigma'_0 + q)^{1-m}\,(\sigma'_0 + \text{POP})^m \) |
| During consolidation, Terzaghi model | \( S\,(\sigma'_0 + q - u(z,t)) \) with \( u \) from the series solution, within 1 % of \( S\,q \) |
| Load placed, consolidated and removed | \( S\,\sigma'^{\,1-m}_0\,(\sigma'_0 + q)^m \) |
| Creep at constant stress, `"isotache"` | \( S\,\sigma'\,\text{OCR}(t)^m \) with OCR(t) as above |
| The example section with and without `shansep` | settlement, time series and cell states equal bit for bit |

There is no comparison with measured strength yet.

## What the code does

- Each cell keeps the largest effective stress of the time steps that
  converged. A step that fails and is repeated with a smaller step does not
  count.
- The strength at an output time is interpolated linearly between the two
  time steps around it, like the other cell values. Between steps it can
  therefore differ slightly from the relation applied to the interpolated
  stresses of the same row.
- The effective stress in the strength is the one of the calculation, with
  its floor of \( 10^{-3} \) kPa.
- With Terzaghi consolidation the same stress state is used.

## Limits of the method

- **One strength per cell.** \( S \) depends on the mode of shearing
  (compression, simple shear, extension). The user gives one value per
  soil, for example the one of direct simple shear.
- **Vertical stress of a 1D vertical.** The stress increase is the vertical
  stress of the load spread. Rotation of the principal stresses under a
  slope, and pore pressure from shearing, are not in the model.
- **Excess pore pressure of the model.** The strength during consolidation
  is as good as the computed pore pressure; see the
  [limitations](../guide/limitations.md) of the flow model.
- **High OCR.** At an OCR well above the range of the tests behind \( S \)
  and \( m \) the relation is an extrapolation. With `pop` this is the case
  close to the surface.
- **Soils without `shansep`** get no strength. The relation is meant for
  soft clay and peat that are sheared undrained.
- **No measured initial strength.** The start is the relation itself, not a
  measured profile. To use measurements, take the gain as the difference
  with the profile at \( t = 0 \) and add it to the measured strength.
- **Not in Monte Carlo or the fit.** \( S \) and \( m \) do not vary and are
  not fitted.

## References

Bjerrum, L. (1967). Engineering geology of Norwegian normally-consolidated
marine clays as related to settlements of buildings. Géotechnique 17(2),
83-118.

Ladd, C.C. (1991). Stability evaluation during staged construction. Journal
of Geotechnical Engineering, ASCE, 117(4), 540-615. Not opened.

Ladd, C.C. and Foott, R. (1974). New design procedure for stability of soft
clays. Journal of the Geotechnical Engineering Division, ASCE, 100(GT7),
763-786. Not opened.

Mesri, G. (1975). Discussion of "New design procedure for stability of soft
clays". Journal of the Geotechnical Engineering Division, ASCE, 101(GT4),
409-412. Not opened.
