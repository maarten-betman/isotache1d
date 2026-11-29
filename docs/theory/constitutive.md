# Compression and creep

This page gives the background of the compression model and then states what
the code computes. The model lives in `crates/core/src/material.rs`. The cell
update that calls it is `Model::step` in `crates/core/src/column.rs`.

Symbols follow the [theory overview](index.md). Strain and compression are
positive. Time is in days and stress in kPa.

## Summary

Every soil cell follows Den Haan's abc-isotache model:

\[
\frac{d\varepsilon}{dt}
= a\,\frac{d \ln \sigma'}{dt}
+ \frac{c}{\tau_0} \left( \frac{\sigma'}{\sigma'_{p0}} \right)^{(b-a)/c}
\exp\left( -\frac{\varepsilon_{vp}}{c} \right)
\]

- \( \varepsilon \) (`eps`) is the vertical strain of the cell, natural or
  linear, as chosen with `settings.strain`.
- \( \sigma' \) (`sig_eff`) is the vertical effective stress.
- \( \sigma'_{p0} \) (`sigp0`) is the preconsolidation stress at
  \( t = 0 \). It follows from `ocr` or `pop`.
- \( \varepsilon_{vp} \) (`eps_vp`) is the creep strain since \( t = 0 \).
- \( a \), \( b \), \( c \) are the reloading, compression and creep
  parameters. They are dimensionless.
- \( \tau_0 \) (`tau0`) is the reference time, 1 day unless
  `settings.tau0` says otherwise.

The first term is the direct strain. It is reversible. The second term is
the visco-plastic strain rate, or creep rate. It is never negative. All
irreversible compression is creep: the model has no separate plastic strain.

## Background

### Primary and secondary compression

Terzaghi (1925) explained the delay of settlement in clay with the outflow of
pore water. In his theory the void ratio depends on the effective stress
only, so compression stops when the excess pore pressure is gone.

Buisman (1936) reported long-duration compression tests on clay and peat in
which the settlement kept growing in proportion to the logarithm of time. He
called this the secular effect and set it apart from the direct effect of a
load. Den Haan (1994a) argues that "secular" describes the phenomenon better
than "secondary compression", because the time dependence acts from the
start of loading and not only after the pore pressures have dissipated.
Koppejan (1948) combined Terzaghi's load-compression relation with Buisman's
secular effect in one formula. The Dutch NEN-Koppejan method is based on
it. The code does not have that method.

Taylor and Merchant (1940) and Taylor (1942) gave the first consolidation
theories with secondary compression in them. Taylor also drew the
compression of clay as a set of parallel lines in the void ratio against log
stress plane, one line for each duration of loading.

### Isotaches and time lines

Šuklje (1957) proposed the isotache method. An isotache is a line of equal
rate of compression in the plane of void ratio and effective stress. The
rate of compression then follows from the current stress and void ratio, and
not from the time since a load was applied.

Bjerrum (1967) described the compression of Norwegian marine clays with time
lines, each for one duration of sustained loading. He separated instant
from delayed compression. A clay that has crept under a constant stress for
a long time has a lower void ratio than a young clay at the same stress. On
further loading it behaves as if it were overconsolidated. Ageing therefore
produces an apparent preconsolidation stress above the stress the soil has
carried. Den Haan (1994a) describes Bjerrum's model as an extension of
Taylor's work. He notes that it does not distinguish clearly between
intrinsic time and the time since loading.

Garlanger (1972) turned Bjerrum's model into a consolidation theory with
creep under constant effective stress. His equations use three slopes in
the void ratio against log stress and log time plane, written \( a \),
\( b \) and \( c \) according to Den Haan (1994a). This is where the names
of the abc parameters come from.

Mesri and Godlewski (1977) found that the ratio of the secondary compression
index \( C_\alpha \) and the compression index \( C_c \) is nearly constant
for a given soil. In the abc model this ratio is \( c/b \).

Leroueil et al. (1985) tested sensitive Canadian clays in several types of
oedometer test, among them tests at a constant rate of strain. They
described the results with one relation
between effective stress, strain and strain rate. In such a relation the
measured preconsolidation stress depends on the strain rate of the test.

Yin and Graham (1989, 1994) wrote an elastic visco-plastic model in terms of
an equivalent time. The equivalent time of a state is the time it would take
to creep from a reference time line to that state at the current stress. The
creep rate is a function of the equivalent time only.

### The abc model

Den Haan (1992) showed that the virgin compression of many soils is a
straight line when the logarithm of the specific volume is plotted against
the logarithm of stress. This is the same as a straight line in natural
strain against log stress. Den Haan (1994a, 1994b, 1996) built a compression
model on this, with three constants:

- \( a \) for the direct, reversible strain,
- \( b \) for the slope of the isotaches, which is the slope of virgin
  compression at a constant rate,
- \( c \) for the distance between the isotaches, which is the slope of
  creep against the logarithm of time.

He introduced the intrinsic time \( \tau \). On an isotache \( \tau \) is
constant and the creep rate is \( c/\tau \). Den Haan (1994a) describes it as
the time needed to reach the present volume and stress if the soil had been
loaded to this stress right away in its initial, unsedimented state. The
intrinsic time is the same idea as Yin and Graham's equivalent time and as
Bjerrum's time lines, now with a strict definition.

The model was implemented in MSettle, later D-Settlement, of Deltares
(Visschedijk and Trompille, 2009). That manual gives the equations in the
form used below (its chapter 16). Benchmarks from that manual are repeated
in [MSettle manual benchmarks](../validation/msettle.md).

Vermeer and Neher (1999) extended the same one-dimensional creep law to a
three-dimensional model, the Soft Soil Creep model.

### Hypothesis A and hypothesis B

There is a long debate on whether creep acts during primary consolidation.
Ladd et al. (1977) named the two views.

- **Hypothesis A.** Creep starts after the end of primary consolidation. The
  strain at the end of primary consolidation is the same for a thin
  laboratory sample and a thick layer in the field. Mesri and Choi (1985)
  defend this with the uniqueness of the end-of-primary compression curve.
- **Hypothesis B.** Creep acts during the whole consolidation period. A
  thick layer takes longer to consolidate, so it creeps more before the end
  of primary consolidation and ends at a larger strain.

Any isotache model is a hypothesis B model, and so is this code. The creep
term in the equation above does not know whether excess pore pressure is
present. Degago et al. (2011) reviewed laboratory and field data on this
question. Their abstract states that the measured behaviour agrees with
hypothesis B and that the isotache concept can explain it. We read the
abstract only, not the full paper.

A consequence for the user: parameters from a 24-hour oedometer test can be
used for a thick layer without a correction for thickness, but the computed
strain at the end of primary consolidation will be larger in the field than
in the test. This is intended behaviour of the model.

## Strain measures

The code has two strain measures (`settings.strain`).

**Linear strain** refers the compression to the initial thickness
\( h_0 \):

\[
\varepsilon^C = \frac{h_0 - h}{h_0}, \qquad h = h_0 \left( 1 - \varepsilon^C \right)
\]

**Natural strain** adds up increments that refer to the current thickness:

\[
d\varepsilon^H = -\frac{dh}{h}, \qquad
\varepsilon^H = \ln \frac{h_0}{h}, \qquad h = h_0 \exp\left( -\varepsilon^H \right)
\]

The two are related by \( \varepsilon^H = -\ln ( 1 - \varepsilon^C ) \).
The MSettle manual attributes the linear measure to Cauchy and the natural
measure to Hencky, hence the superscripts. Hencky (1928) introduced the
logarithmic strain in elasticity. Butterfield (1979) and Den Haan (1992)
applied it to the compression of soil.

For small strains the two measures are equal. At 5 % linear strain the
natural strain is 5.1 %. At 30 % it is 35.7 %. The choice matters for peat
and soft organic clay under embankments, where strains of 20 to 40 % occur:

- A straight line in linear strain against log stress has no limit. A small
  initial stress and a large load can give a linear strain above 1, which is
  a compression larger than the layer thickness. With natural strain the
  thickness \( h_0 \exp(-\varepsilon^H) \) stays positive for any strain.
- Den Haan (1992, 1994a) found the virgin compression line of soft soils
  straight over a wider stress range in natural strain. With linear strain,
  \( C_c \) falls as the stress rises and one constant value fits only a
  limited range.
- An increment of natural strain does not depend on the state that is
  taken as the start of the calculation. An increment of linear strain
  does, through \( h_0 \). The MSettle manual calls the natural
  parameters objective.

The parameters belong to the strain measure. The same number for \( b \)
gives less settlement with natural strain than with linear strain. The code
never converts between them (convention 5 in `CLAUDE.md`). See
[Parameters of other models](#parameters-of-other-models) for conversion by
hand.

What the code does with the strain measure:

| | Linear | Natural |
|---|---|---|
| Thickness of a cell | \( h_0 (1 - \varepsilon) \) | \( h_0 \exp(-\varepsilon) \) |
| Settlement of a cell | \( h_0\,\varepsilon \) | \( h_0 \left( 1 - \exp(-\varepsilon) \right) \) |
| Geometry in the flow terms | initial | deformed |

The constitutive equation itself is the same for both. Only the meaning of
\( \varepsilon \) changes. The flow terms are described in
[Consolidation and vertical drains](consolidation.md).

## The abc-isotache model as implemented

### Strain decomposition

The strain is the sum of a direct and a visco-plastic part:

\[
\varepsilon = \varepsilon_d + \varepsilon_{vp}
\]

The code stores \( \varepsilon \) (`eps`) and \( \varepsilon_{vp} \)
(`eps_vp`) per cell. Both are zero at \( t = 0 \).

### Direct strain

\[
\varepsilon_d = a \ln \frac{\sigma'}{\sigma'_0}
\]

\( \sigma'_0 \) is the effective stress at \( t = 0 \). The direct strain
follows the stress at once and is fully recovered on unloading. The tangent
stiffness is \( d\sigma'/d\varepsilon_d = \sigma'/a \).

### Creep rate

\[
\frac{d\varepsilon_{vp}}{dt}
= \frac{c}{\tau_0} \left( \frac{\sigma'}{\sigma'_{p0}} \right)^{\beta}
\exp\left( -\frac{\varepsilon_{vp}}{c} \right),
\qquad \beta = \frac{b-a}{c}
\]

This is equation (51) of the MSettle manual with the reference creep rate
\( c/\tau_0 \). The rate depends on the state only: on the stress and on the
creep strain so far. The rate rises steeply with stress, because
\( \beta \) is large. For \( c/b = 0.05 \) and \( a/b = 0.1 \),
\( \beta = 18 \), so 10 % more stress gives 5.6 times the creep rate. Every
increment \( c \ln 10 \) of creep strain lowers the rate by a factor 10.

### Isotaches, intrinsic time and preconsolidation stress

The creep rate can be written in three equivalent ways.

**Intrinsic time.** Define

\[
\tau = \tau_0 \left( \frac{\sigma'_{p0}}{\sigma'} \right)^{\beta}
\exp\left( \frac{\varepsilon_{vp}}{c} \right)
\qquad\text{so that}\qquad
\frac{d\varepsilon_{vp}}{dt} = \frac{c}{\tau}
\]

An isotache is the set of states with the same \( \tau \). Solving for the
strain gives the isotache with intrinsic time \( \tau \):

\[
\varepsilon = a \ln \frac{\sigma'_{p0}}{\sigma'_0}
+ b \ln \frac{\sigma'}{\sigma'_{p0}}
+ c \ln \frac{\tau}{\tau_0}
\]

The isotaches are parallel straight lines with slope \( b \) in the plane of
\( \varepsilon \) against \( \ln \sigma' \). Isotaches that differ a factor
10 in \( \tau \) lie \( c \ln 10 \) apart.

**Reference isotache.** The isotache with \( \tau = \tau_0 \) is the
reference isotache. On it the creep rate is \( c/\tau_0 \). The initial
preconsolidation stress \( \sigma'_{p0} \) is the stress on the reference
isotache at the initial strain. With \( \tau_0 = 1 \) day the reference
isotache is close to the compression line of an incremental oedometer test
with one load step per day. Den Haan (1994a) shows this for a Dutch peat:
the 24-hour points almost coincide with one isotache.

**Current preconsolidation stress.** Creep moves the state away from the
reference isotache. The stress on the reference isotache at the current
creep strain is

\[
\sigma'_p = \sigma'_{p0} \exp\left( \frac{\varepsilon_{vp}}{b-a} \right)
\qquad\text{and}\qquad
\frac{d\varepsilon_{vp}}{dt} = \frac{c}{\tau_0}
\left( \frac{\sigma'}{\sigma'_p} \right)^{\beta}
= \frac{c}{\tau_0}\,\text{OCR}^{-\beta}
\]

So the preconsolidation stress grows with creep, as in Bjerrum's
description of ageing. The code does not store \( \sigma'_p \) or
\( \tau \). It stores \( \sigma'_{p0} \) and \( \varepsilon_{vp} \), which
hold the same information.

![Isotaches and the state path of one cell](../assets/figures/constitutive_isotaches.png)

*Isotaches (dashed) and the computed path of one clay cell (solid). The cell
starts at \( \sigma'_0 = 104.5 \) kPa with OCR = 1.5 and \( a = 0.012 \),
\( b = 0.12 \), \( c = 0.006 \), natural strain. A load of 150 kPa is placed
in 100 days and the cell is drained. The path starts with slope \( a \),
bends near \( \sigma'_{p0} \), follows the isotaches with slope \( b \)
during loading and then creeps down at constant stress. After 10 000 days it
has reached the isotache of 10 000 days. Script:
`docs/scripts/constitutive_figures.py`.*

### Initial state: OCR and POP

`Model::new` computes the initial effective stress \( \sigma'_0 \) at the
centre of every cell from the unit weights and the water table (see
[Loads, stress distribution and submergence](loads.md)). The initial
preconsolidation stress is then one of

\[
\sigma'_{p0} = \text{OCR} \cdot \sigma'_0
\qquad\text{or}\qquad
\sigma'_{p0} = \sigma'_0 + \text{POP}
\]

A soil has either `ocr` (at least 1) or `pop` (at least 0, in kPa). With
POP the overconsolidation ratio falls with depth. With OCR it is constant.

### Equivalent age and creep from \( t = 0 \)

At \( t = 0 \) the intrinsic time is

\[
\tau(0) = \tau_0 \left( \frac{\sigma'_{p0}}{\sigma'_0} \right)^{\beta}
= \tau_0\,\text{OCR}^{\beta}
\]

This is the equivalent age of the MSettle manual (its equation 53): the age
the soil would have if all its overconsolidation came from creep at the
present stress. The initial creep rate is \( c/\tau(0) \).

Creep runs from \( t = 0 \), also without load (convention 8 in
`CLAUDE.md`). A cell with OCR = 1 is treated as a soil that was loaded one
day ago. Left alone it strains by \( c \ln(1 + t/\tau_0) \), which is
\( 9.2\,c \) after 10 000 days. That is rarely what a natural deposit does.

!!! note "Choose OCR or POP with the age of the deposit in mind"
    A deposit that has been at rest for a time \( t_{age} \) has, from
    ageing alone,

    \[
    \text{OCR} = \left( \frac{t_{age}}{\tau_0} \right)^{c/(b-a)}
    \]

    For \( a = 0.012 \), \( b = 0.12 \), \( c = 0.006 \) this gives OCR =
    1.39 for 1 year, 1.58 for 10 years, 1.68 for 30 years and 1.79 for 100
    years. An OCR close to 1 in the input means a soil that still creeps
    fast under its own weight. The equivalent age can be given directly as
    `t_age` in place of `ocr` or `pop`; the model converts it with the
    formula above. MSettle and D-Settlement have the same input.

### Unloading

On unloading the direct strain is recovered with the same \( a \). The
creep rate drops by the factor \( (\sigma'_{new}/\sigma'_{old})^{\beta} \)
but stays positive. The model has no swelling creep: a cell never expands
by creep. After a large unloading step the creep rate is so small that the
strain is nearly constant. This is how the model represents the effect of a
temporary surcharge.

### Creep switched off

`c = 0` switches the creep term off. The model is then non-linear elastic
with the single parameter \( a \), and \( b \) and the preconsolidation
stress have no effect.

!!! warning "`c = 0` is not the elasto-plastic limit"
    For \( c \to 0 \) the isotaches collapse on the reference isotache and
    the model tends to an elasto-plastic model with slope \( a \) below and
    \( b \) above \( \sigma'_{p0} \) (Kooi and Erkens, 2020, make the same
    remark). The code does not take this limit at exactly `c = 0`. To get
    elasto-plastic behaviour without visible creep, use a small positive
    `c`. Check with the Python package, drained, OCR = 1.5, load 50 kPa,
    \( a = 0.01 \), \( b = 0.1 \): with `c = 1e-5` the strain differs from
    \( a \ln(\sigma'_{p0}/\sigma'_0) + b \ln(\sigma'/\sigma'_{p0}) \) by at
    most \( 3 \cdot 10^{-7} \) after 1 day and by \( 6.9 \cdot 10^{-5} \)
    after 1000 days. The second number is the creep \( c \ln 1000 \).

    The verification tests against Terzaghi's theory use `c = 0` for this
    reason: they need a linear elastic soil.

### Validation rules

`AbcIsotache::validate` requires \( 0 < a < b \) and \( c \ge 0 \).
`Model::validate` requires \( \tau_0 > 0 \). The reference time is 1 day
unless `settings.tau0` (Rust: `Section.tau0`) gives another value. An
equivalent age `t_age` must be positive and not below \( \tau_0 \), and
needs \( c > 0 \).

The reference time and the preconsolidation stress enter the creep law
only as the product \( \tau_0\,\sigma_{p0}'^{\,(b-a)/c} \). A soil given
with `t_age` therefore behaves the same for every \( \tau_0 \): left
alone and drained it strains by \( c \ln(1 + t/t_{age}) \). A soil given
with `ocr` or `pop` does not: the same OCR with a four times larger
\( \tau_0 \) is a four times older soil. The tests in
`crates/core/tests/reference_time.rs` check both statements.

## Closed-form creep under constant effective stress

This solution is the reference of the tests `creep` and `nen_bjerrum_creep`
in `column.rs`.

Take a cell at a constant effective stress \( \sigma' \) from time \( t_0 \)
on, with creep strain \( \varepsilon_{vp,0} \) at \( t_0 \). Write
\( R = (\sigma'/\sigma'_{p0})^{\beta} \), which is constant. The creep
equation is

\[
\frac{d\varepsilon_{vp}}{dt} = \frac{c R}{\tau_0}
\exp\left( -\frac{\varepsilon_{vp}}{c} \right)
\]

Separate the variables and integrate:

\[
\exp\left( \frac{\varepsilon_{vp}}{c} \right) d\varepsilon_{vp}
= \frac{c R}{\tau_0}\,dt
\quad\Rightarrow\quad
\exp\left( \frac{\varepsilon_{vp}}{c} \right)
= \exp\left( \frac{\varepsilon_{vp,0}}{c} \right) + \frac{R\,(t - t_0)}{\tau_0}
\]

\[
\varepsilon_{vp}(t) = c \ln \left[
\exp\left( \frac{\varepsilon_{vp,0}}{c} \right)
+ \left( \frac{\sigma'}{\sigma'_{p0}} \right)^{\beta} \frac{t - t_0}{\tau_0}
\right]
\]

In terms of the intrinsic time the same result reads
\( \tau(t) = \tau(t_0) + t - t_0 \): at constant stress the intrinsic time
runs at the same pace as the clock, and
\( \varepsilon_{vp}(t) - \varepsilon_{vp,0} = c \ln ( \tau(t)/\tau(t_0) ) \).

Special cases:

1. **No load, from \( t = 0 \).** \( \varepsilon_{vp,0} = 0 \) and
   \( \sigma' = \sigma'_0 \):

    \[
    \varepsilon(t) = c \ln \left( 1 + \text{OCR}^{-\beta}\,\frac{t}{\tau_0} \right)
    \]

    With OCR = 1 this is \( c \ln(1 + t/\tau_0) \). The test `creep` checks
    the strain of every cell at 1000 days against \( c \ln 1001 \), for
    linear and for natural strain, within 2 %.

2. **One drained load step at \( t = 0 \)** from \( \sigma'_0 \) to
   \( \sigma' \):

    \[
    \varepsilon(t) = a \ln \frac{\sigma'}{\sigma'_0}
    + c \ln \left[ 1 + \left( \frac{\sigma'}{\sigma'_{p0}} \right)^{\beta}
    \frac{t}{\tau_0} \right]
    \]

    For \( \sigma' > \sigma'_{p0} \) and
    \( t \gg \tau_0 (\sigma'_{p0}/\sigma')^{\beta} \) the 1 in the bracket
    can be dropped and the familiar form appears (MSettle manual, equation
    57):

    \[
    \varepsilon(t) \approx a \ln \frac{\sigma'_{p0}}{\sigma'_0}
    + b \ln \frac{\sigma'}{\sigma'_{p0}} + c \ln \frac{t}{\tau_0}
    \]

3. **Several drained load steps.** With stress \( \sigma'_i \) during
   the interval \( \Delta t_i \):

    \[
    \varepsilon_{vp}(t) = c \ln \left[ 1 + \sum_i
    \left( \frac{\sigma'_i}{\sigma'_{p0}} \right)^{\beta}
    \frac{\Delta t_i}{\tau_0} \right]
    \]

    This is equation (55) of the MSettle manual for a stress that is
    constant per interval. The Itasca documentation of the Soft Soil Creep
    model gives the same logarithmic form for the creep increment over a
    time step.

4. **NEN-Bjerrum.** With \( c = C_\alpha / \ln 10 \) case 1 becomes
   \( \varepsilon(t) = C_\alpha \log_{10}(1 + t/\tau_0) \), the reference of
   the test `nen_bjerrum_creep`.

The strain is the strain measure of the calculation. With natural strain the
settlement of a cell is \( h_0 (1 - \exp(-\varepsilon)) \).

### Check through the Python package

The cases below were run with `isotache_settlement` on a layer with a high
permeability (\( k_v = 1000 \) m/day), drained at both ends, so that excess
pore pressure plays no role.

![Drained creep against the closed form](../assets/figures/constitutive_creep_check.png)

*Drained creep without load, linear strain, \( a = 0.01 \), \( b = 0.1 \),
\( c = 0.01 \), layer of 1 m, default time grid. Model (solid) and
\( c \ln(1 + \text{OCR}^{-\beta} t/\tau_0) \) (dashed).*

Numbers for case 1, strain of the layer, default time grid (`dt0 = 0.01`,
`growth = 1.15`, `dt_max = 250`):

| OCR | t [day] | model | closed form | difference |
|---|---|---|---|---|
| 1 | 10 | 0.02349 | 0.02398 | -2.02 % |
| 1 | 1000 | 0.06839 | 0.06909 | -1.01 % |
| 1 | 10 000 | 0.09177 | 0.09210 | -0.37 % |
| 1.2 | 100 | 0.02958 | 0.03015 | -1.88 % |
| 1.2 | 10 000 | 0.07536 | 0.07570 | -0.44 % |
| 1.5 | 100 | 0.01255 | 0.01281 | -2.01 % |
| 1.5 | 10 000 | 0.05533 | 0.05565 | -0.58 % |

The model is always below the closed form. This is the time integration
error of backward Euler, see [below](#the-implicit-creep-increment). Values
at times between two steps also contain the linear interpolation of the
output. The error shrinks with the time step: with `dt0 = 0.001` and
`growth = 1.05`, the grid of the Rust tests, the difference for OCR = 1 is
between -0.26 % and -0.71 % at 1, 10, 100, 1000 and 10 000 days.

Further checks with `dt0 = 0.001`, `growth = 1.05`, a layer of 2 m in cells
of 0.25 m, a uniform load, and the strain of every cell compared with the
closed form at 1, 10, 100, 1000 and 10 000 days:

| Case | Strain | Largest relative difference in a cell |
|---|---|---|
| Case 2, load 30 kPa, OCR = 1.5, \( a = 0.01 \), \( b = 0.1 \), \( c = 0.005 \) | linear | 0.14 % |
| Same | natural | 0.14 % |
| Case 2, load 30 kPa, POP = 10 kPa, same abc | linear | 0.19 % |
| Same | natural | 0.19 % |
| Case 3, +40 kPa at \( t = 0 \), -25 kPa at \( t = 100 \) days, POP = 10 kPa, same abc; at 50, 100, 150, 1000 and 10 000 days | natural | 0.10 % |
| Case 4, RR = 0.02, CR = 0.25, \( C_\alpha \) = 0.02, OCR = 1, no load | linear | 0.71 % |

Case 3 includes an unloading step, so it also checks that the creep rate
after unloading follows the factor \( (\sigma'_{new}/\sigma'_{old})^{\beta} \).

The closed forms and the tolerances of the Rust tests are listed in
[Closed-form solutions](../validation/analytical.md).

## Parameters of other models

### Compression indices on log10

The classical indices are slopes against the base-10 logarithm:

\[
C_r = -\frac{de}{d\log_{10}\sigma'} \ \ (\sigma' < \sigma'_p), \qquad
C_c = -\frac{de}{d\log_{10}\sigma'} \ \ (\sigma' > \sigma'_p), \qquad
C_{\alpha e} = -\frac{de}{d\log_{10} t}
\]

and, as strain ratios with the initial void ratio \( e_0 \):

\[
RR = \frac{C_r}{1+e_0}, \qquad CR = \frac{C_c}{1+e_0}, \qquad
C_\alpha = \frac{C_{\alpha e}}{1+e_0}
\]

!!! note
    \( C_\alpha \) in this code and in the MSettle manual is the
    strain-based coefficient, \( d\varepsilon/d\log_{10} t \). Many
    textbooks use the symbol for the void-ratio-based coefficient
    \( C_{\alpha e} \). Divide that one by \( 1 + e_0 \) first.

**Linear strain.** The relation is exact:

\[
a = \frac{RR}{\ln 10}, \qquad b = \frac{CR}{\ln 10}, \qquad
c = \frac{C_\alpha}{\ln 10}, \qquad \ln 10 = 2.3026
\]

**Natural strain.** There is no exact relation with constant factors.
Because \( d\varepsilon^C = (1 - \varepsilon^C)\,d\varepsilon^H \), a
constant natural \( b \) corresponds to a linear-strain slope that falls
with compression:

\[
\frac{d\varepsilon^C}{d\ln\sigma'} = \frac{h}{h_0}\,b
\]

Den Haan (1994a) gives the same in terms of the current specific volume
\( v = 1 + e \): at large time \( C_c = 2.3\,b\,v \) and
\( C_{\alpha e} = 2.3\,c\,v \). Two consequences:

- For small strains the linear-strain formulas above also hold for natural
  parameters. The MSettle manual states this as its equation (39).
- The ratio is the same in both measures: \( c/b = C_{\alpha e}/C_c \).

For large strains the MSettle manual (section 17.7, equations 85 to 87)
gives secant conversions that make the linear and the natural model agree
at one chosen stress level and one chosen time. They do not agree
elsewhere. This code does not contain these conversions. If you need them,
apply them by hand and enter \( a \), \( b \), \( c \).

### Soft Soil Creep

The Soft Soil Creep model (Vermeer and Neher, 1999) uses the modified
indices \( \lambda^* \), \( \kappa^* \) and \( \mu^* \), defined on the
volumetric strain and the natural logarithm of the mean effective stress
\( p' \). Its creep rate has the same form as the one above, with the
exponent \( (\lambda^* - \kappa^*)/\mu^* \) and a reference time of 1 day.
The approximate relations are

\[
b \approx \lambda^* = \frac{C_c}{(1+e)\ln 10}, \qquad
c \approx \mu^* = \frac{C_{\alpha e}}{(1+e)\ln 10}, \qquad
a \approx \frac{1+\nu}{(1-\nu)(1+2K_0)}\,\kappa^*
\]

Caveats:

- \( \lambda^* \) and \( \mu^* \) are slopes against \( \ln p' \), \( b \)
  and \( c \) against \( \ln \sigma' \) of the vertical stress. The slopes
  are equal only when \( K_0 \) is constant, as in virgin one-dimensional
  compression.
- In one-dimensional unloading and reloading \( K_0 \) changes, so the
  factor between \( a \) and \( \kappa^* \) is not 1. The formula above
  follows from isotropic linear elasticity with Poisson's ratio \( \nu \)
  at the current \( K_0 \). For \( \nu = 0.2 \) it gives
  \( \kappa^* = 1.3\,a \) at \( K_0 = 0.5 \) and \( \kappa^* = 2\,a \) at
  \( K_0 = 1 \). The same relation is in the Itasca documentation of the
  model (see References).
- Because \( \kappa^* \ne a \), the exponents \( (b-a)/c \) and
  \( (\lambda^* - \kappa^*)/\mu^* \) differ somewhat, and so does the creep
  rate of an overconsolidated soil.
- Soft Soil Creep defines overconsolidation with an equivalent isotropic
  stress, not with the vertical stress.
- Soft Soil Creep is a small-strain model unless the program updates the
  geometry. Its parameters are then closer to linear-strain abc than to
  natural-strain abc.

Use the relations for a first estimate only, and check against an oedometer
simulation.

## The NEN-Bjerrum variant

A soil may be given with `rr`, `cr` and `c_alpha` instead of `a`, `b` and
`c`. The idealised behaviour for a load above the preconsolidation stress
is (MSettle manual, equations 37 and 38):

\[
\varepsilon = RR \log_{10} \frac{\sigma'_p}{\sigma'_0}
+ CR \log_{10} \frac{\sigma'}{\sigma'_p}
+ C_\alpha \log_{10} \frac{t}{\tau_0}
\]

The name comes from the Dutch practice (NEN standards) and from Bjerrum's
time lines. According to the MSettle manual the model has the same theory
as the abc model, in linear strain and with the parameters on log10.

The code implements it exactly that way. `NenBjerrum::abc` converts

\[
a = \frac{RR}{\ln 10}, \qquad b = \frac{CR}{\ln 10}, \qquad c = \frac{C_\alpha}{\ln 10}
\]

and `NenBjerrum::increment` calls the abc increment with these values.
There is no second set of equations. Two tests guard this:

- `nen_bjerrum_is_abc_on_log10` in `material.rs`: one increment is equal
  bit for bit to the abc increment with converted parameters.
- `nen_bjerrum_matches_abc` in `column.rs`: a full calculation with
  consolidation, drains and two load stages gives the same settlement
  within \( 10^{-12} \) m.

Validation requires \( 0 < RR < CR \) and \( C_\alpha \ge 0 \).

### Why it is rejected with natural strain

RR, CR and \( C_\alpha \) are defined as changes of linear strain. Dividing
them by \( \ln 10 \) gives linear-strain abc parameters. Used in a
natural-strain calculation the same numbers would mean something else and
would give a smaller settlement, without any message. Example: a linear
strain of 0.30 is a compression of 30 % of the layer. A natural strain of
0.30 is a compression of \( 1 - e^{-0.30} = 26 \) %.

The code therefore returns an error when a soil with NEN-Bjerrum parameters
is used with `strain = "natural"`:

```
invalid input: soil 's': NEN-Bjerrum parameters are defined for linear strain only
```

To use natural strain, convert the parameters yourself (see above) and
enter `a`, `b`, `c`.

## The implicit creep increment

The time integration is backward Euler for the whole system
([Numerical method](numerics.md)). The creep strain of a cell is integrated
implicitly as well. Over a step \( \Delta t \) that ends at effective
stress \( \sigma' \), the creep increment \( x \) satisfies

\[
x = \Delta t\,\frac{c}{\tau_0}
\left( \frac{\sigma'}{\sigma'_{p0}} \right)^{\beta}
\exp\left( -\frac{\varepsilon_{vp} + x}{c} \right)
\]

The rate is taken at the end of the step: at the new stress and at the new
creep strain. With \( y = x/c \) this becomes

\[
y\,e^{y} = e^{l}, \qquad
l = \ln\frac{\Delta t}{\tau_0} + \beta \ln\frac{\sigma'}{\sigma'_{p0}}
- \frac{\varepsilon_{vp}}{c}
\]

The solution is \( y = W(e^{l}) \), with \( W \) the Lambert W function
(Corless et al., 1996). The code solves the equivalent equation
\( y + \ln y = l \), so \( e^{l} \) is never formed. The strain increment
of the cell is

\[
\Delta\varepsilon = a \ln \frac{\sigma'}{\sigma'_{old}} + c\,y
\]

Three properties are worth knowing.

- **No overflow and no step limit.** An explicit rate
  \( \Delta t\,(c/\tau_0)(\sigma'/\sigma'_{p0})^{\beta} \) can be
  astronomically large when a load step takes a cell far above the
  preconsolidation stress in one step. The implicit increment stays finite
  for any \( l \).
- **A large step lands on an isotache.** For large \( l \),
  \( y \approx l - \ln l \), so
  \( \varepsilon_{vp} + x \approx (b-a)\ln(\sigma'/\sigma'_{p0})
  + c \ln(\Delta t/\tau_0) \), up to the term \( c \ln l \). The cell ends
  near the isotache with intrinsic time \( \Delta t \). Virgin compression
  along slope \( b \) comes out of the creep law without a yield condition.
- **First-order accuracy, from below.** At constant stress the exact
  increment is \( y = \ln(1 + q) \) with
  \( q = e^{l} \), and backward Euler gives \( y = W(q) \). For small
  \( q \), \( \ln(1+q) \approx q - q^2/2 \) and \( W(q) \approx q - q^2 \).
  Backward Euler therefore gives slightly less creep, which is the sign of
  the differences in the tables above.

The Newton iteration of the column also needs the derivative of the
increment to the stress at the end of the step:

\[
\frac{\partial \Delta\varepsilon}{\partial \sigma'}
= \frac{a}{\sigma'} + \frac{c\,y}{1+y}\,\frac{\beta}{\sigma'}
\]

It follows from \( dy/dl = y/(1+y) \). The test `increment_derivative`
compares it with a finite difference. Details of the Lambert W iteration
and of the Newton solver are in [Numerical method](numerics.md).

The cell state (`eps`, `eps_vp`, `sig_eff`) is updated only after the
Newton iteration of the column has converged (convention 3).

## Parameter values in the literature

We give only values from sources that were opened for this page. They are
few. Treat them as illustration, not as design values.

- Den Haan (1994a) reports for a Dutch peat (his figure 6) \( b = 0.256 \),
  \( c = 0.0154 \) and \( c/b = 0.060 \), in natural strain.
- Den Haan (1994a) states that there is consensus that
  \( C_\alpha / C_c = 0.04 \pm 0.01 \) for most soils. Kooi and Erkens
  (2020) quote \( 0.04 \pm 0.01 \) for inorganic clays and silts and
  attribute it to Mesri and Godlewski (1977). Since
  \( c/b = C_{\alpha e}/C_c \), this is a first estimate of \( c \) when
  \( b \) is known.

We could not open Mesri and Godlewski (1977), Mesri and Castro (1987), Den
Haan (1996) or Den Haan's thesis (1994b), so no values are quoted from
them. The values in `examples/embankment.toml` and in the tests are
illustrative and are not site data.

## Differences with the literature and with MSettle

- **Preconsolidation input.** MSettle accepts POP, OCR or an equivalent
  age. The code accepts POP or OCR.
- **Strain measure.** In the MSettle manual the abc model is tied to
  natural strain and NEN-Bjerrum to linear strain. In the code the abc
  model runs with either measure. NEN-Bjerrum runs with linear strain only.
- **`c = 0`.** Elastic, see [Creep switched off](#creep-switched-off).
- **Reference time.** Fixed at 1 day from the command line and from Python.
- **One-dimensional only.** There is no lateral strain and no change of
  \( K_0 \). The model has no stress-dependent or structure-dependent
  \( b \), no destructuration and no threshold stress. Den Haan (1994a)
  needs an extra structure parameter for brittle, sensitive clays; the code
  does not have it.
- **No swelling creep** and no secondary swelling after unloading.
- **Lower bound on stress.** The effective stress is not allowed below
  \( 10^{-3} \) kPa (`SE_MIN`), so the logarithms stay defined.

## References

Bjerrum, L. (1967). Engineering geology of Norwegian normally-consolidated
marine clays as related to settlements of buildings. Géotechnique 17(2),
83-118.

Buisman, A.S. Keverling (1936). Results of long duration settlement tests.
Proceedings of the 1st International Conference on Soil Mechanics and
Foundation Engineering, Cambridge (Mass.), Vol. 1, 103-106.

Butterfield, R. (1979). A natural compression law for soils (an advance on
e-log p'). Géotechnique 29(4), 469-480.

Corless, R.M., Gonnet, G.H., Hare, D.E.G., Jeffrey, D.J. and Knuth, D.E.
(1996). On the Lambert W function. Advances in Computational Mathematics 5,
329-359.

Degago, S.A., Grimstad, G., Jostad, H.P., Nordal, S. and Olsson, M. (2011).
Use and misuse of the isotache concept with respect to creep hypotheses A
and B. Géotechnique 61(10), 897-908.

Den Haan, E.J. (1992). The formulation of virgin compression of soils.
Géotechnique 42(3), 465-483.

Den Haan, E.J. (1994a). Stress-independent parameters for primary and
secondary compression. Proceedings of the 13th International Conference on
Soil Mechanics and Foundation Engineering, New Delhi, Vol. 1, 65-70.

Den Haan, E.J. (1994b). Vertical compression of soils. PhD thesis, Delft
University of Technology.

Den Haan, E.J. (1996). A compression model for non-brittle soft clays and
peat. Géotechnique 46(1), 1-16.

Garlanger, J.E. (1972). The consolidation of soils exhibiting creep under
constant effective stress. Géotechnique 22(1), 71-78.

Hencky, H. (1928). Über die Form des Elastizitätsgesetzes bei ideal
elastischen Stoffen. Zeitschrift für technische Physik 9, 215-220.

Itasca Consulting Group. Soft-Soil-Creep model. Online documentation of the
constitutive models of FLAC3D and PFC,
docs.itascacg.com/pfc700/common/models/softsoilcreep/doc/modelsoftsoilcreep.html
(opened November 2026).

Kooi, H. and Erkens, G. (2020). Creep consolidation in land subsidence
modelling; integrating geotechnical and hydrological approaches in a new
MODFLOW package (SUB-CR). Proceedings of the International Association of
Hydrological Sciences 382, 499-503.

Koppejan, A.W. (1948). A formula combining the Terzaghi load compression
relationship and the Buisman secular time effect. Proceedings of the 2nd
International Conference on Soil Mechanics and Foundation Engineering,
Rotterdam, 32-37.

Ladd, C.C., Foott, R., Ishihara, K., Schlosser, F. and Poulos, H.G. (1977).
Stress-deformation and strength characteristics. State-of-the-art report.
Proceedings of the 9th International Conference on Soil Mechanics and
Foundation Engineering, Tokyo, Vol. 2, 421-494.

Leroueil, S., Kabbaj, M., Tavenas, F. and Bouchard, R. (1985).
Stress-strain-strain rate relation for the compressibility of sensitive
natural clays. Géotechnique 35(2), 159-180.

Mesri, G. and Castro, A. (1987). \( C_\alpha/C_c \) concept and \( K_0 \)
during secondary compression. Journal of Geotechnical Engineering 113(3),
230-247.

Mesri, G. and Choi, Y.K. (1985). The uniqueness of the end-of-primary (EOP)
void ratio-effective stress relationship. Proceedings of the 11th
International Conference on Soil Mechanics and Foundation Engineering, San
Francisco, Vol. 2, 587-590.

Mesri, G. and Godlewski, P.M. (1977). Time- and stress-compressibility
interrelationship. Journal of the Geotechnical Engineering Division, ASCE,
103(GT5), 417-430.

Šuklje, L. (1957). The analysis of the consolidation process by the
isotaches method. Proceedings of the 4th International Conference on Soil
Mechanics and Foundation Engineering, London, Vol. 1, 200-206.

Taylor, D.W. (1942). Research on consolidation of clays. Serial 82,
Department of Civil and Sanitary Engineering, Massachusetts Institute of
Technology.

Taylor, D.W. and Merchant, W. (1940). A theory of clay consolidation
accounting for secondary compression. Journal of Mathematics and Physics
19, 167-185.

Terzaghi, K. (1925). Erdbaumechanik auf bodenphysikalischer Grundlage.
Franz Deuticke, Leipzig and Vienna.

Vermeer, P.A. and Neher, H.P. (1999). A soft soil model that accounts for
creep. In: Brinkgreve, R.B.J. (ed.), Beyond 2000 in Computational
Geotechnics. Balkema, Rotterdam, 249-261.

Visschedijk, M.A.T. and Trompille, V. (eds.) (2009). MSettle Version 8.2.
Embankment design and soil settlement prediction. User manual. Deltares,
Delft.

Yin, J.-H. and Graham, J. (1989). Viscous-elastic-plastic modelling of
one-dimensional time-dependent behaviour of clays. Canadian Geotechnical
Journal 26(2), 199-209.

Yin, J.-H. and Graham, J. (1994). Equivalent times and one-dimensional
elastic viscoplastic modelling of time-dependent stress-strain behaviour of
clays. Canadian Geotechnical Journal 31(1), 42-52.
