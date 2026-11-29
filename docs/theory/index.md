# Theory overview

This page states in brief what the model solves. The other theory pages give
the detail:

- [Compression and creep](constitutive.md): the abc-isotache model, natural
  and linear strain, NEN-Bjerrum parameters.
- [Consolidation and vertical drains](consolidation.md): the storage
  equation, Darcy flow, the drain sink, and Terzaghi consolidation as the
  second consolidation model.
- [Loads, stress distribution and submergence](loads.md): initial stresses,
  strip loads, staged construction, submergence.
- [Numerical method](numerics.md): cells, backward Euler, Newton, time grid.
- [Undrained shear strength](strength.md): the strength of a cell from its
  effective stress and yield stress (SHANSEP), as output.
- [Calibration and Monte Carlo](probabilistic.md): fitting to settlement
  plates and the spread of the prediction.

## What is solved

The model is quasi-2D. A cross-section is given as polylines: the surface
and the base of every layer. The section is solved as a row of verticals.
Each vertical is an independent one-dimensional column. The verticals
interact only through the loads: a strip load is spread through the subsoil
as on an elastic half-space, so each vertical receives its own stress
increase with depth.

A vertical is divided into cells. For every cell and every time step the
model solves one unknown: the excess pore pressure \( u \). Settlement,
effective stress and strain follow from it.

## Governing equation

In words: the rate of volume loss of a soil element equals the net vertical
outflow of pore water plus the flow to the vertical drains.

\[
\frac{\partial \varepsilon}{\partial t}
= -\frac{\partial}{\partial z}\left( \frac{k_v}{\gamma_w}
\frac{\partial u}{\partial z} \right)
+ \frac{8 k_h}{\gamma_w \, \mu \, D_e^2}\,(u - u_d)
\]

The strain rate on the left comes from the abc-isotache model:

\[
\frac{\partial \varepsilon}{\partial t}
= a \,\frac{\partial \ln \sigma'}{\partial t}
+ \frac{c}{\tau_0} \left( \frac{\sigma'}{\sigma'_{p0}} \right)^{(b-a)/c}
\exp\left( -\frac{\varepsilon_{vp}}{c} \right)
\]

and the effective stress is

\[
\sigma' = \sigma_{tot,0} + \Delta\sigma(t) - u_{hydro} - u
\]

The first term of the strain rate is the direct, reversible strain. The
second is the creep rate. It depends on the state only, so it also acts
while excess pore pressure is present and while no load is applied.

The equations are integrated in time with backward Euler. Each step is a
non-linear system in \( u \), solved with Newton's method.

This is the default, `settings.consolidation = "darcy"`. With
`settings.consolidation = "terzaghi"` the excess pore pressure follows
linear diffusion with a coefficient of consolidation per soil, and the
compression law is applied afterwards to the effective stress that
results. Each step is then one linear solve. See
[Consolidation and vertical drains](consolidation.md).

## Assumptions

1. Strain and flow in the soil are vertical. Water also flows horizontally
   to the drains, as a sink per cell. There is no flow between verticals
   and no lateral deformation.
2. The soil is saturated for the flow calculation. Water and grains are
   incompressible.
3. Darcy's law holds. The permeability is constant or falls with strain
   (`ck`). With Terzaghi consolidation the coefficient of consolidation
   is constant instead, and strain does not act on the pore pressure.
4. All irreversible compression is creep. There is no separate plastic
   strain and no yield condition. Creep starts at \( t = 0 \) from the
   state set by OCR or POP.
5. The parameters \( a \), \( b \), \( c \) are constants of a soil. They
   belong to the chosen strain measure and are never converted.
6. With natural strain the geometry of the cells follows the compression.
   With linear strain the geometry is fixed. With Terzaghi consolidation
   the flow always uses the initial geometry.
7. Drains follow Hansbo's equal-strain solution, with smear and optional
   well resistance. The pressure in the drain is uniform.
8. The stress increase from a load follows the elastic half-space solution
   for the initial geometry. It does not change with settlement, except
   through submergence when that option is on.
9. The initial pore pressure is hydrostatic below the water table and zero
   above it, or follows a piezometric level given per layer base, taken
   as a steady state.
10. The top of a vertical is drained. The bottom is drained or impervious.

What follows from these assumptions for the use of the model is in
[Limitations](../guide/limitations.md).

## Symbols

Units are m, day, kPa and kN/m3. Compression and settlement are positive.
Depth \( z \) is positive downwards from the original surface. The second
column gives the name in the code or in the case file.

| Symbol | Name in code | Unit | Meaning |
|---|---|---|---|
| \( t \) | `t` | day | time |
| \( z \) | `z0` | m | depth below the original surface |
| \( x \) | `x` | m | horizontal position of a vertical |
| \( h_0 \), \( h \) | `h0` | m | initial and current thickness of a cell |
| \( u \) | `u` | kPa | excess pore pressure (the unknown) |
| \( u_{hydro} \) | `u_hydro` | kPa | hydrostatic pore pressure |
| \( u_d \) | `-vacuum` | kPa | pressure in the drain relative to hydrostatic; 0 or minus the vacuum |
| \( \sigma_{tot,0} \) | `sig_tot0` | kPa | initial total vertical stress |
| \( \Delta\sigma(t) \) | `dsig` | kPa | stress increase from the loads |
| \( \sigma' \) | `sig_eff` | kPa | vertical effective stress |
| \( \sigma'_0 \) | | kPa | vertical effective stress at \( t = 0 \) |
| \( \sigma'_{p0} \) | `sigp0` | kPa | preconsolidation stress at \( t = 0 \) |
| OCR | `ocr` | - | overconsolidation ratio, \( \sigma'_{p0} = \text{OCR}\,\sigma'_0 \) |
| POP | `pop` | kPa | pre-overburden pressure, \( \sigma'_{p0} = \sigma'_0 + \text{POP} \) |
| \( \varepsilon \) | `eps` | - | vertical strain, natural or linear |
| \( \varepsilon_{vp} \) | `eps_vp` | - | creep (visco-plastic) strain since \( t = 0 \) |
| \( a \) | `a` | - | reloading and swelling parameter |
| \( b \) | `b` | - | compression parameter |
| \( c \) | `c` | - | creep parameter |
| \( \tau_0 \) | `tau0` | day | reference time, 1 day |
| \( \tau \) | | day | intrinsic time; the creep rate is \( c/\tau \) |
| RR, CR, \( C_\alpha \) | `rr`, `cr`, `c_alpha` | - | NEN-Bjerrum parameters on log10, linear strain |
| \( k_v \), \( k_h \) | `kv`, `kh` | m/day | vertical and horizontal permeability |
| \( c_k \) | `ck` | - | permeability-strain modulus, \( k = k_0\,10^{-\varepsilon/c_k} \); with `ck_natural_strain` the natural strain is used in a linear-strain calculation |
| \( c_v \), \( c_h \) | `cv`, `ch` | m2/day | coefficients of vertical and horizontal consolidation; Terzaghi consolidation only |
| \( m_v \) | `mv` | - | storage of a cell relative to the other soils of the vertical; Terzaghi consolidation only |
| \( \sigma'_y \) | `sig_yield` | kPa | yield stress in the undrained shear strength |
| \( s_u \) | `su` | kPa | undrained shear strength; only for a soil with `shansep` |
| \( S \), \( m \) | `shansep.s`, `shansep.m` | - | SHANSEP strength ratio and exponent |
| \( \gamma_w \) | `GAMMA_W` | kN/m3 | unit weight of water, 9.81 |
| \( \gamma_{unsat} \), \( \gamma_{sat} \) | `gamma_unsat`, `gamma_sat` | kN/m3 | unit weight above and below the water table |
| \( D_e \) | `de()` | m | diameter of the soil cylinder drained by one drain |
| \( \mu \) | `mu()` | - | Hansbo's drain factor, with smear and well resistance |
| \( q \) | `points` of a load | kPa | surface pressure of a strip load |

## References

The publications behind each part of the model are listed on the page of
that part and together in [References](../references.md).
