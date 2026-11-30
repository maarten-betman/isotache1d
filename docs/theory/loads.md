# Loads, stress distribution and submergence

This page describes how the model sets up the initial stresses, how a load on
the surface becomes a stress increase in every cell, how loads are placed in
time, and how the optional submergence correction works. It follows
`crates/core/src/load.rs`, `section.rs` and `column.rs`.

Units are m, day, kPa and kN/m3. Depth \(z\) is positive downwards from the
original surface. Elevation \(y\) is positive upwards. Compression and
settlement are positive.

## The quasi-2D idea

A cross-section is given as polylines in \((x, y)\): the surface and the base
of every layer. Layers may change thickness with \(x\) and may pinch out. The
model solves the cross-section as a row of **verticals**. A vertical is a 1D
column at one position \(x\). It has its own layer thicknesses, its own depth
of the water table and its own cells (see [Numerical method](numerics.md)).

Verticals interact in one way only: the stress increase under a strip load
depends on \(x\). There is no horizontal flow between verticals and no lateral
deformation. Each vertical is an independent 1D problem, and the verticals are
solved in parallel.

At position \(x\) the layer boundaries are interpolated linearly on the
polylines. Beyond the ends of a polyline the first or last value is used. A
layer thinner than \(10^{-6}\) m at \(x\) is dropped from that vertical. Drains
are present in a vertical when \(x_\text{min} \le x \le x_\text{max}\) of the
drain zone.

## Initial stresses

The water table lies at depth

\[
z_w = \max\bigl(y_\text{surface}(x) - y_\text{phreatic},\ 0\bigr)
\]

below the surface of the vertical. A phreatic level above the surface is
treated as a water table at the surface. The model has no free water on top of
the soil.

The initial total vertical stress follows from the unit weights. Soil above
the water table has \(\gamma_\text{unsat}\), soil below it has
\(\gamma_\text{sat}\):

\[
\sigma_{v0}(z) = \int_0^{z} \gamma(\zeta)\, d\zeta ,
\qquad
\gamma = \begin{cases}\gamma_\text{unsat} & \zeta < z_w\\ \gamma_\text{sat} & \zeta \ge z_w\end{cases}
\]

The pore pressure is hydrostatic below the water table and zero above it.
There is no capillary suction:

\[
u_\text{hydro}(z) = \gamma_w \max(z - z_w,\ 0), \qquad \gamma_w = 9.81\ \text{kN/m}^3 .
\]

The initial vertical effective stress is evaluated at the centre of every
cell and has a lower bound of \(10^{-3}\) kPa (`SE_MIN`):

\[
\sigma'_{v0} = \max\bigl(\sigma_{v0} - u_\text{hydro},\ 10^{-3}\bigr).
\]

The initial preconsolidation stress is given per soil, either as an
overconsolidation ratio or as a pre-overburden pressure:

\[
\sigma'_{p0} = \mathrm{OCR}\cdot\sigma'_{v0}
\qquad\text{or}\qquad
\sigma'_{p0} = \sigma'_{v0} + \mathrm{POP}.
\]

The model requires \(\mathrm{OCR} \ge 1\) or \(\mathrm{POP} \ge 0\). A soil has
one of the two, not both.

During the calculation the effective stress in a cell is

\[
\sigma'_v = \max\bigl(\sigma_{v0} + \Delta\sigma(t) - u_\text{hydro} - u,\ 10^{-3}\bigr),
\]

with \(u\) the excess pore pressure and \(\Delta\sigma(t)\) the stress change
by the loads, minus the submergence relief if that option is on.
\(u_\text{hydro}\) keeps its initial value. The water table does not move and a
cell keeps the hydrostatic pressure of its original depth.

!!! note
    Creep starts at \(t = 0\) from the initial state. A column without load
    therefore settles slightly. This is intended; see
    [Compression and creep](constitutive.md).

## Strip loads

### Definition

A strip load is a surface pressure \(q(x)\) in kPa, given as a polyline of
\((x, q)\) points with non-decreasing \(x\). Between the points \(q\) is linear.
Outside the first and last point \(q = 0\). Two points with the same \(x\) make
a vertical edge. A uniform strip has two points with the same \(q\). An
embankment is a trapezoid with \(q = 0\) at the toes. Negative \(q\) is
unloading.

The load acts on the original surface, \(z = 0\), and extends without limit in
the direction normal to the cross-section (plane strain).

### Stress distribution with depth

The subsoil is treated as a homogeneous, isotropic, linear elastic half-space
for this purpose only. Boussinesq (1885) gave the stresses under a point load
on such a half-space. Flamant (1892) derived the plane-strain case of a line
load from it. For a vertical line load \(p\) (kN/m) on the surface, the
vertical stress at horizontal distance \(r\) and depth \(z\) is

\[
\sigma_z = \frac{2p}{\pi}\,\frac{z^3}{(r^2 + z^2)^2}.
\]

This result does not contain the elastic constants. The stress increase under
a strip load is the integral of this expression over the load:

\[
\Delta\sigma_z(x, z) = \frac{2}{\pi}\int q(\xi)\,\frac{z^3}{\bigl((x-\xi)^2 + z^2\bigr)^2}\, d\xi .
\]

The code evaluates the integral in closed form for every linear segment of the
polyline. Take a segment from \((x_1, q_1)\) to \((x_2, q_2)\) with slope
\(m = (q_2 - q_1)/(x_2 - x_1)\). Write \(r = x - \xi\), \(r_1 = x - x_1\),
\(r_2 = x - x_2\), and let \(q_x = q_1 + m\,(x - x_1)\) be the segment load
extrapolated to the position of the vertical. Then \(q(\xi) = q_x - m\,r\) and
the contribution of the segment is

\[
\Delta\sigma_z = \frac{2}{\pi}\Bigl[\, q_x\,\bigl(f(r_1) - f(r_2)\bigr) - m\,\bigl(g(r_1) - g(r_2)\bigr) \Bigr]
\]

with the two antiderivatives

\[
f(r) = \frac{1}{2}\left[\arctan\frac{r}{z} + \frac{r z}{r^2 + z^2}\right],
\qquad
g(r) = -\frac{z^3}{2\,(r^2 + z^2)} .
\]

The first term is the uniform part of the segment and the second term is the
triangular part. The total is the sum over all segments. Segments with
\(x_2 \le x_1\) (vertical edges) contribute nothing.

For a uniform strip this is the textbook result. Under the centre of a strip
of width \(2b\) it reduces to

\[
\frac{\Delta\sigma_z}{q} = \frac{\alpha + \sin\alpha}{\pi}, \qquad \alpha = 2\arctan\frac{b}{z},
\]

which gives 0.818 at \(z = b\). Poulos and Davis (1974) collect these
solutions for uniform and triangular strips in the angle notation. The code
does not use the angle form; it uses \(f\) and \(g\) above, which are the same
integrals.

The unit tests in `load.rs` check three things: the centre-line formula above
to \(10^{-10}\) kPa for \(q = 100\) kPa; a trapezoid against a midpoint-rule
integration of the line-load solution with 200 000 intervals, to
\(10^{-4}\) kPa at five points; and the limits. At \(z = 10^{-3}\) m the
function returns the surface pressure to \(10^{-2}\) kPa, and a strip of
\(2\cdot10^{6}\) m width gives no reduction with depth to \(10^{-3}\) kPa at
\(z = 20\) m.

### How the model uses it

For a vertical at \(x\), the stress increase of a load is computed once, at the
initial depth \(z_0\) of every cell centre:

\[
\Delta\sigma_i = \Delta\sigma_z(x, z_{0,i}) .
\]

This vector is the full value of a **stage**. It does not change during the
calculation. Loads are superposed: the total stress change is the sum over the
stages, each multiplied by the fraction that is in place (next section).

Only the vertical stress is used. The horizontal and shear stresses of the
elastic solution play no role in the model.

## Uniform loads on a single column

A single column can also be loaded without spreading. `Model::add_uniform_load`
and `add_uniform_ramp` in the Rust API apply the same \(\Delta\sigma\) to every
cell. This is the 1D case of a load of infinite extent, as in an oedometer or
under a wide fill.

A case file has strip loads only. A strip that is much wider than the layers
are deep gives the same result. The test `wide_load_matches_1d` checks this:
a strip of \(2\cdot10^{6}\) m width reproduces the settlement of the uniform
load to a relative difference below \(10^{-4}\) at 100 and 3000 days.

## Staged construction and ramps

Every load is one stage with a start time \(t_\text{start}\) and an end time
\(t_\text{end}\). The fraction of the stage that is in place at time \(t\) is

\[
\phi(t) = \begin{cases}
0 & t \le t_\text{start}\\[2pt]
\dfrac{t - t_\text{start}}{t_\text{end} - t_\text{start}} & t_\text{start} < t < t_\text{end}\\[6pt]
1 & t \ge t_\text{end}
\end{cases}
\]

and the stress change by the loads is
\(\Delta\sigma_i(t) = \sum_s \phi_s(t)\,\Delta\sigma_{i,s}\).

A load without `t_end` is an instant stage, \(t_\text{end} = t_\text{start}\).
Its factor is 0 for \(t \le t_\text{start}\) and 1 for \(t > t_\text{start}\).

The time integration is backward Euler, so the load of a step is evaluated at
the end of the step, \(t_\text{new}\). The time loop puts a break point on
every stage start and stage end. Together these two rules give the following
behaviour:

- A load applied at time \(T\) is not present in any step that ends at or
  before \(T\). It first acts in the step that starts at \(T\). The record at
  \(t = T\) shows the state just before the load.
- An instant load acts in full in the first step after \(T\). That step has
  the length of the first time step `dt0`.
- During a ramp the time step is at most 1/20 of the ramp duration. The load
  increases in at least 20 steps.
- A ramp of zero length gives exactly the same result as an instant load (test
  `zero_length_ramp_is_step`).

A staged embankment is a list of loads with increasing `time`. Unloading is a
stage with negative \(q\). The model does not check that the total load stays
positive.

## Submergence

### Physics

Fill that settles below the water table loses weight. A metre of fill above
the water table weighs \(\gamma_\text{unsat}\). Below the water table it weighs
\(\gamma_\text{sat}\) and is lifted by \(\gamma_w\). The same holds for natural
soil that starts above the water table and sinks into it. The total stress on
everything below is reduced by

\[
w = \gamma_\text{unsat} - (\gamma_\text{sat} - \gamma_w)
\]

per metre of material that has passed the water table. For a fill with
\(\gamma_\text{unsat} = 18\) and \(\gamma_\text{sat} = 20\) kN/m3 this is
7.81 kPa per metre. With large settlements the effect is not small: the load
decreases as the settlement increases, and the final settlement is smaller
than without the correction.

Soil that starts below the water table is not part of the correction. Its
stress state is already described by the initial effective stress and the
excess pore pressure.

The option is off by default (`submergence = false`). MSettle has a comparable option
("accurate submerging" in the manual benchmark 3-4); see
[MSettle manual benchmarks](../validation/msettle.md) for what was compared.
MSettle's approximate submerging, which starts from the final settlement, is
not implemented.

### The rule in the code

The water table stays at its initial level. Two kinds of material can
submerge.

**Fill.** A load takes part only if it has a `fill` entry with
\(\gamma_\text{unsat}\) and \(\gamma_\text{sat}\). Its height at the vertical is

\[
H = \frac{q(x)}{\gamma_\text{unsat}}
\]

times the fraction \(\phi(t)\) that is in place. Note that \(q(x)\) is the
surface pressure at the vertical, not the spread stress. A load without `fill`
keeps its weight whatever the settlement. The fill lifts are stacked in the
order of the load list. A stage with negative height removes fill from the top
of the stack. The base of the first lift starts \(z_w\) above the water table,
so with surface settlement \(s\) the submerged height of a lift with base at
height \(B\) above the original surface is

\[
h_\text{sub} = \min\bigl(\max(s - z_w - B,\ 0),\ H\bigr).
\]

The fill itself does not compress.

**Soil above the water table.** A cell with an initial dry part \(d_0\) (the
part of its thickness above the water table) is treated in the same way. Let
\(s_\text{bot}\) be the settlement of the bottom of the cell, which is the sum
of the compression of all cells below it, and \(D\) the initial height of the
cell bottom above the water table (zero for the cell that contains the water
table). The dry part compresses with the cell, \(d = d_0\, h/h_0\). Then

\[
h_\text{sub} = \min\bigl(\max(s_\text{bot} - D,\ 0),\ d\bigr).
\]

**Relief.** The relief \(r_i\) of cell \(i\) is the sum of \(w\,h_\text{sub}\)
over the fill lifts and over the soil cells above cell \(i\):

\[
r_i = \sum_{k\ \text{above}\ i} w_k\, h_{\text{sub},k},
\qquad
\Delta\sigma_i = \sum_s \phi_s(t)\,\Delta\sigma_{i,s} - r_i .
\]

The relief is not spread with depth or sideways. It acts in full on every cell
of the same vertical below the submerged material, also under a narrow load
whose stress increase does spread. Each vertical computes its own relief from
its own settlement.

### Why the relief is solved together with the excess pore pressure

The relief depends on the settlement, and the settlement depends on the
effective stress, which contains the relief. Within one time step this is a
fixed-point problem on top of the consolidation equations.

An earlier version of the code recomputed the relief from the current iterate
in every Newton iteration but left it out of the Jacobian, in the same way as
geometry and permeability. That is a fixed-point iteration on the relief. It
fails when the relief changes strongly with settlement. MSettle benchmark 3-4
has unit weights that take away 80 kPa per metre of settlement; with the
relief frozen in the Jacobian, Newton did not converge on it and the run ended
with `NoConvergence` (`benchmarks/README.md`).

The model therefore treats the relief as a second unknown next to \(u\). One
Newton step solves the storage equation and the relief equation
\(r = R(\text{settlement}(u, r))\) together. Only items that are partly
submerged make the relief depend on the settlement (an item that is fully dry
or fully submerged has a constant contribution), and there are rarely more
than two of those. The coupling is therefore a low-rank addition to the
tridiagonal matrix. [Numerical method](numerics.md#submergence-coupling) gives
the equations. A step converges when the change of \(u\) is below
\(10^{-9}\) kPa and the gap between the relief in use and the relief of the
iterate is below \(10^{-7}\) kPa.

With submergence off, none of this code runs and the results are bit-for-bit
those of the plain solver.

### Checks

`crates/core/tests` holds two closed-form checks, `submerged_fill` and
`submerged_crust`, and the MSettle benchmarks with submerging. The numbers are
on the [validation pages](../validation/index.md). The section test
`submergence_reduces_settlement` checks the sign only: with a 90 kPa fill the
settlement with submergence is smaller under the crest, under the slope and,
by a smaller amount, beyond the toe.

## Fill placed to a level

A design gives the top of the fill at a time, not an amount of fill. With
\(y_0(x)\) the original surface, \(s(x, t)\) its settlement and
\(T(x)\) the thickness of the fill, the top is at

\[ y_{top}(x, t) = y_0(x) - s(x, t) + T(x) \]

A load with `level` asks for \(y_{top}(x, t_L) = L(x)\), so

\[ T(x) = \max\bigl(0,\; L(x) - y_0(x) + s(x, t_L)\bigr) \]

The settlement depends on \(T\). The program starts with \(s = 0\),
runs the section, reads \(s(x, t_L)\) at a row of points, sets \(T\)
and runs again, until \(s\) changes less than 1 mm between two runs. A
metre of fill more gives less than a metre of settlement more, so the
iteration converges; if it has not after 40 runs the case is refused.

The thickness becomes load with the unit weights of the fill. With
\(d\) the depth of water above the original surface (zero on land):

\[ q_{wet} = (\gamma_{sat} - \gamma_w) \min(T, d), \qquad q_{dry} = \gamma_{unsat} \max(T - d, 0) \]

\(q_{wet}\) is a load without `fill`: the model has no free water, so
fill placed in water loads the soil with its submerged weight. \(q_{dry}\)
is a load with `fill`, which loses weight when it settles below the water
level (see [Submergence](#submergence)). The load in place at the start
of a stage is read back as thickness the same way, and the stage places
the difference: the part in water first when it adds fill, last when it
takes fill away.

Checks (`crates/core/tests/levels.rs`): the top is at its level in a
separate run of the loads that were found; on a wide fill the thickness
is the root that a bisection on plain runs finds; fill in water has its
submerged weight; a second stage takes fill away.

## What is not modelled

- **Fixed stress distribution.** \(\Delta\sigma_i\) is computed once, for the
  original geometry and the initial cell depths. It does not change when the
  layers compress, in natural strain as well as in linear strain.
- **Homogeneous elastic half-space.** The distribution ignores layering, the
  stiff base under the soft layers, non-linearity and yielding. A rigid base
  at shallow depth concentrates the stress under the load compared with the
  half-space solution; the model does not account for that.
- **Flexible load.** The fill is a pressure on the surface. Arching in the
  fill, a stiff embankment or a load-transfer platform are not modelled, and
  the load does not redistribute when the surface settles unevenly.
- **No lateral deformation.** Each vertical compresses one-dimensionally.
  Horizontal squeezing under the slopes, the immediate undrained (shear)
  settlement and heave beyond the toe are absent.
- **No horizontal flow between verticals.** Horizontal flow exists only
  towards the drains, inside a vertical.
- **Buoyancy only through the submergence rule.** The water table is fixed.
  The rule covers fill with a `fill` entry and soil that starts above the
  water table. Extra fill that is placed to keep the crest at level is not
  added by the model; it has to be given as a load. The relief is not spread,
  and the fill height follows from the surface pressure at the vertical.
- **Plane strain.** Loads are strips of infinite length. There are no
  circular or rectangular loads and no end effects.

## References

Boussinesq, J. (1885). *Application des potentiels à l'étude de l'équilibre et
du mouvement des solides élastiques*. Gauthier-Villars, Paris.

Flamant, A. (1892). Sur la répartition des pressions dans un solide
rectangulaire chargé transversalement. *Comptes Rendus de l'Académie des
Sciences*, 114, 1465 (first page; the page range was not checked).

Poulos, H. G. and Davis, E. H. (1974). *Elastic Solutions for Soil and Rock
Mechanics*. Wiley, New York.
