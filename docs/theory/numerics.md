# Numerical method

This page describes how one vertical is discretised and solved. It follows
`crates/core/src/column.rs` and the creep increment in
`crates/core/src/material.rs`. The physics is on the pages
[Compression and creep](constitutive.md),
[Consolidation and vertical drains](consolidation.md) and
[Loads, stress distribution and submergence](loads.md).

In short: cells in depth, backward Euler in time, one Newton iteration per
time step for the excess pore pressure of all cells, a tridiagonal matrix
solved with the Thomas algorithm, and a time step that grows geometrically.

The page describes the default consolidation model, Darcy. The step of the
Terzaghi consolidation model is linear and is described in
[The Terzaghi step](#the-terzaghi-step). Cells, time grid, output and
errors are the same for both.

## Cells

Every layer of a vertical is divided into cells of equal thickness. With
target cell size `dz` and layer thickness \(H\), the layer gets

\[
n = \max\bigl(\lceil H/\mathrm{dz}\rceil,\ 1\bigr)
\]

cells of thickness \(h_0 = H/n\). Cells never span a layer boundary, and a
cell is never thicker than `dz`. A vertical may have at most \(10^6\) cells.

All quantities are stored at the cell centre: the initial stresses, the
excess pore pressure \(u\) (the unknown), the effective stress, the strain
\(\varepsilon\) and the creep strain \(\varepsilon_{vp}\). The method is a
cell-centred finite volume method: the equation of a cell is its water
balance.

## Backward Euler and the residual of a cell

Take a step from \(t\) to \(t_\text{new} = t + \Delta t\). All terms are
evaluated at \(t_\text{new}\) (backward Euler). For a trial value \(u_i\) the
effective stress of cell \(i\) is

\[
\sigma'_i = \max\bigl(\sigma_{v0,i} + \Delta\sigma_i(t_\text{new}) - u_{\text{hydro},i} - u_i,\ 10^{-3}\bigr).
\]

The constitutive model returns the strain increment of the step,
\(\Delta\varepsilon_i(\sigma'_i, \Delta t)\), and its derivative
\(\partial\Delta\varepsilon_i/\partial\sigma'_i\). The volume of water that the
cell loses in the step, per unit area, is

\[
\Delta V_i = \begin{cases}
h_0\,\Delta\varepsilon_i & \text{linear strain}\\[2pt]
h_\text{old}\,\bigl(1 - e^{-\Delta\varepsilon_i}\bigr) & \text{natural strain}
\end{cases}
\]

with \(h_\text{old} = h_0\,e^{-\varepsilon_i}\) the thickness at the start of
the step. The natural-strain expression is the exact volume change of the
step, not a linearisation.

The water balance of the cell is the residual

\[
F_i = \frac{\Delta V_i}{\Delta t}
 - T_{i-\frac12}\,(u_i - u_{i-1})
 - T_{i+\frac12}\,(u_i - u_{i+1})
 - S_i\,(u_i - u_{\text{drain}})
 = 0 .
\]

The transmissibility between two cells is the harmonic combination of the two
half cells,

\[
T_{i+\frac12} = \frac{2}{\gamma_w\left(\dfrac{h_i}{k_{v,i}} + \dfrac{h_{i+1}}{k_{v,i+1}}\right)} ,
\]

so that layered soil is handled correctly at a layer boundary. The top of the
column is always drained (\(u = 0\) at the surface), which gives a half-cell
term \(T = 2k_{v,1}/(\gamma_w h_1)\) and \(u_0 = 0\). The bottom is either
drained in the same way or impervious (no term).

The drain sink is \(S_i = 8 k_{h,i}\,h_i / (\gamma_w\,\mu_i\,D_e^2)\) for cells
above the drain tip, once \(t_\text{new}\) is past the installation time, and
zero otherwise; \(u_\text{drain}\) is minus the vacuum. See
[Consolidation and vertical drains](consolidation.md).

In linear strain \(h_i = h_0\). In natural strain \(h_i\) is the deformed
thickness at the iterate, \(h_\text{old}\,e^{-\Delta\varepsilon_i}\), in the
transmissibilities and in the sink. With the optional permeability-strain
relation the permeabilities are \(k = k_0\,10^{-\varepsilon/c_k}\) with the
strain at the iterate.

## Newton iteration

The residual is non-linear in \(u\) through \(\Delta V_i\). Each step is solved
with Newton's method. The start value is \(u\) of the previous step.

The matrix is \(A = -\partial F/\partial u\). Because
\(\partial\sigma'_i/\partial u_i = -1\),

\[
A_{ii} = \frac{1}{\Delta t}\frac{\partial \Delta V_i}{\partial \sigma'_i}
 + S_i + T_{i-\frac12} + T_{i+\frac12},
\qquad
A_{i,i\pm1} = -T_{i\pm\frac12},
\]

with \(\partial\Delta V_i/\partial\sigma'_i = h_i\,\partial\Delta\varepsilon_i/\partial\sigma'_i\).
The matrix is tridiagonal, with a positive diagonal and non-positive
off-diagonals, and it is diagonally dominant. The system \(A\,\delta u = F\) is
solved with the Thomas algorithm (Gaussian elimination for a tridiagonal
matrix, without pivoting), which costs a number of operations proportional to
the number of cells. Then \(u \leftarrow u + \delta u\).

Three details matter.

**Frozen geometry and permeability.** The thicknesses \(h_i\) and the
permeabilities in \(T\) and \(S\) are computed from the current iterate and
then held fixed within the iteration: their derivatives to \(u\) are not in
\(A\). They are refreshed in the next iteration. The converged solution
satisfies the full non-linear residual; only the convergence rate is affected.

**Cap on \(u\).** After the update, \(u_i\) is limited to
\(\sigma_{v0,i} + \Delta\sigma_i - u_{\text{hydro},i} - 10^{-3}\), so the
effective stress of the next iterate is at least \(10^{-3}\) kPa.

**Convergence.** The iteration stops when the largest change of \(u\) in any
cell, after the cap, is below \(10^{-9}\) kPa. This is an absolute tolerance.
With submergence on, the relief must also be within \(10^{-7}\) kPa of the
relief that belongs to the iterate (see below). At most 60 iterations are
made. If the change is not a finite number, or 60 iterations are not enough,
the step fails.

**State is committed only on convergence.** The iteration works on local
copies. When it converges, the strain increment is evaluated once more at the
converged \(u\), and \(\varepsilon\), \(\varepsilon_{vp}\), \(\sigma'\) and
\(u\) of all cells are updated. A failed step leaves the model untouched.

## The implicit creep increment

The creep rate of the abc-isotache model is

\[
\dot\varepsilon_{vp} = \frac{c}{\tau_0}\left(\frac{\sigma'}{\sigma'_{p0}}\right)^{\beta}
 \exp\left(-\frac{\varepsilon_{vp}}{c}\right),
\qquad \beta = \frac{b-a}{c},
\]

with \(\tau_0 = 1\) day. The creep increment \(x\) of a step is also taken
implicitly, with the stress and the creep strain at the end of the step:

\[
x = \Delta t\,\frac{c}{\tau_0}\left(\frac{\sigma'}{\sigma'_{p0}}\right)^{\beta}
 \exp\left(-\frac{\varepsilon_{vp} + x}{c}\right).
\]

Here \(\varepsilon_{vp}\) is the creep strain at the start of the step. Put
\(y = x/c\). Then \(y\,e^{y} = e^{l}\), and after taking the logarithm

\[
y + \ln y = l,
\qquad
l = \ln\frac{\Delta t}{\tau_0} + \beta\,\ln\frac{\sigma'}{\sigma'_{p0}} - \frac{\varepsilon_{vp}}{c} .
\]

The solution is \(y = W(e^{l})\), with \(W\) the principal branch of the
Lambert W function (Corless et al., 1996). The code never forms \(e^{l}\). The
function `lambert_w_exp` solves the equation for \(v = \ln y\),

\[
e^{v} + v = l ,
\]

with Newton's method, \(v \leftarrow v - (e^{v} + v - l)/(e^{v} + 1)\). The
start value is \(v = l\) for \(l < 0\) and \(v = \ln(1 + l)\) otherwise. The
iteration stops when the change is below \(10^{-14}(1 + |v|)\), with at most
60 iterations. A unit test checks \(|y + \ln y - l| < 10^{-9}(1 + |l|)\) for
\(l\) from \(-50\) to \(700\).

The strain increment of the step and its derivative are then

\[
\Delta\varepsilon = a \ln\frac{\sigma'}{\sigma'_\text{old}} + c\,y,
\qquad
\frac{\partial\Delta\varepsilon}{\partial\sigma'} = \frac{a}{\sigma'} + \frac{c\,y}{1+y}\,\frac{\beta}{\sigma'} ,
\]

where the second term uses \(dy/dl = y/(1+y)\). With \(c = 0\) the creep part
is skipped. A unit test compares this derivative with a central difference
(relative difference below \(10^{-6}\)).

### Why not an explicit rate

An explicit scheme would take \(x = \Delta t\,\dot\varepsilon_{vp}\) with the
rate at the trial stress. The exponent \(\beta\) is large: for the peat of the
example case \(\beta = (0.30 - 0.03)/0.02 = 13.5\). When a load step takes the
stress from below to well above the preconsolidation stress, for example
\(\sigma'/\sigma'_{p0} = 5\), the rate is \(5^{13.5} \approx 3\cdot10^{9}\)
times \(c/\tau_0\). Multiplied by any practical time step this is a creep
increment of many times the layer thickness. With smaller \(c\) or a larger
stress ratio the power overflows double precision. Newton also passes through
trial stresses that are far from the solution, so the problem does not need an
extreme case to appear.

The implicit increment does not have this problem. For large \(l\),
\(y \approx l - \ln l\): the increment grows with the logarithm of the rate,
which is the behaviour of the isotache model itself (strain is linear in
\(\ln t\) and \(\ln \sigma'\)). The increment is defined and smooth for every
\(l\), and the Newton iteration for \(u\) receives a bounded, consistent
derivative.

## Time grid

`run` takes four numbers: the end time and the time-grid parameters `dt0`
(first step), `growth` (ratio of successive steps, \(\ge 1\)) and `dt_max`
(largest step). The case file defaults are `dt0 = 0.01` day,
`growth = 1.15` and `dt_max = 250` day.

**Break points.** The start and end time of every load stage, the drain
installation time and the end time are break points. The time loop steps
exactly onto every break point; the last step before a break point is
shortened to fit.

**Geometric growth.** After every break point the step restarts at `dt0`.
Each following step is `growth` times the previous one, up to `dt_max`. A new
load or new drains are therefore always met with small steps.

**Ramp cap.** While a load ramp is in progress, the step is at most 1/20 of
the ramp duration. If several ramps overlap, the smallest cap holds. The cap
also limits `dt0`.

**Load timing.** The load of a step is evaluated at its end. A load applied at
\(T\) first acts in the step that starts at \(T\); see
[Loads](loads.md#staged-construction-and-ramps).

**Step halving.** If the Newton iteration of a step fails, the step is redone
as two half steps, and each half is halved again if needed, up to 30 levels
(a factor \(2^{30}\)). If that is not enough, the run stops with
`NoConvergence { t }`, where `t` is the start of the step that failed. The
halving does not change the grid of the following steps, and one record is
stored per full step.

With the defaults, a run to 10 000 days with one instant load at \(t = 0\)
reaches `dt_max` after 73 steps, at about 1800 days, and takes 106 steps in
total.

## Natural strain geometry

With natural strain the thickness of a cell is \(h = h_0\,e^{-\varepsilon}\).
The deformed thickness enters the calculation in four places: the volume
change of the step (exact, as given above), the transmissibilities between
cells (the drainage path shortens), the drain sink (proportional to \(h\)),
and the settlement, \(\sum_i (h_{0,i} - h_i)\).

With linear strain \(h = h_0(1 - \varepsilon)\) is used for the settlement
only. The flow terms keep the initial geometry.

Two things keep their initial geometry in both cases: the stress increase of
the loads, computed for the initial cell depths, and the depth used for the
drain (tip depth and well resistance), which is the initial depth \(z_0\) of
the cell.

## Submergence coupling

With `submergence` on, the total stress of cell \(i\) is reduced by a relief
\(r_i\) that depends on the settlement ([Loads](loads.md#submergence)). The
relief is an unknown next to \(u\). Write \(R(u, r)\) for the relief that
follows from the cell thicknesses at the iterate. The two sets of equations
are

\[
F(u, r) = 0, \qquad r - R(u, r) = 0 .
\]

Let \(D = \mathrm{diag}(\partial\Delta V_i/\partial\sigma'_i)\). The effective
stress depends on \(u_i + r_i\), so the linearised storage equation is

\[
A\,\delta u + \frac{D}{\Delta t}\,\delta r = F .
\]

Only partly submerged items make \(R\) change. Item \(k\) (a fill lift or a
soil cell) has a weight change \(w_k\) per metre and acts on all cells from
index \(m_k\) down. Its submerged height changes with the compression of the
cells below it, \(-\sum_{j \ge m_k} D_{jj}\,(\delta u_j + \delta r_j)\). With
the \(n \times p\) matrices

\[
G_{ik} = \begin{cases} w_k & i \ge m_k\\ 0 & i < m_k\end{cases},
\qquad
N_{ik} = \begin{cases} D_{ii} & i \ge m_k\\ 0 & i < m_k\end{cases}
\]

the linearised relief equation is

\[
\delta r + G N^{T} (\delta u + \delta r) = R - r .
\]

Here \(p\) is the number of partly submerged items. Eliminating \(\delta r\)
gives

\[
\Bigl[A - \tfrac{1}{\Delta t} D\,G\,K\,N^{T}\Bigr]\,\delta u
 = F - \tfrac{1}{\Delta t} D\,(I + G N^{T})^{-1}(R - r),
\qquad K = (I_p + N^{T} G)^{-1} .
\]

The matrix is the tridiagonal \(A\) plus a term of rank \(p\). It is solved
with the Woodbury identity (Woodbury, 1950; see Hager, 1989, for a survey):
for \(U = \tfrac{1}{\Delta t} D\,G\,K\) and \(Z = A^{-1}U\),

\[
(A - U N^{T})^{-1} b = y + Z\,(I_p - N^{T} Z)^{-1} N^{T} y, \qquad y = A^{-1} b .
\]

The same identity gives \((I + G N^{T})^{-1} = I - G K N^{T}\). The cost is one
Thomas factorisation, \(p + 1\) tridiagonal solves and a few dense
\(p \times p\) solves (Gaussian elimination with partial pivoting). In
practice \(p\) is one or two. Then
\(\delta r = (I + G N^{T})^{-1}(R - r - G N^{T}\delta u)\), and both \(u\) and
\(r\) are updated.

At the start of a step \(r\) is the relief of the committed state with the
fill of \(t_\text{new}\). The step converges when \(\max|\delta u| < 10^{-9}\)
kPa and \(\max|R - r| < 10^{-7}\) kPa. A singular \(p \times p\) system fails
the step, which then is halved like any other failed step.

The Jacobian of the relief is approximate in two respects: the dry part of a
soil cell is scaled with the cell thickness in \(R\) but treated as constant
in \(N\), and an item that changes between dry, partly submerged and fully
submerged changes the set of columns from one iteration to the next. Neither
changes the converged solution.

With `submergence` off, the plain Thomas solve is used and the code path of
this section is not executed.

## The Terzaghi step

With `settings.consolidation = "terzaghi"` a step has two parts
(`step_terzaghi` and `commit_terzaghi` in `column.rs`). The equations are on
[Consolidation and vertical drains](consolidation.md#the-terzaghi-consolidation-model).

1. **Pore pressure.** The backward Euler equation of cell \(i\) is

    \[
    \Bigl(\frac{m_{v,i} h_{0,i}}{\Delta t} + \sum_j T_{ij} + S_i\Bigr) u_i
    - \sum_j T_{ij}\, u_j
    = \frac{m_{v,i} h_{0,i}}{\Delta t}\,\bigl(u_i^\text{old} + \Delta\sigma_i^\text{step}\bigr)
    + S_i\, u_d .
    \]

    The matrix is tridiagonal with a positive diagonal and non-positive
    off-diagonals. It does not depend on \(u\) or on the strain, so one
    Thomas solve gives \(u\) at \(t_\text{new}\). There is no iteration,
    no convergence test and no step halving. \(\Delta\sigma_i^\text{step}\)
    is the total stress of the cell at \(t_\text{new}\) minus the value
    stored at the end of the previous step.
2. **Strain.** Each cell gets the strain increment of the compression law
   at \(\sigma'_i = \max(\sigma_{v0,i} + \Delta\sigma_i - u_{\text{hydro},i} - u_i,\ 10^{-3})\),
   with the implicit creep increment of
   [The implicit creep increment](#the-implicit-creep-increment). The state
   is stored. The strain is not used in part 1 of this or any later step.

The cell thickness in \(T\) and \(S\) is \(h_0\), with both strain
measures.

With `submergence` on, the total stress depends on the settlement through
the relief, so part 1 is no longer linear. \(u\) and the relief are then
solved together with the Newton step of
[Submergence coupling](#submergence-coupling). The matrix \(A\) is the
constant matrix above. The storage that multiplies the relief is
\(m_v h_0/\Delta t\), and the change of the cell thicknesses with \(u\)
comes from the compression law. A step that does not converge in 60
iterations is halved.

The Darcy step is not changed by this option: with
`settings.consolidation = "darcy"` the results are bit-for-bit those of
before.

## Output between steps

The time grid is set by the load history and the grid parameters only. Output
times do not change it. A value at an output time is interpolated linearly
between the two records around it. The same holds for cell profiles: every
cell quantity (current depth, \(u\), \(\sigma'\), \(\varepsilon\),
\(\varepsilon_{vp}\)) is interpolated linearly between the two steps around
the requested time.

Two consequences:

- Adding or removing output times does not change any result.
- Late in a run the steps are long (up to `dt_max`), and settlement is closer
  to linear in \(\ln t\) than in \(t\). Linear interpolation inside a long
  step then gives a value that is slightly too small. An output time that
  coincides with a break point (for example the end time) is not interpolated.

A record holds the time, the settlement, the largest excess pore pressure and
the average excess pore pressure, weighted with the initial cell thickness.

## Errors

The core does not panic on user input. Functions that take input return
`Result<_, Error>` with two variants:

- `InvalidInput(message)`: the input is outside what the model accepts. The
  message names the item and the rule. All numbers are checked before a run
  starts (finite, sign, ordering such as \(0 < a < b\), `growth >= 1`, output
  times not beyond the end time).
- `NoConvergence { t }`: step halving was exhausted in the step that starts
  at `t`.

In Python these become `ValueError` and `RuntimeError`.

## Convergence study

The script `docs/scripts/numerics_convergence.py` measures the discretisation
error on Terzaghi's problem (Terzaghi, 1943): a 5 m layer, drained at the top
and impervious at the base, with an instant uniform load. It uses the public
Python package, so the full solver is exercised.

Set-up: linear strain, \(a = 0.01\), \(c = 0\), \(k_v = 10^{-4}\) m/day, POP
\(10^6\) kPa (elastic). A 0.1 m cap with a submerged weight of 100 kPa and a
clay with \(\gamma_\text{sat} = \gamma_w\) give a uniform initial effective
stress of 100 kPa in the clay. The cap is stiff and permeable
(\(k_v = 10^{3}\) m/day), so it acts as the drained boundary. The load is
0.01 kPa, so the stiffness \(\sigma'/a\) changes by a factor \(10^{-4}\) at
most and \(c_v = k_v\,\sigma'/(\gamma_w\,a) = 0.1019\) m2/day is constant.
\(T_v = 1\) corresponds to 245.3 days.

The measure is the average excess pore pressure in the clay divided by the
load, \(\bar u/q\), at \(T_v\) = 0.05, 0.2 and 0.8. The series solution gives
0.7477, 0.4959 and 0.1126. Each run ends at the time of interest, so no
interpolation is involved. The tables give model minus exact.

**Cell size.** The time grid is very fine (`dt0 = 0.001`,
`growth = 1.00002`), so the error of the cells remains.

| dz [m] | cells in the clay | \(T_v\) = 0.05 | \(T_v\) = 0.2 | \(T_v\) = 0.8 |
|---:|---:|---:|---:|---:|
| 1.0 | 5 | +1.40e-02 | +6.62e-03 | +2.77e-03 |
| 0.5 | 10 | +3.22e-03 | +1.63e-03 | +6.81e-04 |
| 0.25 | 20 | +7.92e-04 | +4.03e-04 | +1.63e-04 |
| 0.1 | 50 | +1.26e-04 | +6.09e-05 | +1.86e-05 |
| 0.05 | 100 | +3.16e-05 | +1.21e-05 | -2.09e-06 |
| 0.025 | 200 | +7.97e-06 | -5.65e-08 | -7.25e-06 |

Halving the cell size divides the error by about four: the scheme is second
order in space. Below about \(10^{-5}\) the remaining error of the time grid
shows. With 20 cells over the drainage length the error is below 0.001.

**Growth factor.** Fine cells (`dz = 0.025`), `dt0 = 0.01`, no `dt_max`.

| growth | steps to \(T_v\) = 0.8 | \(T_v\) = 0.05 | \(T_v\) = 0.2 | \(T_v\) = 0.8 |
|---:|---:|---:|---:|---:|
| 2.0 | 15 | +7.57e-03 | +1.75e-02 | +4.87e-02 |
| 1.5 | 23 | +5.52e-03 | +1.18e-02 | +3.43e-02 |
| 1.3 | 34 | +3.54e-03 | +8.45e-03 | +2.51e-02 |
| 1.15 | 58 | +2.05e-03 | +4.64e-03 | +1.40e-02 |
| 1.05 | 142 | +7.77e-04 | +1.71e-03 | +5.17e-03 |
| 1.02 | 302 | +3.38e-04 | +7.09e-04 | +2.14e-03 |
| 1.01 | 532 | +1.87e-04 | +3.62e-04 | +1.09e-03 |

The error is proportional to `growth - 1` for small values: backward Euler is
first order in time, and on a geometric grid the step is a fixed fraction of
the elapsed time. The error is positive: the model lags behind the exact
solution, as expected from backward Euler.

**First step.** Fine cells, `growth = 1.15`, no `dt_max`.

| dt0 [day] | steps to \(T_v\) = 0.8 | \(T_v\) = 0.05 | \(T_v\) = 0.2 | \(T_v\) = 0.8 |
|---:|---:|---:|---:|---:|
| 10 | 10 | +1.95e-02 | +1.80e-02 | +2.35e-02 |
| 1 | 25 | +4.18e-03 | +5.95e-03 | +1.46e-02 |
| 0.1 | 41 | +2.28e-03 | +4.86e-03 | +1.39e-02 |
| 0.01 | 58 | +2.05e-03 | +4.64e-03 | +1.40e-02 |
| 0.001 | 74 | +2.07e-03 | +4.63e-03 | +1.37e-02 |
| 0.0001 | 91 | +2.04e-03 | +4.67e-03 | +1.42e-02 |

Once `dt0` is small compared with the time of interest it has no further
influence. The error is set by `growth`.

**Largest step.** Fine cells, `dt0 = 0.01`, `growth = 1.15`.

| dt_max [day] | steps to \(T_v\) = 0.8 | \(T_v\) = 0.05 | \(T_v\) = 0.2 | \(T_v\) = 0.8 |
|---:|---:|---:|---:|---:|
| 250 | 58 | +2.05e-03 | +4.64e-03 | +1.40e-02 |
| 20 | 58 | +2.05e-03 | +4.64e-03 | +1.31e-02 |
| 5 | 78 | +2.05e-03 | +4.38e-03 | +5.01e-03 |
| 2 | 130 | +2.05e-03 | +2.45e-03 | +2.13e-03 |
| 1 | 223 | +1.77e-03 | +1.33e-03 | +1.08e-03 |
| 0.5 | 414 | +1.10e-03 | +6.92e-04 | +5.43e-04 |

`dt_max` reduces the error only from the time at which it starts to limit the
step.

![Error in the average excess pore pressure of Terzaghi's problem against cell size (left) and against the growth factor of the time step (right)](../assets/figures/numerics_convergence.png)

**What this means for the defaults.** With `dz = 0.1` and the default time
grid the errors in \(\bar u/q\) are +0.0022, +0.0047 and +0.0141 at the three
times. The last one is 1.4 percentage points in the degree of consolidation
(87.3 % computed against 88.7 % exact). The time grid, not the cell size,
sets the accuracy. Where the rate of consolidation after a load step matters
to that level, lower `growth` (1.05 gives 0.5 percentage points, 1.02 gives
0.2) or lower `dt_max`. The study covers linear elastic consolidation only.
It says nothing about the error in problems with creep, drains or large
strain; for those, repeat a run with a smaller `growth` and compare.

## References

Corless, R. M., Gonnet, G. H., Hare, D. E. G., Jeffrey, D. J. and Knuth, D. E.
(1996). On the Lambert W function. *Advances in Computational Mathematics*,
5, 329-359.

Hager, W. W. (1989). Updating the inverse of a matrix. *SIAM Review*, 31(2),
221-239.

Terzaghi, K. (1943). *Theoretical Soil Mechanics*. Wiley, New York.

Woodbury, M. A. (1950). *Inverting modified matrices*. Memorandum Report 42,
Statistical Research Group, Princeton University, Princeton, NJ. (Cited from
Hager, 1989; the report itself was not consulted.)
