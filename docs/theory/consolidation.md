# Consolidation and vertical drains

This page gives the background of the consolidation part of the model and
then states what `crates/core/src/column.rs` solves. The compression law is
on the page [Compression and creep](constitutive.md), the stress increase
and submergence on [Loads, stress distribution and submergence](loads.md),
and the solver on [Numerical method](numerics.md).

Units are m, day, kPa and kN/m3. Permeability is in m/day and
\( \gamma_w = 9.81 \) kN/m3. Depth \( z \) is positive downwards.
Compression is positive.

## Terzaghi's one-dimensional theory

Terzaghi (1925, 1943) described the delay of settlement in saturated clay
as a diffusion process. The assumptions are:

1. The soil is saturated and homogeneous. Water and grains are
   incompressible.
2. Flow and strain are vertical only.
3. Darcy's law holds, with a constant permeability \( k_v \).
4. Strain is a linear function of effective stress with a constant
   compressibility \( m_v \). There is no creep.
5. Strains are small. The layer thickness and the drainage length do not
   change.
6. The total stress change is applied at once and is constant in time.

With these assumptions the excess pore pressure \( u \) follows

\[
\frac{\partial u}{\partial t} = c_v \frac{\partial^2 u}{\partial z^2},
\qquad c_v = \frac{k_v}{\gamma_w m_v}
\]

All soil behaviour is in the single constant \( c_v \). The degree of
consolidation then depends only on the time factor
\( T_v = c_v t / H^2 \), with \( H \) the drainage length.

This model keeps assumptions 1 and 2 and Darcy's law. It drops the constant
permeability, the linear compression law without creep, the small strains
and the constant load. A coefficient of consolidation is therefore not an
input and does not appear in the code.

## The storage equation that is solved

### Continuous form

Water conservation in a saturated soil element with incompressible water
and grains reads: the rate of volume loss equals the net outflow. With
Darcy's law for the vertical flow and a sink for the flow to the drains:

\[
\frac{\partial \varepsilon}{\partial t}
= -\frac{\partial}{\partial z}\left( \frac{k_v}{\gamma_w}
\frac{\partial u}{\partial z} \right)
+ \frac{8 k_h}{\gamma_w \, \mu \, D_e^2}\,(u - u_d)
\]

Here \( \varepsilon \) is the vertical strain, \( u \) the excess pore
pressure, \( k_v \) and \( k_h \) the vertical and horizontal permeability,
and the last term the drain sink (see [Vertical drains](#vertical-drains)).
The first term on the right is positive where water flows out, for example
near a drained boundary.

The strain rate on the left is not \( m_v \, \partial\sigma'/\partial t \).
It comes from the constitutive model, which for the abc-isotache model is

\[
\frac{\partial \varepsilon}{\partial t}
= a \,\frac{\partial \ln \sigma'}{\partial t}
+ \frac{c}{\tau_0} \left( \frac{\sigma'}{\sigma'_{p0}} \right)^{(b-a)/c}
\exp\left( -\frac{\varepsilon_{vp}}{c} \right)
\]

with the effective stress (convention 1 of the repository)

\[
\sigma' = \sigma_{tot,0} + \Delta\sigma(t) - u_{hydro} - u ,
\qquad \sigma' \ge 10^{-3}\ \text{kPa}
\]

The differences with a \( c_v \)-based calculation follow from these two
equations:

- The elastic part has the stiffness \( \partial\varepsilon/\partial\sigma'
  = a/\sigma' \). It changes with stress, so with depth and with time.
- The creep part is a source of water that does not depend on the rate of
  stress change. It keeps producing excess pore pressure after the load is
  constant, and it acts from \( t = 0 \) (convention 8).
- The load term \( \Delta\sigma(t) \) may change in time and with depth.
- The permeability may change with strain, and with natural strain the
  geometry changes too.

Only when creep is off (`c = 0`), the stress change is small against
\( \sigma' \), and the stress is uniform, does the equation reduce to
Terzaghi's, with

\[
m_v = \frac{a}{\sigma'}, \qquad c_v = \frac{k_v \, \sigma'}{\gamma_w \, a}
\]

The verification tests use exactly this limit, see
[Closed forms used by the tests](#closed-forms-used-by-the-tests).

### Discrete form

A vertical is divided into cells. Each layer gets
`ceil(thickness / dz)` cells of equal thickness. A cell is a fixed amount
of soil: it moves and thins with the settlement (natural strain) or keeps
its place (linear strain). The unknown is \( u_i \) at the cell centre at
the end of the time step (backward Euler). For cell \( i \) with thickness
\( h_i \):

\[
\frac{\Delta V_i}{\Delta t}
= \sum_{j = i \pm 1} T_{ij}\,(u_i - u_j) + S_i\,(u_i - u_d)
\]

\( \Delta V_i \) is the volume loss of the cell over the step per unit
area [m], \( T_{ij} \) the transmissibility between two cells [m/day/kPa]
and \( S_i \) the drain sink coefficient [m/day/kPa].

| Term | Linear strain | Natural strain |
|---|---|---|
| \( \Delta V_i \) | \( h_{0,i}\,\Delta\varepsilon_i \) | \( h_i^{old} \left( 1 - e^{-\Delta\varepsilon_i} \right) \) |
| \( h_i \) in \( T_{ij} \) and \( S_i \) | \( h_{0,i} \) | \( h_{0,i}\, e^{-\varepsilon_i} \), at the end of the step |

\( \Delta\varepsilon_i \) is the backward Euler strain increment of the
constitutive model for the effective stress at the end of the step. The
system is non-linear in \( u \) and is solved with Newton's method, see
[Numerical method](numerics.md).

### Permeability between cells

The flow between two neighbouring cells crosses half of each cell. The two
halves are resistances in series:

\[
T_{i,i+1} = \frac{1}{\gamma_w \left( \dfrac{h_i}{2 k_{v,i}}
+ \dfrac{h_{i+1}}{2 k_{v,i+1}} \right)}
\]

This is the thickness-weighted harmonic mean of the two permeabilities.
At a layer boundary the less permeable soil governs, as it should for flow
across layers. Cell boundaries coincide with layer boundaries, so no cell
contains two soils.

### Boundary conditions

- **Top**: always drained. \( u = 0 \) at the top face of the first cell,
  at half a cell from its centre:
  \( T_{top} = 2 k_{v,1} / (\gamma_w h_1) \).
- **Bottom**, `settings.bottom = "drained"`: \( u = 0 \) at the bottom face
  of the last cell, with the same half-cell transmissibility.
- **Bottom**, `settings.bottom = "impervious"`: no flow through the base.

There is no option for an impervious top, for a prescribed head at the
base other than hydrostatic, or for a drained boundary inside the column.
A sand layer inside the column drains only as far as its own permeability
and its connection to the top or bottom allow.

The initial condition is \( u = 0 \) in all cells. An instant load gives
\( u \) equal to the stress increase in the first step only as far as the
soil does not drain within that step.

### Strain-dependent permeability

A soil may have the optional parameter `ck`. Both permeabilities of a cell
are then multiplied by the same factor:

\[
k = k_0 \cdot 10^{-\varepsilon / c_k}
\]

\( \varepsilon \) is the total strain of the cell in the strain measure of
the calculation, at the current Newton iterate. `ck` must be positive.
Without `ck` the permeability is constant.

`ck` is not accepted together with OCR in the layer at the surface. There
\( \sigma'_p = \mathrm{OCR}\,\sigma'_0 \to 0 \), so the strain of the top
cell under a load grows without bound as the cell gets thinner, its
permeability factor goes to zero and the drained surface seals itself. The
settlement then does not converge with the cell size. With POP the strain
at the surface stays bounded and the result converges.

The background is the linear relation between void ratio and the logarithm
of permeability, \( \Delta e = C_k \, \Delta \log_{10} k \), described by
Taylor (1948) and examined for natural soft clays by Tavenas et al.
(1983). With linear strain \( \varepsilon = -\Delta e/(1+e_0) \), so the
two forms are the same with

\[
c_k = \frac{C_k}{1 + e_0}
\]

With natural strain \( \varepsilon = \ln\big((1+e_0)/(1+e)\big) \). The
relation in the code is then linear in \( \ln(1+e) \) and not in \( e \).
The two agree for small strain. For large strain `ck` is a parameter of
the natural-strain calculation and, like a, b and c, is not converted.

!!! note "Source not opened"
    The correlation \( C_k \approx 0.5\, e_0 \) is attributed to Tavenas et
    al. (1983) in later papers. The 1983 paper was not opened for this
    page, so the value is given here as a secondary quotation only.

### Large strain and the drainage length

In Terzaghi's theory the drainage length is constant. A soft layer that
compresses by 20 % has a drainage length that is 20 % shorter at the end,
and the consolidation time goes with the square of that length. Gibson,
England and Hussey (1967) wrote the theory for finite strain. They follow
the soil skeleton in material coordinates, let compressibility and
permeability depend on void ratio, and take Darcy's law for the velocity
of the water relative to the grains.

With `strain = "natural"` the model follows the same idea in discrete form:

- A cell is a material element. Its thickness is
  \( h = h_0 e^{-\varepsilon} \).
- The transmissibilities use the deformed thickness, so the hydraulic
  gradient is taken over the current distance.
- The volume loss of a step is exact for the step:
  \( h^{old}(1 - e^{-\Delta\varepsilon}) \) (convention 5).
- With `ck`, the permeability falls as the cell compresses.

The shorter flow path speeds consolidation up, and a falling permeability
slows it down. Both effects are absent with `strain = "linear"`, where the
geometry is fixed.

The excess pore pressure is defined against the hydrostatic pressure of
the cell at its initial depth. For soil that starts below the water table
this is exact in terms of effective stress, because the buoyant weight of
the soil above a material point does not change when it settles. Soil and
fill that start above the water table need the submergence option, see
[Loads, stress distribution and submergence](loads.md).

!!! note "What is not verified"
    The test set has no closed-form check of the rate of consolidation
    with natural strain or with `ck`. The verification tests on this page
    all use linear strain and constant permeability.

### Ramp loading

Field loads are placed over weeks. Olson (1977) gave the solution of
Terzaghi's equation for a load that increases linearly up to a time
\( t_c \) and is constant after that. The excess pore pressure never
reaches the full load, because part of it drains during placement.

In the model a load stage has a start `time` and an optional `t_end`. Its
factor is 0 up to `time`, linear in between and 1 from `t_end`. The factor
is evaluated at the end of each step (convention 4). The time loop puts a
break point on the start and the end of each stage and takes at least 20
steps over a ramp. No correction formula is used: the ramp is simply a
time-dependent \( \Delta\sigma(t) \) in the storage equation.

## Vertical drains

### Radial consolidation theory

Barron (1948) solved the consolidation of a soil cylinder with diameter
\( D_e \) that drains radially to a central well with diameter
\( d_w \). He treated two cases. With *free strain* the surface load is
uniform and the surface settles unevenly. With *equal strain* the surface
stays plane and the load redistributes. For equal strain the average
excess pore pressure in the cylinder decays exponentially:

\[
\bar{u}(t) = u_0 \exp\left( -\frac{8\, c_h\, t}{F(n)\, D_e^2} \right),
\qquad
F(n) = \frac{n^2}{n^2-1} \ln n - \frac{3n^2 - 1}{4 n^2},
\qquad n = \frac{D_e}{d_w}
\]

with \( c_h = k_h / (\gamma_w m_v) \). Barron also treated a zone of
disturbed soil around the well (smear) and the flow resistance of the well.

Hansbo (1979, 1981) derived the equal-strain solution for prefabricated
band drains in a simple form, with smear and well resistance:

\[
\bar{u}(t) = u_0 \exp\left( -\frac{8\, c_h\, t}{\mu\, D_e^2} \right)
\]

\[
\mu = \ln\frac{n}{s} + \frac{k_h}{k_s} \ln s - \frac{3}{4}
+ \pi\, z\,(2l - z)\, \frac{k_h}{q_w},
\qquad s = \frac{d_s}{d_w}
\]

| Symbol | Meaning |
|---|---|
| \( d_s \) | diameter of the smear zone |
| \( k_s \) | horizontal permeability in the smear zone |
| \( q_w \) | discharge capacity of the drain [m3/day] |
| \( z \) | depth along the drain, from the end where it discharges |
| \( l \) | length of the drain when it discharges at one end |

The first three terms are the approximation of \( F(n) \) for large
\( n \). For \( n = 19.1 \) and no smear the exact \( F(n) \) is 2.208 and
\( \ln n - 3/4 \) is 2.199, a difference of 0.4 %.

The soil cylinder is the area served by one drain. Equal area gives
\( D_e = 1.05\,s_d \) for a triangular pattern and \( D_e = 1.13\,s_d \)
for a square pattern, with \( s_d \) the centre-to-centre spacing. The
exact factors are \( \sqrt{2\sqrt{3}/\pi} = 1.050 \) and
\( 2/\sqrt{\pi} = 1.128 \).

A band drain with width \( a \) and thickness \( b \) is replaced by a
round drain with the same circumference (Hansbo 1979):

\[
d_w = \frac{2\,(a + b)}{\pi}
\]

A drain of 100 mm by 4 mm gives \( d_w = 0.066 \) m, the value in the
example case. The model does not compute \( d_w \). The case file asks for
\( d_w \) itself.

!!! note "Sources"
    The papers of Barron, Hansbo, Carrillo, Olson, Gibson et al. and
    Tavenas et al. were not available in full text when this page was
    written. Their bibliographic details were checked against library
    records. The formulas for \( F(n) \), the factors 1.05 and 1.13, the
    drain diameter as circumference over \( \pi \), the Terzaghi series
    and Carrillo's relation were checked against Appendix B, "Assessment
    of degree of consolidation", of a design manual of the Civil
    Engineering and Development Department, Hong Kong (file `p3a_b.pdf`
    on `cedd.gov.hk`). Hansbo's \( \mu \) with smear and well resistance is
    given as it is implemented in the code and as it is quoted in the
    later literature. It was not compared with the original paper.

### The drain as a sink term

The model does not use the exponential formula. It puts the flow to the
drain in the storage equation of each cell (convention 6):

\[
S_i = \frac{8\, k_{h,i}}{\gamma_w\, \mu_i\, D_e^2}\; h_i
\]

and the flow from the cell to the drain is \( S_i (u_i - u_d) \). This is
the differential form of Hansbo's solution. For a linear elastic soil
without vertical flow the storage equation of one cell becomes

\[
m_v\, h\, \frac{d u}{d t} = - S\, u
\quad\Rightarrow\quad
u = u_0 \exp\left( -\frac{8\, k_h\, t}{\gamma_w m_v\, \mu\, D_e^2} \right)
\]

which is Hansbo's result. \( u_i \) is therefore the average excess pore
pressure over the soil cylinder at that depth, not the value midway
between drains.

Details of the implementation:

- \( k_{h,i} \) is the horizontal permeability of the soil of the cell,
  including the `ck` factor. Each layer has its own \( k_h \).
- \( \mu_i \) is evaluated per cell. Without `qw` it is the same in all
  cells. With `qw` the well resistance term uses \( z \) = the initial
  depth of the cell centre below the surface, \( l \) = `length`, and the
  current \( k_h \) of the cell. The drain is thus assumed to discharge at
  the surface only. There is no option for a drain that also discharges
  into a sand layer at its tip.
- \( k_h/k_s \) (`kh_ks`) is one ratio for all layers.
- \( h_i \) is the current cell thickness. The volume loss of a cell is
  proportional to \( h_i \) too, so vertical compression does not change
  the radial consolidation rate. \( D_e \) is constant: there is no
  lateral strain.
- The sink is on the diagonal of the Jacobian. The matrix stays
  tridiagonal (convention 7).

### Drain parameters in the case file

All fields of the `[drains]` table, see also the
[Case file reference](../guide/case-file.md):

| Field | Symbol | Meaning | Rule |
|---|---|---|---|
| `x_min`, `x_max` | | verticals with `x_min <= x <= x_max` have drains | `x_min <= x_max` |
| `spacing` | \( s_d \) | centre-to-centre spacing [m] | > 0 |
| `pattern` | | `"triangular"` (\( D_e = 1.05 s_d \)) or `"square"` (\( D_e = 1.13 s_d \)) | |
| `dw` | \( d_w \) | equivalent drain diameter [m] | \( 0 < d_w \le d_s \) |
| `ds` | \( d_s \) | smear zone diameter [m] | \( d_s < D_e \) |
| `kh_ks` | \( k_h/k_s \) | permeability ratio of the smear zone | > 0 |
| `qw` | \( q_w \) | discharge capacity [m3/day]; optional, no well resistance when absent | > 0 |
| `length` | \( l \) | depth of the drain tip below the surface [m] | > 0 |
| `t_install` | | installation time [day]; default 0 | >= 0 |
| `vacuum` | | underpressure in the drain [kPa]; default 0 | >= 0 |

For a drain without smear, set `ds = dw` and `kh_ks = 1`. Then
\( \mu = \ln n - 3/4 \).

### Drains over part of the depth

A cell has a sink when the initial depth of its centre is less than
`length`. Cells below the tip have no sink and drain by vertical flow
only, upwards to the drained zone and downwards to the base if that is
drained. No formula for partly penetrating drains is needed, because the
vertical flow between the two zones is part of the same equation.

The test uses the initial depth. The drain therefore serves the same soil
cells during the whole calculation, also when they settle.

### Installation time

The sink is active in a step when the step ends after `t_install`. The
time loop puts a break point on `t_install`, so the drains start to work
in the step that begins at that time. Before it the vertical behaves as a
vertical without drains. The model has one drain installation time for
the whole section, and drains are never removed.

### Drain pressure and vacuum

The pressure in the drain is \( u_d = -p_{vac} \), with \( p_{vac} \) the
value of `vacuum`. With `vacuum = 0` the drain is at hydrostatic pressure.
With a vacuum the sink pulls the excess pore pressure below zero, which
raises the effective stress by up to \( p_{vac} \) without a change in
total stress.

Limits of this option:

- The underpressure is the same over the whole drain length. There is no
  loss with depth.
- It starts at `t_install` and never stops.
- The top boundary stays at \( u = 0 \). A real vacuum system also puts
  the surface under the membrane at underpressure. Near the surface the
  model therefore loses part of the vacuum by vertical flow from the top.
  In the check below, with 1 kPa vacuum, the average over 5 m of clay is
  \(-0.877\) kPa.
- There is no water level in the drain that can be lowered in stages
  (D-Settlement's dewatering options are not present).

In steady state without creep the storage term vanishes and the equation
becomes \( k_v u'' = (8 k_h / \mu D_e^2)(u + p_{vac}) \). With \( u = 0 \)
at the top and an impervious base at depth \( H \):

\[
u(z) = -p_{vac} \left( 1 - \frac{\cosh \beta (H - z)}{\cosh \beta H}
\right),
\qquad
\bar{u} = -p_{vac} \left( 1 - \frac{\tanh \beta H}{\beta H} \right),
\qquad
\beta^2 = \frac{8\, k_h}{k_v\, \mu\, D_e^2}
\]

## Combined vertical and radial flow

Carrillo (1942) showed that for the linear diffusion equation the
solution of combined vertical and radial flow is the product of the two
separate solutions. For the average degrees of consolidation this gives
the product rule

\[
1 - U = (1 - U_v)(1 - U_h)
\]

The model does not apply this rule. It does not need it, because the sink
and the vertical flow are in the same equation. For a linear elastic soil
with a sink coefficient that is constant in depth and time, the storage
equation is

\[
\frac{\partial u}{\partial t}
= c_v \frac{\partial^2 u}{\partial z^2} - \lambda u,
\qquad \lambda = \frac{8\, c_h}{\mu\, D_e^2}
\]

Substitute \( u = e^{-\lambda t}\, w \). Then \( w \) satisfies Terzaghi's
equation with the same boundary and initial conditions, so

\[
u(z,t) = e^{-\lambda t}\; u_{Terzaghi}(z,t)
\]

and the average is the product rule. The sink formulation gives Carrillo's
result as a special case.

The product rule does not hold when \( \lambda \) varies with depth (well
resistance, layers with different \( k_h \), drains over part of the
depth), when the drains are installed after loading has started, when the
load is a ramp, or when the soil is non-linear or creeps. The sink
formulation needs none of these restrictions.

## What the model does not have

- **Horizontal flow between verticals.** Each vertical is solved on its
  own. The only horizontal flow is the radial flow to the drains inside a
  vertical. Pore pressure does not spread from under the embankment to the
  toe.
- **Biot coupling.** The total vertical stress comes from the load and the
  elastic stress distribution and does not depend on the pore pressure
  field. There is no horizontal deformation and no Mandel-Cryer effect.
- **Unsaturated flow.** Cells above the water table are treated as
  saturated in the storage equation, with \( u_{hydro} = 0 \). There is no
  suction, no degree of saturation and no change of the water table.
- **Gas.** The pore fluid is incompressible. Gas in peat or organic clay,
  which lowers the pore pressure response to a load, is not modelled.
- **Non-Darcy flow**, such as a threshold gradient.
- **Drain details**: no free-strain solution, no loss of discharge
  capacity with time or with kinking, no change of drain length with
  settlement, one drain system per section.

See also [Limitations](../guide/limitations.md).

## Closed forms used by the tests

Four unit tests in `crates/core/src/column.rs` compare the model with the
classical solutions. All use one elastic layer in the limit where the
storage equation is linear:

- `c = 0`, so there is no creep, and a preconsolidation stress far above
  the stress range.
- A uniform initial effective stress of 100 kPa (set directly on the cells
  by a test helper) and a load of 1 kPa. The stiffness \( a/\sigma' \)
  then changes by 1 % over the test.
- Linear strain, top drained, bottom impervious, thickness \( H = 5 \) m.
- \( a = 0.01 \), so \( m_v = 10^{-4} \) 1/kPa.

Each test accepts a difference of 0.01 in \( \bar{u}/q \) or \( u/q \).
The results and figures are on
[Closed-form solutions](../validation/analytical.md).

### `terzaghi`

Terzaghi's equation with \( u = q \) at \( t = 0 \), \( u = 0 \) at
\( z = 0 \) and no flow at \( z = H \). Separation of variables gives the
eigenfunctions \( \sin(M z / H) \) with

\[
M = \frac{\pi}{2}(2m + 1), \quad m = 0, 1, 2, \ldots
\]

The coefficients of the uniform initial condition are \( 2/M \):

\[
\frac{u(z,t)}{q} = \sum_{m=0}^{\infty} \frac{2}{M}
\sin\left( \frac{M z}{H} \right) e^{-M^2 T_v},
\qquad T_v = \frac{c_v t}{H^2}
\]

Integration over the depth gives the average:

\[
\frac{\bar{u}(t)}{q} = \sum_{m=0}^{\infty} \frac{2}{M^2}\, e^{-M^2 T_v}
= 1 - U_v
\]

The test uses \( k_v = 10^{-4} \) m/day, so
\( c_v = k_v \sigma' / (\gamma_w a) = 0.1019 \) m2/day, a cell size of
0.05 m, and compares \( \bar{u}/q \) at \( T_v \) = 0.05, 0.2 and 0.8.

### `terzaghi_profile`

The same case at \( T_v = 0.2 \). Every cell is compared with the series
for \( u(z,t)/q \) above, with \( z \) the initial depth of the cell
centre. The test also checks that asking for a profile does not change the
time grid.

### `olson_ramp`

The load grows linearly from 0 to \( q \) between \( t = 0 \) and
\( t_c \). The equation is linear, so the response is the sum of the
responses to the load increments \( (q/t_c)\,d\tau \) (Duhamel). With
\( T_c = c_v t_c / H^2 \):

\[
\frac{\bar{u}(T_v)}{q} = \frac{1}{T_c} \int_0^{\min(T_v,\,T_c)}
\sum_{m=0}^{\infty} \frac{2}{M^2}\, e^{-M^2 (T_v - \tau)}\, d\tau
\]

During the ramp, \( T_v \le T_c \):

\[
\frac{\bar{u}}{q} = \frac{1}{T_c} \sum_{m=0}^{\infty} \frac{2}{M^4}
\left( 1 - e^{-M^2 T_v} \right)
\]

After the ramp, \( T_v > T_c \):

\[
\frac{\bar{u}}{q} = \frac{1}{T_c} \sum_{m=0}^{\infty} \frac{2}{M^4}
\left( e^{-M^2 (T_v - T_c)} - e^{-M^2 T_v} \right)
\]

This is the solution of Olson (1977) for single drainage, written for the
average excess pore pressure over the final load. The test uses
\( T_c = 0.2 \) and compares at \( T_v \) = 0.1, 0.2 and 0.4.

### `hansbo`

The vertical permeability is set to \( 10^{-12} \) m/day, so only the
drains act. Triangular pattern with spacing 1.2 m, \( d_w = 0.066 \) m,
\( d_s = 0.15 \) m, \( k_h/k_s = 3 \), no well resistance, drains over the
full depth, \( k_h = 2 \cdot 10^{-4} \) m/day. Then

\[
D_e = 1.26\ \text{m}, \quad n = 19.09, \quad s = 2.27, \quad
\mu = \ln\frac{n}{s} + 3 \ln s - \frac{3}{4} = 3.841
\]

\[
c_h = \frac{k_h \sigma'}{\gamma_w a} = 0.2039\ \text{m}^2/\text{day},
\qquad
\frac{\bar{u}}{q} = \exp\left( -\frac{8 c_h t}{\mu D_e^2} \right) = 1 - U_h
\]

The test runs to the times at which \( U_h \) is 0.3 and 0.9 and compares
\( \bar{u}/q \) with 0.7 and 0.1.

## Check through the Python package

The formulas on this page were checked once more through the public
interface, with `isotache_settlement.column`. A case file cannot set a
uniform stress directly. The check therefore puts 10 m of heavy, stiff,
very permeable soil on 5 m of clay with almost no buoyant weight. The
effective stress in the clay is then 100.00 to 100.05 kPa and the top of
the clay is drained. The time grid is that of the unit tests (`dt0 = 1e-4`,
`growth = 1.03`).

| Check | Time | Model \( \bar{u}/q \) | Closed form | Difference |
|---|---|---|---|---|
| Terzaghi | \( T_v = 0.05 \) | 0.7479 | 0.7477 | 0.0002 |
| Terzaghi | \( T_v = 0.2 \) | 0.4963 | 0.4959 | 0.0004 |
| Terzaghi | \( T_v = 0.8 \) | 0.1145 | 0.1126 | 0.0019 |
| Olson, \( T_c = 0.2 \) | \( T_v = 0.1 \) | 0.3804 | 0.3811 | -0.0007 |
| Olson, \( T_c = 0.2 \) | \( T_v = 0.2 \) | 0.6615 | 0.6636 | -0.0021 |
| Olson, \( T_c = 0.2 \) | \( T_v = 0.4 \) | 0.3895 | 0.3908 | -0.0013 |
| Hansbo | \( U_h = 0.3 \) | 0.7002 | 0.7000 | 0.0002 |
| Hansbo | \( U_h = 0.9 \) | 0.1024 | 0.1000 | 0.0024 |
| Carrillo product | 4.91 day | 0.2281 | 0.2263 | 0.0018 |
| Carrillo product | 12.26 day | 0.0299 | 0.0281 | 0.0018 |
| Well resistance, \( q_w = 0.05 \) m3/day | 5 day | 0.4580 | 0.4572 | 0.0008 |
| Well resistance, \( q_w = 0.05 \) m3/day | 20 day | 0.0458 | 0.0437 | 0.0021 |
| Vacuum 1 kPa, steady state | 20000 day | -0.8766 | -0.8765 | -0.0001 |

Notes on the table:

- The well resistance row has no single \( \mu \). The closed form is the
  mean over the cells of \( \exp(-8 c_h t / (\mu(z) D_e^2)) \), with
  \( z \) from 10 to 15 m and \( l = 15 \) m. Without well resistance the
  value at 20 days would be 0.0048.
- The differences are absolute. Late in the process they are a few
  percent of the remaining excess pore pressure. They come mainly from the
  time step, which grows by 3 % per step. With `growth = 1.005` and
  `dt0 = 1e-5` the two Carrillo rows give 0.2254 and 0.0278.
- The vacuum row has no load and the drains switched off in the cap layer
  (cap \( k_h = 10^{-14} \) m/day), so that the top of the clay is at
  \( u = 0 \).

??? example "Script for this table"

    ```python
    import numpy as np
    import isotache_settlement as iso

    GW, a, H, CAP = 9.81, 0.01, 5.0, 10.0
    SE = CAP * (19.81 - GW)             # effective stress under the cap: 100 kPa
    SCALE = (CAP + H) / H               # u_avg is averaged over cap and clay

    def case(t_end, kv=1e-4, kh=2e-4, q=1.0, ramp=None, drains=None, cap_kh=1e4):
        wide = lambda y: [[-1e6, y], [1e6, y]]
        load = dict(time=0.0, points=wide(q))
        if ramp:
            load["t_end"] = ramp
        c = dict(
            surface=wide(0.0), phreatic_level=0.0,
            settings=dict(strain="linear", bottom="impervious", dz=0.05,
                          dt0=1e-4, growth=1.03, dt_max=1e9),
            soil=[dict(name="cap", gamma_unsat=19.81, gamma_sat=19.81, a=1e-9, b=1e-8,
                       c=0.0, kv=1e4, kh=cap_kh, ocr=1.0),
                  dict(name="clay", gamma_unsat=9.82, gamma_sat=9.82, a=a, b=0.1,
                       c=0.0, kv=kv, kh=kh, ocr=1.0)],
            layer=[dict(soil="cap", base=wide(-CAP)), dict(soil="clay", base=wide(-CAP - H))],
            load=[load], output=dict(xs=[0.0], times=[t_end]))
        if drains:
            c["drains"] = drains
        return c

    def u_end(c):                       # average excess pore pressure in the clay
        return iso.column(c, 0.0).u_avg[-1] * SCALE

    M = (2 * np.arange(400) + 1) * np.pi / 2
    cv, ch = 1e-4 * SE / (GW * a), 2e-4 * SE / (GW * a)
    days = lambda tv: tv * H**2 / cv
    terzaghi = lambda tv: np.sum(2 / M**2 * np.exp(-M**2 * tv))

    print("Terzaghi")
    for tv in (0.05, 0.2, 0.8):
        print(f"  Tv={tv}: model {u_end(case(days(tv))):.4f}  exact {terzaghi(tv):.4f}")

    print("Olson, Tc = 0.2")
    tc = 0.2
    for tv in (0.1, 0.2, 0.4):
        decay = 1 - np.exp(-M**2 * tv) if tv <= tc else np.exp(-M**2 * (tv - tc)) - np.exp(-M**2 * tv)
        exact = np.sum(2 / M**4 * decay) / tc
        print(f"  Tv={tv}: model {u_end(case(days(tv), ramp=days(tc))):.4f}  exact {exact:.4f}")

    L = CAP + H
    pvd = dict(x_min=-5, x_max=5, spacing=1.2, pattern="triangular", dw=0.066, ds=0.15,
               kh_ks=3.0, length=L)
    De, n, s = 1.05 * 1.2, 1.05 * 1.2 / 0.066, 0.15 / 0.066
    mu = np.log(n / s) + 3.0 * np.log(s) - 0.75
    lam = 8 * ch / (mu * De**2)

    print("Hansbo, kv = 1e-12")
    for uh in (0.3, 0.9):
        t = -np.log(1 - uh) / lam
        print(f"  Uh={uh}: model {u_end(case(t, kv=1e-12, drains=pvd)):.4f}  exact {1 - uh:.4f}")

    print("Carrillo, kv = 1e-4 and drains")
    for tv in (0.02, 0.05):
        exact = terzaghi(tv) * np.exp(-lam * days(tv))
        print(f"  t={days(tv):.2f} d: model {u_end(case(days(tv), drains=pvd)):.4f}  exact {exact:.4f}")

    print("Well resistance, qw = 0.05 m3/day, kv = 1e-12")
    z = CAP + (np.arange(100) + 0.5) * 0.05
    mu_z = mu + np.pi * z * (2 * L - z) * 2e-4 / 0.05
    for t in (5.0, 20.0):
        exact = np.mean(np.exp(-8 * ch * t / (mu_z * De**2)))
        model = u_end(case(t, kv=1e-12, drains=dict(pvd, qw=0.05)))
        print(f"  t={t} d: model {model:.4f}  exact {exact:.4f}")

    print("Vacuum 1 kPa, steady state")
    beta = np.sqrt(8 * 2e-4 / (1e-4 * mu * De**2))
    exact = -(1 - np.tanh(beta * H) / (beta * H))
    model = u_end(case(20000.0, q=1e-12, drains=dict(pvd, vacuum=1.0), cap_kh=1e-14))
    print(f"  model {model:.4f}  exact {exact:.4f}")
    ```

## References

- Barron, R.A. (1948). Consolidation of fine-grained soils by drain wells.
  *Transactions of the American Society of Civil Engineers*, 113, 718-742.
- Carrillo, N. (1942). Simple two and three dimensional cases in the
  theory of consolidation of soils. *Journal of Mathematics and Physics*,
  21, 1-5.
- Gibson, R.E., England, G.L. and Hussey, M.J.L. (1967). The theory of
  one-dimensional consolidation of saturated clays. I. Finite non-linear
  consolidation of thin homogeneous layers. *Géotechnique*, 17(3), 261-273.
- Hansbo, S. (1979). Consolidation of clay by band-shaped prefabricated
  drains. *Ground Engineering*, 12(5), 16-25.
- Hansbo, S. (1981). Consolidation of fine-grained soils by prefabricated
  drains. *Proceedings of the 10th International Conference on Soil
  Mechanics and Foundation Engineering*, Stockholm, Vol. 3, 677-682.
- Olson, R.E. (1977). Consolidation under time-dependent loading. *Journal
  of the Geotechnical Engineering Division, ASCE*, 103(GT1), 55-60.
- Tavenas, F., Jean, P., Leblond, P. and Leroueil, S. (1983). The
  permeability of natural soft clays. Part II: Permeability
  characteristics. *Canadian Geotechnical Journal*, 20(4), 645-660.
- Taylor, D.W. (1948). *Fundamentals of Soil Mechanics*. John Wiley &
  Sons, New York.
- Terzaghi, K. (1925). *Erdbaumechanik auf bodenphysikalischer Grundlage*.
  Franz Deuticke, Leipzig and Vienna.
- Terzaghi, K. (1943). *Theoretical Soil Mechanics*. John Wiley & Sons,
  New York.
