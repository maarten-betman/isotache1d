# Consolidation and vertical drains

This page gives the background of the consolidation part of the model and
then states what `crates/core/src/column.rs` solves. The model has two
consolidation models. Darcy flow coupled to the compression law is the
default, and most of this page describes it. Terzaghi consolidation with a
coefficient of consolidation per soil is the second; see
[The Terzaghi consolidation model](#the-terzaghi-consolidation-model). The
compression law is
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

The default model (`settings.consolidation = "darcy"`) keeps assumptions 1
and 2 and Darcy's law. It drops the constant permeability, the linear
compression law without creep, the small strains and the constant load. A
coefficient of consolidation is therefore not an input of that model. The
sections that follow describe it.

With `settings.consolidation = "terzaghi"` the model keeps assumptions 1 to
5 for the pore pressure, with \( c_v \) as input, and drops only
assumption 6. The compression law is then applied to the effective stress
that results. See
[The Terzaghi consolidation model](#the-terzaghi-consolidation-model).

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

There is no option for an impervious top or for a drained boundary inside
the column. A piezometric level that differs from the water table can be
given per layer base (`head_base`); it changes the initial pore pressure
and leaves these boundary conditions for the excess pore pressure as they
are, see below.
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

**The law on natural strain in a linear-strain calculation.** With
`settings.ck_natural_strain = true` and `strain = "linear"` the factor is
evaluated with the natural strain \( -\ln(1-\varepsilon) \) of the cell,
while everything else stays in linear strain:

\[
k = k_0 \cdot 10^{\ln(1-\varepsilon) / c_k}
  = k_0 \,(1-\varepsilon)^{\ln 10 / c_k}
  = k_0 \left( \frac{h}{h_0} \right)^{\ln 10 / c_k}
\]

- At small strain the two forms are the same. At 50 % strain and
  \( c_k = 0.4 \) the factor is 0.018 instead of 0.056.
- The permeability goes to zero when a cell is squeezed flat, which the
  default law does not do. \( 1-\varepsilon \) is kept above
  \( 10^{-9} \) in the law.
- The option is off by default. With `strain = "natural"` it changes
  nothing, because the strain is natural already. It is rejected with
  Terzaghi consolidation.
- The reason for the option is empirical. With a permeability derived
  from \( c_v \) and strains of tens of percent, it brings this model
  much closer to D-Settlement during construction, see
  [D-Settlement tutorial 2](../validation/dsettlement-tutorial-2.md) and
  [tutorial 3](../validation/dsettlement-tutorial-3.md). The D-Settlement
  manual gives the law as \( 10^{-\varepsilon/c_k} \) with "the strain"
  and does not say which strain, so it is not established that
  D-Settlement works this way.
- There is evidence against it. Long after construction the excess head
  is set by the creep rate and the permeability alone, and there
  D-Settlement has the head of the default law; the option gives ten
  times more, see
  [tutorial 3](../validation/dsettlement-tutorial-3.md#where-the-positive-head-comes-from).
  The option matches D-Settlement during construction, probably for
  another reason than the one it models.
- With the option a permeability from `darcy_from_cv` no longer gives a
  constant \( c_v \) on the virgin line: \( c_v \) falls as the strain
  grows.

The unit test `ck_on_natural_strain_sets_the_late_decay_rate` checks both
forms: an elastic layer under a load of nine times its stress ends at a
uniform strain of 46 %, and late in the consolidation the excess pore
pressure decays at the rate \( \pi^2 c_v/(4H^2) \) with the permeability
of that strain. The model gives that rate within 1 % with and without
the option; the two rates differ by a factor of two.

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

The excess pore pressure is defined against the initial pore pressure of
the cell at its initial depth. That is the hydrostatic pressure of the
water table, unless layers have a `head_base`: then it is
\( u_{hydro} = \gamma_w (z - z_\varphi) \) with \( z_\varphi \) the depth of
the piezometric level, linear between the top and the base of a layer,
and zero above the water table. The model takes this initial state as a
steady state and solves only the excess over it, with \( u = 0 \) at the
drained boundaries, so the heads at the top and the base keep their
initial values. The steady flow itself is not computed. In a layered
profile it would need level differences in proportion to the thickness
over the permeability of each layer; the input is not checked for that,
and a change of permeability with strain does not change the initial
state. D-Settlement defines its excess head in the same way (Deltares,
2023, user manual, section 17.3.1). In what follows "hydrostatic" stands
for this initial pressure. For soil that starts below the water table
this is exact in terms of effective stress, because the buoyant weight of
the soil above a material point does not change when it settles. Soil and
fill that start above the water table need the submergence option, see
[Loads, stress distribution and submergence](loads.md).

!!! note "What is not verified"
    The test set has no closed-form check of the rate of consolidation
    with natural strain. For `ck` there are two: the late decay rate at a
    known final strain (above) and the solution of Davis and Raymond
    (below), both with linear strain.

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
band drains, with smear and well resistance:

\[
\bar{u}(t) = u_0 \exp\left( -\frac{8\, c_h\, t}{\mu\, D_e^2} \right)
\]

\[
\mu = \frac{n^2}{n^2-1} \left( \ln\frac{n}{s} + \frac{k_h}{k_s} \ln s - \frac{3}{4} \right)
+ \frac{s^2}{n^2-1} \left( 1 - \frac{s^2}{4 n^2} \right)
+ \frac{k_h}{k_s}\, \frac{1}{n^2-1} \left( \frac{s^4-1}{4 n^2} - s^2 + 1 \right)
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

Without smear (\( s = 1 \)) the first three terms are \( F(n) \). For
large \( n \) they tend to the short form

\[
\mu \approx \ln\frac{n}{s} + \frac{k_h}{k_s} \ln s - \frac{3}{4}
\]

which is the one usually quoted. The model uses the full expression
(`Pvd::mu`). The two differ little for a common band drain: for
\( n = 19.1 \) and no smear \( F(n) \) is 2.208 and \( \ln n - 3/4 \) is
2.199, a difference of 0.4 %. With a wide smear zone in a narrow cylinder
the difference is larger and has the other sign: for \( n = 9.7 \),
\( s = 7.8 \) and \( k_h/k_s = 2 \) the full expression gives 3.09 and the
short form 3.57. D-Settlement writes the same term as a leakage length,
\( \lambda^2 = (k_v/k_h)\, \mu\, D_e^2 / 8 \), with \( F(n) \) for \( \mu \)
(Deltares, 2023); benchmark 3-10 of its verification report is a test
(see [MSettle manual benchmarks](../validation/msettle.md)).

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
\( \mu = F(n) \).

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

### Drain pressure, vacuum and dewatering

Without dewatering the pressure in the drain is \( u_d = -p_{vac} \),
with \( p_{vac} \) the value of `vacuum`. With `vacuum = 0` the drain is at
hydrostatic pressure. With a vacuum the sink pulls the excess pore pressure
below zero, which raises the effective stress by up to \( p_{vac} \)
without a change in total stress.

With `water_level` the water in the drain stands at elevation
\( y_{water} \) instead of at the water table. The head in the drain at
elevation \( y \) is then, as in D-Settlement (Deltares, 2023, user
manual, equation 17.14),

\[
\varphi_d(y) = \max(y,\, y_{water}) - \frac{p_{vac}}{\gamma_w}
\]

Above \( y_{water} \) the drain holds no water and its pore pressure is
\( -p_{vac} \). Below it the pressure is hydrostatic from \( y_{water} \).
As an excess pore pressure, relative to the water table at depth
\( z_w \), with \( z_d \) the depth of the water in the drain:

\[
u_d(z) = \gamma_w \max(0,\, z - z_d) - \gamma_w \max(0,\, z - z_w) - p_{vac}
\]

Vacuum and water level act between `t_vacuum_start` and `t_vacuum_end`.
Outside that period \( u_d = 0 \).

Limits of this option:

- The underpressure is the same over the whole drain length. There is no
  loss with depth.
- There is one period and one water level, no table in time.
- The top boundary stays at \( u = 0 \). A real vacuum system also puts
  the surface under the membrane at underpressure. Near the surface the
  model therefore loses part of the vacuum by vertical flow from the top.
  In the check below, with 1 kPa vacuum, the average over 5 m of clay is
  \(-0.877\) kPa.
- The water table in the soil is not lowered. Above the water in the
  drain the soil is drawn towards a pore pressure of \( -p_{vac} \), also
  where that is below the hydrostatic pressure; the soil stays saturated
  in the model.

Benchmark 3-10 of the D-Settlement verification report gives the
stationary head along a drain with dewatering in closed form. The model
reproduces its tables within 0.01 m, see
[MSettle manual benchmarks](../validation/msettle.md#head-along-a-drain-with-dewatering-3-10).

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

## The Terzaghi consolidation model

With `settings.consolidation = "terzaghi"` each soil gets a coefficient of
consolidation `cv` and, for the flow to drains, `ch` [m2/day]. `ch` is
`cv` when it is not given. This is the value that oedometer tests,
dissipation tests and most site reports give. A value in m2/year or m2/s
must be converted to m2/day.

### Equation

The excess pore pressure follows linear diffusion with a source for the
load and a sink for the drains:

\[
\frac{\partial u}{\partial t}
= c_v \frac{\partial^2 u}{\partial z^2}
- \frac{8\, c_h}{\mu\, D_e^2}\,(u - u_d)
+ \frac{\partial \sigma}{\partial t}
\]

\( \sigma \) is the total stress: the load \( \Delta\sigma(t) \) and, when
submergence is on, minus the relief. The first term is Terzaghi's equation
of the first section. The second is the differential form of Hansbo's
solution, as in [The drain as a sink term](#the-drain-as-a-sink-term). The
third lets the load change in time, so ramps and stages need no separate
formula.

The equation does not contain the strain. The pore pressure is computed
first, and the compression law is then integrated at the effective stress
that follows from it:

\[
\sigma' = \sigma_{tot,0} + \Delta\sigma(t) - u_{hydro} - u
\]

The strain does not act back on the pore pressure. This is Terzaghi's
theory: the soil that stores the water is linear, whatever the compression
law does with the stress afterwards.

### Discrete form

The unknown is again \( u_i \) per cell at the end of the step, with
backward Euler. For cell \( i \):

\[
m_{v,i}\, h_{0,i}\, \frac{u_i - u_i^{old} - \Delta\sigma_i^{step}}{\Delta t}
= - \sum_{j = i \pm 1} T_{ij}\,(u_i - u_j) - S_i\,(u_i - u_d)
\]

\[
T_{i,i+1} = \frac{1}{\dfrac{h_{0,i}}{2\, c_{v,i}\, m_{v,i}}
+ \dfrac{h_{0,i+1}}{2\, c_{v,i+1}\, m_{v,i+1}}},
\qquad
S_i = \frac{8\, c_{h,i}\, m_{v,i}}{\mu_i\, D_e^2}\; h_{0,i}
\]

\( \Delta\sigma_i^{step} \) is the change of the total stress in the cell
over the step. The transmissibility is that of the Darcy model with
\( c_v m_v \) in place of \( k_v/\gamma_w \), and the sink is that of the
Darcy model with \( c_h m_v \) in place of \( k_h/\gamma_w \). The boundary
conditions, the load timing, the time grid, the drain length, the
installation time and the vacuum are those of the Darcy model.

Differences with the Darcy step:

- The system is linear in \( u \). One tridiagonal solve gives the step.
  There is no Newton iteration and no step can fail to converge, except
  with submergence (see below).
- The geometry is the initial one, \( h_0 \), also with natural strain.
  The drainage length does not shorten with settlement.
- \( u \) is not limited. The effective stress is kept above
  \( 10^{-3} \) kPa for the compression law only.
- After the solve, each cell gets the backward Euler strain increment of
  the compression law at its new effective stress, with the implicit creep
  increment of [Numerical method](numerics.md).

### Layer boundaries

Inside one soil \( m_v \) drops out of the equation. At a boundary between
two soils it does not. The flux through the boundary is
\( (k_v/\gamma_w)\,\partial u/\partial z = c_v m_v\,\partial u/\partial z \),
so the ratio of the two permeabilities is needed, and \( c_v \) alone does
not give it. The rule is:

- **No soil gives `kv`.** All soils get the same \( m_v \). The ratio of
  the permeabilities at a boundary is then the ratio of the \( c_v \)
  values.
- **Every soil gives `kv`.** Each soil gets
  \( m_v = k_v / (c_v\, \gamma_w) \). The flux at a boundary then follows
  the permeabilities, and each layer keeps its own \( c_v \).
- **Some soils give `kv` and some do not.** The case is rejected.

Only the ratios of \( m_v \) between the soils of one vertical matter. In
a vertical with one soil, `kv` makes no difference.

The first rule is an assumption about the soil, not a property of
Terzaghi's theory. It says that a layer with a ten times higher \( c_v \)
is ten times more permeable. That is wrong for a stiff, permeable layer
next to a soft one: sand between clay layers has a high \( c_v \) mostly
through its stiffness. When the layers differ much in stiffness, give
`kv` for every soil.

Both rules are checked against the exact solution of a two-layer column
(test `two_layers_against_eigenfunctions`).

### Drains

The sink uses \( c_h \) and the same \( \mu \) and \( D_e \) as the Darcy
model. Smear enters through the ratio `kh_ks` and needs no permeability.
Well resistance does: the term \( \pi z (2l - z)\, k_h/q_w \) contains
\( k_h \) itself. A drain with `qw` therefore needs `kh` for every soil
that the drain crosses. Without `qw`, `kh` is not used.

Drains over part of the depth, the installation time and the vacuum work
as described under [Vertical drains](#vertical-drains), because the sink
is a term in the same equation. With a constant \( \lambda \) the model
gives Carrillo's product rule, see
[Combined vertical and radial flow](#combined-vertical-and-radial-flow).

### Combination with creep

Terzaghi's theory has no creep. In the isotache model creep runs during
and after consolidation (Den Haan, 1996). The two are combined in the
simplest way: the pore pressure from the diffusion equation sets the
effective stress, and the compression law, creep included, is integrated
at that stress.

What this leaves out:

- Creep produces no excess pore pressure. In the Darcy model the creep
  rate is a source of water; it holds the pore pressure up and slows the
  last part of consolidation. Here the pore pressure decays as the
  closed forms say.
- A change of stiffness does not change the rate. In the Darcy model a
  cell that passes its preconsolidation stress becomes softer and its
  consolidation slows down. Here the rate is set by `cv` alone.
- Unloading and reloading consolidate at the same rate as virgin loading.

The settlement at a given degree of consolidation still follows the
compression law per cell, with the local effective stress. Cells near a
drained boundary are at their final stress early and yield early. The
settlement is therefore not the degree of consolidation times a final
settlement; see [The degree of consolidation applied to the
load](#the-degree-of-consolidation-applied-to-the-load).

### Submergence

Submergence can be used with the Terzaghi model. The relief lowers the
total stress and depends on the settlement, so it enters the source term
\( \partial\sigma/\partial t \). The pore pressure and the relief are then
solved together with the Newton step of the Darcy model, see
[Numerical method](numerics.md). The storage in that step is
\( m_v h_0 \) and does not come from the compression law.

### What is rejected

- `ck` with Terzaghi: \( c_v \) is constant.
- `cv` or `ch` with Darcy, so that a value is never silently ignored.
- `cv` missing with Terzaghi.
- `kv` for some soils only, see [Layer boundaries](#layer-boundaries).
- `qw` without `kh` for a soil that the drain crosses.

In a fit, the permeability multiplier acts on `cv` and `ch`. In a Monte
Carlo run the permeability variation does the same. See
[Calibration and Monte Carlo](probabilistic.md).

### Relation to the Darcy model

The Darcy model has no \( c_v \), but an equivalent value follows from
its storage. Below the preconsolidation stress the stiffness is
\( a/\sigma' \). On the virgin line it is close to \( b/\sigma' \); it is
not exactly that, because the plastic strain is creep and depends on the
rate. In the chosen strain measure:

\[
c_v \approx \frac{k_v\, \sigma'}{\gamma_w\, a}
\quad \text{(overconsolidated)},
\qquad
c_v \approx \frac{k_v\, \sigma'}{\gamma_w\, b}
\quad \text{(virgin)}
\]

This equivalent \( c_v \) rises with stress, drops by the factor
\( b/a \) when a cell passes its preconsolidation stress, and drops
further when `ck` lowers the permeability. One `cv` per soil cannot
follow that. The value must represent the stress range of the project.
For a load that takes the soil past its preconsolidation stress, that is
the value on the virgin line.

When the Darcy model has a constant stiffness, the two models are the
same. The test `matches_darcy_with_constant_stiffness` runs both on two
layers with drains over part of the depth, an installation time, a vacuum
and a ramp, with `kv = cv * mv * gamma_w`.

### Which model to choose

Choose **Terzaghi** when:

- the site data give \( c_v \) and \( c_h \), and no permeability;
- a calculation made with a degree of consolidation, by hand or with
  another program, has to be followed;
- rate and magnitude are to be calibrated apart: `cv` sets the rate and
  does not depend on a, b and c.

Choose **Darcy** when:

- the permeability is known, or the change of the consolidation rate with
  stress matters: soft soil that is loaded far past its preconsolidation
  stress, large strains, `ck`;
- the pore pressure late in the process matters, where creep holds it up;
- unloading and reloading are part of the load history.

The limitations of the Terzaghi model are listed in
[Limitations](../guide/limitations.md).

## The degree of consolidation applied to the load

The classic way to use Terzaghi's theory does not solve a pore pressure
field. It computes one number per layer, the degree of consolidation
\( U(t) \), and applies it to the load or to the settlement. Hand
calculations work this way. This model does not, but the method is
described here because results are often compared with it.

### The method

1. Compute the degree of consolidation of the layer from closed forms.
2. Set the effective stress at every depth of the layer to

    \[
    \sigma'(z,t) = \sigma'_0(z) + U(t)\, \Delta\sigma(z)
    \]

3. Compute the strain from the compression law at that stress, and sum
   over the depth.

A second variant skips step 2. It computes the settlement of the layer as
if it were drained, \( s_{drained}(t) \), creep included, and multiplies:
\( s(t) = U(t)\, s_{drained}(t) \).

### Closed forms

All of these hold for one layer with constant \( c_v \) and \( c_h \).
\( d \) is the drainage length: the layer thickness with one drained
side, half of it with two. \( T_v = c_v t/d^2 \) and
\( M = \tfrac{\pi}{2}(2m+1) \).

Instant load (Terzaghi 1925, 1943):

\[
U_v = 1 - \sum_{m=0}^{\infty} \frac{2}{M^2}\, e^{-M^2 T_v}
\]

For \( U_v < 0.6 \) this is close to \( \sqrt{4 T_v/\pi} \) (Taylor,
1948).

Load that grows linearly up to \( t_c \) (Olson, 1977), with
\( T_c = c_v t_c/d^2 \). \( U_v \) is the settlement over the final
settlement under the full load:

\[
U_v = \frac{1}{T_c}\left[ T_v - \sum_{m=0}^{\infty} \frac{2}{M^4}
\left( 1 - e^{-M^2 T_v} \right) \right]
\quad (T_v \le T_c)
\]

\[
U_v = 1 - \frac{1}{T_c} \sum_{m=0}^{\infty} \frac{2}{M^4}
\left( e^{M^2 T_c} - 1 \right) e^{-M^2 T_v}
\quad (T_v > T_c)
\]

These are the expressions of [`olson_ramp`](#olson_ramp), written for
\( U_v \) instead of \( \bar{u}/q \): during the ramp
\( U_v = T_v/T_c - \bar{u}/q \), after it \( U_v = 1 - \bar{u}/q \).

Radial flow to drains with equal strain (Barron 1948, Hansbo 1981), with
\( \mu \) as under [Vertical drains](#vertical-drains):

\[
U_h = 1 - \exp\left( -\frac{8\, c_h\, t}{\mu\, D_e^2} \right)
\]

Vertical and radial flow together (Carrillo, 1942):

\[
1 - U = (1 - U_v)(1 - U_h)
\]

Several load stages are superposed: each stage gets its own \( U \) from
its own start time.

### Why it was not chosen

The closed forms cover one homogeneous layer with drains over its full
depth that work from the start. Every case outside that needs an extra
rule. Solving the diffusion equation on the cells needs none, uses the
load, boundary and drain input as it is, and converges to the closed
forms where they hold. It also gives the pore pressure per cell, so the
compression law gets the local effective stress.

### Where the results differ

**Pore pressure against depth.** The method gives every depth the same
share \( U \) of the load. With vertical flow that is not what happens:
soil near a drained boundary is consolidated long before the middle of
the layer. With a non-linear compression law the settlement then differs,
also in one homogeneous layer. See the comparison below.

**Layered profiles.** A closed form needs one \( c_v \) and one drainage
length. Layers are replaced by an equivalent layer, or each layer gets
its own drainage length. Neither satisfies the flux condition at the
boundaries in general. The model solves the layers together, with the
rule of [Layer boundaries](#layer-boundaries).

**Drains over part of the depth.** The product rule holds for a layer
with drains over its full depth. Below the drain tip the soil drains
vertically to the drained zone, which is itself still consolidating. The
hand method needs an assumption for the drainage length of that zone.
The model has the sink in the cells above the tip only and the vertical
flow between the zones in the same equation.

**Installation time.** The product rule assumes that vertical and radial
flow start together from a uniform pore pressure. With drains installed
after loading, the pore pressure at installation is no longer uniform.
A hand calculation usually restarts \( U_h \) at installation for the
remaining excess pore pressure, which is an approximation. In the model the sink
is switched on in the step that starts at `t_install`.

**Vacuum.** A vacuum is not a load on the surface. It lowers the pore
pressure through the drains and is lost in part through the drained top.
A hand calculation usually treats it as an extra load with the same
\( U \). The
model puts the drain pressure \( u_d = -p_{vac} \) in the sink.

No comparison was computed for the last four points. The differences are
those between a general solution of the equation and a closed form used
outside its conditions.

### Comparison for one layer

The script `docs/scripts/consolidation_terzaghi.py` computes the hand
method without the model and compares it with the model. The case is one
clay layer of 6 m, drained at the top and impervious at the base, with
the water table at the surface, under an instant uniform load of 40 kPa.
The parameters are illustrative, not site data.

| Parameter | Value |
|---|---|
| unit weight | 15 kN/m3 |
| a, b, c (linear strain) | 0.02, 0.15, 0.008 |
| POP | 15 kPa |
| \( c_v \), \( c_h \) | 0.01, 0.02 m2/day |
| drains | triangular, spacing 1.5 m, \( d_w \) = 0.066 m, \( d_s \) = 0.15 m, \( k_h/k_s \) = 3, full depth |
| \( D_e \), \( \mu \) | 1.575 m, 4.059 |

\( T_v = 1 \) is at 3600 days and \( U_h = 0.5 \) at 43.6 days.

The hand calculation takes \( U(t) \) from the closed forms above. It
divides the layer in sublayers of 0.05 m and sets the stress of each to
\( \sigma'_0 + U(t)\,q \). For a known stress history the creep law can
be integrated exactly, which gives the strain

\[
\varepsilon(t) = a \ln\frac{\sigma'(t)}{\sigma'_0}
+ c \ln\left( 1 + \frac{1}{\tau_0} \int_0^t
\left( \frac{\sigma'(s)}{\sigma'_{p0}} \right)^{(b-a)/c} ds \right)
\]

The integral is computed with the trapezium rule. The model runs with
`dz = 0.05`, `dt0 = 1e-3` and `growth = 1.02`, which gives 617 steps to
10 000 days.

**Degree of consolidation.** The model value is
\( 1 - \bar{u}/q \). The two agree in all three variants. The largest
difference after the first step is 0.0027 with drains only, 0.0024 with
drains and vertical flow, and 0.0022 with vertical flow only. This is the
error of the time step.

| t [day] | Drains only, hand | model | Drains and vertical, hand | model | Vertical only, hand | model |
|---|---|---|---|---|---|---|
| 10 | 0.1470 | 0.1468 | 0.1977 | 0.1974 | 0.0595 | 0.0593 |
| 30 | 0.3793 | 0.3785 | 0.4432 | 0.4423 | 0.1030 | 0.1028 |
| 100 | 0.7959 | 0.7934 | 0.8343 | 0.8319 | 0.1881 | 0.1878 |
| 300 | 0.9915 | 0.9905 | 0.9943 | 0.9935 | 0.3257 | 0.3253 |
| 1000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.5914 | 0.5904 |
| 3000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.8963 | 0.8941 |
| 10000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.9991 | 0.9989 |

"Drains only" has \( c_v = 10^{-9} \) m2/day.

**Settlement.** "A, stress" is the method above. "A, U x drained" is the
second variant. "B" is the model. Values in m.

| t [day] | Drains only: A, stress | A, U x drained | B | Vertical only: A, stress | A, U x drained | B |
|---|---|---|---|---|---|---|
| 10 | 0.0631 | 0.1162 | 0.0631 | 0.0331 | 0.0470 | 0.0692 |
| 30 | 0.1944 | 0.3198 | 0.1945 | 0.0506 | 0.0869 | 0.1125 |
| 100 | 0.6668 | 0.7171 | 0.6641 | 0.0925 | 0.1694 | 0.1945 |
| 300 | 0.9057 | 0.9456 | 0.9037 | 0.2476 | 0.3107 | 0.3305 |
| 1000 | 1.0012 | 1.0115 | 1.0002 | 0.6014 | 0.5982 | 0.6294 |
| 3000 | 1.0611 | 1.0643 | 1.0604 | 0.9217 | 0.9539 | 0.9309 |
| 10000 | 1.1211 | 1.1221 | 1.1206 | 1.0960 | 1.1211 | 1.0967 |

![Settlement against time for three variants: the hand method with the degree of consolidation on the stress, the hand method with the degree of consolidation times the drained settlement, and the model](../assets/figures/consolidation_terzaghi.png)

What the comparison shows:

- **Drains only.** The pore pressure is uniform over the depth, so
  \( \sigma'_0 + U q \) is the effective stress of every cell. Method A
  on the stress and the model are then the same calculation. They differ
  by at most 0.0027 m, around day 135, and by 0.0005 m at 10 000 days.
  This is the case where the two should agree, and they do.
- **Vertical flow only.** The degree of consolidation agrees, the
  settlement does not. The model is ahead of method A by up to 0.110 m,
  at day 158: 0.19 m against 0.09 m at 100 days. The soil near the
  drained top carries the full load early and yields, while method A
  gives all depths 19 % of the load, which is below the preconsolidation
  stress almost everywhere. The two meet again when consolidation ends:
  1.097 m and 1.096 m at 10 000 days.
- **Drains and vertical flow.** The difference is the same early on,
  +0.036 m at 10 days and at most +0.045 m around day 17. It is gone at
  300 days, because the drains make the pore pressure nearly uniform.
- **U times the drained settlement** differs from the model in all three
  variants: by up to 0.131 m with drains only (day 26) and 0.093 m with
  drains and vertical flow (day 23), both too much settlement, and by up
  to 0.038 m with vertical flow only. With a compression law that is not
  linear in the stress, a share of the load does not give the same share
  of the settlement. The drained settlement at 10 000 days is 1.122 m.

For a linear soil without creep all three give \( s(t) = U(t)\,s_\infty \)
(test `settlement_without_creep`).

### MSettle and D-Settlement

The MSettle 8.2 manual (Visschedijk and Trompille, 2009) was read for
this section. MSettle is the predecessor of D-Settlement. According to
the manual:

- The Terzaghi model of MSettle is a degree-of-consolidation method. It
  does not compute a pore pressure distribution. The layer deformation is
  the degree of consolidation times the deformation under fully drained
  conditions, for the Isotache and NEN-Bjerrum models:
  \( \Delta h = U(t)\, \Delta h_{drained}(\sigma', t) \) (section 15.2.1,
  equation 19). The effective stress in that calculation disregards the
  excess pore pressure (section 15.2.4). This is the variant "U times the
  drained settlement" above, not the Terzaghi model of this page.
- Layers between drained boundaries are replaced by one fictitious layer
  with an equivalent coefficient, from
  \( \sum h_i / \sqrt{c_{v,eq}} = \sum h_i/\sqrt{c_{v,i}} \), and the
  same for \( c_h \) (section 15.2.2, equation 21).
- With drains, the influence of drains and dewatering is averaged along
  a full layer, which the manual calls a limitation "especially
  important for the layer in which the vertical drain ends" (section
  1.5.1). Drains are a leakage term \( (\varphi - \varphi_{drain})/\lambda^2 \)
  in the consolidation equation (section 15.4.1, equation 31). For radial
  flow the leakage length is
  \( \lambda^2 = D_e^2 k_y F(n) / (8 k_x) \), with the \( F(n) \) of
  Barron given under [Vertical drains](#vertical-drains) (section 15.4.2,
  equation 33). That is the sink of this page without smear and well
  resistance; equation 33 has no term for either.
- Submerging with Terzaghi is an initial load reduction from the final
  settlement (sections 1.5 and 13.7.1).
- The manual names as limitations of its Terzaghi model, against its
  Darcy model: the settlement after consolidation always equals the
  drained settlement, also when unloading followed shortly after
  loading; the same consolidation period for loading and for
  un/reloading; and less accuracy with layers of different
  \( c_v \) and with drains (section 1.5.1). It recommends the Darcy
  model "under most circumstances".

What follows from this for a comparison:

- A calculation of MSettle with Terzaghi cannot be reproduced exactly
  with the Terzaghi model of this page. The two agree in the degree of
  consolidation of one homogeneous layer. They differ in the settlement
  during consolidation, as the columns "A, U x drained" and "B" of the
  table show for one case.
- At layer boundaries the two differ as well. A homogeneous layer in the
  scaled depth \( z/\sqrt{c_v} \) has a continuous gradient in that
  depth. That equals the flux condition only when
  \( m_v \sqrt{c_v} \) is the same in the layers. The rule of this model
  without `kv` assumes equal \( m_v \). This remark is a derivation made
  for this page, not a statement of the manual.
- The Darcy model accepts \( c_v \) as input for the storage. According
  to the D-Settlement 23.2 user manual (Deltares, 2023, equation 17.8)
  this is converted to a permeability that falls with strain, from the
  compression parameters and the preconsolidation stress. It is therefore
  not a constant \( c_v \) and not the Terzaghi model of this page. The
  same conversion is available here as a helper:
  `isotache darcy-from-cv` and the Python function `darcy_from_cv` print
  the `kv`, `kh` and `ck` for the Darcy model, see the
  [command line reference](../guide/cli.md#darcy-from-cv). On the virgin
  line the stiffness is \( m_v = b/\sigma' \), so a constant \( c_v \) needs
  \( k = b\,\gamma_w c_v/\sigma' \), which is
  \( k_0\,10^{-\varepsilon/c_k} \) with \( c_k = b \ln 10 \). For an
  elastic soil this is the non-linear theory of Davis and Raymond (1965),
  in which \( \ln(\sigma'_f/\sigma') \) follows Terzaghi's equation; the
  test `constant_cv_gives_the_solution_of_davis_and_raymond` checks the
  Darcy model with these parameters against it.
- D-Settlement divides the consolidation coefficient by the creep rate
  reference time (verification report, section 4.12). With a reference
  time other than 1 day a \( c_v \) from a D-Settlement input must be
  divided by it before it is used here.

**D-Settlement 23.2.** The user manual and the verification report of
D-Settlement 23.2 (Deltares, 2023) were read later. The Terzaghi model,
the equivalent layer and the leakage length are described there as in the
MSettle manual. Three Terzaghi benchmarks of the report were rebuilt, see
[MSettle manual benchmarks](../validation/msettle.md#benchmarks-from-the-d-settlement-232-report):

- The degree of consolidation of one homogeneous layer agrees at the
  0.01 % of the tables (benchmarks 3-8 b and 3-14 a), and the head in
  mid-layer within 0.006 m (3-9 A).
- The settlement during consolidation differs, as expected. For the
  nearly linear soil of benchmark 4-1 the difference is 1.5 % at most.
  For the oedometer sample of benchmarks 3-8 b and 3-14 a, with loading
  and unloading steps and creep, this model gives 7.53 mm against
  7.66 mm at 80 days with drainage at both sides, and 2.37, 4.45 and
  6.51 mm against 1.41, 3.21 and 5.31 mm at 10, 40 and 80 days with
  drainage at one side. In the second case consolidation is far from
  complete (72 % at 80 days), and the soil near the drained side yields
  early, as in the comparison of method A and B above.

!!! note "What has not been compared"
    No D-Settlement result with Terzaghi consolidation and drains, or
    with more than one layer, was computed against this model: benchmarks
    3-11, 3-12, 4-9 and 4-10 use sand walls, dewatering, water loads or
    parameters this model rejects.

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
- **Coupling in the Terzaghi model.** With
  `settings.consolidation = "terzaghi"` creep and changes of stiffness
  produce no pore pressure, and the flow geometry is the initial one.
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
\mu = 3.832
\]

\[
c_h = \frac{k_h \sigma'}{\gamma_w a} = 0.2039\ \text{m}^2/\text{day},
\qquad
\frac{\bar{u}}{q} = \exp\left( -\frac{8 c_h t}{\mu D_e^2} \right) = 1 - U_h
\]

The test runs to the times at which \( U_h \) is 0.3 and 0.9 and compares
\( \bar{u}/q \) with 0.7 and 0.1.

### Tests of the Terzaghi model

The tests in `crates/core/tests/terzaghi_model.rs` run the model with
`Consolidation::Terzaghi`, cells of 0.05 m and a time step that grows by
1 % per step:

| Test | Compared with |
|---|---|
| `instant_load_single_and_double_drainage` | the series for \( \bar{u} \) and \( u(z) \) at \( T_v \) = 0.05, 0.2, 0.8 |
| `ramp_load_olson` | Olson (1977), \( T_c = 0.2 \) |
| `radial_flow_hansbo` | \( 1 - \exp(-8 T_h/\mu) \), with \( \mu \) and \( D_e \) written out |
| `combined_flow_carrillo` | Carrillo's product rule |
| `two_stages_superpose` | the sum of an instant and a ramp solution |
| `settlement_without_creep` | \( a \ln(\sigma'/\sigma'_0) \) per cell, with \( u \) from the series |
| `matches_darcy_with_constant_stiffness` | the Darcy model with `kv = cv * mv * gamma_w` |
| `two_layers_against_eigenfunctions` | the exact two-layer solution, for both rules at the boundary |
| `single_soil_kv_makes_no_difference` | the same column without `kv` |
| `well_resistance_uses_kh` | \( 1 - \exp(-8 T_h/\mu) \) with the well resistance term in \( \mu \) |
| `submerged_fill_end_state` | the fixed point of the final settlement, and the Darcy model |
| `submerged_fill_during_consolidation` | the stress balance at every output time |
| `large_steps_are_stable` | steps far larger than the consolidation time |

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
    n2, s2 = n * n, s * s
    mu = (n2 / (n2 - 1) * (np.log(n / s) + 3.0 * np.log(s) - 0.75)
          + s2 / (n2 - 1) * (1 - s2 / (4 * n2))
          + 3.0 / (n2 - 1) * ((s2 * s2 - 1) / (4 * n2) - s2 + 1))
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
- Den Haan, E.J. (1996). A compression model for non-brittle soft clays
  and peat. *Géotechnique*, 46(1), 1-16. (Cited for the isotache model;
  not opened for this page.)
- Deltares (2023). *D-Settlement. Embankment design and soil settlement
  prediction. Verification Report*, version 23.2. Deltares, Delft.
- Davis, E.H. and Raymond, G.P. (1965). A non-linear theory of
  consolidation. *Géotechnique*, 15(2), 161-173. (Cited for the closed
  form of the test; not opened for this page.)
- Deltares (2023). *D-Settlement. Embankment design and soil settlement
  prediction. User Manual*, version 23.2. Deltares, Delft.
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
- Visschedijk, M.A.T. and Trompille, V. (eds.) (2009). *MSettle Version
  8.2. Embankment Design and Soil Settlement Prediction*. Deltares, Delft.
