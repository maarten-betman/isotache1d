# Closed-form solutions

This page lists the verification tests of the solver that compare the model
with a closed-form solution, and shows each comparison as a figure and a
table of errors.

The tests are unit tests in the Rust core (`crates/core/src/column.rs`,
`load.rs` and `section.rs`). They run with `cargo test --release`. Their
tolerances are fixed: a change to the code that makes one of them fail is
wrong, and the tolerance is not loosened.

The figures and tables on this page do not come from the Rust tests. They
are computed again through the Python package by
`docs/scripts/validation_analytical.py`, so they are a second, independent
run of the same set-ups:

```
python3 docs/scripts/validation_analytical.py
```

## Summary

"Tolerance" is what the Rust test enforces. "Largest difference" is what the
script on this page finds for the same set-up.

| Test | Compared quantity | Tolerance of the test | Largest difference found here |
|---|---|---|---|
| `terzaghi` | average excess pore pressure over the load, at \(T_v\) = 0.05, 0.2, 0.8 | 0.01 | 0.0020 |
| `terzaghi_profile` | excess pore pressure over the load in every cell, at \(T_v\) = 0.2 | 0.01 | 0.0008 |
| `olson_ramp` | average excess pore pressure over the final load, at \(T_v\) = 0.1, 0.2, 0.4 | 0.01 | 0.0021 |
| `hansbo` | average excess pore pressure over the load, at \(U_h\) = 0.3, 0.9 | 0.01 | 0.0025 |
| `creep` | strain in every cell at 1000 days, linear and natural strain | 2 % | 0.35 % |
| `nen_bjerrum_creep` | strain in every cell at 1000 days | 2 % | 0.35 % |
| `submerged_fill` | final settlement, four cases | 0.1 % | 1.6e-12 (relative) |
| `submerged_crust` | final settlement | 0.1 % | 1.8e-9 (relative) |
| `uniform_strip_centre` (`load.rs`) | stress under the centre of a strip of 100 kPa | 1e-10 kPa | 1.1e-14 kPa |
| `trapezoid_numerical` (`load.rs`) | stress under a trapezoidal load of 54 kPa, five points | 1e-4 kPa | 7.8e-10 kPa |
| `limits` (`load.rs`) | stress at very small depth and under a very wide load | 0.01 and 0.001 kPa | below 1e-5 kPa |
| `wide_load_matches_1d` (`section.rs`) | settlement under a very wide strip against the uniform 1D load | 0.01 % | not reproduced, see below |

## How the test set-ups are reproduced in Python

Most tests need an initial effective stress that is the same at every depth.
Then the elastic part of the abc model, \(\mathrm{d}\varepsilon = a\,\mathrm{d}\ln\sigma'\),
has one stiffness \(\sigma'/a\) for the whole layer. In linear strain the
coefficient of consolidation is

\[
c_v = \frac{k_v\,\sigma'}{\gamma_w\,a}
\]

The Rust tests get this state by overwriting the stress of the cells after
the column is built (helper `uniform` in the test module): effective stress
`se` in every cell and an initial preconsolidation stress of 1e9 kPa, so that
the soil stays on the reloading branch.

A case file cannot overwrite cell stresses. The script reaches the same
state with unit weights:

- The soil under test has `gamma_sat = 9.81` kN/m3 and lies below the water
  table. It has no submerged weight, so it adds no effective stress.
- A cap of 1 mm on top of it weighs exactly `se` under water. The cap is
  stiff (`a = 1e-9`) and permeable (`kv = 1000` m/day). It replaces the
  drained surface of the test.
- `pop = 1e9` kPa keeps the soil on the reloading branch.
- A uniform load is a strip load from x = -1e7 m to x = +1e7 m.

The model averages the excess pore pressure over the whole vertical, cap
included. The script takes the average over the cells of the soil under test.

!!! note
    The cap changes the column by 1 mm. The differences in the tables below
    are therefore not bit-for-bit the differences inside the Rust tests, but
    they are computed with the same cell size and the same time grid.

## Terzaghi: one-dimensional consolidation

Tests `terzaghi` and `terzaghi_profile` in `column.rs`.

**Problem.** A layer of thickness \(H\) is drained at the top and impervious
at the base. A uniform load \(q\) is applied at \(t = 0\). The soil is linear
elastic with a constant \(c_v\).

**Closed form** (Terzaghi 1925, 1943). With \(T_v = c_v t / H^2\),
\(M = (2k+1)\pi/2\) and \(z\) the depth below the drained surface:

\[
\frac{u(z,t)}{q} = \sum_{k=0}^{\infty} \frac{2}{M}\,\sin\!\left(\frac{M z}{H}\right) e^{-M^2 T_v}
\qquad
\frac{\bar u(t)}{q} = \sum_{k=0}^{\infty} \frac{2}{M^2}\, e^{-M^2 T_v}
\]

The tests and the script sum the first 200 and 400 terms.

**Parameters.** \(H\) = 5 m, `a` = 0.01, `kv` = 1e-4 m/day, effective stress
100 kPa, \(q\) = 1 kPa, linear strain, no creep (`c = 0`). This gives
\(c_v\) = 0.1019 m2/day; \(T_v = 1\) is 245.3 days. Cell size 0.05 m. Time
grid: first step 1e-4 day, growth factor 1.03, no upper limit on the step.

The load raises the effective stress from 100 to 101 kPa, so the stiffness
of the model changes by 1 % during the test. The closed form has a constant
stiffness.

**Tolerance.** `terzaghi`: \(|\bar u/q - \text{closed form}| < 0.01\) at
\(T_v\) = 0.05, 0.2 and 0.8. `terzaghi_profile`: \(|u/q - \text{closed form}| < 0.01\)
in every cell at \(T_v\) = 0.2. The same test checks that asking for a
profile does not change the result, that the effective stress of each cell
equals \(\sigma'_0 + q - u\), and that the base of the column does not move.

![Average degree of consolidation against time factor, model and Terzaghi series](../assets/figures/analytical_terzaghi.png)

Average excess pore pressure over the load, each run ending at the time
compared:

| \(T_v\) | t [day] | closed form | model | difference |
|---|---|---|---|---|
| 0.05 | 12.3 | 0.7477 | 0.7479 | +0.0002 |
| 0.2 | 49.1 | 0.4959 | 0.4963 | +0.0004 |
| 0.8 | 196.2 | 0.1126 | 0.1146 | +0.0020 |

Over all 403 steps of a run to \(T_v = 2\) the largest difference is 0.0020,
at \(T_v\) = 0.91. The error grows with time because the step grows by 3 %
per step and backward Euler is first-order accurate in time; see
[Numerical method](../theory/numerics.md).

![Excess pore pressure over depth at three time factors, model and Terzaghi series](../assets/figures/analytical_terzaghi_profile.png)

| \(T_v\) | cells | largest difference in \(u/q\) | at depth [m] | part of the test |
|---|---|---|---|---|
| 0.05 | 100 | 0.0014 | 1.175 | no |
| 0.2 | 100 | 0.0008 | 1.975 | yes |
| 0.8 | 100 | 0.0031 | 4.975 | no |

## Olson: load that increases linearly

Test `olson_ramp` in `column.rs`.

**Problem.** As above, but the load grows linearly from 0 at \(t = 0\) to
\(q\) at \(t_c\) and is constant afterwards.

**Closed form** (Olson 1977). With \(T_c = c_v t_c / H^2\), the average
excess pore pressure over the final load is

\[
\frac{\bar u}{q} =
\begin{cases}
\dfrac{1}{T_c} \displaystyle\sum_{k=0}^{\infty} \dfrac{2}{M^4}\left(1 - e^{-M^2 T_v}\right) & T_v \le T_c \\[2ex]
\dfrac{1}{T_c} \displaystyle\sum_{k=0}^{\infty} \dfrac{2}{M^4}\left(e^{M^2 T_c} - 1\right) e^{-M^2 T_v} & T_v > T_c
\end{cases}
\]

The code writes the second line as \(e^{-M^2 (T_v - T_c)} - e^{-M^2 T_v}\) to
avoid the large exponent.

**Parameters.** As for Terzaghi, with \(T_c\) = 0.2 (49.1 days). In the model
the load of a stage is evaluated at the end of each step, and during
placement the step is at most 1/20 of the placement time.

**Tolerance.** \(|\bar u/q - \text{closed form}| < 0.01\) at \(T_v\) = 0.1,
0.2 and 0.4.

![Average excess pore pressure under a ramp load, model and Olson's solution](../assets/figures/analytical_olson_ramp.png)

| \(T_v\) | t [day] | closed form | model | difference |
|---|---|---|---|---|
| 0.1 | 24.5 | 0.3811 | 0.3804 | -0.0007 |
| 0.2 | 49.1 | 0.6636 | 0.6615 | -0.0021 |
| 0.4 | 98.1 | 0.3908 | 0.3896 | -0.0012 |

Over all steps of a run to \(T_v = 2\) the largest difference is 0.0021, at
the end of placement.

## Hansbo: radial consolidation to vertical drains

Test `hansbo` in `column.rs`.

**Problem.** A layer with vertical drains over its full thickness and no
vertical flow. A uniform load \(q\) is applied at \(t = 0\).

**Closed form.** The equal-strain solution of Barron (1948) in the form of
Hansbo (1981), with smear and without well resistance:

\[
U_h = 1 - \exp\!\left(-\frac{8\,c_h\,t}{\mu\,D_e^2}\right)
\qquad
n = \frac{D_e}{d_w},\quad s = \frac{d_s}{d_w}
\]

\[
\mu = \frac{n^2}{n^2-1} \left( \ln\frac{n}{s} + \frac{k_h}{k_s} \ln s - \frac{3}{4} \right)
+ \frac{s^2}{n^2-1} \left( 1 - \frac{s^2}{4 n^2} \right)
+ \frac{k_h}{k_s}\, \frac{1}{n^2-1} \left( \frac{s^4-1}{4 n^2} - s^2 + 1 \right)
\]

with \(c_h = k_h \sigma'/(\gamma_w a)\). The model uses \(D_e = 1.05\,S\) for
a triangular pattern and \(1.13\,S\) for a square pattern, with \(S\) the
drain spacing. The model applies the same expression as a sink term in every
cell, so this test checks the implementation of the sink and of the time
integration. It does not check the equal-strain assumption itself.

**Parameters.** Thickness 5 m, `a` = 0.01, `kh` = 2e-4 m/day, `kv` = 1e-12
m/day (no vertical flow), effective stress 100 kPa, \(q\) = 1 kPa, linear
strain. Drains: spacing 1.2 m, triangular, `dw` = 0.066 m, `ds` = 0.15 m,
`kh_ks` = 3, length 5 m, no well resistance. This gives \(D_e\) = 1.26 m,
\(\mu\) = 3.832, \(c_h\) = 0.2039 m2/day and a rate
\(8 c_h/(\mu D_e^2)\) = 0.2681 per day. Cell size 0.25 m; time grid as for
Terzaghi.

**Tolerance.** \(|\bar u/q - (1 - U_h)| < 0.01\) at the times where the
closed form gives \(U_h\) = 0.3 and 0.9.

![Degree of consolidation with vertical drains, model and Hansbo's solution](../assets/figures/analytical_hansbo.png)

| \(U_h\) | t [day] | closed form \(\bar u/q\) | model | difference |
|---|---|---|---|---|
| 0.3 | 1.33 | 0.7000 | 0.7003 | +0.0003 |
| 0.9 | 8.59 | 0.1000 | 0.1025 | +0.0025 |

Over all steps of a run to \(U_h\) = 0.999 the largest difference is 0.0025.

## Creep at constant effective stress

Tests `creep` and `nen_bjerrum_creep` in `column.rs`.

**Problem.** A drained layer that is normally consolidated (OCR = 1) and
carries no load. The effective stress stays at the preconsolidation stress,
and the layer creeps from \(t = 0\) (see
[Compression and creep](../theory/constitutive.md)).

**Closed form.** The abc-isotache model (Den Haan 1996) as implemented has
the creep rate

\[
\frac{\mathrm{d}\varepsilon_{vp}}{\mathrm{d}t} = \frac{c}{\tau_0}
\left(\frac{\sigma'}{\sigma'_{p0}}\right)^{(b-a)/c} \exp\!\left(-\frac{\varepsilon_{vp}}{c}\right)
\]

With \(\sigma' = \sigma'_{p0}\) and \(\varepsilon_{vp}(0) = 0\) this
integrates to

\[
\varepsilon(t) = c\,\ln\!\left(1 + \frac{t}{\tau_0}\right)
\]

The reference time \(\tau_0\) is 1 day. For the NEN-Bjerrum parameters the
same holds on log10: \(\varepsilon = C_\alpha \log_{10}(1 + t/\tau_0)\),
because the model converts \(c = C_\alpha/\ln 10\).

**Parameters.** Thickness 1 m, unit weight 15 kN/m3, water table at the
surface, `kv` = `kh` = 1000 m/day, base drained, four cells. `creep`:
`a` = 0.01, `b` = 0.1, `c` = 0.01, in linear and in natural strain.
`nen_bjerrum_creep`: `rr` = 0.02, `cr` = 0.25, `c_alpha` = 0.02, linear
strain. Time grid: first step 1e-3 day, growth factor 1.05, run to 1000 days.
These set-ups need no cap; the script uses them as they are in the tests.

**Tolerance.** The strain of every cell at 1000 days is within 2 % of the
closed form.

![Creep strain against time, model and closed form](../assets/figures/analytical_creep.png)

| Case | cells | closed form | model, all cells | difference |
|---|---|---|---|---|
| `creep`, linear strain | 4 | 0.06909 | 0.06885 | -0.35 % |
| `creep`, natural strain | 4 | 0.06909 | 0.06885 | -0.35 % |
| `nen_bjerrum_creep` | 4 | 0.06001 | 0.05980 | -0.35 % |

The curves in the figure are the strain derived from the settlement of every
step (the strain is the same in all cells). From 1 day onwards the largest
relative difference is 0.73 %, at 4.7 days. The model is below the closed
form: backward Euler evaluates the creep rate at the end of each step, where
it is lowest.

## Submergence of fill

Test `submerged_fill` in `column.rs`.

**Problem.** An elastic, drained layer with the water table at the surface
carries a uniform fill. Fill that settles below the water table loses
weight: \(\Delta\gamma = \gamma_{unsat} - \gamma_{sat} + \gamma_w\) per metre
(see [Loads, stress distribution and submergence](../theory/loads.md)).

**Closed form.** Let \(f(q)\) be the final compression of the layer under a
load \(q\). For a layer of thickness \(H\) with uniform initial stress
\(\sigma'_0\) and \(\varepsilon = a \ln((\sigma'_0 + q)/\sigma'_0)\):

\[
f(q) = H\,\varepsilon \ \ \text{(linear strain)}
\qquad
f(q) = H\left(1 - e^{-\varepsilon}\right) \ \ \text{(natural strain)}
\]

The final settlement \(s\) is the root of

\[
s = f\bigl(q_{fill} + q_{extra} - \Delta\gamma\,\min(s,\,h_{fill})\bigr)
\qquad h_{fill} = \frac{q_{fill}}{\gamma_{unsat}}
\]

The test and the script solve it by bisection. This follows from the
definition of the submergence rule; it is not taken from a publication.

**Parameters.** \(H\) = 10 m, `a` = 0.1, \(\sigma'_0\) = 50 kPa, `kv` = 10
m/day, base drained, cell size 0.1 m, run to 1000 days. Fill: 18 kN/m3
unsaturated, 20 kN/m3 saturated, so \(\Delta\gamma\) = 7.81 kPa/m. Two load
cases: a fill of 90 kPa (5 m high, submerges partly), and a fill of 9 kPa
(0.5 m high, submerges completely) under a surcharge of 80 kPa that is not
fill. Both in linear and in natural strain.

**Tolerance.** Settlement within 0.1 % of the root. The test also requires
that submergence lowers the settlement by more than 1 %, so that the case
tests something.

![Final settlement against fill load with submergence, model and closed form](../assets/figures/analytical_submerged_fill.png)

Final settlement [m]:

| strain | fill [kPa] | surcharge [kPa] | closed form without submergence | closed form | model | relative difference |
|---|---|---|---|---|---|---|
| linear | 90 | 0 | 1.0296 | 0.9738 | 0.9738 | 1.4e-12 |
| linear | 9 | 80 | 1.0225 | 0.9940 | 0.9940 | 1.5e-12 |
| natural | 90 | 0 | 0.9784 | 0.9302 | 0.9302 | 1.5e-12 |
| natural | 9 | 80 | 0.9719 | 0.9462 | 0.9462 | 1.6e-12 |

The figure extends the test to fill loads from 10 to 180 kPa without
surcharge. The largest relative difference over that range is 1.7e-12.

## Submergence of soil above the water table

Test `submerged_crust` in `column.rs`.

**Problem.** Soil that starts above the water table submerges too. A stiff
crust of 1 m lies above the water table on a soft elastic layer of 10 m. A
uniform load \(q\) that is not fill is applied. The crust behaves like a
fill of 1 m that stands at the water table.

**Closed form.** The crust has \(\gamma_{unsat} = \gamma_{sat}\), so a
submerged metre loses \(\gamma_w\):

\[
s = H\,a\,\ln\frac{\sigma'_0 + q - \gamma_w \min(s,\ 1\,\text{m})}{\sigma'_0}
\]

**Parameters.** Soft layer: \(H\) = 10 m, `a` = 0.1, \(\sigma'_0\) = 50 kPa.
Crust: `a` = 1e-9. \(q\) = 90 kPa, linear strain, base drained, cell size
0.1 m. In the script the crust has a unit weight of 50 kN/m3, so that it
gives the 50 kPa on the soft layer; the test sets that stress directly.

**Tolerance.** Settlement within 0.1 % of the root.

![Final settlement against load with a crust that submerges, model and closed form](../assets/figures/analytical_submerged_crust.png)

| | settlement [m] |
|---|---|
| model without submergence | 1.0296 |
| closed form | 0.9600 |
| model | 0.9600 |
| relative difference | 1.8e-9 |

For loads from 10 to 180 kPa the largest relative difference is 3.2e-9.

## Stress under strip loads

Tests `uniform_strip_centre`, `trapezoid_numerical` and `limits` in
`load.rs`.

**Problem.** The vertical stress increase in the subsoil under a strip load
(plane strain) with a surface pressure that is piecewise linear in x.

**Closed form.** The model integrates Flamant's solution for a line load
\(p\) on a homogeneous elastic half-space over the load, segment by segment,
in closed form. For a line load at horizontal distance \(r\) and depth \(z\)
(Poulos & Davis 1974):

\[
\sigma_z = \frac{2p}{\pi}\,\frac{z^3}{(r^2 + z^2)^2}
\]

For a uniform strip of pressure \(q\) and half-width \(B\), with
\(\theta_1 = \arctan\frac{x+B}{z}\), \(\theta_2 = \arctan\frac{x-B}{z}\) and
\(\alpha = \theta_1 - \theta_2\):

\[
\sigma_z = \frac{q}{\pi}\bigl[\alpha + \sin\alpha\,\cos(\theta_1 + \theta_2)\bigr]
\]

Under the centre this is \(\sigma_z/q = (\alpha + \sin\alpha)/\pi\) with
\(\alpha = 2\arctan(B/z)\), which gives 0.818 at \(z = B\).

**What the tests check.**

- `uniform_strip_centre`: strip of 2 m and 100 kPa, centre line, \(z\) = 0.2,
  1 and 5 m, against the centre formula. Tolerance 1e-10 kPa. Also
  \(\sigma_z/q\) = 0.8183 at \(z = B\), tolerance 1e-4.
- `trapezoid_numerical`: trapezoidal load of 54 kPa (toes at x = -14 and 14
  m, crest from -5 to 5 m) at five points, against a midpoint-rule
  integration of the line-load solution with 200 000 intervals. Tolerance
  1e-4 kPa.
- `limits`: at \(z\) = 0.001 m the stress equals the surface pressure (54
  kPa under the crest, 27 kPa halfway up the slope), tolerance 0.01 kPa. A
  strip of 2e6 m gives 10 kPa of 10 kPa at 20 m depth, tolerance 0.001 kPa.

**How the script reads the stress from the model.** The Python package does
not return the stress increase of a load. The script runs a drained, elastic
vertical until the excess pore pressure is gone and takes the effective
stress of each cell at the end minus the effective stress at \(t = 0\). The
remaining excess pore pressure is below 1e-100 kPa. Where the test asks for
one depth, the script uses a single cell centred on that depth.

![Vertical stress increase with depth under a uniform strip, model and closed form](../assets/figures/analytical_strip_load.png)

Strip of 2 m and 100 kPa, centre line [kPa]:

| z [m] | closed form | model | difference |
|---|---|---|---|
| 0.2 | 99.676096 | 99.676096 | 0 |
| 1.0 | 81.830989 | 81.830989 | 0 |
| 5.0 | 24.809280 | 24.809280 | 1.1e-14 |

Over the four verticals of the figure (x = 0, 1, 2 and 4 m, 200 depths each)
the largest difference from the general strip formula is 2.8e-14 kPa.

![Vertical stress increase with depth under a trapezoidal load, model and numerical integration](../assets/figures/analytical_trapezoid_load.png)

Trapezoidal load of 54 kPa [kPa]:

| x [m] | z [m] | numerical integration | model | difference |
|---|---|---|---|---|
| 0 | 0.5 | 53.99448 | 53.99448 | 0 |
| 7 | 2 | 41.25610 | 41.25610 | -1.1e-12 |
| 14 | 4 | 7.13013 | 7.13013 | -7.8e-10 |
| 25 | 8 | 1.18583 | 1.18583 | -4.7e-11 |
| -9 | 1 | 29.98447 | 29.98447 | -4.4e-12 |

The differences in this table are the error of the numerical integration,
not of the model. The curves of the figure use 20 000 intervals; their
largest difference is 2.5e-6 kPa.

Limits [kPa]:

| Case | expected | model |
|---|---|---|
| trapezoid, x = 0 m, z = 0.001 m | 54 | 54.00000 |
| trapezoid, x = -9.5 m, z = 0.001 m | 27 | 27.00000 |
| strip of 2e6 m, x = 3 m, z = 20 m | 10 | 10.0000000 |

## A very wide strip against the uniform load

Test `wide_load_matches_1d` in `section.rs`.

**Problem.** A cross-section with two layers (the upper one varies in
thickness with x), natural strain, creep, POP = 10 kPa and a drained base
carries a strip load of 50 kPa from x = -1e6 to +1e6 m. The vertical at x =
10 m must give the same settlement as a single column that is built from the
same layers and loaded with a uniform load of 50 kPa without spreading
(`Model::add_uniform_load`).

**Tolerance.** Settlement at 100 and 3000 days within 0.01 % (relative
1e-4).

**Not reproduced here.** The uniform load without spreading exists only in
the Rust API. Every load of a case file is a strip load, so the Python
package cannot build the reference side of this test. There is no figure.

As a documentation check (not a test of the code), the script runs the
section of the test with strips of decreasing width. The settlement at x =
10 m stops changing once the strip is much wider than the depth of the
layers (8 m):

| half-width [m] | settlement at 100 days [m] | settlement at 3000 days [m] | relative to 1e6 m, at 3000 days |
|---|---|---|---|
| 1e6 | 0.65342 | 1.49902 | 0 |
| 1e5 | 0.65342 | 1.49902 | -1.5e-14 |
| 1e4 | 0.65342 | 1.49902 | -1.6e-11 |
| 1e3 | 0.65342 | 1.49902 | -1.6e-8 |
| 100 | 0.65340 | 1.49899 | -1.7e-5 |
| 20 | 0.64982 | 1.49054 | -5.7e-3 |

## Documentation checks

The three checks in this section are not tests of the code base. They are
computed only by the script of this page, as extra independent comparisons.

### Vertical and radial flow together: Carrillo's product rule

Carrillo (1942) showed that for combined vertical and radial flow the
remaining excess pore pressure is the product of the two separate solutions:

\[
U = 1 - (1 - U_v)(1 - U_r)
\]

The set-up is that of the Terzaghi test (5 m, base impervious, cell size
0.05 m) with `kv` = 1e-4 and `kh` = 2e-4 m/day and the drains of the Hansbo
test. \(U_v\) is the Terzaghi series and \(U_r\) Hansbo's expression.

![Degree of consolidation with vertical and radial flow, model and Carrillo's product rule](../assets/figures/analytical_carrillo.png)

Each row is a run that ends at that time:

| t [day] | \(U_v\) (Terzaghi) | \(U_r\) (Hansbo) | product rule | model | difference |
|---|---|---|---|---|---|
| 1 | 0.0721 | 0.2352 | 0.2903 | 0.2900 | -0.0003 |
| 2 | 0.1019 | 0.4151 | 0.4747 | 0.4740 | -0.0007 |
| 5 | 0.1611 | 0.7383 | 0.7805 | 0.7786 | -0.0019 |
| 10 | 0.2279 | 0.9315 | 0.9471 | 0.9450 | -0.0021 |
| 20 | 0.3222 | 0.9953 | 0.9968 | 0.9962 | -0.0006 |

Over all steps of a run to 245 days the largest difference is 0.0023, at 7.7
days. This is the time-integration error of the radial part (compare the
Hansbo table). The model's combined run differs by at most 0.0003 from the
product of its own vertical-only and radial-only runs.

### Drained base against impervious base

With a drained base the drainage length is \(H/2\). The Terzaghi series then
applies with \(T_v = c_v t/(H/2)^2\), and every degree of consolidation is
reached four times sooner. The set-up is that of the Terzaghi test.

![Degree of consolidation with impervious and with drained base, model and Terzaghi series](../assets/figures/analytical_double_drainage.png)

Time to reach a degree of consolidation, from the time factors \(T_{50}\) =
0.1963 and \(T_{90}\) = 0.8480 of the series, and from the model by linear
interpolation between steps:

| \(U\) | base impervious, closed form [day] | base impervious, model [day] | base drained, closed form [day] | base drained, model [day] | ratio of the model times |
|---|---|---|---|---|---|
| 0.5 | 48.2 | 48.3 | 12.04 | 12.09 | 3.999 |
| 0.9 | 208.0 | 210.1 | 51.99 | 52.51 | 4.000 |

The largest difference in \(\bar u/q\) over all steps is 0.0020 with the
impervious base and 0.0036 with the drained base.

### Water balance

The volume of water that leaves a vertical equals its settlement. The check
uses a case with creep and a load that is placed over time, so that it does
not depend on a closed form: 5 m of clay with unit weight 16 kN/m3, `a` =
0.01, `b` = 0.1, `c` = 0.004, OCR = 1.2, `kv` = 1e-3 m/day, base impervious,
water table at the surface, 40 kPa placed in 30 days, run to 5000 days, cell
size 0.1 m, default time grid.

The script asks for a profile at every time step and sums the outflow
through the drained surface as the model discretises it,
\(\Delta t\; 2 k_v u_1 / (\gamma_w h_1)\), with \(u_1\) and \(h_1\) the excess
pore pressure and the current thickness of the top cell at the end of the
step.

| strain | steps | settlement [m] | outflow through the surface [m] | difference [m] |
|---|---|---|---|---|
| linear | 136 | 0.862761 | 0.862761 | 1.1e-16 |
| natural | 136 | 0.780335 | 0.780335 | 3.4e-14 |

The balance closes to round-off. This shows that the scheme is conservative
and that the reported settlement, pore pressures and strains belong to the
same state. It says nothing about the accuracy in time; for the effect of
cell size and step size see [Numerical method](../theory/numerics.md).

## Other tests in the same modules

These tests have no closed-form reference. They check consistency and are
listed for completeness.

| Test | File | What it asserts |
|---|---|---|
| `stage_factor` | `column.rs` | load factor of a stage: 0 up to and including its start, linear during placement, 1 from its end; an instant stage is active just after its time |
| `ramp_lowers_pore_pressure` | `column.rs` | a placed load gives a lower peak pore pressure than an instant load and the same final settlement in elastic soil (relative 1e-6) |
| `deep_water_table_no_submergence` | `column.rs` | with the water table below the column the submergence switch changes nothing, bit for bit |
| `fill_stack_order` | `column.rs` | removing fill takes it from the top of the stack |
| `nen_bjerrum_matches_abc` | `column.rs` | NEN-Bjerrum input gives the same run as abc with the parameters divided by ln 10 (settlement within 1e-12 m) |
| `nen_bjerrum_needs_linear_strain` | `column.rs` | NEN-Bjerrum input is rejected with natural strain |
| `natural_strain_bounded` | `column.rs` | natural strain cannot compress a 2 m layer by more than 2 m |
| `lambert` | `material.rs` | the solver of \(y + \ln y = l\) used for the implicit creep increment, relative 1e-9 |
| `increment_derivative` | `material.rs` | analytic derivative of the strain increment against a finite difference, relative 1e-6 |
| `nen_bjerrum_is_abc_on_log10` | `material.rs` | the two parameter sets give the same strain increment, bit for bit |
| `profile_follows_boundaries` | `section.rs` | layer thicknesses of a vertical follow the layer boundaries |
| `zero_length_ramp_is_step` | `section.rs` | a placement time of zero is the same as an instant load |
| `ramped_strip_load` | `section.rs` | a placed strip load lags behind the instant load and ends within 1 % of it |
| `submergence_reduces_settlement` | `section.rs` | submergence lowers the settlement, most under the fill |
| `symmetric_trough` | `section.rs` | a symmetric section and load give a symmetric settlement trough |

## References

- Barron, R.A. (1948). Consolidation of fine-grained soils by drain wells.
  *Transactions of the American Society of Civil Engineers*, 113, 718-742.
- Carrillo, N. (1942). Simple two and three dimensional cases in the theory
  of consolidation of soils. *Journal of Mathematics and Physics*, 21(1-4),
  1-5.
- Den Haan, E.J. (1996). A compression model for non-brittle soft clays and
  peat. *Géotechnique*, 46(1), 1-16.
- Hansbo, S. (1981). Consolidation of fine-grained soils by prefabricated
  drains. *Proceedings of the 10th International Conference on Soil
  Mechanics and Foundation Engineering*, Stockholm, Vol. 3, 677-682.
- Olson, R.E. (1977). Consolidation under time-dependent loading. *Journal
  of the Geotechnical Engineering Division, ASCE*, 103(GT1), 55-60.
- Poulos, H.G. and Davis, E.H. (1974). *Elastic Solutions for Soil and Rock
  Mechanics*. John Wiley & Sons, New York.
- Terzaghi, K. (1925). *Erdbaumechanik auf bodenphysikalischer Grundlage*.
  Franz Deuticke, Leipzig and Vienna.
- Terzaghi, K. (1943). *Theoretical Soil Mechanics*. John Wiley & Sons, New
  York.
