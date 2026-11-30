# Case file reference

A case is one TOML file. This page lists every table and key that the
parser accepts, with type, unit, default and validation rule. The source of
truth is `crates/cli/src/input.rs`; the rules are in `crates/core`.

The Python functions accept the same layout as a dict, see
[Python API](python-api.md).

## Conventions

- **Units**: m, day, kPa, kN/m3. Permeability in m/day
  (1 m/s = 86 400 m/day). Coefficient of consolidation in m2/day
  (1 m2/year = 2.738e-3 m2/day, 1 m2/s = 86 400 m2/day). The unit weight
  of water is fixed at 9.81 kN/m3.
- **Coordinates**: `x` is horizontal. Elevations are positive upwards.
  Depths (`length` of the drains, `z0` in the output) are positive
  downwards from the original surface.
- **Signs**: compression and settlement are positive.
- **Polylines** are arrays of `[x, value]` points. A polyline needs at
  least one point, finite numbers, and x that does not decrease. Between
  points the value is interpolated linearly. Left of the first point and
  right of the last point the value stays constant (loads are the
  exception: they are zero outside their points). Two points with the same
  x make a step.
- **Unknown keys are errors.** A misspelled key stops the run with a
  message that names the key and the accepted keys.
- **Numbers**: a key of type float also accepts a TOML integer (`dz = 1`).
  `nan` and `inf` are rejected by the rules below.
- "Positive" means finite and > 0. "Not negative" means finite and >= 0.

## Overview

| Table or key | Required | Purpose |
|---|---|---|
| `surface` | yes | elevation of the ground surface |
| `phreatic_level` | yes | elevation of the water table |
| `[settings]` | yes | strain measure, consolidation model, bottom boundary, cell size, time grid |
| `[[soil]]` | yes, one or more | soil parameters |
| `[[layer]]` | yes, one or more | which soil lies where |
| `[drains]` | no | vertical drains |
| `[[load]]` | no | load stages |
| `[output]` | yes | where and when to report |
| `[monte_carlo]` | no | settings of `isotache mc` |

In TOML the top-level keys `surface` and `phreatic_level` must come before
the first table header.

A complete, commented example is `examples/embankment.toml`. A minimal case
is at the [end of this page](#a-minimal-case), followed by
[a case with Terzaghi consolidation](#a-case-with-terzaghi-consolidation).

## Top-level keys

| Key | Type | Unit | Rule |
|---|---|---|---|
| `surface` | polyline `[x, elevation]` | m | polyline rules |
| `phreatic_level` | float | m (elevation) | finite |

```toml
surface = [[-40.0, 0.0], [40.0, 0.0]]
phreatic_level = -0.5
```

The water table is level. Where `phreatic_level` lies above the surface,
the water table is taken at the surface: the model has no free water on top
of the soil.

## [settings]

| Key | Type | Unit | Default | Rule |
|---|---|---|---|---|
| `strain` | `"natural"` or `"linear"` | | required | |
| `consolidation` | `"darcy"` or `"terzaghi"` | | `"darcy"` | decides which flow keys a soil needs |
| `bottom` | `"drained"` or `"impervious"` | | required | |
| `dz` | float | m | required | positive; at most 1 000 000 cells per vertical |
| `t_end` | float | day | largest of `output.times` | positive; no output time beyond it |
| `dt0` | float | day | 0.01 | positive |
| `growth` | float | - | 1.15 | >= 1 |
| `dt_max` | float | day | 250.0 | positive |
| `submergence` | bool | | `false` | |
| `ck_natural_strain` | bool | | `false` | `consolidation = "darcy"` only |
| `tau0` | float | day | 1.0 | positive |
| `yield_stress` | `"max-stress"` or `"isotache"` | | `"max-stress"` | only used for soils with `shansep` |
| `level_spacing` | float | m | 2.5 | positive; only used for loads with `level` |

- **`strain`**. With `"natural"` the strain is \( \ln(h_0/h) \) and the
  flow terms use the deformed cell thickness. With `"linear"` the strain is
  \( (h_0-h)/h_0 \) and the geometry stays fixed. The soil parameters a, b,
  c belong to this choice and are not converted. See
  [Compression and creep](../theory/constitutive.md).
- **`consolidation`**. How the excess pore pressure is computed.
    - `"darcy"`: flow follows from the permeabilities `kv` and `kh`, and
      the storage from the compression of the soil. Pore pressure and
      strain are solved together. The rate of consolidation changes with
      the stress state.
    - `"terzaghi"`: the excess pore pressure follows Terzaghi's linear
      diffusion equation with a constant coefficient of consolidation `cv`
      per soil, and `ch` towards the drains. The compression and creep of
      each cell are computed afterwards, at the effective stress that this
      pore pressure gives. The strain does not act back on the pore
      pressure. The flow uses the initial layer thicknesses, also with
      `strain = "natural"`. `submergence` can be used.

    The choice decides which flow keys a soil must have and may have, see
    [`[[soil]]`](#soil). See
    [Consolidation and vertical drains](../theory/consolidation.md).
- **`bottom`**. The boundary under the lowest layer. The surface is always
  drained.
- **`dz`** is a target cell size. Each layer in a vertical is divided into
  `ceil(thickness / dz)` equal cells.
- **`t_end`**. The calculation runs to `t_end`. Set it beyond the last
  output time to make the time series files run longer. `isotache mc` and
  `isotache fit` do not use it, see [below](#which-command-uses-what).
- **`dt0`, `growth`, `dt_max`** define the time grid. The first step is
  `dt0`. Each next step is `growth` times longer, up to `dt_max`. The step
  restarts at `dt0` at every load start, load end and at the drain
  installation time. During a load ramp the step is at most 1/20 of the
  ramp duration. Output times do not change the grid. See
  [Numerical method](../theory/numerics.md).
- **`tau0`** is the reference time of the creep law. Leave it at 1 day
  unless the soil parameters were derived with another reference time: the
  preconsolidation stress and `tau0` belong together. An `ocr` or `pop`
  that was determined with a reference time of 4 days gives another creep
  rate with 1 day. With a larger `tau0` and the same preconsolidation the
  soil creeps more slowly. See
  [Compression and creep](../theory/constitutive.md).
- **`submergence`**. When `true`, fill and soil that started above the
  water table lose weight when they settle below it. Only loads with a
  `fill` table can submerge. See
  [Loads, stress distribution and submergence](../theory/loads.md).
- **`yield_stress`**. The yield stress in the undrained shear strength of
  soils with `shansep`. It never changes the settlement.
    - `"max-stress"`: the largest effective stress the cell has had, and at
      least its preconsolidation stress at the start.
    - `"isotache"`: also at least the preconsolidation stress on the
      reference isotache, which grows with creep. This gives a higher
      strength; use it only when the strength ratio was derived in the
      same way.

    See [Undrained shear strength](../theory/strength.md).

```toml
[settings]
strain = "natural"
bottom = "drained"
dz = 0.1
```

## [[soil]]

One table per soil. A soil is used by naming it in a `[[layer]]`.

| Key | Type | Unit | Default | Rule |
|---|---|---|---|---|
| `name` | string | | required | unique among the soils |
| `gamma_unsat` | float | kN/m3 | required | positive |
| `gamma_sat` | float | kN/m3 | required | positive |
| `a`, `b`, `c` | float | - | see below | 0 < a < b; c not negative |
| `rr`, `cr`, `c_alpha` | float | - | see below | 0 < rr < cr; c_alpha not negative; `strain = "linear"` only |
| `kv` | float | m/day | see below | positive |
| `kh` | float | m/day | see below | positive |
| `cv` | float | m2/day | see below | positive; `consolidation = "terzaghi"` only |
| `ch` | float | m2/day | `cv` | positive; `consolidation = "terzaghi"` only |
| `ck` | float | - | none | positive; `consolidation = "darcy"` only; not together with `ocr` or `t_age` in a layer at the surface |
| `pop` | float | kPa | see below | not negative |
| `ocr` | float | - | see below | >= 1 |
| `t_age` | float | day | see below | >= `settings.tau0`; needs `c` or `c_alpha` > 0 |
| `shansep` | table | | none | keys `s` (positive) and `m` (above 0, at most 1); see below |
| `variation` | table | | none | see below |

**Unit weights.** `gamma_unsat` applies above the water table, `gamma_sat`
below it. They set the initial stresses. With `submergence = true` they
also set the weight that soil loses when it settles below the water table.

**Compression parameters.** Give exactly one of the two sets, all three
keys of it:

- `a`, `b`, `c`: abc-isotache parameters in the strain measure of
  `settings.strain`. `a` is the reloading and swelling index, `b` the
  virgin compression index, `c` the secondary compression index. `c = 0`
  switches creep off.
- `rr`, `cr`, `c_alpha`: NEN-Bjerrum ratios on \( \log_{10} \). They are
  used as a = rr / ln 10, b = cr / ln 10, c = c_alpha / ln 10 in linear
  strain. They are rejected with `strain = "natural"`.

**Flow parameters.** Which keys a soil needs depends on
`settings.consolidation`:

| Key | `"darcy"` | `"terzaghi"` |
|---|---|---|
| `kv` | required | optional, for every soil or for none |
| `kh` | required | optional; needed for well resistance |
| `cv` | rejected | required |
| `ch` | rejected | optional, default `cv` |
| `ck` | optional | rejected |

**Permeability** (`"darcy"`). `kv` drives the vertical flow, `kh` the flow
to the drains. `kh` is required even without drains. With `ck` the
permeability falls with strain:

\[
k = k_0 \cdot 10^{-\varepsilon / c_k}
\]

for both `kv` and `kh`, with \( \varepsilon \) the strain in the strain
measure of the case. Without `ck` the permeability is constant.

With `settings.ck_natural_strain = true` in a case with
`strain = "linear"`, the law uses the natural strain
\( -\ln(1-\varepsilon) \) instead, so the permeability falls faster at
large strain: \( k = k_0 (1-\varepsilon)^{\ln 10/c_k} \). The rest of
the calculation stays in linear strain. The setting applies to every soil
with `ck`. It changes nothing with `strain = "natural"` and is rejected
with `consolidation = "terzaghi"`. Use it for a permeability that was
derived from a consolidation coefficient (`darcy-from-cv`) when strains
reach tens of percent and the result is to be compared with D-Settlement,
see [Consolidation and vertical drains](../theory/consolidation.md#strain-dependent-permeability).

`ck` is rejected for a soil with `ocr` in a layer that lies at the surface.
With `ocr` the preconsolidation stress goes to zero at the surface, the top
cells strain without bound under a load, and with `ck` their permeability
then falls so far that the result depends on `dz`. Give `pop` for such a
soil, or leave `ck` out. Below another layer `ck` with `ocr` is accepted.
The same holds for `t_age`, which is an `ocr`.

**Coefficient of consolidation** (`"terzaghi"`). `cv` sets the rate of the
vertical flow and `ch` the rate of the flow to the drains. Without `ch` the
drains use `cv`. Both are constant: they do not change with stress or
strain, so `ck` is rejected.

The unit is m2/day. Site reports mostly give m2/year or m2/s:

| Value in | Multiply by | Example |
|---|---|---|
| m2/year | 1 / 365.25 = 2.738e-3 | 2 m2/year = 5.476e-3 m2/day |
| m2/s | 86 400 | 1e-7 m2/s = 8.64e-3 m2/day |

A value that is entered in m2/year without conversion makes consolidation
365 times too fast.

`kv` and `kh` have two uses with `"terzaghi"`:

- **`kv` at layer boundaries.** `cv` alone does not say how much water
  crosses a boundary between two soils; that takes the permeability, or
  the compressibility \( m_v = k_v / (c_v \gamma_w) \), of both.
    - No soil has `kv`: all soils get the same \( m_v \). The ratio of
      the permeabilities of two layers is then the ratio of their `cv`.
    - Every soil has `kv`: \( m_v = k_v / (c_v \gamma_w) \) per soil.
    - Some soils have `kv` and some do not: rejected.

    A case with more than one soil and no `kv` is accepted with a warning
    on stderr, because equal \( m_v \) is an assumption and not a property
    of the ground. Sand between clay, for example, has a much higher
    permeability than the ratio of `cv` gives; give `kv` there.
    `examples/terzaghi.toml` has no `kv` and gets this warning.

    Only the ratio of \( m_v \) between soils matters. With one soil
    `kv` changes nothing. `kv` does not change the rate inside a layer and
    does not change the compression: that comes from a, b, c as always.
- **`kh` for well resistance.** A drain with `qw` needs `kh` for every
  soil that it crosses. Without `qw`, `kh` is not used.

**Preconsolidation.** Give exactly one of `pop`, `ocr` and `t_age`. The
initial preconsolidation stress of a cell is the initial vertical effective
stress plus `pop`, or times `ocr`. Use `pop = 0.0` or `ocr = 1.0` for a
normally consolidated soil.

`t_age` is the equivalent age in days: the time the soil would have crept
at its present stress to reach its present state. The creep rate at the
start is then `c / t_age`, whatever `tau0` is. It is the same as

\[
\text{ocr} = \left( \frac{t_{age}}{\tau_0} \right)^{c/(b-a)}
\]

with `c_alpha`, `cr` and `rr` in place of `c`, `b` and `a` for NEN-Bjerrum.
A soil without creep has no equivalent age. `isotache fit` cannot fit the
POP of a soil with `ocr` or `t_age`, and the Monte Carlo variation of
`pop` must be 0 for it.

```toml
[[soil]]
name = "peat"
gamma_unsat = 10.5
gamma_sat = 10.5
a = 0.03
b = 0.30
c = 0.020
kv = 8.64e-4            # 1e-8 m/s
kh = 1.728e-3           # 2e-8 m/s
pop = 10.0
```

```toml
[[soil]]
name = "clay"
gamma_unsat = 14.0
gamma_sat = 15.0
rr = 0.03               # needs strain = "linear"
cr = 0.30
c_alpha = 0.015
kv = 1e-4
kh = 1e-4
ck = 0.5
ocr = 1.3
```

**Undrained shear strength.** `shansep = { s = 0.25, m = 0.8 }` adds the
undrained shear strength \( s_u = S\,\sigma'\,\text{OCR}^m \) of this soil
to the cell profiles, with `s` the strength ratio of the normally
consolidated soil and `m` the exponent. Both keys are required. The
strength is output only and changes no other result. When at least one
soil has `shansep`, the profile files get the columns `sig_yield_kPa` and
`su_kPa`; `su_kPa` is empty for the cells of a soil without it. `mc` and
`fit` ignore the key. See
[Undrained shear strength](../theory/strength.md).

```toml
[[soil]]
name = "clay"
# ... unit weights, compression and flow parameters, pop
shansep = { s = 0.25, m = 0.8 }
```

### variation

Coefficients of variation for `isotache mc`. `isotache run` and
`isotache fit` ignore it.

| Key | Type | Default | Rule |
|---|---|---|---|
| `kv` | float | 0 | not negative |
| `kh` | float | 0 | not negative |
| `b` | float | 0 | not negative |
| `c` | float | 0 | not negative |
| `pop` | float | 0 | not negative; must be 0 for a soil defined with `ocr` or `t_age` |

The values of the soil are the means. `b` and `c` stand for `cr` and
`c_alpha` in a NEN-Bjerrum soil. With `consolidation = "terzaghi"` the
keys keep their names: `kv` varies `cv` and `kh` varies `ch`, see
[Monte Carlo](monte-carlo.md#what-varies). A key left out does not vary. The
distributions are described in [Monte Carlo](monte-carlo.md).

```toml
variation = { kv = 0.5, kh = 0.5, b = 0.1, c = 0.2, pop = 0.2 }
```

The soil must be used by a layer.

## [[layer]]

Layers from top to bottom, in the order of the file.

| Key | Type | Unit | Rule |
|---|---|---|---|
| `soil` | string | | name of a `[[soil]]` |
| `base` | polyline `[x, elevation]` | m | polyline rules |
| `head_base` | float | m (elevation) | optional; finite; a value other than `phreatic_level` needs `bottom = "drained"` |

```toml
[[layer]]
soil = "peat"
base = [[-40.0, -2.0], [40.0, -4.0]]

[[layer]]
soil = "clay"
base = [[-40.0, -10.0], [40.0, -10.0]]
```

The top of a layer is the base of the layer above it, or the surface. A
base that lies above the top of its layer is lowered to that top, so the
layer pinches out there. A layer thinner than 1e-6 m at a vertical is left
out of that vertical. A vertical without any soil is an error
(`no soil at x = ...`), reported when the vertical is built.

The model stops at the base of the lowest layer. What lies below is
represented only by `settings.bottom`.

**`head_base`** is for a site where the pore pressure is not hydrostatic
at the start, for example a sand layer under the clay with a piezometric
level above or below the water table. It is the elevation of the
piezometric level at the base of the layer. The level at the top of a
layer is that at the base of the layer above, and `phreatic_level` for the
first layer. Inside a layer it varies linearly. A layer without
`head_base` has the level of its top over its whole thickness.

```toml
phreatic_level = -0.5

[[layer]]
soil = "crust"
base = [[-40.0, -1.5], [40.0, -1.5]]      # level -0.5 m over the whole layer

[[layer]]
soil = "clay"
base = [[-40.0, -5.5], [40.0, -5.5]]
head_base = 0.0                           # from -0.5 m at the top to 0.0 m at the base

[[layer]]
soil = "sand"
base = [[-40.0, -11.0], [40.0, -11.0]]    # 0.0 m over the whole layer
```

The initial pore pressure below the water table is then
\( \gamma_w \) times the height of the piezometric level above the point,
and not below zero. It sets the initial effective stress and with it the
preconsolidation stress. The calculation treats this state as a steady
state: the excess pore pressure is counted from it, and the flow that
belongs to it is not computed. This is how D-Settlement uses its
piezometric lines per layer. Three consequences:

- The bottom must be drained. With an impervious bottom there is no
  steady flow, and a level other than the water table is rejected.
- The water table itself does not move, and the pore pressure above it
  stays zero.
- Vertical drains are at the pressure of the water table. Where the
  piezometric level is higher, the drains take that excess away, and the
  soil settles for that reason alone.

## [drains]

Optional. One zone of prefabricated vertical drains. Verticals with
`x_min <= x <= x_max` get drains; the others do not.

| Key | Type | Unit | Default | Rule |
|---|---|---|---|---|
| `x_min` | float | m | required | finite, `x_min <= x_max` |
| `x_max` | float | m | required | finite |
| `spacing` | float | m | required | positive |
| `pattern` | `"triangular"` or `"square"` | | required | |
| `dw` | float | m | required | 0 < dw <= ds |
| `ds` | float | m | required | ds < De |
| `kh_ks` | float | - | required | positive |
| `qw` | float | m3/day | none | positive |
| `length` | float | m | required | positive |
| `t_install` | float | day | 0.0 | not negative |
| `vacuum` | float | kPa | 0.0 | not negative |
| `water_level` | float | m (elevation) | `phreatic_level` | finite |
| `t_vacuum_start` | float | day | 0.0 | not negative |
| `t_vacuum_end` | float | day | none (never ends) | later than `t_vacuum_start` |

- **`spacing`, `pattern`**. The diameter of the unit cell is
  De = 1.05 × spacing for a triangular pattern and 1.13 × spacing for a
  square pattern.
- **`dw`** is the equivalent drain diameter, **`ds`** the diameter of the
  smear zone, **`kh_ks`** the ratio of `kh` to the permeability of the
  smear zone. For no smear use `ds = dw` and `kh_ks = 1.0`.
- **`qw`** is the discharge capacity of the drain. Without it there is no
  well resistance. With `consolidation = "terzaghi"` a drain with `qw`
  needs `kh` for every soil that it crosses: well resistance depends on
  the permeability itself, not on `ch`. A soil is crossed where one of its
  cells has its centre above the drain tip, anywhere between `x_min` and
  `x_max`.
- **`length`** is the depth of the drain tip below the original surface.
  Cells with their centre above the tip drain to the drain.
- **`t_install`**. The drains act in steps that end after `t_install`.
- **`vacuum`** is the underpressure in the drain. Without the keys below
  the excess pore pressure in the drain is `-vacuum` over the whole drain
  length, from `t_install` on.
- **`water_level`** is the elevation of the water in the drain during
  dewatering, for a system that pumps the drains down. Below this level
  the pressure in the drain is hydrostatic from this level, minus
  `vacuum`. Above it the drain holds no water and its pressure is
  `-vacuum`. In terms of head this is
  \( \max(y, y_{water}) - p_{vacuum}/\gamma_w \) at elevation \( y \), the
  rule of D-Settlement. A level below the water table adds
  \( \gamma_w \) times the difference to the suction on the soil below it.
- **`t_vacuum_start`, `t_vacuum_end`**. `vacuum` and `water_level` act in
  the steps that start at or after `t_vacuum_start` and end at or before
  `t_vacuum_end`. Outside that period the drain is at the hydrostatic
  pressure of the water table. Both times are break points of the time
  grid.

```toml
[drains]
# ... spacing, dw and so on
vacuum = 35.0             # kPa
water_level = -2.2        # the drains are pumped down to this elevation
t_vacuum_start = 54.0
t_vacuum_end = 438.0
```

The sink term and Hansbo's \( \mu \) are given in
[Consolidation and vertical drains](../theory/consolidation.md).

```toml
[drains]
x_min = -20.0
x_max = 20.0
spacing = 1.0
pattern = "triangular"
dw = 0.066
ds = 0.132
kh_ks = 2.0
length = 10.0
```

## [[load]]

Optional, any number. Each table is one load stage: a strip load that
extends without limit perpendicular to the section.

| Key | Type | Unit | Default | Rule |
|---|---|---|---|---|
| `time` | float | day | required | not negative |
| `t_end` | float | day | none | finite, `t_end >= time` |
| `points` | polyline `[x, q]` | m, kPa | this or `level` | at least two points, finite, x does not decrease |
| `level` | polyline `[x, elevation]` | m | this or `points` | at least two points, finite, x does not decrease; needs `fill` |
| `level_at` | float | day | `t_end`, or `time` without it | only with `level`; not before the end of placement, after 0, not beyond the end time |
| `fill` | table | | none | see below; required with `level` |

- **`points`** give the surface pressure `q`. It is interpolated linearly
  between the points and is zero left of the first and right of the last
  point. Start and end with `q = 0` for an embankment with slopes; start
  and end with `q > 0` for a load with vertical sides.
- **Stages add up.** `q` is the pressure added by this stage, not the
  total. A negative `q` removes load.
- **`time`, `t_end`**. Without `t_end` the stage is placed instantly at
  `time`. With `t_end` it is placed linearly between `time` and `t_end`.
  A load applied at `time` first acts in the step that starts at `time`,
  so an output at exactly `time` does not contain it.
- The stress increase with depth follows from Flamant's solution, see
  [Loads, stress distribution and submergence](../theory/loads.md).

### fill

| Key | Type | Unit | Rule |
|---|---|---|---|
| `gamma_unsat` | float | kN/m3 | positive |
| `gamma_sat` | float | kN/m3 | positive |

`fill` marks the load as soil. Its height at x is `q(x) / gamma_unsat`.
With `settings.submergence = true` the part of the fill that settles below
the water table loses `gamma_unsat - gamma_sat + 9.81` kN/m3. A load
without `fill` keeps its weight. Without `submergence` the `fill` table has
no effect.

```toml
[[load]]
time = 0.0
t_end = 30.0
points = [[-14.0, 0.0], [-5.0, 54.0], [5.0, 54.0], [14.0, 0.0]]
fill = { gamma_unsat = 18.0, gamma_sat = 20.0 }
```

A case without any load is accepted. It shows the creep of the unloaded
column.

### Fill placed to a level

A load with `level` instead of `points` gives the top of the fill, and
`level_at` the time at which the top must be there. The thickness of fill
that takes depends on the settlement, and the settlement on the
thickness. When the case is read, the program runs it until the two fit
and puts the loads it found in place of the load with `level`. Every
command then works on those loads.

```toml
[[load]]
time = 0.0
t_end = 60.0
level = [[-15.5, 0.0], [-5.0, 3.5], [5.0, 3.5], [15.5, 0.0]]
level_at = 365.0
fill = { gamma_unsat = 18.0, gamma_sat = 20.0 }
```

- **Thickness.** At every x the fill gets the thickness
  `level - surface + settlement at level_at`, and never less than zero.
  A level at the original surface therefore fills the settlement up to
  that surface; give a level below the settled surface to take all fill
  away.
- **Outside the polyline** the stage leaves the fill as it is. End the
  polyline where the level meets the surface or the fill of an earlier
  stage.
- **Fill in place.** All load that is in place at `time` counts as fill
  with the unit weights of this stage. The stage places the difference
  with what the level needs, and takes fill away where there is more:
  the load is then negative.
- **Order.** A stage with `level` starts at or after `level_at` of the
  stage with `level` before it. Loads with `points` can come at any
  time.
- **Fill placed in water.** Where the surface lies below
  `phreatic_level`, the first metres of fill, up to the water level, are
  a load of `gamma_sat - 9.81` per metre without `fill`, placed first.
  The rest is a load of `gamma_unsat` per metre with `fill`. This is the
  set-up of the [reclamation example](../examples/reclamation.md), made
  by the program. `gamma_sat` must be above 9.81.
- **Points of the load.** The settlement is read at the points of the
  polyline, at the kinks of the surface, the layer bases and the other
  loads, on both sides of the ends of the drains, and at most
  `settings.level_spacing` apart. Between two points the load is linear
  and the settlement is not, so the top can be off by centimetres there;
  lower `level_spacing` where that matters.
- **Precision and cost.** The fit stops when the settlement at those
  points changes less than 1 mm between two runs; the levels then hold
  to about a millimetre at the points. That takes 5 to 10 runs of the
  case up to the last `level_at`.
- `isotache levels <CASE>` prints the loads that were found, see
  [the command line](cli.md#levels). `examples/levels.toml` is a worked
  case.

## [design]

Optional. A target for the residual settlement: the settlement between
two times, for example between hand-over and the end of the life. `run`,
`mc` and `fit` do not use it.

| Key | Type | Unit | Default | Rule |
|---|---|---|---|---|
| `residual_from` | float | day | required | not negative, below `residual_to` |
| `residual_to` | float | day | required | not beyond the end time |
| `residual_max` | float | m | required | positive |
| `xs` | array of floats | m | `output.xs` | at least one, finite |

```toml
[design]
residual_from = 375.0
residual_to = 10000.0
residual_max = 0.20
xs = [-5.0, 0.0, 5.0]
```

`isotache residual <CASE>` prints the settlement in the period at every
x of `xs` against `residual_max`. `isotache design <CASE>` changes one
thing in the case until the largest of them is `residual_max`: the level
of a load with `level`, the spacing or the installation time of the
drains, or the waiting period before a load. See
[the command line](cli.md#residual-and-design). Together with loads that
give a `level` this covers the two usual targets of a preload design:
the level at the end, and the settlement after hand-over.

## [output]

| Key | Type | Unit | Rule |
|---|---|---|---|
| `xs` | array of floats | m | at least one for `run` and `mc`; finite; soil must be present at each x |
| `times` | array of floats | day | at least one; each not negative and not beyond the end time |
| `state` | boolean | - | default `false`; `true` makes `isotache run` also write the [state files](cli.md#files-written-by-run) |

```toml
[output]
xs = [-10.0, 0.0, 10.0]
times = [90.0, 365.0, 1000.0, 10000.0]
```

Each x in `xs` is one vertical. Only these verticals are solved. Results at
`times` are interpolated linearly between the time steps, so the choice of
output times does not change the results.

The end time is `settings.t_end` or else the largest output time. It must
be positive, so `times = [0.0]` alone is rejected.

## [monte_carlo]

Optional. Used by `isotache mc` and by the Python function `monte_carlo`.

| Key | Type | Default | Rule |
|---|---|---|---|
| `realisations` | integer | 200 | >= 1 |
| `seed` | integer | 0 | not negative |
| `residual` | `[t1, t2]` in days | none | 0 <= t1 < t2 |

`residual` adds the settlement between `t1` and `t2` to the report. The two
times need not be output times. See [Monte Carlo](monte-carlo.md).

```toml
[monte_carlo]
realisations = 200
seed = 1
residual = [365.0, 10000.0]
```

## Which command uses what

| | `run` | `mc` | `fit` |
|---|---|---|---|
| `output.xs` | yes | yes | no: the x of the plates |
| `output.times` | yes | yes | no: the times of the plates |
| `settings.t_end` | yes | no: runs to the largest output or residual time | no: runs to the last reading |
| `dt0`, `growth`, `dt_max` | yes | yes | yes |
| `soil.variation`, `[monte_carlo]` | checked only | yes | checked only |

All commands read and validate the whole file.

## What `check` does and does not find

`isotache check` parses the file and applies the rules for the surface, the
layers and their soils, the drains, the loads and the Monte Carlo settings.
This includes the flow keys that belong to `settings.consolidation`.
These rules are applied later, when a command solves the case:

- `output.xs` and `output.times` are not empty;
- output times lie between 0 and the end time, and the end time is
  positive;
- `dt0`, `dt_max` positive and `growth >= 1`;
- soil is present at every output x;
- `dz` does not give more than 1 000 000 cells in a vertical.

The rule that a drain with `qw` needs `kh` (Terzaghi) is checked at the two
ends of the drain zone, at every point of the surface and of the layer
bases in between, and halfway between those. It is checked again for each
vertical that is solved.

A soil that no layer uses is not validated.

## Error messages

A key that is unknown, missing or of the wrong type gives a parse error
with the line:

```
$ isotache check case.toml
error: cannot read case file: TOML parse error at line 8, column 1
  |
8 | foo = 1
  | ^^^
unknown field `foo`, expected one of `strain`, `bottom`, `dz`, `t_end`, `dt0`, `growth`, `dt_max`, `submergence`, `consolidation`, `tau0`
```

A number that breaks a rule gives `invalid input` with the item and the
rule:

```
error: invalid input: soil 'clay': NEN-Bjerrum parameters are defined for linear strain only
error: invalid input: soil 'clay': give exactly one of pop, ocr and t_age
error: invalid input: soil 'clay': OCR must be >= 1, got 0.9
error: invalid input: drains: need 0 < dw <= ds < De, got dw = 0.066, ds = 2, De = 1.13
error: invalid input: load: ramp ends at 5, before it starts at 10
error: invalid input: layer refers to unknown soil 'sand'
error: invalid input: soil 'peat': cv is required with Terzaghi consolidation
error: invalid input: soil 'peat': cv and ch are only used with Terzaghi consolidation; with Darcy give kv and kh
```

Each rule of the core has a test in `crates/core/tests/validation.rs`.

## A minimal case

One layer, one load, NEN-Bjerrum parameters in linear strain:

```toml
surface = [[0.0, 0.0]]
phreatic_level = -1.0

[settings]
strain = "linear"
bottom = "impervious"
dz = 0.25

[[soil]]
name = "clay"
gamma_unsat = 14.0
gamma_sat = 15.0
rr = 0.03
cr = 0.30
c_alpha = 0.015
kv = 1e-4
kh = 1e-4
ocr = 1.3

[[layer]]
soil = "clay"
base = [[0.0, -6.0]]

[[load]]
time = 0.0
points = [[-10.0, 40.0], [10.0, 40.0]]

[output]
xs = [0.0]
times = [100.0, 1000.0]
```

```
$ isotache run minimal.toml --no-files
   x [m]      100 d     1000 d
     0.0      0.151      0.411
```

The parameters are illustrative.

## A case with Terzaghi consolidation

Peat over clay with drains, `cv` per soil and `ch` for the peat. No soil
has `kv`, so both get the same compressibility at their boundary. The file
is `examples/terzaghi.toml`:

```toml
surface = [[-40.0, 0.0], [40.0, 0.0]]
phreatic_level = -0.5

[settings]
strain = "natural"
consolidation = "terzaghi"  # default "darcy"
bottom = "drained"
dz = 0.1

[[soil]]
name = "peat"
gamma_unsat = 10.5
gamma_sat = 10.5
a = 0.03
b = 0.30
c = 0.020
cv = 2.738e-2           # 10 m2/year
ch = 5.476e-2           # 20 m2/year; optional, default cv
pop = 10.0

[[soil]]
name = "clay"
gamma_unsat = 15.0
gamma_sat = 15.0
a = 0.012
b = 0.12
c = 0.006
cv = 2.738e-3           # 1 m2/year; no ch: the drains use cv
pop = 10.0

[[layer]]
soil = "peat"
base = [[-40.0, -3.0], [40.0, -3.0]]

[[layer]]
soil = "clay"
base = [[-40.0, -10.0], [40.0, -10.0]]

[drains]
x_min = -20.0
x_max = 20.0
spacing = 1.0
pattern = "triangular"
dw = 0.066
ds = 0.132
kh_ks = 2.0
length = 10.0

[[load]]
time = 0.0
t_end = 30.0
points = [[-14.0, 0.0], [-5.0, 54.0], [5.0, 54.0], [14.0, 0.0]]

[output]
xs = [-10.0, 0.0, 10.0]
times = [90.0, 365.0, 1000.0, 10000.0]
```

```
$ isotache check examples/terzaghi.toml
examples/terzaghi.toml: ok (2 layers, 1 loads, 3 verticals, 4 output times)
```

A test keeps this listing equal to the file. The parameters are
illustrative.

## References

This page cites no publications.
