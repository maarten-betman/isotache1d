# Sand cap and a surcharge that moves from work box to work box

A reclamation on soft clay under water. First the sand cap is placed, then
vertical drains are installed everywhere at once. After that a surcharge of
4 m of sand moves over three work boxes of 50 m: it is removed from a box
before the next box is surcharged. The slopes of the surcharge are 1:3 and
lie in the neighbouring boxes. The example shows what happens at the
boundary of two boxes. Soil parameters are illustrative, not site data.

![Deformed cross-section at five times](../assets/figures/example_surcharge_boxes_deformed.png)

## The case

| | |
|---|---|
| Seabed | -1.5 m CD, top of 12 m of soft clay on dense sand (drained) |
| Water level | 0 m CD |
| Sand cap | 2.5 m, to the working platform at +1 m CD, placed from day 0 to 30 |
| Sand | 18 kN/m3 above water, 20 kN/m3 saturated |
| Drains | 1.0 m triangular, everywhere, to the sand, from day 60 |
| Surcharge | 4 m of sand (72 kPa), slopes 1:3, so 12 m into the next box |
| Submergence | on |

| Box | x [m] | Surcharge placed [day] | Removed [day] |
|---|---|---|---|
| A | 0 to 50 | 90 to 105 | 255 to 270 |
| B | 50 to 100 | 270 to 285 | 435 to 450 |
| C | 100 to 150 | 450 to 465 | 615 to 630 |

## Water above the seabed, and submergence

The model has no free water above the surface: a water table above the
surface is taken at the surface. Free water adds the same amount to the
total stress and to the pore pressure, so the initial effective stress is
right. `make_case.py` splits the fill at the water level:

- The cap from -1.5 to 0 m CD is a load of 1.5 m times 20 - 9.81 kN/m3,
  without `fill`. It is under water from the start and keeps that weight.
- The cap from 0 to +1 m CD is a load of 1 m times 18 kN/m3 with `fill`.
  It is the first lift of fill, so its base is at the water table of the
  model, as it is at the real water level.
- The surcharge is placed and removed as loads with `fill`. A removal is
  the same polyline with negative `q`.

With `submergence = true` the fill then loses 18 - 20 + 9.81 = 7.81 kPa per
metre that settles below the water level: first the top of the cap and,
beyond 1 m of settlement, the surcharge. `check_submergence.py` runs the
case with and without submergence and compares the total stress:

| x [m] | Time [day] | Settlement [m] | Fill above water as placed [m] | Relief [kPa] | 7.81 times the submerged height [kPa] |
|---|---|---|---|---|---|
| 25 | 255, under the surcharge | 1.41 | 5.0 | 11.03 | 11.04 |
| 25 | 900, surcharge removed | 1.33 | 1.0 | 7.81 | 7.81 |
| -40 | 900, cap only | 0.69 | 1.0 | 5.40 | 5.40 |

## At the boundaries of the boxes

![Surcharge, pore pressure and settlement against time](../assets/figures/example_surcharge_boxes_slope.png)

Printed by `plot.py`. The pore pressure is the largest excess pore
pressure in the vertical (`u_max_kPa` of the time series files).

| x [m] | Position | Surcharge [m day] | Settlement at 90 d [m] | at 255 d [m] | at 435 d [m] | at 615 d [m] | at 900 d [m] |
|---|---|---|---|---|---|---|---|
| 25 | centre of A | 660 | 0.36 | 1.41 | 1.33 | 1.33 | 1.33 |
| 44 | in A, under the slope of B | 990 | 0.36 | 1.40 | 1.37 | 1.32 | 1.32 |
| 50 | boundary of A and B | 1320 | 0.36 | 1.34 | 1.39 | 1.31 | 1.31 |
| 56 | in B, under the slope of A | 990 | 0.36 | 1.08 | 1.41 | 1.33 | 1.33 |
| 75 | centre of B | 660 | 0.36 | 0.61 | 1.42 | 1.33 | 1.33 |
| 100 | boundary of B and C | 1320 | 0.36 | 0.61 | 1.34 | 1.39 | 1.31 |
| 125 | centre of C | 660 | 0.36 | 0.60 | 0.66 | 1.42 | 1.33 |

Days 255, 435 and 615 are the last day of the surcharge on A, B and C.
The same verticals are marked in the cross-sections, in the same colours.
"Surcharge" is the height of surcharge at the vertical, summed over time.

- **The cap.** Without drains the clay hardly consolidates: 0.06 m in 60
  days, with 34 kPa of excess pore pressure. With the drains the
  settlement is 0.36 m at day 90, with 12 kPa left when the surcharge on A
  starts. Away from the boxes, at x = -40 m, the cap alone gives 0.69 m at
  day 900.
- **The strip at the boundary is loaded twice.** At x = 50 m the full
  surcharge is there with A and again with B. It rebounds when A is
  removed and is reloaded with B. From x = 38 to 62 m the second surcharge
  adds half or more of the height again.
- **Under the slope of A the first surcharge does half the work.** At
  x = 56 m the height is 2 m with A. At day 255 the settlement is 1.08 m
  against 1.41 m at the centre of A. The rest comes with B.
- **Reloading gives little pore pressure and little settlement.** At
  x = 44 and 50 m the second surcharge acts on clay that is
  overconsolidated by the first one. The excess pore pressure rises less
  than under first loading and is gone sooner (see the figure), and the settlement at day
  435 is 1.37 and 1.39 m against 1.40 and 1.34 m at day 255.
- **Removal** gives a small negative excess pore pressure (-2 to -3 kPa)
  and a rebound of 0.08 m (1.41 to 1.33 m at the centre of a box).
- **The boundary of B and C repeats that of A and B**, 180 days later.
  Box C waits longest: under the cap alone it has settled 0.66 m at day
  435, before its surcharge.
- **The end result is even.** At day 900 the settlement is 1.31 to
  1.33 m across the three boxes, although the boundary carried the surcharge for
  twice as long. What counts is the largest effective stress that was
  reached, and the surcharge period was long enough for that everywhere:
  1 to 3 kPa of excess pore pressure was left at each removal.
- **The platform ends below water.** Placed at +1 m CD, it lies at about
  -0.3 m CD in the boxes and at +0.3 m CD beside them. The fill is not
  topped up in the model.

## What the example assumes and leaves out

- **The cap is a load, not soil.** It has no stiffness and its drainage
  is not modelled: the top of the clay is a drained boundary. The cap is
  not topped up to keep +1 m CD; to keep the level, add load stages.
- **The clay starts at an effective stress of zero at the seabed**, with
  a POP of 15 kPa. The first decimetres are very soft and take a large
  strain.
- **No flow between verticals.** Each vertical drains to its own drains
  and vertically. With drains at 1.0 m this matters little.
- **Elastic load spreading** on the original geometry, for a strip of
  unlimited length: the boxes are 50 m wide in the section and endless
  perpendicular to it. A corner of a box gets less stress than this.
- **Removal and placing do not overlap.** The surcharge leaves a box in 15
  days and is placed on the next box in the 15 days after.
- **Stability** of the cap and of the slopes is not checked.

See [Limitations](../guide/limitations.md).

## Run

The files are in [`examples/surcharge-boxes/`](https://github.com/maarten-betman/isotache1d/tree/main/examples/surcharge-boxes) of the repository. From the
repository root:

```
python3 examples/surcharge-boxes/make_case.py      # writes case.toml
cargo run --release -- run examples/surcharge-boxes/case.toml -o out/surcharge-boxes
python3 examples/surcharge-boxes/plot.py           # writes the two figures
python3 examples/surcharge-boxes/check_submergence.py
```

The scripts need numpy and matplotlib, not the Python package.
