# Work boxes surcharged one after the other

Three work boxes of 50 m on a reclamation. Vertical drains are installed
in all boxes first. Then each box gets 4 m of sand as surcharge, 90 days
after the box before it. The slopes of a surcharge are 1:3 and lie in the
neighbouring boxes; the next surcharge is placed against the slope. The
example shows what happens under such a slope. Soil parameters are
illustrative, not site data.

![Deformed cross-section at four times](deformed.png)

## The case

| | |
|---|---|
| Working platform | +1 m CD |
| Water level | 0 m CD |
| Sand cap | 2.5 m, +1 to -1.5 m CD, 18 kN/m3 moist, 20 kN/m3 saturated |
| Soft clay | 12 m, -1.5 to -13.5 m CD, on dense sand (drained) |
| Drains | 1.2 m triangular, everywhere, to the sand, from t = 0 |
| Surcharge | 4 m of sand (72 kPa), slopes 1:3, so 12 m into the next box |
| Submergence | on, for the cap and the surcharge |

| Box | x [m] | Surcharge placed [day] |
|---|---|---|
| A | 0 to 50 | 30 to 45 |
| B | 50 to 100 | 120 to 135 |
| C | 100 to 150 | 210 to 225 |

`make_case.py` describes the fill as a height above the platform after
each stage. The load of a stage is the new height minus the old one, times
18 kN/m3. So the load of box B is zero at x = 50 m and grows to 72 kPa at
x = 62 m, where the slope of A ends.

## Under the slope

![Surcharge, pore pressure and settlement against time](slope.png)

The verticals run from the centre of box A across the slope of A into
box B. Printed by `plot.py`:

| x [m] | Position | Surcharge with A [m] | Settlement at 120 d [m] | at 210 d [m] | at 730 d [m] | Largest excess pore pressure [kPa] |
|---|---|---|---|---|---|---|
| 25 | centre of A | 4.0 | 0.70 | 0.98 | 1.32 | 63 at 45 d |
| 50 | boundary A/B, crest of A | 4.0 | 0.59 | 0.94 | 1.32 | 58 at 45 d |
| 56 | middle of the slope | 2.0 | 0.39 | 0.85 | 1.31 | 51 at 135 d |
| 62 | toe of the slope | 0.0 | 0.17 | 0.76 | 1.30 | 61 at 135 d |
| 75 | centre of B | 0.0 | 0.07 | 0.72 | 1.30 | 63 at 135 d |

The pore pressure is the largest excess pore pressure in the vertical
(`u_max_kPa` of the time series files).

- **The strip under the slope is loaded in two steps.** At x = 56 m half
  of the load comes with A and half with B. The peak of the excess pore
  pressure is 51 kPa, against 63 kPa at the centre of a box.
- **The crest of A feels B.** At x = 50 m the load of B is zero, but the
  stress spread of B raises the excess pore pressure from 37 to 41 kPa
  during the placing of B. In the same way the toe at x = 62 m, without
  load from A, has 19 kPa at day 45 and has settled 0.17 m before B is
  placed.
- **The boundary lags behind the centre of A.** At day 120 the crest at
  x = 50 m has settled 0.59 m against 0.70 m at the centre, because part of
  the load is missing beside it. The gap closes once B is placed.
- **Consolidation time counts from the last load.** The strip under the
  slope reaches full load with B, 90 days after A. A surcharge period that
  is counted from the placing of A is 90 days short there.
- **After 2 years** the settlement is 1.30 to 1.32 m in A and B. The
  platform, placed at +1 m CD, lies about 0.3 m below the water level.

## What the example assumes and leaves out

- **The clay starts in equilibrium under the sand cap.** The model cannot
  start with excess pore pressure. On a fresh reclamation the clay is still
  consolidating under the cap when the drains go in; that settlement is
  missing here.
- **Creep of the unloaded ground.** Creep starts at t = 0 from the initial
  state (POP of 10 kPa). Away from the boxes, at x = -40 m, that gives
  0.18 m in 2 years and a few kPa of excess pore pressure in the first
  weeks. Part of it is stress spread from box A.
- **No flow between verticals.** Each vertical drains to its own drains
  and vertically. With drains at 1.2 m this matters little.
- **Elastic load spreading** on the original geometry, for a strip of
  unlimited length: the boxes are 50 m wide in the section and endless
  perpendicular to it. A corner of a box gets less stress than this.
- **The surcharge stays.** Removing it, or moving it to the next box, would
  be load stages with negative `q`.
- **The fill is not topped up**, and **stability** of the slopes is not
  checked.

See [Limitations](../../docs/guide/limitations.md).

## Run

From the repository root:

```
python3 examples/surcharge-boxes/make_case.py      # writes case.toml
cargo run --release -- run examples/surcharge-boxes/case.toml -o out/surcharge-boxes
python3 examples/surcharge-boxes/plot.py           # writes deformed.png and slope.png
```

The scripts need numpy and matplotlib, not the Python package.
