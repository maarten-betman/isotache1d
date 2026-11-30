# Reclamation bund on soft marine clay

A sand bund placed in four lifts on 12 m of soft marine clay, with the
seabed under water. It shows how to set up fill that is placed through
water, and how to draw the deformed cross-section from the profile files.
Soil parameters are illustrative, not site data.

![Deformed cross-section at four times](../assets/figures/example_reclamation_deformed.png)

## The case

| | |
|---|---|
| Seabed | -5 m CD, level |
| Water level | +1 m CD |
| Upper marine clay | -5 to -9 m CD |
| Lower marine clay | -9 to -17 m CD, on dense sand (drained) |
| Bund | toe at x = ±63 m, slopes 1:4, crest 30 m wide at +7 m CD |
| Fill | 18 kN/m3 above water, 20 kN/m3 saturated |
| Drains | 1.2 m triangular, x = ±35 m, to the sand, from day 120 |

| Lift | Fill to [m CD] | Placed [day] |
|---|---|---|
| 1 | -1.0 | 0 to 30 |
| 2 | +2.5 | 60 to 90 |
| 3 | +5.0 | 180 to 210 |
| 4 | +7.0 | 330 to 360 |

## Results at x = 0

Printed by `plot.py`.

| Time [day] | Settlement [m] | Top of fill [m CD] |
|---|---|---|
| 30 | 0.04 | -1.04 |
| 210 | 1.22 | +3.78 |
| 360 | 2.09 | +4.91 |
| 10 950 | 3.03 | +3.97 |

## Fill placed through water

The model has no free water above the surface: a water table above the
surface is taken at the surface. Free water adds the same amount to the
total stress and to the pore pressure, so the initial effective stress is
right. The loads must then be the effective weight of the fill.
`make_case.py` splits each lift at +1 m CD:

- The part placed under water is a load of 20 - 9.81 kN/m3 per metre,
  without `fill`. It keeps that weight.
- The part placed above water is a load of 18 kN/m3 per metre with
  `fill`. The first lift of fill has its base at the water table of the
  model, as it has at the real water level.

With `submergence = true` the fill above water loses 18 - 20 + 9.81 =
7.81 kPa per metre that settles below +1 m CD. With 3 m of settlement that
is 24 kPa at the centre, on about 170 kPa. Without submergence the
settlement at the centre after 30 years is 3.19 m instead of 3.03 m. The
[work box example](surcharge-boxes.md) checks this relief
against a run without submergence.

## What the example leaves out

- **The fill is not topped up.** The top of the fill ends 3.0 m below the
  level as placed. To keep a level, add lifts.
- **Vertical displacement only.** There is no lateral squeeze and no heave
  at the toe. The step in the seabed at x = ±35 m is the edge of the drain
  zone: a vertical is either drained or not.
- **Pore pressure near a drain.** The shading is the average over the unit
  cell of a drain, not the drawdown towards each drain.
- **Stability** of the lifts is not checked.

See [Limitations](../guide/limitations.md).

## Run

The files are in [`examples/reclamation/`](https://github.com/maarten-betman/isotache1d/tree/main/examples/reclamation) of the repository. From the
repository root:

```
python3 examples/reclamation/make_case.py      # writes case.toml
cargo run --release -- run examples/reclamation/case.toml -o out/reclamation
python3 examples/reclamation/plot.py           # writes the figure
```

The scripts need numpy and matplotlib, not the Python package.
