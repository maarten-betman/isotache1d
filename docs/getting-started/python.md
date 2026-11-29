# First run with Python

This page runs the example case with the Python package
`isotache_settlement`. Install the package first, see
[Installation](installation.md). The commands run from the repository root.
The outputs shown were produced with the code on this page.

A notebook with the same tour and more plots is in
`examples/embankment.ipynb`.

## Run a case

A case is the path of a TOML file, or a dict with the same layout.

```python
import isotache_settlement as iso
import numpy as np
np.set_printoptions(precision=3, suppress=True)

res = iso.run("examples/embankment.toml")
print(res)
print(res.xs)
print(res.times)
print(res.settlement.shape)
```

```
SectionResult(13 verticals, 4 output times)
[-30. -25. -20. -15. -10.  -5.   0.   5.  10.  15.  20.  25.  30.]
[   90.   365.  1000. 10000.]
(13, 4)
```

`res.settlement[ix, it]` is the settlement in metres of vertical `ix` at
output time `it`, positive downwards. `res.u_avg` has the same shape and
holds the excess pore pressure in kPa, averaged over the original thickness
of the vertical.

```python
i = int(np.argmin(np.abs(res.xs)))      # the vertical at x = 0
print(i)
print(res.settlement[i])
print(res.u_avg[i])
```

```
6
[1.674 2.561 2.677 2.845]
[14.261  1.74   0.275  0.018]
```

At x = 0 the settlement is 1.674 m at 90 days and 2.845 m at 10 000 days.
At 90 days 14.3 kPa of excess pore pressure is left from stage 1. The value
at 90 days does not contain stage 2, which starts at that time.

The settlement trough at the last output time:

```python
print(res.settlement[:, -1])
```

```
[0.113 0.125 0.22  0.5   2.087 2.717 2.845 2.803 2.232 0.564 0.204 0.109
 0.092]
```

## Time series and profiles

`timeseries(ix)` returns every time step of one vertical as a dict of
arrays.

```python
ts = res.timeseries(i)
print(list(ts))
print(ts["t"].shape)
print(ts["t"][:4])
print(ts["settlement"][-1])
```

```
['t', 'settlement', 'u_avg', 'u_max']
(159,)
[0.    0.01  0.021 0.035]
2.844624289814761
```

`profile(ix, it)` returns all cells of one vertical at one output time,
from top to bottom.

```python
prof = res.profile(i, 1)                # x = 0, 365 days
print(list(prof))
print(prof["z0"].shape)
print(prof["u"].max(), prof["z0"][prof["u"].argmax()])
```

```
['z0', 'depth', 'u', 'sig_eff', 'eps', 'eps_vp']
(100,)
3.213784146246576 5.15
```

There are 100 cells of 0.1 m. At 365 days the largest excess pore pressure
is 3.2 kPa, in the cell that started at 5.15 m depth. The meaning of each
array is in the [Python API](../guide/python-api.md).

## One vertical

`column` solves a single vertical and returns its time series directly. It
does not need the `[output]` positions of the case.

```python
col = iso.column("examples/embankment.toml", x=0.0, t_end=365.0)
print(col)
print(col.t[-1], col.settlement[-1])
print(col.u_max.max(), col.t[col.u_max.argmax()])
```

```
ColumnResult(x=0, 113 time steps)
365.0 2.561921888127944
62.379339941314456 90.01
```

The largest excess pore pressure, 62.4 kPa, occurs at 90.01 days. That is
the first step after stage 2 is placed.

## Change the case in Python

Read the TOML file into a dict with `tomllib`, change it, and pass the dict.
Here the drains are removed and the output is reduced to one vertical:

```python
import tomllib

with open("examples/embankment.toml", "rb") as f:
    case = tomllib.load(f)

del case["drains"]
case["output"] = {"xs": [0.0], "times": [365.0, 10000.0]}
without = iso.run(case)
print(without.settlement)
print(without.u_avg)
```

```
[[1.664 2.811]]
[[47.923  0.698]]
```

Without drains the settlement at x = 0 after 365 days is 1.664 m instead of
2.561 m, and 47.9 kPa of excess pore pressure is left instead of 1.7 kPa.
At 10 000 days the difference is small: 2.811 m against 2.845 m.

## Errors

Bad input raises `ValueError`. The message names the item and the rule.

```python
case["soil"][0]["a"] = 0.5
try:
    iso.run(case)
except ValueError as e:
    print(e)
```

```
invalid input: soil 'peat': need 0 < a < b, got a = 0.5, b = 0.3
```

A file that cannot be read raises `OSError`. A calculation that does not
converge raises `RuntimeError`.

## A plot

```python
import matplotlib.pyplot as plt

res = iso.run("examples/embankment.toml")
fig, ax = plt.subplots(figsize=(7, 4.2))
for ix in (4, 6, 8):                    # x = -10, 0 and 10 m
    ts = res.timeseries(ix)
    ax.plot(ts["t"][1:], ts["settlement"][1:], label=f"x = {res.xs[ix]:g} m")
ax.set_xscale("log")
ax.invert_yaxis()
ax.set_xlabel("time [day]")
ax.set_ylabel("settlement [m]")
ax.legend()
fig.savefig("settlement.png", dpi=160)
```

The figure on the [home page](../index.md) is made this way; its script is
`docs/scripts/index_example.py`.

## Next steps

- All functions and result classes: [Python API](../guide/python-api.md).
- Calibration: [Fitting to settlement plates](../guide/fitting.md).
- Ranges instead of single numbers: [Monte Carlo](../guide/monte-carlo.md).

## References

This page cites no publications.
