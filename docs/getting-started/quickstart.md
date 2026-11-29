# First run with the CLI

This page runs the example case with the command line program and explains
what comes out. Build the program first, see
[Installation](installation.md). All commands run from the repository root.

## The example case

`examples/embankment.toml` describes this cross-section:

- A level surface at elevation 0 m, water table at -0.5 m.
- Peat on soft clay. The peat base dips from -2 m at x = -40 m to -4 m at
  x = 40 m. The clay base is at -10 m. The bottom is drained.
- Drains between x = -20 m and x = 20 m, triangular pattern at 1 m spacing,
  tips at 10 m depth.
- Load stage 1 at day 0: an embankment of 54 kPa, crest from x = -5 m to
  5 m, toes at x = -14 m and 14 m.
- Load stage 2 at day 90: 36 kPa more on the same footprint.
- Natural strain, cell size 0.1 m.
- Output at 13 verticals from x = -30 m to 30 m and at 90, 365, 1000 and
  10 000 days.

The soil parameters are illustrative, not site data. Every key of the file
is described in the [case file reference](../guide/case-file.md).

## Check the file

`check` reads and validates the case without solving it:

```
$ isotache check examples/embankment.toml
examples/embankment.toml: ok (2 layers, 2 loads, 13 verticals, 4 output times)
```

## Run it

```
$ isotache run examples/embankment.toml
   x [m]       90 d      365 d     1000 d    10000 d
   -30.0      0.004      0.013      0.028      0.113
   -25.0      0.005      0.016      0.032      0.125
   -20.0      0.028      0.085      0.128      0.220
   -15.0      0.084      0.256      0.347      0.500
   -10.0      0.931      1.739      1.891      2.087
    -5.0      1.557      2.427      2.547      2.717
     0.0      1.674      2.561      2.677      2.845
     5.0      1.631      2.509      2.630      2.803
    10.0      1.030      1.874      2.028      2.232
    15.0      0.089      0.282      0.387      0.564
    20.0      0.026      0.079      0.118      0.204
    25.0      0.004      0.014      0.029      0.109
    30.0      0.003      0.011      0.023      0.092
66 files written to out
```

The run takes about 0.1 second. The verticals are solved in parallel.

## Reading the table

Each row is one vertical, each column one output time. The numbers are
settlement of the original surface in metres, positive downwards.

- **Under the crest** (x = -5 to 5 m) the settlement at 10 000 days is
  about 2.7 to 2.8 m. That is large because 10 m of peat and soft clay
  carries 90 kPa.
- **The trough is not symmetric.** At x = 10 m the settlement is 2.232 m,
  at x = -10 m it is 2.087 m. The peat is thicker on the right.
- **The first column is the state just before stage 2.** The output time
  90 days is also the start of stage 2. A load applied at time T first acts
  in the step that starts at T, so the value at 90 days contains stage 1
  only.
- **Beyond the toes** (|x| > 14 m) there is no load on the surface. The
  settlement there comes from two sources. The load spreads sideways with
  depth, so the deeper cells still receive a stress increase. And creep
  runs from t = 0 in every vertical, also without load. At x = ±30 m most
  of the settlement at 10 000 days is creep of the unloaded column: the
  same case without any load gives 0.102 m at x = -30 m and 0.079 m at
  x = 30 m, against 0.113 m and 0.092 m with the load.

!!! note "An unloaded column settles"
    Creep starts at t = 0 from the initial OCR or POP state. This is
    intended. A vertical far from any load therefore shows a small
    settlement that grows with the logarithm of time. With a larger POP or
    OCR this background creep is smaller.

## The output files

`run` writes CSV files to the directory given with `--out` (short `-o`).
The default is `out` in the current directory. The directory is created if
needed, and existing files with the same name are overwritten. With
`--no-files` only the table is printed.

```
isotache run examples/embankment.toml --out results/embankment
```

The example writes 66 files: one `settlement.csv`, 13 `timeseries_x<x>.csv`
and 13 × 4 `profile_x<x>_t<t>.csv`.

### settlement.csv

The table above with five decimals. One row per vertical, one column per
output time.

```
x_m,s_90d_m,s_365d_m,s_1000d_m,s_10000d_m
-30,0.00409,0.01324,0.02750,0.11298
-25,0.00484,0.01589,0.03216,0.12480
-20,0.02791,0.08527,0.12771,0.21951
```

### timeseries_x&lt;x&gt;.csv

Every time step of one vertical, from t = 0 to the end time. First and last
lines of `timeseries_x0.csv`:

```
t_day,settlement_m,u_avg_kPa,u_max_kPa
0,0.00000,0.000,0.000
0.01,0.00183,49.679,53.986
0.0215,0.00394,49.627,53.967
...
9638.187547603511,2.84218,0.019,0.029
9888.187547603511,2.84388,0.018,0.028
10000,2.84462,0.018,0.028
```

| Column | Meaning |
|---|---|
| `t_day` | time at the end of the step [day] |
| `settlement_m` | settlement of the surface [m] |
| `u_avg_kPa` | excess pore pressure, averaged over the original thickness [kPa] |
| `u_max_kPa` | largest excess pore pressure in the vertical [kPa] |

These rows are the time grid of the calculation. The step starts at
`dt0 = 0.01` day, grows by a factor 1.15 per step up to 250 days, and
restarts at `dt0` at every load stage. The grid does not depend on the
output times. The values in `settlement.csv` are interpolated linearly
between these rows.

After 0.01 day the average excess pore pressure at x = 0 is 49.7 kPa for a
surface load of 54 kPa. It is below 54 kPa because the load spreads with
depth: the same case without drains and with an impervious bottom gives
49.7 kPa as well. The largest value, 53.985 kPa, is close to the surface
load.

### profile_x&lt;x&gt;_t&lt;t&gt;.csv

All cells of one vertical at one output time, from top to bottom. First and
last lines of `profile_x0_t365.csv`:

```
z0_m,depth_m,u_kPa,sig_eff_kPa,eps,eps_vp
0.0500,2.5825,0.009,90.516,0.846161,0.691665
0.1500,2.6266,0.027,91.548,0.790569,0.668691
0.2500,2.6728,0.044,92.580,0.754869,0.647979
...
9.7500,9.7795,0.724,111.982,0.125597,0.113831
9.8500,9.8677,0.464,112.466,0.125550,0.113880
9.9500,9.9559,0.168,112.986,0.125828,0.114248
```

| Column | Meaning |
|---|---|
| `z0_m` | depth of the cell centre below the original surface at t = 0 [m] |
| `depth_m` | current depth of the cell centre below the original surface [m] |
| `u_kPa` | excess pore pressure [kPa] |
| `sig_eff_kPa` | vertical effective stress [kPa] |
| `eps` | total strain in the strain measure of the case |
| `eps_vp` | creep part of the strain |

The top cell started at 0.05 m depth and is at 2.58 m after 365 days. It
has moved down by 2.53 m, a little less than the surface (2.561 m), because
the upper half of the cell has compressed as well. The strains of the top cells are large. They are natural
strains: `eps = 0.846` means the cell is at `exp(-0.846) = 43 %` of its
original thickness. Peat at very low initial stress under 90 kPa gives such
numbers with these illustrative parameters; whether they are realistic is a
question for the parameters, not for the output format.

## Next steps

- Change the case: [Case file reference](../guide/case-file.md).
- All commands and options: [Command line](../guide/cli.md).
- The same run from Python, with plots: [First run with Python](python.md).

## References

This page cites no publications.
