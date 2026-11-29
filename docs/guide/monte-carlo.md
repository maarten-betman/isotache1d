# Monte Carlo

A single run gives one settlement curve for one set of soil parameters.
`isotache mc` and the Python function `monte_carlo` run the case many
times with soil parameters drawn at random and report the 5 %, 50 % and
95 % quantiles of settlement: P5, P50 and P95.

The distributions, the random generator and the quantile rule are described
in [Calibration and Monte Carlo](../theory/probabilistic.md). This page
shows how to use it and how to read the result.

## What varies

A soil takes part when it has a `variation` table in the case file. The
table holds coefficients of variation (standard deviation divided by mean).
The parameter values of the soil are the means.

```toml
[[soil]]
name = "peat"
# ... the usual keys ...
pop = 10.0
variation = { kv = 0.5, kh = 0.5, b = 0.1, c = 0.2, pop = 0.2 }
```

| Key | Parameter | Distribution |
|---|---|---|
| `kv`, `kh` | permeability | lognormal with the given mean and coefficient of variation; `kv` and `kh` use the same random number, so they move together |
| `b` | b, or CR | lognormal; kept above 1.001 a (or RR) |
| `c` | c, or C_alpha | lognormal |
| `pop` | POP | normal with standard deviation `pop` × POP; cut off at 0 |

With `consolidation = "terzaghi"` the keys keep their names. `kv` varies
`cv`, and `kh` varies `ch`. A `kv` or `kh` that the soil has gets the same
factor as `cv` or `ch`, so the ratio `kv / cv` stays as it is in the case.
A soil without `ch` uses `cv` for its drains: the `kh` key then varies that
horizontal coefficient, starting from the `cv` of the case.

Rules:

- A key left out, or set to 0, keeps that parameter fixed, bit for bit.
- All values must be not negative.
- `pop` can only vary for a soil defined with `pop`, not with `ocr`.
- The soil must be used by a layer.
- Within one realisation a soil has the same parameters everywhere in the
  section. Different soils are drawn independently. The four parameters of
  one soil are drawn independently too.

Not varied: `a` (or `rr`), the unit weights, `ck`, OCR, the geometry, the
water table, the drains and the loads.

## Settings

The optional table `[monte_carlo]` holds the settings:

```toml
[monte_carlo]
realisations = 200            # default 200
seed = 1                      # default 0
residual = [365.0, 10000.0]   # optional
```

| Key | Meaning |
|---|---|
| `realisations` | number of runs of the whole section |
| `seed` | seed of the random generator; the same seed gives the same result, on any number of threads |
| `residual` | `[t1, t2]`: also report the settlement between these two times |

The quantiles are reported at `output.xs` and `output.times`. Each
realisation runs to the largest of the output times and the residual
times; `settings.t_end` is not used.

## Run it

The example case has `variation` tables for both soils and the
`[monte_carlo]` table shown above.

```
$ isotache mc examples/embankment.toml -o mc
```

The output has one block per output time and one for the residual
settlement. The blocks for 90, 365 and 1000 days are left out here:

```
settlement [m] at 10000 days
   x [m]        P5       P50       P95
   -30.0     0.050     0.109     0.243
   -25.0     0.061     0.122     0.254
   -20.0     0.129     0.226     0.417
   -15.0     0.373     0.507     0.705
   -10.0     1.858     2.102     2.305
    -5.0     2.441     2.725     2.940
     0.0     2.566     2.852     3.075
     5.0     2.527     2.816     3.027
    10.0     1.997     2.246     2.468
    15.0     0.418     0.576     0.777
    20.0     0.123     0.217     0.387
    25.0     0.052     0.115     0.249
    30.0     0.039     0.098     0.228

residual settlement [m] between 365 and 10000 days
   x [m]        P5       P50       P95
   -30.0     0.045     0.097     0.216
   -25.0     0.053     0.107     0.225
   -20.0     0.085     0.141     0.255
   -15.0     0.178     0.262     0.387
   -10.0     0.283     0.362     0.541
    -5.0     0.240     0.301     0.476
     0.0     0.234     0.294     0.457
     5.0     0.243     0.305     0.473
    10.0     0.292     0.373     0.542
    15.0     0.204     0.297     0.421
    20.0     0.078     0.137     0.244
    25.0     0.046     0.100     0.218
    30.0     0.036     0.086     0.201

200 realisations

quantiles written to mc/montecarlo.csv
```

The run of 200 realisations of 13 verticals took 11 seconds on the machine
used for this page. The realisations run in parallel.

`-n` and `--seed` override the case file:

```
isotache mc examples/embankment.toml -n 1000 --seed 7
```

The columns of `montecarlo.csv` are in [Command line](cli.md#mc).

### In Python

```python
import numpy as np
import isotache_settlement as iso
np.set_printoptions(precision=3, suppress=True)

mc = iso.monte_carlo("examples/embankment.toml")
print(mc)
print(mc.p5.shape, mc.residual_p50.shape, mc.realisations, mc.clamped)
i = list(mc.xs).index(0.0)
print(mc.p5[i]); print(mc.p50[i]); print(mc.p95[i])
print(mc.residual_p5[i], mc.residual_p50[i], mc.residual_p95[i])
```

```
MonteCarloResult(200 realisations, 13 verticals, 4 output times)
(13, 4) (13,) 200 0
[1.352 2.271 2.402 2.566]
[1.637 2.532 2.675 2.852]
[1.886 2.8   2.904 3.075]
0.23426342709363832 0.29396884679293067 0.4573255899317501
```

The arguments `realisations`, `seed` and `residual` override the case, see
[Python API](python-api.md#monte_carlo).

## A fan chart

The quantiles exist only at the output times. For a curve, ask for many
output times. Output times do not change the time grid of the calculation,
so this costs little. The script `docs/scripts/guide_montecarlo.py` replaces
the output times of the example by 50 times between 1 and 10 000 days and
plots the vertical at x = 0:

![Fan chart of settlement at x = 0: P5 to P95 band and median, 200 realisations](../assets/figures/guide_montecarlo_fan.png)

| Time [day] | P5 [m] | P50 [m] | P95 [m] | Run with the mean parameters [m] |
|---|---|---|---|---|
| 10 | 0.410 | 0.678 | 0.938 | 0.709 |
| 100 | 1.542 | 1.856 | 2.131 | 1.900 |
| 1000 | 2.402 | 2.675 | 2.904 | 2.677 |
| 10 000 | 2.566 | 2.852 | 3.075 | 2.845 |

The band is widest in relative terms early, during consolidation: at 10
days P95 is 2.3 times P5. The permeability has the largest coefficient of
variation (0.5) and governs the rate. At 10 000 days consolidation is over
in every realisation and the band of ±0.25 m reflects b, c and POP.

The same run gives the trough with its band:

![Settlement trough at 10 000 days with P5 to P95 band](../assets/figures/guide_montecarlo_trough.png)

## How to read P5, P50 and P95

**They are quantiles over the realisations.** P95 at a given x and time is
the settlement that 95 % of the realisations stay below. P5 to P95 holds
90 % of the realisations. With 200 realisations each tail holds ten of
them.

**They are conditional on the input.** The band shows how the chosen
coefficients of variation carry through the model. It is not a prediction
interval for a site. The coefficients of variation in the example are
illustrative, like the parameters. The band is only as good as these
choices and as the model.

**P50 is not the run with the mean parameters.** At x = 0 and 10 days the
median is 0.678 m and the run with the mean parameters gives 0.709 m. The
model is not linear and the lognormal distributions are skewed: the median
of the permeability lies below its mean. Later the two are close (2.852 m
against 2.845 m at 10 000 days).

**A P95 curve is not one realisation.** The quantiles are taken per
vertical and per time separately. The realisation that is at P95 after 10
days need not be the one at P95 after 10 000 days. The same holds along x:
the P95 trough is not a trough that occurs in one realisation, so do not
take differential settlement from the difference of two quantile curves.

**Residual settlement has its own quantiles.** With `residual = [t1, t2]`
the difference s(t2) − s(t1) is taken within each realisation, and the
quantiles are taken over these differences. At x = 0 this gives
P5 = 0.234 m, P50 = 0.294 m, P95 = 0.457 m. Subtracting the quantile
columns gives something else: P95(10 000) − P95(365) = 3.075 − 2.800 =
0.275 m, far below the P95 of the residual settlement. A realisation with
slow consolidation has little settlement at 365 days and much left to
come.

**The tails are noisy.** The table shows the quantiles at x = 0 and 10 000
days for five seeds (1 to 5), as lowest and highest value found:

| Realisations | P5 [m] | P50 [m] | P95 [m] |
|---|---|---|---|
| 50 | 2.566 to 2.666 | 2.804 to 2.871 | 3.049 to 3.172 |
| 200 | 2.566 to 2.623 | 2.832 to 2.852 | 3.058 to 3.140 |
| 1000 | 2.587 to 2.627 | 2.835 to 2.844 | 3.071 to 3.108 |

With 200 realisations P95 moves by 0.08 m between seeds, the median by
0.02 m. Do not read P5 and P95 to more digits than this. Run a second seed
to see the scatter in your own case.

**Check `clamped`.** A lognormal b can fall below a, and a normal POP can
fall below zero. Such draws are held at the limit (b = 1.001 a, POP = 0).
The result counts the realisations in which this happened: `clamped` in
Python, and a line in the CLI report:

```
in <n> of them b or POP was held at its limit (b just above a, POP at 0): the variation is wide
```

In the example the count is 0. With the coefficient of variation of the
peat POP raised from 0.2 to 0.8 it is 20 of 200. More than a few means the
distribution does not fit the parameter; the quantiles are then shaped by
the limits.

## What is not covered

- **No correlation between parameters.** b, c, POP and the permeability of
  a soil are drawn independently. Only `kv` and `kh` move together. Soils
  are independent of each other.
- **No spatial variability.** A soil is uniform over the whole section
  within a realisation. Scatter from point to point, which partly averages
  out over a layer, is not modelled. Differential settlement from local
  variation is not modelled either.
- **Fixed distributions.** Lognormal for kv, kh, b and c, normal for POP.
  No other distributions, no truncation other than the two limits.
- **Only five parameters per soil.** `a`, unit weights, `ck`, OCR, layer
  boundaries, water table, drain properties (smear, spacing, discharge
  capacity) and loads do not vary.
- **No model uncertainty.** The limits of the model itself are outside the
  band, see [Limitations](limitations.md).
- **No link with the fit.** The Monte Carlo does not use plate readings or
  the result of [`isotache fit`](fitting.md). It does not update the band
  with measurements.
- **Only three quantiles.** The realisations themselves, means, standard
  deviations and other quantiles are not returned.
- **No failed realisations.** If one realisation does not converge, the
  whole run stops with that error.

## References

This page cites no publications. The method and its references are in
[Calibration and Monte Carlo](../theory/probabilistic.md).
