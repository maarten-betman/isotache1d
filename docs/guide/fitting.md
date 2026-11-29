# Fitting to settlement plates

`isotache fit` and the Python function `fit` adjust soil parameters so that
the computed settlement matches settlement plate readings. This page shows
the input, a worked example and the pitfalls. The method is described in
[Calibration and Monte Carlo](../theory/probabilistic.md).

## What is fitted

The fit works per soil. Four parameters can be fitted:

| Name | What changes | Start | Bounds |
|---|---|---|---|
| `k` | `kv` and `kh` are multiplied by the same factor | 1 | 0.01 to 100 |
| `b` | `b` (or `cr`) is multiplied by a factor | 1 | from 1.001 a/b, at least 0.01, to 100 |
| `c` | `c` (or `c_alpha`) is multiplied by a factor | 1 | 0.01 to 100 |
| `pop` | a shift in kPa is added to POP | 0 | minus the POP of the case to +100 |

- The values in the case file are the start values.
- `a` (or `rr`), the unit weights, `ck` and the drain parameters are not
  fitted.
- The ratio `kh / kv` of a soil stays as it is in the case.
- With `consolidation = "terzaghi"` the name `k` stays, and the factor
  multiplies `cv` and `ch`. A `kv` or `kh` that the soil has is multiplied
  too, so the ratio `kv / cv` (the compressibility that is used at layer
  boundaries) and the ratio `ch / cv` stay as they are. The report still
  says `k multiplier`.
- `pop` cannot be fitted for a soil defined with `ocr`.
- A soil has the same fitted values everywhere in the section.
- The lower bound of `b` keeps b above a. The lower bound of the POP shift
  keeps POP at or above 0.
- The bounds and start values are fixed in the CLI and in the Python
  function.

The parameters are declared on the command line, not in the case file:

```
isotache fit case.toml plates.csv                      # k and pop of every soil
isotache fit case.toml plates.csv -s peat -p k,b       # k and b of the peat only
isotache fit case.toml plates.csv -s peat -s clay -p k,pop,c
```

`--params` applies to every soil given with `--soil`. It is not possible to
fit `k` for one soil and `pop` for another in one call. In Python the
arguments are `soils=["peat"]` and `params=["k", "b"]`.

The fit minimises the sum of squares of weight × (measured − computed)
with a Levenberg-Marquardt search. Multipliers are searched in log space.
The Jacobian comes from finite differences, so each step of the search
costs one model run per parameter plus the trial runs. The search stops
after at most 50 accepted steps.

## The plates file

A CSV file with one reading per line:

```
x_m,t_day,settlement_m
-10,7,0.1779
-10,14,0.2867
0,7,0.4008
```

| Column | Unit | Rule |
|---|---|---|
| x | m | finite; soil must be present there |
| t | day | > 0 |
| settlement | m | finite, positive downwards |
| weight (optional) | - | >= 0, default 1 |

- The separator is a comma or a semicolon. The decimal mark is a point.
- The first line with content may be a header. It is skipped when it does
  not consist of numbers. The column names are free.
- Empty lines and lines that start with `#` are skipped.
- A line has three or four numbers. Lines with and without a weight may be
  mixed.
- Weight 0 leaves a reading out of the fit. It still counts in the number
  of readings and in the residual RMS of the report.
- Readings need not be sorted. Plates may have different reading times.

The settlement is that of the original surface at x, since t = 0 of the
case. A plate installed later, or zeroed later, must be corrected to that
reference before fitting. Time is the time of the case: the first load
stage of the example is at t = 0.

The output positions and times of the case (`[output]`) are not used. The
model is evaluated at each x and t of the readings; every distinct x is
one vertical.

## A worked example

No field data ship with the repository. This example makes synthetic
plates from the example case with changed parameters and then recovers the
changes. It was run as shown.

### Make the plates

The "true" soil differs from `examples/embankment.toml` in four ways:

| Soil | Change | In fit terms |
|---|---|---|
| peat | `kv`, `kh` halved | k multiplier 0.5 |
| peat | `pop` 10 → 15 kPa | POP shift +5 |
| clay | `kv`, `kh` doubled | k multiplier 2 |
| clay | `pop` 10 → 7 kPa | POP shift −3 |

Three plates at x = −10, 0 and 10 m are read at 13 times up to 700 days.
Normal noise with a standard deviation of 3 mm is added.

```python
"""Synthetic settlement plates: the example case with changed soil
parameters, sampled at three plates, with 3 mm of noise."""
import sys
import tomllib
import numpy as np
import isotache_settlement as iso

out = sys.argv[1]
with open("examples/embankment.toml", "rb") as f:
    truth = tomllib.load(f)

peat, clay = truth["soil"]
peat["kv"] *= 0.5          # k multiplier 0.5
peat["kh"] *= 0.5
peat["pop"] += 5.0         # POP shift +5 kPa
clay["kv"] *= 2.0          # k multiplier 2
clay["kh"] *= 2.0
clay["pop"] -= 3.0         # POP shift -3 kPa

times = [7, 14, 30, 60, 90, 100, 120, 150, 200, 270, 365, 500, 700]
truth["output"] = {"xs": [-10.0, 0.0, 10.0], "times": times}
res = iso.run(truth)

rng = np.random.default_rng(2024)
with open(out, "w") as f:
    f.write("x_m,t_day,settlement_m\n")
    for ix, x in enumerate(res.xs):
        for it, t in enumerate(res.times):
            s = res.settlement[ix, it] + rng.normal(0.0, 0.003)
            f.write(f"{x:g},{t:g},{s:.4f}\n")
```

```
$ python3 make_plates.py plates.csv
$ head -6 plates.csv
x_m,t_day,settlement_m
-10,7,0.1779
-10,14,0.2867
-10,30,0.4755
-10,60,0.7081
-10,90,0.8579
```

The file has 39 readings.

### Fit

The case file is the unchanged example. The default fits `k` and `pop` of
both soils, four parameters.

```
$ isotache fit examples/embankment.toml plates.csv -o fit
soil        parameter              start      fitted
peat        k multiplier           1.000      0.5086
peat        POP shift [kPa]        0.000      4.9745
clay        k multiplier           1.000      1.9684
clay        POP shift [kPa]        0.000     -2.9850

residual RMS: 0.0027 m, was 0.0856 m at the start (39 readings)
converged after 7 steps and 54 model runs

correlation between the parameters (multipliers in log space):
   1   1.000   0.461  -0.785  -0.520
   2   0.461   1.000   0.042  -0.980
   3  -0.785   0.042   1.000   0.086
   4  -0.520  -0.980   0.086   1.000

residuals written to fit/fit_residuals.csv
```

The run took 1.6 seconds.

| Parameter | True | Fitted |
|---|---|---|
| peat, k multiplier | 0.5 | 0.509 |
| peat, POP shift | +5 kPa | +4.97 kPa |
| clay, k multiplier | 2 | 1.968 |
| clay, POP shift | −3 kPa | −2.98 kPa |

The residual RMS of 2.7 mm is at the level of the noise that was put in
(3 mm). This recovery says that the search works when the model can
describe the data exactly and the readings cover both load stages. It says
nothing about how the model performs on field data.

The same in Python:

```python
import numpy as np
import isotache_settlement as iso

plates = np.loadtxt("plates.csv", delimiter=",", skiprows=1)
fit = iso.fit("examples/embankment.toml", plates)
print(fit)
for p in fit.parameters:
    print(p)
```

```
FitResult(4 parameters, rms=0.0027 m, converged=True)
{'soil': 'peat', 'parameter': 'k', 'start': 1.0, 'value': 0.5086047014422507, 'lower': 0.01, 'upper': 100.0}
{'soil': 'peat', 'parameter': 'pop', 'start': 0.0, 'value': 4.974538046579921, 'lower': -10.0, 'upper': 100.0}
{'soil': 'clay', 'parameter': 'k', 'start': 1.0, 'value': 1.9683882737323146, 'lower': 0.01, 'upper': 100.0}
{'soil': 'clay', 'parameter': 'pop', 'start': 0.0, 'value': -2.9849804083459612, 'lower': -10.0, 'upper': 100.0}
```

## Reading the report

**The parameter table.** `start` is 1 for a multiplier and 0 for the POP
shift. `fitted` is the multiplier or the shift, not the parameter itself.
The fitted peat permeability is 0.5086 × 8.64e-4 = 4.39e-4 m/day, and the
fitted peat POP is 10 + 4.97 = 14.97 kPa. The case file is not changed;
enter the new values yourself.

When a fitted value sits on a bound, the report adds a line below it:
`^ at its bound (<lower> to <upper>)`. Such a value is not a result. The
readings push the parameter further than the bound allows, which usually
means that another parameter or the model itself is wrong.

**Residual RMS.** The root mean square of measured minus computed
settlement over all readings, in m, before and after the fit. It is not
weighted. Compare it with the accuracy of the plates. A value far above
that accuracy means the model cannot describe the readings with the chosen
parameters. A value far below it, with few readings, means the fit follows
the noise.

**Converged.** `converged after 7 steps and 54 model runs` means the search
met its stopping rule: the last step changed the sum of squares or the
parameters by less than the tolerance. `NOT converged` means it used all 50
steps, or could not evaluate a single trial point. The values are then the
best found so far, and the exit code is still 0.

**No effect.** A parameter that changes none of the readings is marked
`^ no effect on the readings: not fitted` and keeps its start value. This
happens for a soil that lies under no plate; `isotache fit` without
`--soil` fits every soil, so such a soil is then in the list. The other
parameters are fitted as if it was not listed. The correlation is not
available in that case. When no parameter at all has an effect, the fit
ends with an error.

**Correlation.** The matrix is numbered in the order of the parameter
table. It comes from \( (J^T J)^{-1} \) at the fitted values, with the
multipliers in log space. A value near +1 or −1 means that the readings
cannot separate the two parameters: a change in one can be made up by a
change in the other. Here the POP shifts of peat and clay have −0.980. The
readings fix the sum of their effects well, and the split between the two
soils poorly. That the fit still returned both to within 0.03 kPa is helped
by the low noise.

When \( J^T J \) is singular the report says
`correlation: not available, the readings cannot tell these parameters apart`.

**fit_residuals.csv** lists every reading with the computed value:

```
x_m,t_day,measured_m,computed_m,residual_m,weight
-10,7,0.17790,0.17527,0.00263,1
-10,14,0.28670,0.28236,0.00434,1
-10,30,0.47550,0.47261,0.00289,1
```

Plot `residual_m` against time per plate. Residuals that keep one sign over
a long period show a misfit in shape that the RMS hides.

## Pitfalls

Each case below was run on the plates of the worked example.

### Too few readings, too early

Only the first four readings of the plate at x = 0, up to 60 days:

```
$ isotache fit examples/embankment.toml plates_early.csv
soil        parameter              start      fitted
peat        k multiplier           1.000      0.4285
peat        POP shift [kPa]        0.000     -2.4319
clay        k multiplier           1.000      2.4882
clay        POP shift [kPa]        0.000     13.3159

residual RMS: 0.0013 m, was 0.1525 m at the start (4 readings)
converged after 36 steps and 222 model runs

correlation between the parameters (multipliers in log space):
   1   1.000   1.000  -1.000  -1.000
   2   1.000   1.000  -1.000  -1.000
   3  -1.000  -1.000   1.000   1.000
   4  -1.000  -1.000   1.000   1.000
```

The fit is close: 1.3 mm. The values are wrong: the clay POP shift is
+13.3 kPa where the truth is −3 kPa. Four readings and four parameters
leave nothing to check the fit with. All correlations are ±1.000. A small
residual is no evidence of correct parameters.

The program refuses only the case with fewer readings than parameters:

```
$ isotache fit examples/embankment.toml plates_early.csv -p k,b,c,pop
error: invalid input: fit: 4 readings cannot determine 8 parameters
```

Readings during consolidation carry information on permeability and little
on creep. To fit `c`, the readings must extend well beyond the end of
consolidation.

### Too many parameters

All four parameters for both soils on the full 39 readings:

```
$ isotache fit examples/embankment.toml plates.csv -p k,b,c,pop
soil        parameter              start      fitted
peat        k multiplier           1.000      0.5233
peat        b multiplier           1.000      1.0048
peat        c multiplier           1.000      1.0390
peat        POP shift [kPa]        0.000      5.5971
clay        k multiplier           1.000      1.8893
clay        b multiplier           1.000      0.9870
clay        c multiplier           1.000      0.8992
clay        POP shift [kPa]        0.000     -4.4048

residual RMS: 0.0024 m, was 0.0856 m at the start (39 readings)
converged after 8 steps and 95 model runs

correlation between the parameters (multipliers in log space):
   1   1.000   0.110   0.493   0.612  -0.306  -0.181  -0.601  -0.810
   2   0.110   1.000  -0.517  -0.388  -0.722  -0.965   0.509   0.109
   3   0.493  -0.517   1.000   0.961   0.607   0.463  -0.946  -0.742
   4   0.612  -0.388   0.961   1.000   0.502   0.296  -0.912  -0.861
   5  -0.306  -0.722   0.607   0.502   1.000   0.722  -0.414  -0.044
   6  -0.181  -0.965   0.463   0.296   0.722   1.000  -0.452   0.028
   7  -0.601   0.509  -0.946  -0.912  -0.414  -0.452   1.000   0.825
   8  -0.810   0.109  -0.742  -0.861  -0.044   0.028   0.825   1.000
```

The residual went from 2.7 to 2.4 mm, below the noise. The parameters got
worse: the clay POP shift is −4.40 kPa (true −3) and the clay c multiplier
is 0.90 (true 1). Correlations of 0.96 between c and POP of the peat and
−0.965 between b of the peat and b of the clay show why. Typical pairs that
settlement readings cannot separate:

- b and POP of one soil: both set how much primary compression a load
  gives;
- c and POP of one soil: both set the creep rate at a given stress;
- the same parameter of two layers under one plate: the plate sees only the
  sum.

Fit few parameters. Fix the others from laboratory tests.

### Fitting the wrong soil

Only the peat is fitted, while the clay differs as well:

```
$ isotache fit examples/embankment.toml plates.csv -s peat -p k,pop
soil        parameter              start      fitted
peat        k multiplier           1.000      0.6159
peat        POP shift [kPa]        0.000      0.3623

residual RMS: 0.0399 m, was 0.0856 m at the start (39 readings)
converged after 5 steps and 33 model runs

correlation between the parameters (multipliers in log space):
   1   1.000   0.668
   2   0.668   1.000
```

The search converges and the correlation looks harmless. The residual of
40 mm against 3 mm of noise is the warning: the fitted parameters cannot
describe the readings. The peat values absorb part of the error of the
clay: POP shift +0.36 kPa where the truth is +5 kPa.

### Other points

- **Local minimum.** The search starts from the case values and finds one
  minimum. Start from a case with plausible parameters. To test the result,
  change the start values in the case file and fit again.
- **Systematic errors in the data.** A wrong zero reading, a wrong date of
  a load stage or a wrong fill weight are absorbed by the soil parameters.
  The fit cannot detect them.
- **Model error.** The fit assumes that the model is right. Lateral
  deformation under a real embankment adds settlement that this model does
  not have, see [Limitations](limitations.md). Fitted parameters then
  compensate for it and are not soil properties.
- **Extrapolation.** Parameters fitted on the first year are least certain
  for what matters most later: the creep. Report a range, not one curve.
  [Monte Carlo](monte-carlo.md) gives a range for assumed coefficients of
  variation; it does not use the result of the fit.
- **No standard deviations.** The report gives correlations but no
  standard deviations of the fitted parameters.
- **Weights.** Use weights to reduce the influence of doubtful readings or
  to balance plates with many and few readings. Weights are relative; they
  are not standard deviations.

## References

This page cites no publications. The method and its references are in
[Calibration and Monte Carlo](../theory/probabilistic.md).
