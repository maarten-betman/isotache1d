# Calibration and Monte Carlo

The model has two tools around the deterministic calculation. **Calibration**
adjusts soil parameters so that the computed settlement fits settlement plate
readings. **Monte Carlo** repeats the calculation with randomly drawn soil
parameters and reports quantiles of the settlement. This page describes what
both do, as coded in `crates/fit/src/` and `crates/core/src/montecarlo.rs`.
The user guides are [Fitting to settlement plates](../guide/fitting.md) and
[Monte Carlo](../guide/monte-carlo.md).

## Calibration

### Problem statement

A reading \(i\) is a measured settlement \(s_i\) at position \(x_i\) and time
\(t_i > 0\), with a weight \(w_i \ge 0\) (default 1). For a parameter vector
\(\theta\) the model gives the computed settlement \(\hat s_i(\theta)\). The
residual is

\[
r_i(\theta) = w_i\,\bigl(s_i - \hat s_i(\theta)\bigr)
\]

and the fit minimises the sum of squares

\[
S(\theta) = \sum_i r_i(\theta)^2
\qquad\text{subject to}\qquad \theta_\text{lower} \le \theta \le \theta_\text{upper} .
\]

This is a bounded non-linear least-squares problem. Every evaluation of
\(S\) is a full run of the cross-section, on the verticals and times of the
readings, with the time grid of the case. The computed value at a reading time
is interpolated linearly between time steps, as for any output time.

The weight multiplies the residual, so it enters the sum of squares squared.
In statistical terms \(w_i = 1/\sigma_i\), with \(\sigma_i\) the standard
deviation of reading \(i\) in metres, makes the fit a weighted least-squares
estimate. A weight of 0 leaves a reading out of the fit; it still counts in
the reported RMS, which is unweighted:

\[
\mathrm{RMS} = \sqrt{\frac{1}{n}\sum_i \bigl(s_i - \hat s_i\bigr)^2} .
\]

The fit needs at least as many readings as parameters.

### Parameters, transforms and bounds

A fit parameter belongs to one soil and changes that soil in every layer that
uses it. There are four kinds.

| Kind | Acts on | Meaning of the value | Start | Default lower bound | Default upper bound |
|---|---|---|---:|---:|---:|
| `k` | \(k_v\) and \(k_h\) together | multiplier | 1 | 0.01 | 100 |
| `b` | \(b\), or CR | multiplier | 1 | \(\max(1.001\,a/b,\ 0.01)\) | 100 |
| `c` | \(c\), or \(C_\alpha\) | multiplier | 1 | 0.01 | 100 |
| `pop` | POP | shift in kPa, added | 0 | \(-\mathrm{POP}\) | +100 |

The lower bound of the `b` multiplier keeps \(b > a\) (or CR > RR). The lower
bound of the POP shift keeps POP at or above zero. A soil that is defined with
OCR cannot have its POP fitted. \(a\) (or RR), the unit weights and the drain
parameters cannot be fitted.

The command line and the Python function fit `k` and `pop` of every soil when
nothing else is asked.

Multipliers are fitted in log space. The optimiser works with
\(\theta = \ln(\text{multiplier})\), and the bounds are transformed in the same
way. A multiplier therefore stays positive, and a factor 2 up counts the same
as a factor 2 down. The POP shift is fitted as it is, in kPa. The Rust API
accepts other start values and bounds, with
\(\text{lower} \le \text{start} \le \text{upper}\), \(\text{lower} < \text{upper}\),
and a positive lower bound for a multiplier.

### Levenberg-Marquardt

The minimisation uses the Levenberg-Marquardt method (Levenberg, 1944;
Marquardt, 1963), written for this purpose in `crates/fit/src/lm.rs` without
third-party code. With the Jacobian \(J_{ij} = \partial r_i/\partial\theta_j\),
each iteration solves the damped normal equations

\[
\bigl(J^{T}J + \lambda\,\mathrm{diag}(J^{T}J)\bigr)\,\delta = -J^{T} r
\]

for the step \(\delta\). The damping scales with the diagonal of \(J^{T}J\),
as proposed by Marquardt, which makes the step independent of the units of the
parameters. Diagonal entries are taken as at least \(10^{-30}\). A small
\(\lambda\) gives the Gauss-Newton step, a large \(\lambda\) a short step along
the scaled steepest descent direction.

The steps of the algorithm, as coded:

1. Start at the start values, projected onto the bounds, with
   \(\lambda = 10^{-3}\).
2. Solve for \(\delta\) and form the trial point \(\theta + \delta\).
   **Project it onto the box**: every component is clipped to its bounds.
3. Run the model at the trial point. If \(S\) is finite and lower than the
   current value, accept the point and divide \(\lambda\) by 10 (not below
   \(10^{-12}\)). Otherwise multiply \(\lambda\) by 10 and repeat from 2. A
   model run that fails at a trial point (for example `NoConvergence`) only
   rejects that trial.
4. If \(\lambda\) reaches \(10^{12}\) without an accepted point, no direction
   lowers \(S\) any further and the fit stops as converged. If not one trial
   point could be evaluated (the system could not be solved for any
   \(\lambda\)), it stops as not converged.
5. After an accepted step, recompute the Jacobian. Stop as converged when

    - every parameter changed by at most
      \(10^{-7}\,(1 + |\theta_j|)\) (`xtol`), or
    - \(S\) decreased by at most \(10^{-10}\,S\) (`ftol`), or
    - \(S = 0\).

6. Stop as **not converged** after `max_iter` = 50 accepted steps.

The bounds are kept by projection only. There is no active-set logic: a
parameter on its bound stays in the normal equations. The report marks a
fitted value that lies on its bound.

A parameter whose diagonal entry of \(J^T J\) is at most \(10^{-14}\) times
the largest one has no effect on the readings. Its row and column would
leave the damped system singular for every \(\lambda\), so it is taken out
of the step (\(\delta_j = 0\)) and reported. This is checked again at every
Jacobian. If it holds for all parameters the fit ends with an error.

### Finite-difference Jacobian

The model has no analytical derivatives to the soil parameters. Column \(j\)
of the Jacobian is a one-sided difference,

\[
J_{ij} \approx \frac{r_i(\theta + h_j e_j) - r_i(\theta)}{h_j},
\qquad h_j = \eta\,\max(|\theta_j|,\ 1),
\]

with \(\eta = 10^{-3}\) (`fd_step`). For a multiplier this is a change of about 0.1 %
in the multiplier; for a POP shift it is at least 0.001 kPa. The step is taken
downwards when the upward point would cross the upper bound and the downward
point stays within the lower bound, or when the model run at the upward point
fails.

Each Jacobian costs one model run per parameter. The reported number of model
runs is the number of runs of the optimiser plus two (the run at the start
values and the final run).

A one-sided difference of this size assumes that the computed settlement is a
smooth function of the parameters. The time grid does not depend on the soil
parameters, which helps; step halving after a failed Newton step would change
the grid for one of the two runs and add noise to that derivative.

### Correlation between the fitted parameters

After the fit the code forms, with the Jacobian at the fitted point,

\[
C = (J^{T}J)^{-1},
\qquad
\rho_{jk} = \frac{C_{jk}}{\sqrt{C_{jj}\,C_{kk}}} .
\]

\(\rho\) is the correlation matrix of the parameter estimates in the usual
linearised least-squares theory, in which the covariance of the estimate is
\(\sigma^2 (J^{T}J)^{-1}\) with \(\sigma^2\) the variance of a residual. The
factor \(\sigma^2\) cancels in \(\rho\). The code reports \(\rho\) only. It
does not estimate \(\sigma^2\) and does not report standard errors or
confidence intervals of the fitted values.

How to read it:

- \(\rho\) refers to the internal variables: the logarithm of a multiplier,
  and the POP shift in kPa.
- A value near \(+1\) or \(-1\) between two parameters means that the
  readings determine a combination of the two but not each one separately.
  A typical case is POP and \(b\) of the same soil when all readings come
  from one load stage, or the permeabilities of two layers.
- The matrix is `None` ("not available") when \(J^{T}J\) is singular to
  working precision (a pivot below \(10^{-14}\) times the largest entry) or
  has a non-positive diagonal in its inverse. The readings then do not respond
  to at least one parameter or combination. Fit fewer parameters.
- It is a local, linear measure. It ignores the bounds, the non-linearity of
  the model away from the fitted point and any error of the model itself.
- A low RMS with a correlation near \(\pm 1\) is a warning: the fit
  reproduces the readings, but the individual parameter values are not
  identified, and a prediction for another load or a later time can be wrong.

### Limits of the calibration

- The fit finds a local minimum near the start values. It does not search for
  other minima.
- All readings are fitted with one set of soil parameters for the whole
  cross-section. A soil has the same parameters at every plate.
- Everything that is not a fit parameter is taken as exact: geometry, loads
  and their timing, unit weights, drain properties, \(a\). An error in one of
  those is absorbed by the fitted parameters.
- No prior information on the parameters is used other than the bounds.

## Monte Carlo

### What varies

Per soil, four random numbers are drawn in every realisation, one for each of

1. the permeability (\(k_v\) and \(k_h\)),
2. \(b\), or CR for a NEN-Bjerrum soil,
3. \(c\), or \(C_\alpha\),
4. POP.

The value in the case file is the **mean**. The spread is given per soil and
per parameter as a **coefficient of variation** \(V\) (standard deviation over
mean) in the `variation` table: `kv`, `kh`, `b`, `c`, `pop`. A parameter
without an entry, or with \(V = 0\), does not vary. \(a\) (or RR), OCR, the
unit weights, the layer geometry, the drains and the loads do not vary. A soil
defined with OCR cannot have a POP variation.

A soil has the same parameters everywhere in the cross-section within one
realisation: in every layer that uses it, at every \(x\) and every depth.

### Distributions

**Lognormal for \(k_v\), \(k_h\), \(b\), \(c\).** With \(z\) a standard normal
number and \(m\) the mean,

\[
X = m\,\exp\left(s z - \tfrac12 s^2\right),
\qquad s^2 = \ln\left(1 + V^2\right).
\]

This is the lognormal distribution with mean exactly \(m\) and coefficient of
variation exactly \(V\). Its median is \(m/\sqrt{1 + V^2}\), below the mean.
For \(V = 0.5\): \(s = 0.472\), the median is \(0.894\,m\), and 90 % of the
values lie between \(0.41\,m\) and \(1.94\,m\). With \(V = 0\) the factor is
exactly 1 and the parameter is bit-for-bit unchanged.

**Shared draw for \(k_v\) and \(k_h\).** Both use the same \(z\), each with
its own \(V\). With equal \(V\) the ratio \(k_h/k_v\) is the same in every
realisation. With different \(V\) the two are still fully dependent: a
realisation with a high \(k_v\) has a high \(k_h\).

**Normal for POP.**

\[
\mathrm{POP} = m\,(1 + V z), \qquad \text{set to 0 when negative.}
\]

The standard deviation is \(V m\). The cut at zero happens with probability
\(\Phi(-1/V)\): \(3\cdot10^{-7}\) for \(V = 0.2\) and 2.3 % for \(V = 0.5\).
When it happens often, the distribution is no longer normal and its mean is
above \(m\).

**Limit on \(b\).** After the draw, \(b\) is raised to \(1.001\,a\) if it is
lower (CR to \(1.001\,\mathrm{RR}\)), because the model requires \(a < b\).

**The `clamped` count.** The result reports in how many realisations at least
one of these two limits was applied (POP set to 0, or \(b\) raised). It counts
realisations, not parameters. Those realisations are kept in the statistics.
A count that is not small compared with the number of realisations means that
the chosen coefficients of variation do not fit the chosen distributions, and
the quantiles are then influenced by the limits.

All draws are independent of each other, except for the shared draw of
\(k_v\) and \(k_h\).

### Random numbers

The generator is part of the code (`Rng` in `montecarlo.rs`), so results do
not depend on a library version or platform.

- **Generator:** xorshift64\*. The state is one 64-bit word. One step applies
  the xorshift operations of Marsaglia (2003), with shifts 12 (right), 25
  (left) and 27 (right), and returns the state multiplied by the constant
  2685821657736338717 (hexadecimal `2545F4914F6CDD1D`) modulo \(2^{64}\). The
  multiplication is the scrambling step studied by Vigna (2016). The shifts
  and the constant are quoted here from the code; they were not compared with
  the tables of that paper in the preparation of this page.
- **Seeding:** the seed passes through one round of the mixing function that
  the code calls splitmix64 (SplitMix generators: Steele et al., 2014), so
  that any seed, also 0, gives a usable non-zero state.
- **Uniform numbers:** the top 53 bits \(k\) of an output give
  \(u = (k + \tfrac12)/2^{53}\), which lies strictly between 0 and 1.
- **Normal numbers:** the Box-Muller transform (Box and Muller, 1958),
  \(z = \sqrt{-2\ln u_1}\,\cos(2\pi u_2)\). Only the cosine value is used, so
  one normal number takes two uniform numbers.

A unit test checks 200 000 normal numbers: mean within 0.01 of 0, standard
deviation within 0.01 of 1, and the fraction below \(-1.645\) within 0.003 of
0.05. This is a sanity check, not a test of the generator's quality.

### Reproducibility

All random numbers are drawn before any calculation starts, in a fixed order:
realisation by realisation, within a realisation soil by soil in the order of
the soils that have a `variation` table, and per soil always four normal
numbers in the order permeability, \(b\), \(c\), POP. The four numbers are
drawn whether they are used or not.

Three properties follow.

- The same seed gives the same result on any machine and with any number of
  threads. The realisations are solved in parallel, each on one thread, but
  their input is fixed beforehand.
- Switching the variation of one parameter on or off does not change the
  random numbers of the other parameters.
- Realisation \(n\) is the same whether 200 or 2000 realisations are asked
  for. A longer run extends a shorter one.

Adding a `variation` table to another soil, or changing the order of the
soils, does change the numbers that the following soils receive.

The defaults are 200 realisations and seed 0.

### Quantiles

Every realisation is a full run of the cross-section with the time grid of
the case. For each vertical and each output time the settlements of the \(n\)
realisations are sorted, \(v_0 \le \dots \le v_{n-1}\), and the 5 %, 50 % and
95 % quantiles are computed by linear interpolation between neighbours:

\[
Q(q) = v_i + (v_{i+1} - v_i)\,(q\,(n-1) - i), \qquad i = \lfloor q\,(n-1) \rfloor .
\]

This is definition 7 of Hyndman and Fan (1996), the default of R and NumPy.
With 200 realisations P5 lies between the 10th and 11th smallest value.

The quantiles are taken per vertical and per time, independently. The P95
values at different times, or at different verticals, do not belong to one
realisation. A P95 line is an envelope, not a possible settlement curve.

If one realisation fails (`NoConvergence`), the whole Monte Carlo run returns
that error. Failed realisations are not skipped.

The accuracy of a quantile depends on the number of realisations. The 5 % and
95 % quantiles from 200 realisations rest on about ten values in each tail;
repeat the run with another seed to see the scatter.

### Residual settlement

With `residual = [t1, t2]` the result also holds the quantiles of the
settlement between the two times, per vertical. In every realisation the
difference

\[
\Delta s = s(t_2) - s(t_1)
\]

is computed first, and the quantiles are taken over these differences. This
is not the difference of the quantiles at \(t_2\) and \(t_1\): a realisation
with a high permeability settles more before \(t_1\) and less after it. The two
times ride along as extra output times, and every run continues to the latest
of all times.

### Limits

- **No spatial variability.** A soil is one random variable per parameter
  for the whole cross-section. There is no variation with depth or with
  \(x\) inside a soil, no scale of fluctuation and no averaging over the layer
  thickness. Where real variability within a layer averages out over the
  thickness, a point coefficient of variation from site data is too high for
  this model; the layer average is what should be entered.
- **No correlation between parameters.** \(b\), \(c\), POP and the
  permeability of a soil are drawn independently, and so are different soils.
  In real soil these are related (for example \(c\) and \(b\), or
  permeability and compressibility through the void ratio). Independent draws
  can widen or narrow the band compared with correlated ones.
- **No model uncertainty.** The spread reflects the four parameters only.
  The 1D assumption, the elastic stress distribution, the drain model, the
  constitutive model, the loads, the geometry and the water table are taken
  as exact.
- **Fixed distribution types.** Lognormal and normal as described; no other
  choice, and no truncation other than the two limits.
- **No link with the calibration.** The Monte Carlo does not use the result
  or the parameter correlation of a fit. Narrowing the band with measurements
  (Bayesian updating) is not implemented.

The P5 to P95 band is therefore the answer to a narrow question: how does the
computed settlement change when these parameters, per soil as a whole, have
these distributions.

### Choosing coefficients of variation

The model does not prescribe values. Phoon and Kulhawy (1999) compiled
coefficients of variation of soil properties from the literature and separate
three sources: inherent variability of the soil, measurement error and
transformation uncertainty. Their paper is given here as background for
choosing input. No number from it is used in the code or quoted on this page.
The values in `examples/embankment.toml` are illustrative, not site data.

## References

Box, G. E. P. and Muller, M. E. (1958). A note on the generation of random
normal deviates. *The Annals of Mathematical Statistics*, 29(2), 610-611.

Hyndman, R. J. and Fan, Y. (1996). Sample quantiles in statistical packages.
*The American Statistician*, 50(4), 361-365.

Levenberg, K. (1944). A method for the solution of certain non-linear
problems in least squares. *Quarterly of Applied Mathematics*, 2(2), 164-168.

Marquardt, D. W. (1963). An algorithm for least-squares estimation of
nonlinear parameters. *Journal of the Society for Industrial and Applied
Mathematics*, 11(2), 431-441.

Marsaglia, G. (2003). Xorshift RNGs. *Journal of Statistical Software*,
8(14), 1-6.

Phoon, K.-K. and Kulhawy, F. H. (1999). Characterization of geotechnical
variability. *Canadian Geotechnical Journal*, 36(4), 612-624.

Steele, G. L., Lea, D. and Flood, C. H. (2014). Fast splittable pseudorandom
number generators. *ACM SIGPLAN Notices*, 49(10), 453-472 (OOPSLA 2014).

Vigna, S. (2016). An experimental exploration of Marsaglia's xorshift
generators, scrambled. *ACM Transactions on Mathematical Software*, 42(4),
1-23.
