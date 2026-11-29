# MSettle manual benchmarks

This page compares the model with benchmarks from the user manual of
MSettle 8.2, the predecessor of D-Settlement.

## Source

Visschedijk and Trompille (2009), *MSettle Version 8.2 - Embankment Design
and Soil Settlement Prediction*, Deltares, part "Verification", chapters 19
to 24. The manual is in the TU Delft repository:
<https://repository.tudelft.nl/record/uuid:88aa11df-55a9-4266-89f1-aefb5568dca2>

For each benchmark the manual gives the input and a table with a reference
value (an analytical or spreadsheet result) next to the result of MSettle.
The tests in `crates/core/tests/msettle_benchmarks.rs` rebuild the
benchmarks that this model can express and compare them with the reference
column of those tables. They run with `cargo test --release`.

No input or output files of MSettle or D-Settlement were available.
Everything on this page comes from the numbers printed in the manual. The
reference values quoted here were compared with Tables 20-2, 20-7, 20-8,
20-9, 22-3, 22-4, 22-7, 22-18 and 23-1 of the PDF when this page was
written.

The model results on this page are computed through the Python package by
`docs/scripts/validation_msettle.py`:

```
python3 docs/scripts/validation_msettle.py
```

They agree with the values listed in `benchmarks/README.md`, which come from
the Rust tests.

## Results

| Benchmark | Manual | What is compared | Reference | This model | Difference |
|---|---|---|---|---|---|
| 1-2 | 20.2, Table 20-2 | Stress at 1 m under a 2 m strip of 1 kPa, x = 0 and 1 m | 0.818, 0.480 kPa | 0.8183, 0.4797 kPa | none at the precision of the table |
| 1-7 | 20.7, Table 20-7 | Stress at 25 m under a triangular load, 7 points | 5.56 to 32.78 kPa | 5.560 to 32.780 kPa | at most 0.005 kPa |
| 1-8 | 20.8, Table 20-8 | Same, asymmetrical triangle | 6.73 to 32.90 kPa | 6.728 to 32.900 kPa | at most 0.003 kPa |
| 1-9 | 20.9, Table 20-9 | Same, "embankment" load | 13.70 to 54.28 kPa | 13.704 to 54.279 kPa | at most 0.005 kPa |
| 3-2 | 22.2, Table 22-3 | abc-isotache, drained oedometer with unloading and reloading, settlement at 3 and 8 days, four kinds of preconsolidation | 0.72 to 7.08 mm | 0.718 to 7.076 mm | at most 0.004 mm |
| 3-3 | 22.3, Table 22-4 | NEN-Bjerrum, same test, linear strain | 0.18 to 9.29 mm | 0.178 to 9.295 mm | at most 0.005 mm |
| 3-4 (D, F) | 22.4, Table 22-7 | Accurate submerging: load on the surface in every phase, three lifts, one removed | 18, 30, 18 kPa (\(\gamma_w\) = 10) | 18.076, 30.133, 18.076 kPa (\(\gamma_w\) = 9.81) | none after the correction for \(\gamma_w\); partial phases follow the manual's formulas within 1e-9 kPa |
| 3-9 C | 22.9, Table 22-18 | Darcy consolidation, head in mid-layer at 0.944, 2.82, 4.65 days, constant `kv` | 19.54, 16.22, 13.92 m | 19.70, 16.30, 13.92 m | +0.8 %, +0.5 %, 0.0 % |
| 3-9 E | 22.9, Table 22-18 | Same, strain dependent permeability | 19.63, 16.79, 14.67 m | 19.78, 16.80, 14.58 m | +0.7 %, +0.1 %, -0.6 % |
| 4-1 | 23.1, Table 23-1 | Final settlement of the 3-9 case | 0.0191 m | 0.01906 m | none at the precision of the table |

All differences are within the rounding of the tables, except for benchmark
3-9, where the reference contains a term that this model does not have (see
the notes).

The value of benchmark 4-1 is a result of MSettle itself. Table 23-1
compares two consolidation models of MSettle and has no independent
reference.

## How the benchmarks are built in Python

The Rust tests set two things directly that a case file cannot set. The
script reaches the same state in another way. This is also how a user would
have to set up such a case.

**Uniform initial effective stress.** The oedometer and consolidation
benchmarks assume one effective stress over the whole layer. The script
gives the soil `gamma_sat = 9.81` kN/m3 below the water table, so that it
has no submerged weight, and puts a thin cap on top that weighs the wanted
stress. The cap is stiff (`a = 1e-9`) and permeable (`kv = 1000` m/day).

**Reference time of 4 days.** Benchmarks 3-2 and 3-3 use a creep reference
time \(\tau_0\) of 4 days. The case file has no entry for \(\tau_0\); the
model uses 1 day. In the creep law of the model, \(\tau_0\) and the initial
preconsolidation stress \(\sigma'_{p0}\) appear only as the product
\(\tau_0\,\sigma_{p0}'^{\,(b-a)/c}\). A calculation with \(\tau_0\) = 4 days
and \(\sigma'_{p0}\) is therefore the same as one with \(\tau_0\) = 1 day and

\[
\sigma'_{p0}\cdot 4^{\,c/(b-a)}
\]

The script enters this value as POP. The Rust tests set `Model.tau0 = 4.0`.

## Stress under strip loads (1-2, 1-7, 1-8, 1-9)

The manual calls these loads "according to Boussinesq". They are plane-strain
loads, for which the model integrates the line-load solution in closed form
(see [Closed-form solutions](analytical.md#stress-under-strip-loads)).

- 1-2: a strip of 2 m and 1 kPa, stress at 1 m depth.
- 1-7: triangular load, 0 at x = 0 rising to 80 kPa at x = 40 m.
- 1-8: asymmetrical triangle, 0 at x = 0, 80 kPa at x = 30 m, 0 at x = 40 m.
- 1-9: "embankment" load, 0 at x = 0, 80 kPa from x = 10 to 40 m.

For 1-7 to 1-9 the stress increase at 25 m depth is compared at x = -10 to
50 m. The script reads the stress increase from the model as the effective
stress of a drained, elastic cell at the end of a run minus its initial
value.

![Stress increase at 25 m depth under three strip loads, model and manual](../assets/figures/msettle_stress.png)

| Benchmark | x [m] | manual [kPa] | this model [kPa] | difference [kPa] |
|---|---|---|---|---|
| 1-2 (z = 1 m) | 0 | 0.818 | 0.8183 | +0.0003 |
| 1-2 (z = 1 m) | 1 | 0.480 | 0.4797 | -0.0003 |
| 1-7 | -10 | 5.56 | 5.560 | 0.000 |
| 1-7 | 0 | 11.44 | 11.445 | +0.005 |
| 1-7 | 10 | 20.52 | 20.523 | +0.003 |
| 1-7 | 20 | 29.60 | 29.604 | +0.004 |
| 1-7 | 30 | 32.78 | 32.780 | 0.000 |
| 1-7 | 40 | 25.78 | 25.775 | -0.005 |
| 1-7 | 50 | 14.35 | 14.349 | -0.001 |
| 1-8 | -10 | 6.73 | 6.728 | -0.002 |
| 1-8 | 0 | 13.87 | 13.867 | -0.003 |
| 1-8 | 10 | 24.34 | 24.337 | -0.003 |
| 1-8 | 20 | 32.90 | 32.900 | 0.000 |
| 1-8 | 30 | 32.00 | 31.998 | -0.002 |
| 1-8 | 40 | 21.45 | 21.448 | -0.002 |
| 1-8 | 50 | 10.86 | 10.859 | -0.001 |
| 1-9 | -10 | 13.70 | 13.704 | +0.004 |
| 1-9 | 0 | 27.53 | 27.531 | +0.001 |
| 1-9 | 10 | 44.52 | 44.522 | +0.002 |
| 1-9 | 20 | 54.28 | 54.279 | -0.001 |
| 1-9 | 30 | 51.03 | 51.032 | +0.002 |
| 1-9 | 40 | 36.18 | 36.176 | -0.004 |
| 1-9 | 50 | 19.39 | 19.395 | +0.005 |

The tests allow 0.0005 kPa for 1-2 and 0.006 kPa for 1-7 to 1-9, which is
the rounding of the tables.

## Drained oedometer test (3-2, 3-3)

A sample of 20 mm with an initial effective stress of 0.28 kPa is loaded in
eight steps of one day: +5, -5, +5, +5, -5, +5, +10 and +20 kPa. The sample
is drained. The settlement after 3 and 8 days is compared with the
spreadsheet column of the manual.

- 3-2: abc-isotache with `a` = 0.01, `b` = 0.1, `c` = 0.04, natural strain.
- 3-3: NEN-Bjerrum, linear strain, \(C_\alpha\) = 0.01. Cases b and d use the
  ratios RR = 0.022 and CR = 0.22. Cases a and c use the indices
  \(C_r\) = 0.008 and \(C_c\) = 0.12 with \(e_0\) = 0.15, converted with
  RR = \(C_r/(1+e_0)\).

Each benchmark has four ways to give the preconsolidation: a
preconsolidation stress of 8 kPa, a POP of 5 kPa, an OCR of 1.2, and an
equivalent age of 10 days, for which
\(\sigma'_p = \sigma'_0\,(t_{age}/\tau_0)^{c/(b-a)}\).

Time grid: first step 1e-6 day, growth factor 1.05, largest step 0.001 day.

![Settlement of the oedometer sample in time, model and manual](../assets/figures/msettle_oedometer.png)

Settlement [mm]:

| Case | t [day] | manual, spreadsheet | manual, MSettle | this model | this model - spreadsheet |
|---|---|---|---|---|---|
| 3-2 Pc | 3 | 0.72 | 0.72 | 0.718 | -0.002 |
| 3-2 Pc | 8 | 2.86 | 2.86 | 2.861 | +0.001 |
| 3-2 POP | 3 | 0.89 | 0.89 | 0.891 | +0.001 |
| 3-2 POP | 8 | 3.46 | 3.46 | 3.460 | 0.000 |
| 3-2 OCR | 3 | 4.42 | 4.43 | 4.419 | -0.001 |
| 3-2 OCR | 8 | 7.08 | 7.08 | 7.076 | -0.004 |
| 3-2 equivalent age | 3 | 4.10 | 4.12 | 4.102 | +0.002 |
| 3-2 equivalent age | 8 | 6.81 | 6.82 | 6.811 | +0.001 |
| 3-3a Pc | 3 | 0.18 | 0.18 | 0.178 | -0.002 |
| 3-3a Pc | 8 | 1.55 | 1.55 | 1.547 | -0.003 |
| 3-3b POP | 3 | 0.60 | 0.60 | 0.596 | -0.004 |
| 3-3b POP | 8 | 4.32 | 4.32 | 4.323 | +0.003 |
| 3-3c OCR | 3 | 2.45 | 2.46 | 2.447 | -0.003 |
| 3-3c OCR | 8 | 4.23 | 4.24 | 4.229 | -0.001 |
| 3-3d equivalent age | 3 | 5.47 | 5.48 | 5.472 | +0.002 |
| 3-3d equivalent age | 8 | 9.29 | 9.31 | 9.295 | +0.005 |

The largest difference is 0.005 mm, which is the rounding of the table.
MSettle itself differs by up to 0.02 mm from the same spreadsheet values.
The tests allow 0.006 mm. The "MSettle" column is that of the Terzaghi cases
A to D of the manual's tables.

## Submerged load stack (3-4)

Three lifts of fill with deliberately odd unit weights stand on a water
table 0.1 m below the surface:

| Lift | height [m] | \(\gamma_{unsat}\) [kN/m3] | \(\gamma_{sat}\) [kN/m3] | placed [day] | removed [day] |
|---|---|---|---|---|---|
| 1 | 0.2 | 100 | 30 | 0 | - |
| 2 | 0.2 | 100 | 80 | 0 | - |
| 3 | 0.3 | 70 | 50 | 100 | 2000 |

The manual gives formulas for the load on the original surface in every
phase of submergence, as a function of the settlement, and lists 18, 30 and
18 kPa at 100, 2000 and 10 000 days for the fully submerged state with
\(\gamma_w\) = 10 kN/m3 (Table 22-7, case D).

The manual does not print the soil of this benchmark, so its settlements
cannot be reproduced. The loads can, on any soil that settles enough. The
test uses 10 m of clay (`a` = 0.02, `b` = 0.3, `c` = 0.02, `kv` = 1e-3
m/day, 15 kN/m3, natural strain, base drained) and compares the load on the
surface, taken as the change of total stress in the top cell, with the
manual's formulas evaluated at the model's own settlement and with
\(\gamma_w\) = 9.81 kN/m3. Tolerance 1e-6 kPa.

![Load on the original surface in time, model and the formulas of the manual](../assets/figures/msettle_submerged_load.png)

Each row is a run that ends at that time:

| t [day] | lifts | settlement [m] | phase | formulas, \(\gamma_w\) = 9.81 [kPa] | this model [kPa] | difference [kPa] | formulas, \(\gamma_w\) = 10 [kPa] | Table 22-7, case D [kPa] |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 2 | 0.0696 | all dry | 40.0000 | 40.0000 | 0 | 40.000 | |
| 3 | 2 | 0.2041 | lift 1 partly submerged | 31.6950 | 31.6950 | -1.9e-11 | 31.675 | |
| 20 | 2 | 0.4235 | lift 2 partly submerged | 20.3554 | 20.3554 | -2.1e-11 | 20.294 | |
| 100 | 2 | 0.8041 | all submerged | 18.0760 | 18.0760 | -3.6e-15 | 18.000 | 18 |
| 150 | 3 | 1.1350 | all submerged | 30.1330 | 30.1330 | -3.6e-15 | 30.000 | |
| 2000 | 3 | 3.2992 | all submerged | 30.1330 | 30.1330 | -3.6e-15 | 30.000 | 30 |
| 10 000 | 2 | 3.3311 | all submerged | 18.0760 | 18.0760 | -3.6e-15 | 18.000 | 18 |

A load placed at 100 days first acts in the step that starts at 100 days, so
the run that ends at 100 days still has two lifts. Over all 225 steps of a
run to 10 000 days the largest difference from the formulas is 1.7e-10 kPa.

The settlements in this table belong to the soil chosen for the test. They
are not a comparison with the manual.

## Darcy consolidation (3-9, 4-1)

A layer of 20 m, drained at both sides, with an effective stress of 1000 kPa
and an initial hydraulic head of 10 m is loaded with 100 kPa. The soil is
the Isotache model without creep (`a` = 0.01) with `kv` = 0.001 m/day. The
hydraulic head in the middle of the layer at three times is compared with
the analytical column of Table 22-18.

- Case C: constant permeability.
- Case E: strain dependent permeability,
  \(k = k_0\,10^{-\varepsilon/c_k}\) with \(c_k\) = 0.01.

Linear strain, cell size 0.1 m, time grid: first step 1e-4 day, growth
factor 1.05, largest step 0.5 day. The head is \(10 + u/\gamma_w\) with
\(u\) the excess pore pressure at mid-layer.

![Hydraulic head at mid-layer in time, model, manual and MSettle](../assets/figures/msettle_darcy_head.png)

| Case | t [day] | manual, analytical [m] | manual, MSettle [m] | this model [m] | this model - analytical | MSettle - analytical |
|---|---|---|---|---|---|---|
| 3-9 C | 0.944 | 19.54 | 19.35 | 19.699 | +0.81 % | -1.0 % |
| 3-9 C | 2.82 | 16.22 | 16.12 | 16.295 | +0.46 % | -0.6 % |
| 3-9 C | 4.65 | 13.92 | 13.94 | 13.916 | -0.03 % | +0.1 % |
| 3-9 E | 0.944 | 19.63 | 19.38 | 19.777 | +0.75 % | -1.3 % |
| 3-9 E | 2.82 | 16.79 | 16.31 | 16.803 | +0.08 % | -2.9 % |
| 3-9 E | 4.65 | 14.67 | 14.18 | 14.584 | -0.59 % | -3.3 % |

The tests allow 1 % on the head. The final settlement of case C at 100 days
is 0.01906 m; Table 23-1 (benchmark 4-1) lists 0.0191 m, and the test allows
0.00005 m.

## Notes on the differences

- **3-2 and 3-3, reference time.** Section 22.1 of the manual sets the creep
  rate reference time to 4 days, and 22.2 and 22.3 use "the same input
  values". With \(\tau_0\) = 4 days all sixteen values match. With the
  default of 1 day only the equivalent-age cases do, because they do not
  depend on \(\tau_0\).
- **3-3, parameter sets.** The manual lists ratios (RR, CR) for cases b and
  d and indices (\(C_r\), \(C_c\), \(e_0\)) for cases a and c. The table
  matches with exactly that assignment.
- **3-2 and 3-3, time step.** These cases need a largest step of 0.001 day
  to come within the rounding of the table. With 0.02 day the result is up
  to 0.01 mm low: backward Euler under-predicts creep slightly just after a
  load step.
- **3-9, early times.** The analytical solution of the manual uses
  \(c_v = k_v / (\gamma_w (m_v + n/K_w))\) with porosity \(n\) = 0.4 and a
  bulk modulus of water \(K_w\) = 2000 MPa. The term \(n/K_w\) is 2 % of
  \(m_v = a/\sigma'\) here. This model has no compressibility of the pore
  water. The elastic
  stiffness of the model, \(\sigma'/a\), also changes by 10 % over the load
  step from 1000 to 1100 kPa. MSettle's own results differ from the same
  reference by up to 1.0 % (case C) and 3.3 % (case E).
- **3-4, unit weight of water.** The manual computes with 10 kN/m3, this
  model with 9.81 kN/m3 (a constant of the code). The comparison evaluates
  the manual's formulas with 9.81. In the fully submerged state the
  difference is 0.19 kPa per metre of submerged fill: 0.076 kPa for two
  lifts and 0.133 kPa for three.

## What benchmark 3-4 changed in the code

Benchmark 3-4 uses unit weights that make submergence take away 80 kPa per
metre of settlement. In an earlier version the submergence relief was held
fixed in the Jacobian of the Newton iteration. Newton did not converge on
this benchmark and the run stopped with `NoConvergence`. The relief is now
solved together with the excess pore pressure (`newton_with_relief` in
`column.rs`); see [Numerical method](../theory/numerics.md). Results of
cases that converged before did not change.

## Benchmarks that cannot be expressed

The manual has more benchmarks than the ten above. The others were not
reproduced, for these reasons:

| Benchmark | Reason |
|---|---|
| 1-1, 1-6, 1-10 (Buisman, rectangular and circular loads) | Other load types and spreading rules than this model has |
| 1-3, 1-4, 2-3, 2-5, 3-1, 3-7 (NEN-Koppejan) | Model not implemented |
| 1-5, 2-4 (degree of consolidation) | The manual does not print the layer and its consolidation coefficient |
| 2-1, 2-2 (strip load, final stresses) | Position of the load and initial stresses not printed |
| 3-4, settlements | The soil of the benchmark is not printed; only its loads could be checked |
| 3-4 A, B, C, E | Approximate submerging (from the final settlement), not implemented |
| 3-5, 3-6, 3-13 | Multi-layer stress tables with water loads and load columns specific to MSettle |
| 3-8, 3-11, 3-12, 3-14, 4-9, 4-10 | Terzaghi consolidation model. Not rebuilt: the benchmarks date from before this model had Terzaghi consolidation, and MSettle applies a degree of consolidation to the drained settlement where this model solves the pore pressure per cell; see [Consolidation and vertical drains](../theory/consolidation.md) |
| 3-9 A, B | Storage given as a consolidation coefficient, not as a permeability |
| 3-10 | Drain as a leakage term with a water level in the drain and dewatering stages; this model has the Hansbo sink with an optional vacuum |
| 3-15, 4-3 to 4-6 | FOSM, maintain profile, fit factors, imaginary surface, initial load: features of MSettle |
| 4-2, 4-8 | Darcy against Terzaghi; drain input not printed |
| 4-7 | The printed parameters do not reproduce the printed settlements; the conversion set-up is not fully described |
| 4-11, 4-12 | Approximate submerging; initial stress of the sample not printed |
| 5-1 | Horizontal displacements, not modelled |

This list is taken from `benchmarks/README.md`. The reasons were not checked
again against the manual for this page.

## Still open

The benchmarks above cover load spreading, the two constitutive
formulations in a drained sample, the submergence rule and consolidation
without drains. They do not cover:

- a full settlement curve of an embankment with consolidation and creep
  together;
- vertical drains. D-Settlement solves the drain as a leakage term; this
  model uses Hansbo's equal-strain sink. This is the part most likely to
  differ.

A comparison of full settlement curves with D-Settlement (Isotache, Darcy,
natural strain, with and without drains) needs input and output files from
someone who can run D-Settlement.

## References

- Visschedijk, M.A.T. and Trompille, V. (eds.) (2009). *MSettle Version 8.2
  - Embankment Design and Soil Settlement Prediction*. Deltares, Delft.
  <https://repository.tudelft.nl/record/uuid:88aa11df-55a9-4266-89f1-aefb5568dca2>
