# Benchmarks against MSettle / D-Settlement

Source: M.A.T. Visschedijk and V. Trompille (eds.), *MSettle Version 8.2 -
Embankment Design and Soil Settlement Prediction*, Deltares, 2009, part
"Verification", chapters 19 to 24. MSettle is the predecessor of
D-Settlement. The manual is in the TU Delft repository:
<https://repository.tudelft.nl/record/uuid:88aa11df-55a9-4266-89f1-aefb5568dca2>

The manual gives, per benchmark, the input and a table with a reference
value (analytical or spreadsheet) next to MSettle's own result. The tests in
`crates/core/tests/msettle_benchmarks.rs` rebuild the benchmarks that this
model can express and compare with the manual's tables. They run with
`cargo test --release`; they take a fraction of a second, so they are not
behind `--ignored`.

A second source was added later: *D-Settlement Verification Report*,
version 23.2, Deltares, 14 August 2023. It has the same benchmarks with the
same numbers; its tables are numbered 1.1 to 5.2 and are named "23.2" below.
The reference values did not change between the two documents.

The first ten rows of the table come from the numbers printed in the MSettle
manual alone. For the rows marked 23.2, input that the report does not print
was read from the benchmark input files that are installed with D-Settlement
23.2.1 (`bm*.sli`, plain text). Those files are not in this repository; the
values taken from them are written out in the tests. No D-Settlement output
of the benchmarks was available, only the tables of the report.

## Results

| Benchmark | Manual | What is compared | Reference | This model | Difference |
|---|---|---|---|---|---|
| 1-2 | 20.2, Table 20-2 | Stress at 1 m under a 2 m strip of 1 kPa (Flamant), x = 0 and 1 m | 0.818, 0.480 kPa | 0.8183, 0.4797 | none at the table's precision |
| 1-7 | 20.7, Table 20-7 | Stress at 25 m under a triangular load, 7 points | 5.56 to 32.78 kPa | equal | none at 0.01 kPa |
| 1-8 | 20.8, Table 20-8 | Same, asymmetrical triangle | 6.73 to 32.90 kPa | equal | none at 0.01 kPa |
| 1-9 | 20.9, Table 20-9 | Same, "embankment" load | 13.70 to 54.28 kPa | equal | none at 0.01 kPa |
| 3-2 | 22.2, Table 22-3 | abc-isotache, drained oedometer with unloading and reloading, settlement at 3 and 8 days, four kinds of preconsolidation | 0.72 to 7.08 mm | 0.718 to 7.076 mm | at most 0.005 mm |
| 3-3 | 22.3, Table 22-4 | NEN-Bjerrum, same test, linear strain | 0.18 to 9.29 mm | 0.178 to 9.295 mm | at most 0.005 mm |
| 3-4 (D) | 22.4, Table 22-7 | Accurate submerging: load on the surface in every phase, three lifts, one removed | 18, 30, 18 kPa (gamma_w = 10) | 18.076, 30.133, 18.076 (gamma_w = 9.81) | none; partial phases match the manual's formulas to 1e-6 kPa |
| 3-9 C | 22.9, Table 22-18 | Darcy consolidation, head in mid-layer at 0.944, 2.82, 4.65 days, constant kv | 19.54, 16.22, 13.92 m | 19.70, 16.30, 13.92 m | 0.8%, 0.5%, 0.0% |
| 3-9 E | 22.9, Table 22-18 | Same, strain dependent permeability | 19.63, 16.79, 14.67 m | 19.78, 16.80, 14.58 m | 0.8%, 0.1%, 0.6% |
| 4-1 | 23.1, Table 23-1 | Final settlement of the 3-9 case | 0.0191 m (MSettle's own result; the table has no independent reference) | 0.01906 m | none at the table's precision |
| 3-4 F | 23.2, Table 3.6 | Settlement with accurate submerging, abc-isotache, drained clay of 1 m, at 100, 2000 and 10000 days | 0.412, 0.641, 0.654 m (D-Settlement: 0.413, 0.642, 0.654) | 0.412, 0.642, 0.657 m | at most 0.003 m |
| 3-8 b | 23.2, Table 3.22 | Terzaghi consolidation, 20 mm sample drained at both sides, degree of consolidation at 0.95, 9.66 and 80 days | 16.16, 51.47, 98.86 % | 16.16, 51.46, 98.86 % | at most 0.01 % |
| 3-14 a | 23.2, Table 3.48 | Same, drained at one side, at 0.1, 0.95, 9.66 and 80 days | 2.62, 8.08, 25.77, 72.08 % | 2.62, 8.08, 25.77, 72.08 % | none at the table's precision |
| 3-9 A | 23.2, Table 3.23 | Terzaghi consolidation with cv = 0.0002 m2/s, head in mid-layer at 0.944, 2.82, 4.65 days | 18.40, 13.83, 11.75 m | 18.40, 13.83, 11.76 m | at most 0.006 m |
| 4-1 | 23.2, Table 4.1 | Settlement of that case with Terzaghi consolidation at 0.94, 4.65, 31.21 and 100 days | 0.0087, 0.0169, 0.0191, 0.0191 m | 0.0088, 0.0170, 0.0191, 0.0191 m | +1.5 %, +0.6 %, none, none: see the notes |
| 3-10 | 23.2, Table 3.27 | Leakage length of strip and column drains, cases E to H | 1.141, 1.038, 1.481, 1.351 m | 1.141, 1.038, 1.481, 1.351 m | at most 0.0003 m |
| 3-10 E, H | 23.2, Tables 3.29, 3.30 | Stationary head along a drain with dewatering (lowered water level and underpressure), four depths | -5.30, -6.96, -7.01, -6.52 m and -3.76, -4.47, -4.49, -4.17 m | -5.300, -6.962, -7.012, -6.523 m and -3.757, -4.470, -4.490, -4.166 m | at most 0.004 m |

## Notes on the differences

- **3-2 and 3-3, reference time.** Section 22.1 sets the creep rate
  reference time to 4 days and 22.2 and 22.3 use "the same input values".
  With `tau0 = 4` all eight cases match; with the default of 1 day only the
  equivalent-age cases do (they do not depend on `tau0`). The tests set
  `Model.tau0 = 4.0`.
- **3-3, parameter sets.** The manual lists ratios (RR, CR) for cases b and
  d and indices (Cr, Cc, e0) for cases a and c. The table matches with
  exactly that assignment; indices are converted with RR = Cr/(1 + e0).
- **3-2 and 3-3, time step.** These need a largest step of 0.001 day to get
  within the rounding of the table. With 0.02 day the result is up to
  0.01 mm low: backward Euler under-predicts creep slightly right after a
  load step.
- **3-9, early times.** The manual's analytical solution includes the
  compressibility of pore water (n/Kw, about 2% of the storage), which this
  model does not have. The elastic stiffness `a ln(sigma')` is also slightly
  non-linear over the load step. MSettle's own results differ from the same
  reference by up to 1% (case C) and 3.5% (case E).
- **3-4, unit weight of water.** The manual computes with 10 kN/m3, this
  model with 9.81. The test evaluates the manual's formulas with 9.81.

- **3-4 F, set-up.** From `bm3-4f.sli`: clay with unit weight 14 kN/m3
  above and 11 below the water table, a = 0.1, b = 0.3, c = 0.12, OCR 1.2,
  drained. The initial load of the benchmark is present before the
  calculation starts and goes under water like the other lifts; in the
  test it is a stiff soil layer of 0.2 m on top of the clay. The reference
  computes with a unit weight of water of 10 kN/m3 and D-Settlement stops
  its submerging iteration at 0.01 m, which is the tolerance of the test.
- **3-8 and 3-14, consolidation coefficient.** D-Settlement divides the
  consolidation coefficient by the creep rate reference time (the report
  says so in section 4.12). These benchmarks have a reference time of
  4 days, so the tables follow from cv/4. The test uses that value.
- **3-8 b, first row.** The spreadsheet column has 5.37 % at 0.1 day. The
  formula of the report gives 5.24 % and D-Settlement 5.25 %; this model
  gives 5.24 %. The row is checked against the formula.
- **3-8 and 3-14, what is compared.** The degree of consolidation is that
  of one load step from t = 0, as in the tables. The settlements of these
  benchmarks (Tables 3.21 and 3.47) are not compared: D-Settlement
  multiplies the drained settlement by the degree of consolidation, this
  model computes the strain at every depth from its own pore pressure.
- **3-9 A, unit weight of water.** The benchmark computes with 10 kN/m3
  (`bm3-9a.sli`); the test converts the excess pore pressure to head with
  that value. With it, the analytical column is Terzaghi's series for
  cv = 17.28 m2/day to the last digit except the third time (11.753 m,
  printed as 11.75; this model 11.756). D-Settlement's own Darcy result is
  up to 2.6 % off the column.
- **4-1, which column.** The two result columns of Table 4.1 are labelled
  the wrong way round: `bm4-1a.sli` is the run with Terzaghi consolidation
  and its column is the one that equals the degree of consolidation times
  the final settlement.
- **4-1, settlement during consolidation.** This model gives 0.00883 and
  0.01701 m at 0.94 and 4.65 days, against 0.0087 and 0.0169 m in the
  table. The cause is the method, not the discretisation: `a ln(s')` is
  curved over a load step of 10 %, so the strain summed over depth is
  larger than the final strain times the average degree of consolidation.
  The test checks these two rows against that closed form (difference
  below 0.00002 m) and only the final settlement against the table.
- **3-10, leakage length.** D-Settlement writes the drain as a leakage
  length, `lambda^2 = (kv/kh) De^2 mu / 8`, with
  `mu = n^2/(n^2-1) ln n - 3/4 + 1/(4 n^2)`, `n = De/dw`,
  `De = 1.05 D` or `1.13 D` and `dw = 2 (w + t)/pi` for a strip. That is
  the sink of this model, `8 kh/(gamma_w mu De^2)`. When the benchmark was
  added this model had Hansbo's short form `mu = ln n - 3/4`, which gave a
  leakage length 0.3 to 0.7 % shorter for these cases (n = 10.5 to 15).
  `Pvd::mu` was then changed to the full expression of Hansbo (1981), with
  smear; without smear it is the expression above and the table is
  reproduced to its last digit.
- **3-10 E and H, set-up.** Soil from `bm3-10e.sli`: kv = 0.005 m/day,
  kh/kv = 1.3, a = 0.01, no creep. The 1 m of water above the surface is a
  soil layer that is very permeable vertically and has no flow to the
  drains, with the water table at its top. The drains have a water level
  and an underpressure between day 300 and day 600 (`Pvd.water_depth`,
  `vacuum`, `t_vacuum_start`, `t_vacuum_end`).

## What this benchmark changed in the code

Benchmark 3-4 uses unit weights that make submergence take away 80 kPa per
metre of settlement. With the relief frozen in the Jacobian (the WP2
design) Newton did not converge on it and the run stopped with
`NoConvergence`. The relief is now solved together with the excess pore
pressure (`newton_with_relief` in `column.rs`): the tridiagonal matrix plus
a low-rank term, one extra tridiagonal solve per partly submerged item.
Results of cases that converged before are unchanged.

## Benchmarks that were not reproduced

| Benchmark | Reason |
|---|---|
| 1-1, 1-6, 1-10 (Buisman, rectangular and circular loads) | Other load types and spreading rules than this model has |
| 1-3, 1-4, 2-3, 2-5, 3-1, 3-7 (NEN-Koppejan) | Model not implemented |
| 1-5, 2-4 (degree of consolidation) | NEN-Koppejan soils in the input files; not yet rebuilt with an equivalent elastic soil |
| 2-1, 2-2 (strip load, final stresses) | Position of the load and initial stresses not printed |
| 3-4 A, B, C, E | Approximate submerging (from final settlement), not implemented |
| 3-4 D | NEN-Bjerrum with accurate submerging: possible, not yet done |
| 3-5, 3-6, 3-13 | Multi-layer stress tables with water loads and MSettle-specific load columns |
| 3-8 and 3-14, settlements | D-Settlement applies a degree of consolidation to the drained settlement where this model solves the pore pressure per cell (see `docs/theory/consolidation.md`); only the degree of consolidation is compared |
| 3-14 b | Sample undrained at both sides; the surface of this model is always drained |
| 3-11, 3-12, 4-9, 4-10 | Terzaghi with drains, sand walls, dewatering or water loads, and a = b, which this model rejects |
| 3-9 A with Darcy, 3-9 B | Darcy with storage from a consolidation coefficient (planned as a helper, WP11); NEN-Koppejan |
| 3-10 A to C, F, I and the second vertical | Sand walls; underpressure and water level as a table in time; a drain effect outside the drain zone |
| 3-15, 4-3 to 4-6 | FOSM, maintain profile, fit factors, imaginary surface, initial load: features of MSettle |
| 4-2 | Darcy from a consolidation coefficient against Terzaghi; not yet rebuilt |
| 4-8 | The drain is a sand wall |
| 4-7 | The printed parameters do not reproduce the printed settlements (the conversion set-up is not fully described) |
| 4-11 | Approximate submerging |
| 4-12 | Darcy from a consolidation coefficient and preconsolidation by equivalent age (planned, WP11) |
| 5-1 | Horizontal displacements, not modelled |

## Still open

A comparison of full settlement curves with D-Settlement for an embankment
case. The output files of the D-Settlement tutorials (settlement and head
per time step) are available to the owner; the comparison is step 3 of
WP11 in `PLAN.md`. The drain formulation is closer than was assumed here
before: see the note on benchmark 3-10. What differs is the head in the
drain when its pressure changes in steps.
