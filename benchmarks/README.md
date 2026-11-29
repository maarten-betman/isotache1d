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

No input or output files of D-Settlement itself were available. Everything
here comes from the numbers printed in the manual.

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
| 1-5, 2-4 (degree of consolidation) | The manual does not print the layer and its consolidation coefficient |
| 2-1, 2-2 (strip load, final stresses) | Position of the load and initial stresses not printed |
| 3-4, settlements | The soil of the benchmark is not printed; only its loads could be checked |
| 3-4 A, B, C, E | Approximate submerging (from final settlement), not implemented |
| 3-5, 3-6, 3-13 | Multi-layer stress tables with water loads and MSettle-specific load columns |
| 3-8, 3-11, 3-12, 3-14, 4-9, 4-10 | Terzaghi consolidation model. Not rebuilt: the benchmarks date from before this model had Terzaghi consolidation, and MSettle applies a degree of consolidation to the drained settlement where this model solves the pore pressure per cell (see `docs/theory/consolidation.md`) |
| 3-9 A, B | Storage given as a consolidation coefficient, not a permeability |
| 3-10 | Drain as a leakage term with a water level in the drain and dewatering stages; this model has the Hansbo sink with an optional vacuum |
| 3-15, 4-3 to 4-6 | FOSM, maintain profile, fit factors, imaginary surface, initial load: features of MSettle |
| 4-2, 4-8 | Darcy against Terzaghi; drain input not printed |
| 4-7 | The printed parameters do not reproduce the printed settlements (the conversion set-up is not fully described) |
| 4-11, 4-12 | Approximate submerging; initial stress of the sample not printed |
| 5-1 | Horizontal displacements, not modelled |

## Still open

A comparison of full settlement curves with D-Settlement for a real
embankment case (Isotache, Darcy, natural strain, with and without drains)
needs input and output files from someone who can run D-Settlement. The
drain formulation is the part most likely to differ: D-Settlement solves
the drain as a leakage term, this model uses Hansbo's equal-strain sink.
