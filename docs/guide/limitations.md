# Limitations

This page lists what the model does not do and where its results should not
be trusted. Read it before using a result for a decision.

## Status

isotache1d is version 0.1.0. The Python package is marked "Development
Status :: 3 - Alpha". The model has been checked against closed-form
solutions and against tables in the MSettle manual. It has not been
compared with full settlement curves from another program. Comparisons
with measured embankments are few. See
[Validation status](#validation-status) below.

The soil parameters in the examples, the tests and this documentation are
illustrative. They are not site data. No result on this site is a
prediction for a real embankment.

## Quasi-2D: what the cross-section leaves out

A cross-section is a row of 1D verticals. The verticals share only the
spread of the strip loads with depth. Everything else is one-dimensional.

- **No lateral deformation.** Soil moves only vertically. Under a real
  embankment on soft soil the soil is also squeezed sideways. This adds
  settlement under the embankment and heave beside it, mostly during and
  shortly after loading and more so when the factor of safety is low. The
  model has none of it. Close to failure it underestimates settlement.
- **No stability.** The model does not check bearing capacity or slope
  stability. It computes a settlement for any load, also for one that the
  soil cannot carry. Check the stability of every load stage with other
  tools. The undrained shear strength that the model can write (see
  [Undrained shear strength](#undrained-shear-strength)) is input for
  such a check, not the check itself.
- **No horizontal displacements.** Lateral movement of the toe, loads on
  piles and movement of nearby structures cannot be derived.
- **No horizontal flow between verticals.** Excess pore pressure dissipates
  vertically and to the drains of its own vertical. Flow from under the
  embankment towards the sides is absent. Near the toe, and for an
  embankment that is narrow compared with the layer thickness,
  consolidation without drains is slower in the model than in reality.
  At the edge of a drain zone a vertical is either fully drained or not
  drained.
- **Plane strain only.** Loads are strips of unlimited length. There are no
  rectangular or circular loads and no end effects.
- **Elastic load spreading.** The stress increase with depth follows
  Flamant's solution for a homogeneous elastic half-space, on the original
  geometry. Layering, a stiff base at shallow depth, yielding and arching
  in the fill do not change it. The stress increase does not change with
  time, except through submergence.
- **Settlement beside the embankment** comes from this stress spread and
  from creep of the unloaded column. Heave beside the embankment is not
  modelled. Treat the computed trough beyond the toes as indicative only.

## Constitutive models

- **Two models only.** abc-isotache, and NEN-Bjerrum as the same model
  with log10 parameters in linear strain. There is no NEN-Koppejan, no
  Soft Soil Creep with a 3D stress state, and no model with destructuring
  or strain-rate dependent parameters.
- **Constant a, b and c.** Each soil has one set of parameters for all
  stresses and strains. Soils whose compression index changes strongly
  with stress, such as sensitive clays past yield, are not described.
- **Creep runs from t = 0.** The creep rate at the start follows from OCR
  or POP alone. An unloaded column settles from the first day; in the
  example case this gives about 0.1 m in 10 000 days far from the
  embankment. The model has no separate ageing state. A soil that is known
  to creep slowly must get that through its OCR or POP.
  At the Väsby test fill, with the published preconsolidation (OCR about
  1.1), the column settles 0.36 m in 57 years without any load; see
  [Väsby](../validation/vasby.md). The initial OCR that belongs to a
  deposit of age \( t_{age} \) is
  \( (t_{age}/\tau_0)^{c/(b-a)} \); see
  [Compression and creep](../theory/constitutive.md).
- **`c = 0` gives a purely elastic soil.** All plastic strain comes from
  the creep term. With `c = 0` only `a` acts, and `b`, OCR and POP have no
  effect. A rate-independent parameter set therefore still needs a small
  positive `c`. D-Settlement does compress a soil with
  \( C_\alpha = 0 \) along CR, so a case taken over from it needs that
  small value too, see
  [D-Settlement tutorial 1](../validation/dsettlement-tutorial-1.md).
- **One reference time for all soils.** The reference time
  \( \tau_0 \) of the creep law is a setting of the case
  (`settings.tau0`, 1 day unless given), not a soil parameter.
- **Unloading and reloading are simple.** On unloading, the direct strain
  \( a \ln \sigma' \) is recovered, so the model gives heave. The creep
  term stays in the same form and is never negative: it only slows down
  when the effective stress drops. There is no viscoplastic swelling, no
  hysteresis and no change of `a` on reloading. The preconsolidation
  stress is not a separate state that is updated; the creep strain is the
  only memory. (The largest effective stress is kept per cell, but only
  for the undrained shear strength.) Preloading with surcharge removal is computed, and
  benchmarks 3-2 and 3-3 of the MSettle manual (an oedometer test with one
  unloading and reloading) are reproduced, but the settlement after
  unloading depends on a model feature that has had little checking
  beyond those benchmarks. Treat residual settlement after surcharge
  removal with care.
- **Strain measures are not converted.** a, b and c belong to
  `settings.strain`. Parameters determined in linear strain give other
  results when used with natural strain, and the reverse. Strains are
  large in peat, so the difference is large there.
- **Effective stress floor.** The effective stress is not allowed below
  0.001 kPa. Cells at the surface with the water table at the surface
  start near this floor; their strains are very large and sensitive to
  POP.

## Undrained shear strength

Soils with `shansep` get an undrained shear strength in the cell profiles.
See [Undrained shear strength](../theory/strength.md).

- **Output only.** The strength does not limit the load and does not
  change the settlement.
- **SHANSEP on the vertical effective stress of a 1D vertical.** One
  strength per cell, for one mode of shearing. No rotation of principal
  stresses under a slope and no pore pressure from shearing. The strength
  during consolidation is as good as the computed excess pore pressure.
- **The yield stress is a choice.** The isotache model has no single yield
  stress. The default, the largest effective stress so far, gives no
  strength from ageing. `yield_stress = "isotache"` does, and gave a 25 %
  higher strength in the example of the theory page. Which one is right
  depends on how the strength ratio was derived.
- **High OCR is an extrapolation.** Close to the surface a `pop` gives a
  very high OCR, outside the range for which SHANSEP parameters are
  measured.
- **No measured initial strength.** The start is the relation itself. To
  use a measured profile, add the computed gain since \( t = 0 \) to it.
- **Not in Monte Carlo or the fit.** The strength parameters do not vary
  and cannot be fitted; `mc` reports settlement only.
- **Not compared with measurements.** The strength is checked against
  closed forms only.

## Flow and drains

- **Saturated soil.** There is no compressibility of pore water. Soil
  above the water table follows the same flow equations as soil below it;
  there is no unsaturated flow.
- **Two consolidation models**, chosen with `settings.consolidation`:
  Darcy flow coupled to the compression law (the default, input `kv` and
  `kh`) and Terzaghi consolidation (input `cv` and `ch`). The points below
  on the Terzaghi model do not apply to Darcy. See
  [Consolidation and vertical drains](../theory/consolidation.md).
- **Terzaghi: not coupled.** The pore pressure follows linear diffusion
  and the compression law is applied afterwards. Creep produces no excess
  pore pressure, and a soil that becomes softer past its preconsolidation
  stress does not consolidate more slowly. In the Darcy model creep holds
  some excess pore pressure up late in the process; here it does not.
  Unloading and reloading
  consolidate at the same rate as virgin loading.
- **Terzaghi: constant `cv` and `ch`.** One value per soil for all
  stresses and strains. In the soil it changes with stress and drops
  sharply at the preconsolidation stress; the value must be chosen for
  the stress range of the project. `ck` is rejected with Terzaghi.
- **Terzaghi: fixed flow geometry.** The cell thickness in the flow
  equation is the initial one, also with natural strain. The drainage
  length does not shorten with settlement, so the faster consolidation
  that the Darcy model with natural strain gets from the shorter flow
  path is absent.
- **Terzaghi: layer boundaries.** `cv` does not give the permeability.
  Without `kv` all soils of a vertical get the same compressibility, so a
  layer with a ten times higher `cv` counts as ten times more permeable.
  This is wrong where layers differ much in stiffness, such as sand
  between clay layers. Give `kv` for every soil in that case. A mix of
  soils with and without `kv` is rejected.
- **Terzaghi: well resistance needs `kh`** for every soil that the drain
  crosses.
- **Terzaghi is not the Terzaghi model of MSettle.** MSettle 8.2
  multiplies the drained settlement by a degree of consolidation; this
  model solves the pore pressure per cell. The settlement during
  consolidation differs between the two methods: by up to 0.13 m on a
  final settlement of 1.12 m in the single-layer comparison on the page
  [Consolidation and vertical drains](../theory/consolidation.md), where
  the hand method was computed by a script, not with MSettle.
- **The surface is always drained.** Only the bottom boundary can be
  chosen.
- **Hansbo's equal-strain sink.** The drain is a sink term per cell, not a
  radial flow field. The pore pressure in a cell is the average over the
  unit cell. Smear is one zone with one permeability ratio.
- **One drain zone**, with one spacing, length and installation time. No
  drain shortening or kinking with settlement. Vacuum is one
  underpressure over the whole drain length, with one start and one end
  time and no loss with depth. The water level in the drain during
  dewatering is one elevation. There is no table of pressures in time.
- **Constant water table.** The water table is level and does not change
  in time. There is no free water above the surface. Dewatering exists
  only inside the drains (`water_level`); the water table in the soil
  outside the drain zone does not move.
- **`ck` with OCR at the surface is rejected.** In a layer at the surface
  that is defined with OCR, `ck` gives a settlement that keeps falling
  with smaller `dz`, so the input is refused. Use POP there.
- **Permeability change** (Darcy only) is only the log-linear `ck`
  relation with strain, \( k = k_0 \, 10^{-\varepsilon/c_k} \), with the strain of the
  chosen strain measure. With natural strain this is not the usual
  e-log k law, which is linear in void ratio and so in linear strain;
  According to the MSettle manual, D-Settlement's predecessor uses linear
  strain here also with the a, b, c model. A
  \( C_k/(1+e_0) \) from the literature can be used unchanged only at
  small strain. At the 35 to 40 % strain of the peat at
  [Bloemendalerpolder](../validation/bloemendalerpolder.md) the difference
  changes the settlement at half a year by more than 0.1 m.
- **`ck_natural_strain` is an empirical option.** It makes the
  permeability law use natural strain in a linear-strain calculation. It
  was added because it brings the model closer to D-Settlement on two
  tutorials of one site (the lead during construction falls from about
  0.23 m to 0.07 to 0.09 m). It is not established that D-Settlement
  works this way, and there is no laboratory basis given for it here.
  After construction it makes little difference: at day 900 to 1000 the
  model is within 0.013 m of D-Settlement with it and within 0.024 m
  without. Long after construction it gives a creep-driven
  excess head ten times that of D-Settlement (0.13 m against 0.01 m at
  day 2000 in tutorial 3), which suggests that a lower permeability is
  not what makes D-Settlement slow. It is off by default.
- **Vacuum does not act on the surface.** The top boundary stays at zero
  excess pore pressure while the drain is at underpressure, so part of the
  vacuum is lost through the top: 1 kPa of vacuum gives 0.88 kPa on
  average over 5 m of clay in the check on the page
  [Consolidation and vertical drains](../theory/consolidation.md).
- **Well resistance assumes that the drain discharges at the top only.**
  A drain that also discharges into a sand layer at its tip has half the
  flow path; the model has no option for that.

## Loads and geometry

- **The fill is a load, not soil.** It has no stiffness, does not
  consolidate and does not spread the load. Its top level is not tracked
  during a run. A load with `level` gets the thickness that brings its
  top to a level at one time
  ([Fill placed to a level](case-file.md#fill-placed-to-a-level)); it is
  placed once, and is not topped up to keep that level. Between that time
  and the next stage the top goes on settling.
- **Residual settlement as a target** (`[design]`, `isotache design`)
  is solved for one variable at a time; the others stay as they are in
  the file. There is no search over several variables and no cost. The
  residual settlement is taken to change one way over the interval that
  is given. It is the settlement of the model: after a surcharge is
  taken off it is creep after unloading, see
  [Constitutive models](#constitutive-models). Stability is not part of
  it: a higher surcharge or a shorter wait must be checked elsewhere.
- **A load with `level`** is fitted on the case as it is in the file.
  Monte Carlo and the fit on plates keep those loads, so a realisation
  with more settlement ends below the level. All load in place counts as
  fill of the stage. The level holds at the points of the load, to about
  a millimetre; between them to centimetres.
- **Submergence** is optional and local to the vertical. It needs the
  unit weights of the fill. The approximate method of MSettle (from final
  settlement) is not implemented.
- **Large strains** are handled by natural strain with updated cell
  thickness. This is not a full large-strain formulation with self-weight
  consolidation. Fresh dredged fill and slurry are outside the scope.
- **Initial state.** Hydrostatic pore pressure, or a piezometric level
  per layer base (`head_base`) that is taken as a steady state: the flow
  that belongs to it is not computed, and does not change when the
  permeability changes with strain. No excess pore pressure at t = 0, and
  no history other than OCR, POP or an equivalent age. A site that is still
  consolidating under an earlier load cannot be started in that state,
  other than by modelling the earlier load as a stage.

## Calibration and Monte Carlo

- A fit compensates for everything the model lacks. Parameters fitted on
  plates under a real embankment contain lateral deformation and errors in
  the load history. See [Fitting to settlement plates](fitting.md).
- The fit reports correlations, no standard deviations. Bounds and start
  values cannot be set.
- The Monte Carlo band reflects only the coefficients of variation that
  were entered, for five parameters per soil, without correlation and
  without spatial variability. It contains no model uncertainty. See
  [Monte Carlo](monte-carlo.md).

## Numerical

- Backward Euler is first order in time. It underpredicts settlement
  after a load step. With the default time grid (`growth = 1.15`) the
  degree of consolidation in Terzaghi's problem is 87.3 % where the exact
  value is 88.7 %; with `growth = 1.05` the difference is 0.5 percentage
  points. The cell size matters much less. Check a result by halving `dt0`,
  `dt_max` and `dz`; see [Numerical method](../theory/numerics.md).
- Results at output times are interpolated linearly between time steps.
  The states before and after a load step (the state files and
  `load_step_state`) are not. The state "after" is one time step after
  the load step, so it is not a fully undrained state: near a drained
  boundary and around drains some pore pressure is gone already.
  With the default `dt_max` of 250 days this is visible only in very long
  runs.
- If Newton does not converge after halving the step 30 times, the run
  stops with `no convergence at t = ... days`. There is no fallback.

## Validation status

What has been checked, with the numbers, is on the
[validation pages](../validation/index.md). In short:

- **Closed-form solutions**: Terzaghi consolidation, a ramp load, radial
  consolidation to drains, creep at constant stress, submergence and the
  strip load stresses. These are tests in the repository with fixed
  tolerances. The Terzaghi consolidation model has its own set, with a
  two-layer solution and a comparison with the Darcy model at constant
  stiffness (`crates/core/tests/terzaghi_model.rs`).
- **MSettle manual benchmarks**: the benchmarks that this model can
  express were rebuilt from the tables printed in the manual (Visschedijk
  and Trompille, 2009). According to `benchmarks/README.md` the strip load
  stresses agree at the 0.01 kPa of the tables, the oedometer settlements
  of benchmarks 3-2 and 3-3 within 0.005 mm, and the heads of the Darcy
  consolidation benchmark 3-9 within 0.8 %. Benchmarks 3-2 and 3-3 need a
  reference time of 4 days (`settings.tau0`). Most benchmarks of the manual could not be
  reproduced, because they use models or load types this model does not
  have, or because the manual does not print the full input.

What has not been checked:

- **Terzaghi consolidation against D-Settlement: pore pressures only.**
  According to `benchmarks/README.md` the degree of consolidation of
  benchmarks 3-8 b and 3-14 a and the heads of 3-9 A of the D-Settlement
  23.2 verification report are reproduced at the precision of the tables.
  Settlements during consolidation are not comparable in general:
  D-Settlement's Terzaghi model is a different method.
- **Comparison with D-Settlement on full cases: four tutorials.** Tutorial
  1 of the D-Settlement manual (no drains) agrees within 0.002 m at the
  end for the drained and Darcy variants, see
  [D-Settlement tutorial 1](../validation/dsettlement-tutorial-1.md).
  Tutorial 2 (an embankment on peat with drains) agrees within 0.024 m
  from day 900 on, but during construction this model consolidates
  faster, with 8 to 10 % more settlement and a quarter of the excess pore
  pressure at the end of construction, see
  [D-Settlement tutorial 2](../validation/dsettlement-tutorial-2.md).
  Tutorial 3 (the same embankment with fourteen stages and a plate fit)
  shows the same on both counts, see
  [D-Settlement tutorial 3](../validation/dsettlement-tutorial-3.md).
  With `ck_natural_strain = true` the difference during construction
  falls to about a third.
  Tutorial 4 (natural strain, vertical flow, strains up to 22 %) agrees
  within 4 % in settlement and 5 % in pore pressure, see
  [D-Settlement tutorial 4](../validation/dsettlement-tutorial-4.md); a
  permeability from a consolidation coefficient must then be given per
  depth, by splitting a thick layer into soils.
  That difference grows with strain and is not resolved: with a
  permeability from a consolidation coefficient and strains of tens of
  percent, treat the pore pressures during construction with care. The
  drain
  term of D-Settlement (a leakage length) is the sink of this model
  without smear, and the head in a drain during dewatering follows the
  same rule; both are checked on benchmark 3-10 only.
- **Prediction without calibration is not validated.** One laboratory
  series and four field cases from the literature were computed with
  published parameters. Only one of them, peat with wick drains at
  Bloemendalerpolder, was predicted within a few centimetres. The others
  were off by up to 35 % low and 62 % high, mostly through the rate of
  consolidation, and matched only after calibration. The numbers are on
  the [validation pages](../validation/index.md). All but one of the field
  comparisons use measurements read from figures in later publications.
- **No comparison with a 2D finite element calculation**, so the size of
  the error from the quasi-2D assumption is not quantified.
- The worked examples for the fit and the Monte Carlo use synthetic data
  from the model itself. They show that the tools work, not that the
  model is right.

## When not to use it

- Embankments with a low factor of safety during construction.
- Questions about horizontal deformation or about structures beside the
  embankment.
- Narrow loads on thick soft layers without drains, where horizontal flow
  matters.
- Final design without an independent check of the settlement.

## References

- Visschedijk, M.A.T. and Trompille, V. (eds.) (2009). *MSettle Version
  8.2. Embankment Design and Soil Settlement Prediction*. Deltares, Delft.
