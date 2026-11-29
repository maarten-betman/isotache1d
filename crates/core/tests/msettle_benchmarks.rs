//! Benchmarks from the verification part of the MSettle 8.2 user manual
//! (Deltares, 2009; MSettle is the predecessor of D-Settlement).
//!
//! Source: Visschedijk & Trompille (eds.), "MSettle Version 8.2 -
//! Embankment Design and Soil Settlement Prediction", chapters 20 to 23.
//! The second half of the file adds benchmarks from the D-Settlement
//! Verification Report, version 23.2 (2023), which has the same set.
//! `benchmarks/README.md` lists every benchmark, what was compared, the
//! differences found, and the benchmarks that could not be reproduced.
//!
//! The reference numbers are copied from the manual's tables. They are
//! rounded there, so each tolerance is the rounding of the table plus what
//! the manual itself reports between its own spreadsheet and MSettle.

use isotache1d::*;

fn soil(model: Material, k: f64) -> Soil {
    Soil {
        name: "benchmark".into(),
        gamma_unsat: 18.0,
        gamma_sat: 18.0,
        model,
        kv: Some(k),
        kh: Some(k),
        cv: None,
        ch: None,
        ck: None,
        precon: Precon::Ocr(1.0),
        shansep: None,
    }
}

/// The manual's thin-sample benchmarks assume a constant effective stress
/// over the layer; set that state directly.
fn uniform(m: &mut Model, sig_eff: f64, sig_p: f64) {
    for c in &mut m.cells {
        c.sig_tot0 = sig_eff + c.u_hydro;
        c.sig_eff = sig_eff;
        c.sigp0 = sig_p;
    }
}

fn polyline_load(points: &[(f64, f64)]) -> StripLoad {
    StripLoad { time: 0.0, t_end: None, points: points.to_vec(), fill: None }
}

// ---------------------------------------------------------------- loads

/// Benchmark 1-2 (section 20.2): strip load of 1 kPa, 2 m wide, stress at
/// 1 m depth according to Flamant. Table 20-2.
#[test]
fn bm1_2_strip_load_flamant() {
    let load = StripLoad::uniform(0.0, -1.0, 1.0, 1.0);
    assert!((load.sigma_z(0.0, 1.0) - 0.818).abs() < 5e-4);
    assert!((load.sigma_z(1.0, 1.0) - 0.480).abs() < 5e-4);
}

/// Benchmarks 1-7, 1-8 and 1-9 (sections 20.7 to 20.9): change in vertical
/// stress at 25 m depth under a triangular, an asymmetrical triangular and
/// an "embankment" load of 80 kPa over 40 m (Boussinesq). Tables 20-7 to
/// 20-9, x = -10 to 50 m.
#[test]
fn bm1_7_to_1_9_triangular_and_embankment_loads() {
    type Case = (&'static str, &'static [(f64, f64)], [f64; 7]);
    let cases: [Case; 3] = [
        ("1-7", &[(0.0, 0.0), (40.0, 80.0), (40.0, 0.0)], [5.56, 11.44, 20.52, 29.60, 32.78, 25.78, 14.35]),
        ("1-8", &[(0.0, 0.0), (30.0, 80.0), (40.0, 0.0)], [6.73, 13.87, 24.34, 32.90, 32.00, 21.45, 10.86]),
        (
            "1-9",
            &[(0.0, 0.0), (10.0, 80.0), (40.0, 80.0), (40.0, 0.0)],
            [13.70, 27.53, 44.52, 54.28, 51.03, 36.18, 19.39],
        ),
    ];
    for (name, points, table) in cases {
        let load = polyline_load(points);
        for (i, want) in table.iter().enumerate() {
            let x = -10.0 + 10.0 * i as f64;
            let got = load.sigma_z(x, 25.0);
            assert!((got - want).abs() < 0.006, "benchmark {name}, x = {x}: {got:.3} vs {want}");
        }
    }
}

// ------------------------------------------------------ drained oedometer

/// Loading and un/reloading steps of benchmarks 3-1 to 3-3 (Table 22-1):
/// one step per day on a 20 mm sample with sigma'0 = 0.28 kPa.
const OEDOMETER_STEPS: [f64; 8] = [5.0, -5.0, 5.0, 5.0, -5.0, 5.0, 10.0, 20.0];
const SIGMA_0: f64 = 0.28;
/// "The creep rate reference time is t0 = 4 days" (section 22.1, and
/// "the same input values" in 22.2 and 22.3).
const TAU_0: f64 = 4.0;

/// Settlement in mm after 3 and 8 days.
fn oedometer(model: Material, strain: StrainType, sig_p: f64) -> (f64, f64) {
    let layers = [Layer { thickness: 0.02, soil: soil(model, 1.0) }];
    let mut m = Model::new(&layers, 0.0, 0.005, strain, Bottom::Drained).unwrap();
    uniform(&mut m, SIGMA_0, sig_p);
    m.tau0 = TAU_0;
    for (day, step) in OEDOMETER_STEPS.iter().enumerate() {
        m.add_uniform_load(day as f64, *step);
    }
    let recs = m.run(8.0, 1e-6, 1.05, 0.001).unwrap();
    (1000.0 * record_at(&recs, 3.0).settlement, 1000.0 * record_at(&recs, 8.0).settlement)
}

fn check_oedometer(name: &str, got: (f64, f64), table: (f64, f64)) {
    // the table gives 0.01 mm; the manual's own MSettle column is up to 0.02 mm off
    for (g, w) in [(got.0, table.0), (got.1, table.1)] {
        assert!((g - w).abs() < 0.006, "benchmark {name}: {g:.4} mm vs {w} mm");
    }
}

/// Benchmark 3-2 (section 22.2): abc-isotache, a = 0.01, b = 0.1,
/// c = 0.04, natural strain, drained. Spreadsheet column of Table 22-3
/// (equation 58 of the manual). Four ways to give the preconsolidation.
#[test]
fn bm3_2_isotache_loading_and_unloading() {
    let abc = Material::abc(0.01, 0.1, 0.04);
    let run = |sig_p: f64| oedometer(abc, StrainType::Natural, sig_p);
    check_oedometer("3-2 Pc", run(8.0), (0.72, 2.86));
    check_oedometer("3-2 POP", run(SIGMA_0 + 5.0), (0.89, 3.46));
    check_oedometer("3-2 OCR", run(1.2 * SIGMA_0), (4.42, 7.08));
    // equivalent age 10 days: sigma_p = sigma'0 * (t_age/tau0)^(c/(b-a))
    let from_age = SIGMA_0 * (10.0f64 / TAU_0).powf(0.04 / (0.1 - 0.01));
    check_oedometer("3-2 equivalent age", run(from_age), (4.10, 6.81));
}

/// Benchmark 3-3 (section 22.3): NEN-Bjerrum, linear strain, drained.
/// Spreadsheet column of Table 22-4. The manual uses two parameter sets:
/// ratios RR = 0.022, CR = 0.22 (cases b and d) and indices Cr = 0.008,
/// Cc = 0.12 with e0 = 0.15 (cases a and c); C_alpha = 0.01 in both.
#[test]
fn bm3_3_nen_bjerrum_loading_and_unloading() {
    let ratio = Material::nen_bjerrum(0.022, 0.22, 0.01);
    let (rr, cr) = (0.008 / 1.15, 0.12 / 1.15);
    let index = Material::nen_bjerrum(rr, cr, 0.01);
    let run = |m: Material, sig_p: f64| oedometer(m, StrainType::Linear, sig_p);
    check_oedometer("3-3a Pc", run(index, 8.0), (0.18, 1.55));
    check_oedometer("3-3b POP", run(ratio, SIGMA_0 + 5.0), (0.60, 4.32));
    check_oedometer("3-3c OCR", run(index, 1.2 * SIGMA_0), (2.45, 4.23));
    let from_age = SIGMA_0 * (10.0f64 / TAU_0).powf(0.01 / (0.22 - 0.022));
    check_oedometer("3-3d equivalent age", run(ratio, from_age), (5.47, 9.29));
}

// ------------------------------------------------------------ submergence

/// Benchmark 3-4 (section 22.4), cases D and F: the accurate submerging
/// model. Three lifts with (deliberately odd) unit weights on a water
/// table 0.1 m below the surface; the third lift is placed at 100 days
/// and removed at 2000 days.
///
/// The manual gives the load on the surface in every phase of submergence
/// (parts A to G); Table 22-7 lists 18, 30 and 18 kPa at 100, 2000 and
/// 10000 days for the fully submerged phases, with gamma_w = 10. The
/// manual does not give the soil of this benchmark, so its settlements
/// cannot be reproduced; the loads can, on any soil that settles enough.
#[test]
fn bm3_4_submerged_load_stack() {
    let lifts = [
        (0.2, Fill { gamma_unsat: 100.0, gamma_sat: 30.0 }),
        (0.2, Fill { gamma_unsat: 100.0, gamma_sat: 80.0 }),
        (0.3, Fill { gamma_unsat: 70.0, gamma_sat: 50.0 }),
    ];
    // the manual's formulas of parts A to G, for a surface settlement s
    let manual_load = |s: f64, n_lifts: usize, gamma_w: f64| -> f64 {
        let (mut base, mut load) = (0.1, 0.0);
        for (h, f) in &lifts[..n_lifts] {
            let wet = (s - base).clamp(0.0, *h);
            load += (h - wet) * f.gamma_unsat + wet * (f.gamma_sat - gamma_w);
            base += h;
        }
        load
    };
    // Table 22-7, case D, is these formulas with gamma_w = 10
    assert!((manual_load(1.0, 2, 10.0) - 18.0).abs() < 1e-12 && (manual_load(1.0, 3, 10.0) - 30.0).abs() < 1e-12);

    let mut phases_seen = [false; 4];
    for t_end in [0.5, 3.0, 20.0, 100.0, 150.0, 2000.0, 10_000.0] {
        let mut clay = soil(Material::abc(0.02, 0.3, 0.02), 1e-3);
        (clay.gamma_unsat, clay.gamma_sat) = (15.0, 15.0);
        let layers = [Layer { thickness: 10.0, soil: clay }];
        let mut m = Model::new(&layers, 0.1, 0.1, StrainType::Natural, Bottom::Drained).unwrap();
        m.submergence = true;
        let before = m.cells[0].sig_eff;
        m.add_uniform_fill(0.0, 0.0, 20.0, lifts[0].1);
        m.add_uniform_fill(0.0, 0.0, 20.0, lifts[1].1);
        m.add_uniform_fill(100.0, 100.0, 21.0, lifts[2].1);
        m.add_uniform_fill(2000.0, 2000.0, -21.0, lifts[2].1);
        let s = m.run(t_end, 0.01, 1.15, 250.0).unwrap().last().unwrap().settlement;

        // load on the surface = change of total stress in the top cell
        let top = &m.cells[0];
        let got = top.sig_eff + top.u - before;
        let n_lifts = if t_end > 100.0 && t_end <= 2000.0 { 3 } else { 2 };
        let want = manual_load(s, n_lifts, GAMMA_W);
        assert!((got - want).abs() < 1e-6, "t = {t_end}: load {got} vs {want} at settlement {s}");

        phases_seen[match s {
            s if s < 0.1 => 0,  // part A: everything dry
            s if s < 0.3 => 1,  // part B: first lift partly submerged
            s if s < 0.5 => 2,  // part C: second lift partly submerged
            _ => 3,             // parts D to G: fully submerged
        }] = true;
        if t_end >= 100.0 {
            // the fully submerged values of Table 22-7, case D, at our gamma_w
            let table = if n_lifts == 3 { 30.0 } else { 18.0 };
            let shift = (10.0 - GAMMA_W) * if n_lifts == 3 { 0.7 } else { 0.4 };
            assert!((got - (table + shift)).abs() < 1e-6, "t = {t_end}: {got} vs {table} + {shift}");
        }
    }
    assert_eq!(phases_seen, [true; 4], "the run must pass through every phase");
}

// ------------------------------------------------------ Darcy consolidation

/// Hydraulic head [m] in the middle of a 20 m layer drained at both sides,
/// sigma'0 = 1000 kPa, loaded with 100 kPa, initial head 10 m.
fn darcy_heads(ck: Option<f64>, times: &[f64]) -> (Vec<f64>, f64) {
    let mut clay = soil(Material::abc(0.01, 0.1, 0.0), 0.001);
    clay.ck = ck;
    // `uniform` below sets the stress state; ck with OCR is not accepted at the surface
    clay.precon = Precon::Pop(0.0);
    let layers = [Layer { thickness: 20.0, soil: clay }];
    let mut m = Model::new(&layers, 0.0, 0.1, StrainType::Linear, Bottom::Drained).unwrap();
    uniform(&mut m, 1000.0, 1e9);
    m.add_uniform_load(0.0, 100.0);
    let (recs, profiles) = m.run_profiles(100.0, 1e-4, 1.05, 0.5, times).unwrap();
    let n = profiles[0].cells.len();
    let heads = profiles.iter().map(|p| 10.0 + 0.5 * (p.cells[n / 2 - 1].u + p.cells[n / 2].u) / GAMMA_W).collect();
    (heads, recs.last().unwrap().settlement)
}

/// Benchmark 3-9 (section 22.9), case C: Darcy consolidation with the
/// Isotache model (a = 0.01, no creep) and constant kv = 0.001 m/day.
/// Analytical column of Table 22-18. The manual's solution includes the
/// compressibility of water (2% of the storage), which this model leaves
/// out; MSettle itself is up to 1% off the same numbers.
#[test]
fn bm3_9c_darcy_hydraulic_head() {
    let times = [0.944, 2.82, 4.65];
    let (heads, settlement) = darcy_heads(None, &times);
    for ((got, want), t) in heads.iter().zip([19.54, 16.22, 13.92]).zip(times) {
        assert!((got / want - 1.0).abs() < 0.01, "t = {t}: head {got:.3} m vs {want} m");
    }
    // final settlement of benchmark 4-1 (Table 23-1): 0.0191 m
    assert!((settlement - 0.0191).abs() < 5e-5, "final settlement {settlement}");
}

/// Benchmark 3-9, case E: the same with strain dependent permeability,
/// k = k0 * 10^(-eps/0.01). Analytical column of Table 22-18 (MSettle
/// itself is up to 3.5% off these numbers).
#[test]
fn bm3_9e_darcy_strain_dependent_permeability() {
    let times = [0.944, 2.82, 4.65];
    let (heads, _) = darcy_heads(Some(0.01), &times);
    for ((got, want), t) in heads.iter().zip([19.63, 16.79, 14.67]).zip(times) {
        assert!((got / want - 1.0).abs() < 0.01, "t = {t}: head {got:.3} m vs {want} m");
    }
}

// =========================================================================
// D-Settlement 23.2
//
// The benchmarks below were added from the "D-Settlement Verification
// Report", version 23.2 (Deltares, 14 August 2023). It has the same
// benchmarks with the same numbers as the MSettle manual; the tables are
// numbered 1.1 to 5.2 there. Input that the report does not print comes
// from the benchmark input files installed with D-Settlement 23.2.1
// (`bm*.sli`), which are not in this repository.
// =========================================================================

// ----------------------------------------------------------------- drains

/// Benchmark 3-10, Table 3.27: the leakage length of D-Settlement for
/// strip and column drains (user manual, equation 17.15),
///   lambda^2 = (kv/kh) De^2/8 [n^2/(n^2-1) ln n - 3/4 + 1/(4 n^2)],  n = De/dw.
/// This is the drain sink of this model, `8 kh/(gamma_w mu De^2)`, written
/// as a length: `lambda^2 = (kv/kh) mu De^2 / 8` with `mu` of `Pvd::mu`
/// without smear, `De = 1.13 D` (rectangular) or `1.05 D` (triangular) and
/// `dw = 2 (w + t)/pi` for a strip. The table gives 0.001 m.
///
/// Cases D and I have an "undetermined" grid (De = D), which `Pvd` does
/// not have. Only the formula is compared: the head profiles of the
/// benchmark need a water level in the drain and dewatering stages.
#[test]
fn bm3_10_leakage_length_of_strip_and_column_drains() {
    let strip = 2.0 * (0.3 + 0.05) / std::f64::consts::PI;
    let kh_kv = 1.3;
    let cases = [
        ("E", 2.5, DrainPattern::Square, 0.25, 1.141),
        ("F", 2.5, DrainPattern::Triangular, 0.25, 1.038),
        ("G", 3.0, DrainPattern::Square, strip, 1.481),
        ("H", 3.0, DrainPattern::Triangular, strip, 1.351),
    ];
    for (name, spacing, pattern, dw, table) in cases {
        let pvd =
            Pvd { spacing, pattern, dw, ds: dw, kh_ks: 1.0, qw: None, length: 19.0, t_install: 0.0, vacuum: 0.0, water_depth: None, t_vacuum_start: 0.0, t_vacuum_end: f64::INFINITY };
        pvd.validate().unwrap();
        let lambda = (pvd.de().powi(2) * pvd.mu(0.0, 1.0) / (8.0 * kh_kv)).sqrt();
        assert!((lambda - table).abs() < 6e-4, "case {name}: leakage length {lambda:.4} m vs {table} m");
    }
}

/// Benchmark 3-10, Tables 3.29 and 3.30, cases E and H: the stationary
/// head along a drain with enforced dewatering (Darcy). A layer of 20 m
/// with a piezometric level 1 m above its surface, drained at both sides.
/// From day 300 to day 600 the water level in the drain is lowered and an
/// underpressure is applied; the head in the drain is then
/// `max(y, y_water) - p_air/gamma_w` (user manual, equation 17.14). The
/// spreadsheet column is the analytical solution of the report (equation
/// 3.23) for vertical 1, inside the drain zone.
///
/// - E: column drains 0.25 m, rectangular grid of 2.5 m, to -18 m,
///   water level -5.5 m, underpressure 15 kPa.
/// - H: strip drains 0.3 x 0.05 m, triangular grid of 3 m, to -19 m,
///   water level -4 m, underpressure 5 kPa.
///
/// Soil from `bm3-10e.sli`: kv = 0.005 m/day, kh/kv = 1.3, a = 0.01, no
/// creep; gamma_w = 9.81. The water above the surface is a layer of 1 m
/// here that is very permeable vertically and has no flow to the drains,
/// with the water table at its top. Before and after the dewatering the
/// head is the initial 1.00 m (rows "300/1000" of the tables).
#[test]
fn bm3_10_head_along_a_drain_with_dewatering() {
    let strip = 2.0 * (0.3 + 0.05) / std::f64::consts::PI;
    type Case = (&'static str, f64, DrainPattern, f64, f64, f64, f64, [f64; 4]);
    let cases: [Case; 2] = [
        ("E", 2.5, DrainPattern::Square, 0.25, -18.0, -5.5, 15.0, [-5.30, -6.96, -7.01, -6.52]),
        ("H", 3.0, DrainPattern::Triangular, strip, -19.0, -4.0, 5.0, [-3.76, -4.47, -4.49, -4.17]),
    ];
    for (name, spacing, pattern, dw, tip, water, p_air, table) in cases {
        let mut water_layer = soil(Material::abc(1e-7, 1e-6, 0.0), 1e3);
        water_layer.kh = Some(1e-9);
        let mut clay = soil(Material::abc(0.01, 0.1, 0.0), 0.005);
        clay.kh = Some(1.3 * 0.005);
        let layers = [Layer { thickness: 1.0, soil: water_layer }, Layer { thickness: 20.0, soil: clay }];
        let mut m = Model::new(&layers, 0.0, 0.1, StrainType::Linear, Bottom::Drained).unwrap();
        // depths are measured from the top of the water layer, at elevation +1 m
        m.pvd = Some(Pvd {
            spacing,
            pattern,
            dw,
            ds: dw,
            kh_ks: 1.0,
            qw: None,
            length: 1.0 - tip,
            t_install: 0.0,
            vacuum: p_air,
            water_depth: Some(1.0 - water),
            t_vacuum_start: 300.0,
            t_vacuum_end: 600.0,
        });
        let times = [300.0, 600.0, 1000.0];
        let (_, profiles) = m.run_profiles(1000.0, 0.01, 1.2, 20.0, &times).unwrap();
        let head = |p: &Profile, y: f64| -> f64 {
            // the cells are 0.1 m: y lies on a cell boundary, take the two cells next to it
            let i = ((1.0 - y) / 0.1).round() as usize;
            1.0 + 0.5 * (p.cells[i - 1].u + p.cells[i].u) / GAMMA_W
        };
        for (y, want) in [-4.0, -8.0, -12.0, -16.0].into_iter().zip(table) {
            let got = head(&profiles[1], y);
            assert!((got - want).abs() < 0.01, "case {name}, y = {y}: head {got:.3} m vs {want} m");
            for p in [&profiles[0], &profiles[2]] {
                let rest = head(p, y);
                assert!((rest - 1.0).abs() < 0.005, "case {name}, y = {y}, t = {}: head {rest:.3} m", p.t);
            }
        }
    }
}

// --------------------------------------------------- Terzaghi consolidation

/// Degree of consolidation [%] of benchmarks 3-8 and 3-14 at the given
/// times: the 20 mm sample of benchmark 3-2 with Terzaghi consolidation,
/// cv = 1e-10 m2/s, first load step of 5 kPa. D-Settlement divides the
/// consolidation coefficient by the creep rate reference time (4 days in
/// these benchmarks; see the note in section 4.12 of the report), so the
/// coefficient that acts is cv/4.
fn dissipation(bottom: Bottom, times: &[f64]) -> Vec<f64> {
    let cv = 1e-10 * 86400.0 / TAU_0;
    let mut clay = soil(Material::abc(0.01, 0.1, 0.04), 1.0);
    (clay.kv, clay.kh, clay.cv) = (None, None, Some(cv));
    let layers = [Layer {
        thickness: 0.02,
        soil: clay,
    }];
    let mut m = Model::with_consolidation(
        &layers,
        0.0,
        0.00004,
        StrainType::Natural,
        bottom,
        Consolidation::Terzaghi,
    )
    .unwrap();
    uniform(&mut m, SIGMA_0, 1.2 * SIGMA_0);
    m.tau0 = TAU_0;
    m.add_uniform_load(0.0, 5.0);
    let recs = m.run(80.0, 1e-5, 1.005, 0.02).unwrap();
    times
        .iter()
        .map(|t| 100.0 * (1.0 - record_at(&recs, *t).u_avg / 5.0))
        .collect()
}

/// Closed form of the report (section 3.8.2), in percent, for the time
/// factor `tv = cv t / h^2` with `h` the drainage length.
fn degree_of_consolidation(tv: f64) -> f64 {
    let pi2 = std::f64::consts::PI.powi(2);
    let sum: f64 = (1..400)
        .map(|n| ((2 * n - 1) as f64).powi(2))
        .map(|k| (-pi2 * k * tv / 4.0).exp() / k)
        .sum();
    100.0 * (1.0 - 8.0 / pi2 * sum)
}

/// Benchmark 3-8 b, Table 3.22: sample drained at both sides, spreadsheet
/// column. The table gives 0.01%; D-Settlement itself is up to 0.12% (of
/// the value) off. The first row of the spreadsheet (5.37% at 0.1 day)
/// does not follow from the report's own formula, which gives 5.24%;
/// D-Settlement has 5.25%. That row is checked against the formula.
#[test]
fn bm3_8b_terzaghi_dissipation() {
    let times = [0.1, 0.95, 9.66, 80.0];
    let got = dissipation(Bottom::Drained, &times);
    let formula = degree_of_consolidation(1e-10 * 86400.0 / TAU_0 * 0.1 / 0.01f64.powi(2));
    assert!(
        (formula - 5.24).abs() < 0.005,
        "formula at 0.1 day: {formula}"
    );
    for ((g, want), t) in got.iter().zip([formula, 16.16, 51.47, 98.86]).zip(times) {
        assert!((g - want).abs() < 0.05, "t = {t}: {g:.3}% vs {want}%");
    }
}

/// Benchmark 3-14 a, Table 3.48: the same sample drained at one side only.
#[test]
fn bm3_14a_terzaghi_dissipation_one_side_drained() {
    let times = [0.1, 0.95, 9.66, 80.0];
    let got = dissipation(Bottom::Impervious, &times);
    for ((g, want), t) in got.iter().zip([2.62, 8.08, 25.77, 72.08]).zip(times) {
        assert!((g - want).abs() < 0.05, "t = {t}: {g:.3}% vs {want}%");
    }
}

/// Benchmarks 3-9 A and 4-1: the layer of benchmark 3-9 (20 m, drained at
/// both sides, sigma'0 = 1000 kPa, load 100 kPa, a = 0.01, no creep) with
/// a consolidation coefficient cv = 0.0002 m2/s instead of a permeability.
///
/// - Table 3.23, case A, analytical column: head in mid-layer. The
///   benchmark computes with a unit weight of water of 10 kN/m3 (input
///   file `bm3-9a.sli`), so the head is `10 + u/10` here. D-Settlement's
///   own Darcy result is up to 2.6% off this column.
/// - Table 4.1: settlement with the Terzaghi model of D-Settlement. The
///   two result columns of that table are labelled the wrong way round:
///   `bm4-1a.sli` is the Terzaghi run, and its column (0.0087, 0.0169,
///   0.0191, 0.0191 m) is the one that equals the degree of consolidation
///   times the final settlement.
///   This model does not multiply the final settlement by a degree of
///   consolidation; it takes the strain of every depth at its own pore
///   pressure. Because `a ln(s')` is curved over the load step of 10%, it
///   gives 0.0088 and 0.0170 m at 0.94 and 4.65 days, 1.4% and 0.6% more
///   than the table and more than its rounding. Those two rows are
///   therefore checked against the closed form of this model, and only
///   the final settlement against the table.
#[test]
fn bm3_9a_and_4_1_terzaghi_head_and_settlement() {
    let mut clay = soil(Material::abc(0.01, 0.1, 0.0), 1.0);
    (clay.kv, clay.kh, clay.cv) = (None, None, Some(0.0002 * 86400.0));
    let layers = [Layer {
        thickness: 20.0,
        soil: clay,
    }];
    let mut m = Model::with_consolidation(
        &layers,
        0.0,
        0.1,
        StrainType::Natural,
        Bottom::Drained,
        Consolidation::Terzaghi,
    )
    .unwrap();
    uniform(&mut m, 1000.0, 1e9);
    m.add_uniform_load(0.0, 100.0);
    let head_times = [0.944, 2.82, 4.65];
    let (recs, profiles) = m
        .run_profiles(100.0, 1e-4, 1.005, 0.004, &head_times)
        .unwrap();
    let n = profiles[0].cells.len();
    for (p, want) in profiles.iter().zip([18.40, 13.83, 11.75]) {
        let head = 10.0 + 0.5 * (p.cells[n / 2 - 1].u + p.cells[n / 2].u) / 10.0;
        assert!(
            (head - want).abs() < 0.01,
            "t = {}: head {head:.3} m vs {want} m",
            p.t
        );
    }
    // Table 4.1: only the final settlement can be compared at the table's
    // precision, see the doc comment.
    for t in [31.21, 100.0] {
        let s = record_at(&recs, t).settlement;
        assert!(
            (s - 0.0191).abs() < 1e-4,
            "t = {t}: settlement {s:.5} m vs 0.0191 m"
        );
    }
    // During consolidation: the closed form of this model, the strain
    // a ln(s'/s'0) of every depth at the pore pressure of Terzaghi's series.
    let own = |t: f64| -> f64 {
        let tv = 0.0002 * 86400.0 * t / 100.0;
        let u = |zd: f64| -> f64 {
            (0..300)
                .map(|k| (2 * k + 1) as f64 * std::f64::consts::FRAC_PI_2)
                .map(|m| 200.0 / m * (m * zd).sin() * (-m * m * tv).exp())
                .sum()
        };
        let n = 2000;
        (0..n)
            .map(|i| {
                1.0 - (-0.01 * (1.0 + (100.0 - u((i as f64 + 0.5) / n as f64)) / 1000.0).ln()).exp()
            })
            .sum::<f64>()
            * 20.0
            / n as f64
    };
    for (t, table) in [(0.94, 0.0087), (4.65, 0.0169)] {
        let s = record_at(&recs, t).settlement;
        assert!(
            (s - own(t)).abs() < 2e-5,
            "t = {t}: settlement {s:.6} m vs closed form {:.6} m",
            own(t)
        );
        // 1 to 2% above the table: recorded in benchmarks/README.md
        assert!(
            s > table && s < 1.02 * table,
            "t = {t}: settlement {s:.5} m vs table {table} m"
        );
    }
}

// ------------------------------------------------- submergence, settlement

/// Benchmark 3-4, case F (Table 3.6): settlement with the accurate
/// submerging model, abc-isotache with Darcy. The report does not print
/// the soil; from `bm3-4f.sli`: one drained clay layer of 1 m, unit weight
/// 14 kN/m3 above and 11 below the water table, which lies 0.1 m under the
/// surface, a = 0.1, b = 0.3, c = 0.12, OCR = 1.2, reference time 1 day.
/// Loads as in `bm3_4_submerged_load_stack`.
///
/// The initial load (0.2 m, 100 and 30 kN/m3) is there before the
/// calculation starts and submerges like the others. Here it is a stiff
/// soil layer on top of the clay, so that it belongs to the initial
/// stress and can go under water.
///
/// Spreadsheet column: 0.412, 0.641, 0.654 m; D-Settlement 0.413, 0.642,
/// 0.654 m. Both compute with gamma_w = 10 and D-Settlement stops its
/// submerging iteration at 0.01 m, which is the tolerance here.
#[test]
fn bm3_4f_settlement_with_submergence() {
    let mut initial_load = soil(Material::abc(1e-7, 1e-6, 0.0), 1.0);
    (initial_load.gamma_unsat, initial_load.gamma_sat) = (100.0, 30.0);
    let mut clay = soil(Material::abc(0.1, 0.3, 0.12), 1.0);
    (clay.gamma_unsat, clay.gamma_sat) = (14.0, 11.0);
    clay.precon = Precon::Ocr(1.2);
    let layers = [
        Layer {
            thickness: 0.2,
            soil: initial_load,
        },
        Layer {
            thickness: 1.0,
            soil: clay,
        },
    ];
    let mut m = Model::new(&layers, 0.3, 0.02, StrainType::Natural, Bottom::Drained).unwrap();
    m.submergence = true;
    m.add_uniform_fill(
        0.0,
        0.0,
        20.0,
        Fill {
            gamma_unsat: 100.0,
            gamma_sat: 80.0,
        },
    );
    let lift = Fill {
        gamma_unsat: 70.0,
        gamma_sat: 50.0,
    };
    m.add_uniform_fill(100.0, 100.0, 21.0, lift);
    m.add_uniform_fill(2000.0, 2000.0, -21.0, lift);
    let recs = m.run(10_000.0, 0.001, 1.1, 100.0).unwrap();
    for (t, want) in [(100.0, 0.412), (2000.0, 0.641), (10_000.0, 0.654)] {
        let s = record_at(&recs, t).settlement;
        assert!(
            (s - want).abs() < 0.01,
            "t = {t}: settlement {s:.4} m vs {want} m"
        );
    }
}
