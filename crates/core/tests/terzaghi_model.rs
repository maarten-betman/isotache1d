//! Terzaghi consolidation as a model (`Consolidation::Terzaghi`) against
//! closed-form solutions, and against the Darcy model where that has a
//! constant stiffness.
//!
//! The tolerances are discretisation only: cells of 0.05 m and a time step
//! that grows by 1% per step (backward Euler).

use isotache1d::{
    Bottom, Consolidation, DrainPattern, Fill, Layer, Material, Model, Precon, Pvd, Record, Soil, StrainType, GAMMA_W,
};
use std::f64::consts::{FRAC_PI_2, PI};

const DZ: f64 = 0.05;
const DT0: f64 = 1e-3;
const GROWTH: f64 = 1.01;

/// Soil without creep (c = 0): strain is `a ln(s'/s'0)`.
fn soil(name: &str, a: f64, cv: Option<f64>, ch: Option<f64>, kv: Option<f64>, kh: Option<f64>) -> Soil {
    Soil {
        name: name.into(),
        gamma_unsat: 15.0,
        gamma_sat: 15.0,
        model: Material::abc(a, 10.0 * a, 0.0),
        kv,
        kh,
        cv,
        ch,
        ck: None,
        precon: Precon::Ocr(1.0),
        shansep: None,
    }
}

fn terzaghi_soil(cv: f64) -> Soil {
    soil("clay", 0.01, Some(cv), None, None, None)
}

fn terzaghi(layers: &[Layer], bottom: Bottom) -> Model {
    Model::with_consolidation(layers, 0.0, DZ, StrainType::Linear, bottom, Consolidation::Terzaghi).unwrap()
}

/// Same effective stress in every cell and no preconsolidation effect, so
/// that the elastic model has one stiffness `mv = a/se` for a small load.
fn uniform(m: &mut Model, se: f64) {
    for c in &mut m.cells {
        c.sig_tot0 = se + c.u_hydro;
        c.sig_eff = se;
        c.sigp0 = 1e9;
    }
}

fn run(m: &mut Model, t_end: f64) -> Vec<Record> {
    m.run(t_end, DT0, GROWTH, 1e9).unwrap()
}

/// Terzaghi, instant load: average excess pore pressure over the load,
///   1 - U_v = sum 2/M^2 exp(-M^2 Tv),  M = pi/2 (2m+1)
fn u_avg_instant(tv: f64) -> f64 {
    if tv <= 0.0 {
        return 1.0;
    }
    (0..400)
        .map(|k| {
            let m = (2 * k + 1) as f64 * FRAC_PI_2;
            2.0 / (m * m) * (-m * m * tv).exp()
        })
        .sum()
}

/// Terzaghi, instant load: u/q at depth ratio `zd = z/d` from the drained side,
///   sum 2/M sin(M z/d) exp(-M^2 Tv)
fn u_instant(zd: f64, tv: f64) -> f64 {
    (0..400)
        .map(|k| {
            let m = (2 * k + 1) as f64 * FRAC_PI_2;
            2.0 / m * (m * zd).sin() * (-m * m * tv).exp()
        })
        .sum()
}

/// Olson (1977), load growing linearly up to Tc: average excess pore
/// pressure over the final load.
///   Tv <= Tc: U = (Tv - sum 2/M^4 (1 - exp(-M^2 Tv)))/Tc, and the load in place is Tv/Tc
///   Tv >  Tc: 1 - U = sum 2/M^4 (exp(M^2 Tc) - 1) exp(-M^2 Tv) / Tc
fn u_avg_ramp(tv: f64, tc: f64) -> f64 {
    if tv <= 0.0 {
        return 0.0;
    }
    (0..400)
        .map(|k| {
            let m2 = ((2 * k + 1) as f64 * FRAC_PI_2).powi(2);
            let decay = if tv <= tc {
                1.0 - (-m2 * tv).exp()
            } else {
                // (exp(M^2 Tc) - 1) exp(-M^2 Tv) without the large exponent
                (-m2 * (tv - tc)).exp() - (-m2 * tv).exp()
            };
            2.0 / (m2 * m2) * decay
        })
        .sum::<f64>()
        / tc
}

/// Instant load, single and double drainage: degree of consolidation and
/// the profile u(z) against the series at Tv = 0.05, 0.2 and 0.8.
#[test]
fn instant_load_single_and_double_drainage() {
    let (cv, h, q) = (0.01, 5.0, 10.0);
    let layers = [Layer { thickness: h, soil: terzaghi_soil(cv) }];
    let (mut worst_avg, mut worst_u): (f64, f64) = (0.0, 0.0);
    for (bottom, d) in [(Bottom::Impervious, h), (Bottom::Drained, 0.5 * h)] {
        for tv in [0.05, 0.2, 0.8] {
            let t = tv * d * d / cv;
            let mut m = terzaghi(&layers, bottom);
            m.add_uniform_load(0.0, q);
            let (recs, profiles) = m.run_profiles(t, DT0, GROWTH, 1e9, &[t]).unwrap();
            let got = recs.last().unwrap().u_avg / q;
            let exact = u_avg_instant(tv);
            worst_avg = worst_avg.max((got - exact).abs());
            assert!((got - exact).abs() < 2e-3, "{bottom:?} Tv={tv}: {got} vs {exact}");
            for c in &profiles[0].cells {
                // the series holds from one drained side to the other (z/d from 0 to 2)
                let exact = u_instant(c.z0 / d, tv);
                worst_u = worst_u.max((c.u / q - exact).abs());
                assert!((c.u / q - exact).abs() < 3e-3, "{bottom:?} Tv={tv} z={}: {} vs {exact}", c.z0, c.u / q);
            }
        }
    }
    println!("instant load: largest error in u_avg/q {worst_avg:.2e}, in u(z)/q {worst_u:.2e}");
}

/// Ramp load against Olson (1977), single drainage, Tc = 0.2: during the
/// ramp, at its end and after it.
#[test]
fn ramp_load_olson() {
    let (cv, h, q, tc) = (0.01, 5.0, 10.0, 0.2);
    let layers = [Layer { thickness: h, soil: terzaghi_soil(cv) }];
    let days = |tv: f64| tv * h * h / cv;
    let mut worst: f64 = 0.0;
    for tv in [0.1, 0.2, 0.4, 0.8] {
        let mut m = terzaghi(&layers, Bottom::Impervious);
        m.add_uniform_ramp(0.0, days(tc), q);
        let got = run(&mut m, days(tv)).last().unwrap().u_avg / q;
        // during the ramp the excess pore pressure is the load in place minus what has consolidated
        let exact = if tv <= tc { tv / tc - (tv - tc * u_avg_ramp(tv, tc)) / tc } else { u_avg_ramp(tv, tc) };
        worst = worst.max((got - exact).abs());
        assert!((got - exact).abs() < 2e-3, "Tv={tv}: {got} vs {exact}");
    }
    println!("ramp load: largest error in u_avg/q {worst:.2e}");
}

/// The drain of the radial tests, with mu and De written out by hand.
///   De = 1.05 * 1.2 = 1.26 m (triangular), n = De/dw, s = ds/dw
///   mu = ln(n/s) + (kh/ks) ln(s) - 3/4
fn drain(length: f64) -> (Pvd, f64, f64) {
    let pvd = Pvd {
        spacing: 1.2,
        pattern: DrainPattern::Triangular,
        dw: 0.066,
        ds: 0.15,
        kh_ks: 3.0,
        qw: None,
        length,
        t_install: 0.0,
        vacuum: 0.0, water_depth: None, t_vacuum_start: 0.0, t_vacuum_end: f64::INFINITY,
    };
    let de = 1.26;
    // Hansbo (1981), full expression with smear
    let (n, s, kh_ks) = (1.26f64 / 0.066, 0.15f64 / 0.066, 3.0);
    let (n2, s2) = (n * n, s * s);
    let mu = n2 / (n2 - 1.0) * ((n / s).ln() + kh_ks * s.ln() - 0.75)
        + s2 / (n2 - 1.0) * (1.0 - s2 / (4.0 * n2))
        + kh_ks / (n2 - 1.0) * ((s2 * s2 - 1.0) / (4.0 * n2) - s2 + 1.0);
    (pvd, de, mu)
}

/// Radial flow only (cv negligible): U_h = 1 - exp(-8 Th/mu), Th = ch t/De^2.
#[test]
fn radial_flow_hansbo() {
    let (ch, h, q) = (0.02, 5.0, 10.0);
    let layers = [Layer { thickness: h, soil: soil("clay", 0.01, Some(1e-12), Some(ch), None, None) }];
    let (pvd, de, mu) = drain(h);
    let mut worst: f64 = 0.0;
    for uh in [0.3, 0.6, 0.9] {
        let t = -(1.0f64 - uh).ln() * mu * de * de / (8.0 * ch);
        let mut m = terzaghi(&layers, Bottom::Impervious);
        m.pvd = Some(pvd.clone());
        m.add_uniform_load(0.0, q);
        let got = run(&mut m, t).last().unwrap().u_avg / q;
        worst = worst.max((got - (1.0 - uh)).abs());
        assert!((got - (1.0 - uh)).abs() < 2e-3, "Uh={uh}: {got}");
    }
    println!("radial flow: largest error in u_avg/q {worst:.2e}");
}

/// Vertical and radial flow together, Carrillo (1942):
///   1 - U = (1 - U_v)(1 - U_h)
/// `ch` not given: it is `cv`.
#[test]
fn combined_flow_carrillo() {
    let (h, q) = (2.0, 10.0);
    let (pvd, de, mu) = drain(h);
    let mut worst: f64 = 0.0;
    for (cv, ch) in [(0.01, Some(0.02)), (0.01, None)] {
        let layers = [Layer { thickness: h, soil: soil("clay", 0.01, Some(cv), ch, None, None) }];
        for t in [5.0, 20.0, 60.0] {
            let mut m = terzaghi(&layers, Bottom::Impervious);
            m.pvd = Some(pvd.clone());
            m.add_uniform_load(0.0, q);
            let got = run(&mut m, t).last().unwrap().u_avg / q;
            let exact = u_avg_instant(cv * t / (h * h)) * (-8.0 * ch.unwrap_or(cv) * t / (mu * de * de)).exp();
            assert!(exact > 0.02, "the case must still have pore pressure");
            worst = worst.max((got - exact).abs());
            assert!((got - exact).abs() < 2e-3, "cv={cv} ch={ch:?} t={t}: {got} vs {exact}");
        }
    }
    println!("combined flow: largest error in u_avg/q {worst:.2e}");
}

/// Two stages superpose: an instant load at t = 0 and a ramp from day 300
/// to day 500, against the sum of the two closed forms.
#[test]
fn two_stages_superpose() {
    let (cv, h) = (0.01, 5.0);
    let (q1, q2, t1, t2) = (10.0, 6.0, 300.0, 500.0);
    let layers = [Layer { thickness: h, soil: terzaghi_soil(cv) }];
    let tv = |t: f64| cv * t / (h * h);
    let mut m = terzaghi(&layers, Bottom::Impervious);
    m.add_uniform_load(0.0, q1);
    m.add_uniform_ramp(t1, t2, q2);
    let recs = run(&mut m, 2500.0);
    let mut worst: f64 = 0.0;
    for t in [200.0, 400.0, 500.0, 800.0, 2500.0] {
        let tc = tv(t2 - t1);
        let ts = tv((t - t1).max(0.0));
        let ramp = if ts <= tc { ts / tc - (ts - tc * u_avg_ramp(ts, tc)) / tc } else { u_avg_ramp(ts, tc) };
        let exact = q1 * u_avg_instant(tv(t)) + q2 * ramp;
        let got = isotache1d::record_at(&recs, t).u_avg;
        worst = worst.max((got - exact).abs() / (q1 + q2));
        assert!((got - exact).abs() < 2e-3 * (q1 + q2), "t={t}: {got} vs {exact}");
    }
    println!("two stages: largest error in u_avg/(q1+q2) {worst:.2e}");
}

#[test]
fn instant_load_at_fractional_breakpoint_starts_in_next_step() {
    let layers = [Layer { thickness: 5.0, soil: terzaghi_soil(0.01) }];
    let breakpoint = 0.9;
    let mut reference = terzaghi(&layers, Bottom::Impervious);
    reference.add_uniform_load(0.07, 10.0);
    let reference = reference.run(breakpoint, 1.0, 1.01, 1.0).unwrap();

    let mut model = terzaghi(&layers, Bottom::Impervious);
    model.add_uniform_load(0.07, 10.0);
    model.add_uniform_load(breakpoint, 30.0);
    let records = model.run(1.0, 1.0, 1.01, 1.0).unwrap();
    let at_breakpoint = records.iter().find(|r| r.t == breakpoint).unwrap();
    let before_load = reference.last().unwrap().u_max;

    assert!(
        (at_breakpoint.u_max - before_load).abs() < 1e-12,
        "instant load applied before its first step: {} vs {before_load}",
        at_breakpoint.u_max
    );
    assert!(records.last().unwrap().u_max > before_load + 20.0);
}

/// Settlement without creep. The strain of a cell follows its own
/// effective stress: `a ln((s'0 + q - u)/s'0)` with u from the series. For
/// a load that is small against the stress the stiffness is constant and
/// this is the classic `s(t) = U(t) s_inf`.
#[test]
fn settlement_without_creep() {
    let (a, cv, h) = (0.01, 0.01, 5.0);
    let layers = [Layer { thickness: h, soil: terzaghi_soil(cv) }];

    // real stress profile and a load that is large against it
    let q = 50.0;
    let (mut worst_local, mut worst_u): (f64, f64) = (0.0, 0.0);
    for tv in [0.05, 0.2, 0.8, 4.0] {
        let mut m = terzaghi(&layers, Bottom::Impervious);
        m.add_uniform_load(0.0, q);
        let got = run(&mut m, tv * h * h / cv).last().unwrap().settlement;
        let exact: f64 = m
            .cells
            .iter()
            .map(|c| {
                let se0 = c.sig_tot0 - c.u_hydro;
                c.h0 * a * ((se0 + q * (1.0 - u_instant(c.z0 / h, tv))) / se0).ln()
            })
            .sum();
        worst_local = worst_local.max((got / exact - 1.0).abs());
        assert!((got / exact - 1.0).abs() < 2e-3, "Tv={tv}: {got} vs {exact}");
        assert!(m.cells.iter().all(|c| c.eps_vp == 0.0));
    }

    // constant stiffness: s(t) = U(t) s_inf
    let (se, q) = (100.0, 0.01);
    for tv in [0.05, 0.2, 0.8] {
        let mut m = terzaghi(&layers, Bottom::Impervious);
        uniform(&mut m, se);
        m.add_uniform_load(0.0, q);
        let got = run(&mut m, tv * h * h / cv).last().unwrap().settlement;
        let s_inf = h * a * ((se + q) / se).ln();
        let exact = (1.0 - u_avg_instant(tv)) * s_inf;
        worst_u = worst_u.max((got - exact).abs() / s_inf);
        assert!((got - exact).abs() < 2e-3 * s_inf, "Tv={tv}: {got} vs {exact}");
    }
    println!("settlement: largest relative error {worst_local:.2e} (local stress), {worst_u:.2e} of s_inf (U s_inf)");
}

/// The Darcy model with a constant stiffness is Terzaghi's theory: uniform
/// stress `se`, elastic soil and a load that is small against `se`, so
/// `mv = a/se`, with `kv = cv mv gamma_w` and `kh = ch mv gamma_w`. Two
/// layers with different stiffness and permeability, drains over part of
/// the depth that are installed at day 20 and carry a vacuum, and a second
/// load stage as a ramp. Both models run on the same time grid.
///
/// The Terzaghi column gets `kv` for both soils, so its storage ratio at
/// the layer boundary is that of the Darcy column (rule "every soil gives
/// kv"). The two differ by the change of stiffness over the load, q/se =
/// 1e-4, and nothing else.
#[test]
fn matches_darcy_with_constant_stiffness() {
    let (se, q) = (100.0, 0.01);
    let spec = [(2.0, 0.01, 0.004, 0.008), (3.0, 0.03, 0.02, 0.02)]; // thickness, a, cv, ch
    let darcy: Vec<Layer> = spec
        .iter()
        .map(|&(thickness, a, cv, ch)| {
            let mv = a / se;
            Layer { thickness, soil: soil("s", a, None, None, Some(cv * mv * GAMMA_W), Some(ch * mv * GAMMA_W)) }
        })
        .collect();
    let terz: Vec<Layer> = darcy
        .iter()
        .zip(&spec)
        .map(|(l, &(_, _, cv, ch))| Layer { soil: Soil { cv: Some(cv), ch: Some(ch), ..l.soil.clone() }, ..l.clone() })
        .collect();
    let (mut pvd, _, _) = drain(3.5);
    pvd.t_install = 20.0;
    pvd.vacuum = 0.004;
    let solve = |layers: &[Layer], consolidation: Consolidation| {
        let mut m =
            Model::with_consolidation(layers, 0.0, DZ, StrainType::Linear, Bottom::Impervious, consolidation).unwrap();
        uniform(&mut m, se);
        m.pvd = Some(pvd.clone());
        m.add_uniform_load(0.0, q);
        m.add_uniform_ramp(60.0, 90.0, 0.5 * q);
        let (recs, profiles) = m.run_profiles(600.0, DT0, 1.1, 20.0, &[10.0, 40.0, 75.0, 200.0]).unwrap();
        (recs, profiles)
    };
    let (rd, pd) = solve(&darcy, Consolidation::Darcy);
    let (rt, pt) = solve(&terz, Consolidation::Terzaghi);
    assert_eq!(rd.len(), rt.len());
    let s_end = rd.last().unwrap().settlement;
    assert!(rd.iter().any(|r| r.u_avg < 0.0), "the vacuum must show");
    let (mut worst_u, mut worst_s): (f64, f64) = (0.0, 0.0);
    for (x, y) in rd.iter().zip(&rt) {
        assert_eq!(x.t, y.t);
        worst_u = worst_u.max((x.u_avg - y.u_avg).abs() / q).max((x.u_max - y.u_max).abs() / q);
        worst_s = worst_s.max((x.settlement - y.settlement).abs() / s_end);
    }
    for (x, y) in pd.iter().zip(&pt) {
        for (c, d) in x.cells.iter().zip(&y.cells) {
            worst_u = worst_u.max((c.u - d.u).abs() / q);
        }
    }
    println!("Darcy cross-check: largest difference in u/q {worst_u:.2e}, in settlement/s_end {worst_s:.2e}");
    assert!(worst_u < 3e-4 && worst_s < 3e-4, "u {worst_u}, settlement {worst_s}");
}

/// Two layers, top drained and base impervious, instant load: the exact
/// eigenfunction solution, for both rules at the layer boundary.
///
/// Layer i has thickness h_i, coefficient c_i and storage m_i, so its
/// permeability is proportional to c_i m_i. With z from the top and H the
/// total thickness the modes are
///   layer 1: sin(lambda z/sqrt(c1))
///   layer 2: A cos(lambda (H - z)/sqrt(c2))
/// Equal u and equal flux c_i m_i du/dz at the boundary give, with
/// a = lambda h1/sqrt(c1) and b = lambda h2/sqrt(c2),
///   A = sin a / cos b,   tan a tan b = (m1/m2) sqrt(c1/c2) = rho
/// The layers are chosen with h1/sqrt(c1) = h2/sqrt(c2) = theta, so a = b
/// = x and the roots are known: tan^2 x = rho, x = k pi +- atan(sqrt(rho)).
/// The modes are orthogonal with weight m_i, and each decays as
/// exp(-lambda^2 t) with lambda = x/theta.
///
/// - no kv given: m1 = m2 (the ratio of cv governs)
/// - kv given for both: m_i = kv_i/(cv_i gamma_w)
#[test]
fn two_layers_against_eigenfunctions() {
    let (h1, c1, h2, c2): (f64, f64, f64, f64) = (2.0, 0.04, 1.0, 0.01);
    let theta = 10.0; // h1/sqrt(c1) = h2/sqrt(c2)
    let q = 10.0;

    // u/q at depth z and time t, and its storage-weighted average
    let exact = |m1: f64, m2: f64, t: f64, zs: &[f64]| -> (Vec<f64>, f64) {
        let rho = m1 / m2 * (c1 / c2).sqrt();
        let alpha = rho.sqrt().atan();
        let mut u = vec![0.0; zs.len()];
        let mut stored = 0.0;
        for k in 0..400 {
            let x = (k / 2) as f64 * PI + if k % 2 == 0 { alpha } else { PI - alpha };
            let lambda = x / theta;
            let amp = x.sin() / x.cos();
            // integral of the mode and of its square, weighted with m
            let int1 = c1.sqrt() / lambda * (1.0 - x.cos());
            let int2 = amp * c2.sqrt() / lambda * x.sin();
            let sq1 = 0.5 * h1 - c1.sqrt() / (4.0 * lambda) * (2.0 * x).sin();
            let sq2 = amp * amp * (0.5 * h2 + c2.sqrt() / (4.0 * lambda) * (2.0 * x).sin());
            let coef = (m1 * int1 + m2 * int2) / (m1 * sq1 + m2 * sq2) * (-lambda * lambda * t).exp();
            for (ui, &z) in u.iter_mut().zip(zs) {
                *ui += coef
                    * if z < h1 { (lambda * z / c1.sqrt()).sin() } else { amp * (lambda * (h1 + h2 - z) / c2.sqrt()).cos() };
            }
            stored += coef * (m1 * int1 + m2 * int2);
        }
        (u, stored / (m1 * h1 + m2 * h2))
    };

    let (kv1, kv2) = (3e-4, 1e-5);
    let cases = [
        ("equal storage", None, None, 1.0, 1.0),
        ("storage from kv", Some(kv1), Some(kv2), kv1 / (c1 * GAMMA_W), kv2 / (c2 * GAMMA_W)),
    ];
    for (label, k1, k2, m1, m2) in cases {
        let layers = [
            Layer { thickness: h1, soil: soil("upper", 0.01, Some(c1), None, k1, None) },
            Layer { thickness: h2, soil: soil("lower", 0.01, Some(c2), None, k2, None) },
        ];
        let mut worst: f64 = 0.0;
        for t in [5.0, 20.0, 100.0] {
            let mut m = terzaghi(&layers, Bottom::Impervious);
            m.add_uniform_load(0.0, q);
            let (_, profiles) = m.run_profiles(t, DT0, GROWTH, 1e9, &[t]).unwrap();
            let zs: Vec<f64> = profiles[0].cells.iter().map(|c| c.z0).collect();
            let (u, avg) = exact(m1, m2, t, &zs);
            for (c, want) in profiles[0].cells.iter().zip(&u) {
                worst = worst.max((c.u / q - want).abs());
                assert!((c.u / q - want).abs() < 3e-3, "{label} t={t} z={}: {} vs {want}", c.z0, c.u / q);
            }
            // the storage-weighted average of the cells
            let got: f64 =
                m.cells.iter().map(|c| c.mv * c.h0 * c.u).sum::<f64>() / m.cells.iter().map(|c| c.mv * c.h0).sum::<f64>() / q;
            assert!((got - avg).abs() < 2e-3, "{label} t={t}: average {got} vs {avg}");
        }
        println!("two layers, {label}: largest error in u(z)/q {worst:.2e}");
    }
    // the two rules give different answers here, so the test tells them apart
    let (a, b) = (exact(1.0, 1.0, 100.0, &[1.0]).0[0], exact(cases[1].3, cases[1].4, 100.0, &[1.0]).0[0]);
    assert!((a - b).abs() > 0.05, "{a} vs {b}");
}

/// In a column of one soil the storage cancels: the result is the same
/// with and without `kv`, up to rounding.
#[test]
fn single_soil_kv_makes_no_difference() {
    let solve = |kv: Option<f64>| {
        let layers = [Layer { thickness: 4.0, soil: soil("clay", 0.02, Some(0.01), Some(0.03), kv, None) }];
        let mut m = terzaghi(&layers, Bottom::Drained);
        let (mut pvd, _, _) = drain(3.0);
        pvd.t_install = 5.0;
        pvd.vacuum = 20.0;
        m.pvd = Some(pvd);
        m.add_uniform_load(0.0, 30.0);
        m.add_uniform_ramp(40.0, 60.0, 20.0);
        run(&mut m, 400.0)
    };
    let (without, with) = (solve(None), solve(Some(3.7e-5)));
    assert_eq!(without.len(), with.len());
    assert!(without.iter().any(|r| r.u_avg > 5.0));
    for (x, y) in without.iter().zip(&with) {
        assert!((x.u_avg - y.u_avg).abs() < 1e-10 && (x.u_max - y.u_max).abs() < 1e-10, "t={}", x.t);
        assert!((x.settlement - y.settlement).abs() < 1e-12);
    }
}

/// Well resistance needs the permeability itself: mu grows by
/// pi z (2L - z) kh/qw. Radial flow in a thin layer at depth, so that mu is
/// nearly constant over it, against 1 - exp(-8 Th/mu).
#[test]
fn well_resistance_uses_kh() {
    let (ch, kh, qw, q) = (0.02, 2e-3, 0.05, 10.0);
    let stiff = soil("cover", 1e-6, Some(1e-12), Some(1e-12), None, Some(kh));
    let clay = soil("clay", 0.01, Some(1e-12), Some(ch), None, Some(kh));
    let layers = [Layer { thickness: 4.0, soil: stiff }, Layer { thickness: 0.1, soil: clay }];
    let (mut pvd, de, mu0) = drain(4.1);
    pvd.qw = Some(qw);
    let z = 4.05;
    let mu = mu0 + PI * z * (2.0 * 4.1 - z) * kh / qw;
    assert!(mu > 1.2 * mu0, "well resistance must matter");
    let t = 0.7 * mu * de * de / (8.0 * ch);
    let mut m = terzaghi(&layers, Bottom::Impervious);
    m.pvd = Some(pvd);
    m.add_uniform_load(0.0, q);
    run(&mut m, t);
    let got = m.cells.iter().filter(|c| c.z0 > 4.0).map(|c| c.u).sum::<f64>() / 2.0 / q;
    println!("well resistance: error in u/q {:.2e}", (got - (-0.7f64).exp()).abs());
    assert!((got - (-0.7f64).exp()).abs() < 2e-3, "{got} vs {}", (-0.7f64).exp());
}

/// Root of `s = f(s)` for a decreasing `f`, by bisection on [0, hi].
fn fixed_point(f: impl Fn(f64) -> f64, hi: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, hi);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid < f(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

const FILL: Fill = Fill { gamma_unsat: 18.0, gamma_sat: 20.0 };

/// Submergence with Terzaghi consolidation: the same check as
/// `submerged_fill` for the Darcy model. Elastic layer, water table at the
/// surface, uniform fill. The final settlement satisfies
///   s = f(q - (gamma_unsat - gamma_sat + GAMMA_W) * min(s, h_fill))
/// with f the elastic compression of the layer; for a fill that submerges
/// partly and one that submerges completely, in both strain measures. The
/// Darcy model must end at the same settlement.
#[test]
fn submerged_fill_end_state() {
    let (a, se, hl) = (0.1, 50.0, 10.0);
    let dgam = FILL.gamma_unsat - FILL.gamma_sat + GAMMA_W;
    for strain in [StrainType::Linear, StrainType::Natural] {
        for (q_fill, q_extra) in [(90.0, 0.0), (9.0, 80.0)] {
            let solve = |consolidation: Consolidation| {
                let s = match consolidation {
                    Consolidation::Darcy => soil("clay", a, None, None, Some(10.0), Some(10.0)),
                    Consolidation::Terzaghi => soil("clay", a, Some(5.0), None, None, None),
                };
                let layers = [Layer { thickness: hl, soil: s }];
                let mut m = Model::with_consolidation(&layers, 0.0, 0.1, strain, Bottom::Drained, consolidation).unwrap();
                uniform(&mut m, se);
                m.submergence = true;
                m.add_uniform_fill(0.0, 0.0, q_fill, FILL);
                m.add_uniform_load(0.0, q_extra);
                let recs = m.run(1000.0, 0.01, 1.2, 100.0).unwrap();
                (recs, m)
            };
            let (recs, m) = solve(Consolidation::Terzaghi);
            let got = recs.last().unwrap().settlement;
            let h_fill = q_fill / FILL.gamma_unsat;
            let compression = |q: f64| {
                let eps = a * ((se + q) / se).ln();
                match strain {
                    StrainType::Linear => hl * eps,
                    StrainType::Natural => hl * (1.0 - (-eps).exp()),
                }
            };
            let exact = fixed_point(|s| compression(q_fill + q_extra - dgam * s.min(h_fill)), hl);
            assert!(exact < 0.99 * compression(q_fill + q_extra), "test must have a real submergence effect");
            assert!((got - exact).abs() < 1e-3 * exact, "{strain:?} q={q_fill}: {got} vs {exact}");
            let darcy = solve(Consolidation::Darcy).0.last().unwrap().settlement;
            assert!((got - darcy).abs() < 1e-6 * exact, "{strain:?} q={q_fill}: {got} vs Darcy {darcy}");
            // during the run: the relief in use is the one of the settlement at that moment
            let relief = q_fill + q_extra - m.cells[0].dsig;
            assert!((relief - dgam * got.min(h_fill)).abs() < 1e-6, "{relief} vs {}", dgam * got.min(h_fill));
            assert!(recs.iter().all(|r| r.settlement.is_finite() && r.u_max < q_fill + q_extra + 1e-9));
        }
    }
}

/// Submergence while the layer consolidates and creeps, soft soil and a
/// slow cv, natural strain: at every output time the total stress in use
/// is the load minus the relief that belongs to the settlement of that
/// moment, and the pore pressure carries the difference with the
/// effective stress.
#[test]
fn submerged_fill_during_consolidation() {
    let s = Soil { model: Material::abc(0.03, 0.3, 0.02), precon: Precon::Pop(5.0), ..terzaghi_soil(0.005) };
    let layers = [Layer { thickness: 8.0, soil: s }];
    let dgam = FILL.gamma_unsat - FILL.gamma_sat + GAMMA_W;
    let (q, h_fill) = (72.0, 72.0 / FILL.gamma_unsat);
    let run_to = |t: f64, on: bool| {
        let mut m =
            Model::with_consolidation(&layers, 0.0, 0.1, StrainType::Natural, Bottom::Drained, Consolidation::Terzaghi)
                .unwrap();
        m.submergence = on;
        m.add_uniform_fill(0.0, 30.0, q, FILL);
        let s = m.run(t, 0.01, 1.15, 250.0).unwrap().last().unwrap().settlement;
        (m, s)
    };
    for t in [10.0, 30.0, 300.0, 10_000.0] {
        let (m, s) = run_to(t, true);
        let load = q * (t / 30.0f64).min(1.0);
        let fill_now = h_fill * (t / 30.0f64).min(1.0);
        for c in &m.cells {
            assert!((load - c.dsig - dgam * s.min(fill_now)).abs() < 1e-6, "t={t}: relief {}", load - c.dsig);
            assert!((c.sig_eff - (c.sig_tot0 + c.dsig - c.u_hydro - c.u)).abs() < 1e-9);
        }
        let dry = run_to(t, false).1;
        assert!(s < dry, "t={t}: {s} vs {dry}");
        if t == 10_000.0 {
            assert!(s > 1.0 && s < 0.95 * dry, "{s} vs {dry}");
        }
    }
}

/// The time step is not part of the answer: a load step that is much
/// larger than the stress, and a step far beyond the consolidation time,
/// do not upset the solve.
#[test]
fn large_steps_are_stable() {
    let layers = [Layer { thickness: 3.0, soil: Soil { model: Material::abc(0.02, 0.2, 0.01), ..terzaghi_soil(0.01) } }];
    let mut m = terzaghi(&layers, Bottom::Drained);
    m.add_uniform_load(0.0, 500.0);
    let recs = m.run(1e6, 10.0, 3.0, 1e6).unwrap();
    assert!(recs.iter().all(|r| r.u_max <= 500.0 + 1e-9 && r.u_avg >= -1e-9 && r.settlement.is_finite()));
    assert!(recs.last().unwrap().u_max < 1e-6);
}
