//! Undrained shear strength from SHANSEP, `su = S * s' * OCR^m` with
//! `OCR = yield stress / s'`, against closed forms.
//!
//! The strength is output only. Each test therefore needs no more than an
//! effective stress and a yield stress that are known in closed form.

use isotache1d::examples::{example_section, EXAMPLE_DT0, EXAMPLE_DT_MAX, EXAMPLE_GROWTH};
use isotache1d::{
    Bottom, CellState, Consolidation, Layer, Material, Model, Precon, Profile, Shansep, Soil, StrainType, YieldStress,
    GAMMA_W,
};
use std::f64::consts::FRAC_PI_2;

const S: f64 = 0.25;
const M: f64 = 0.8;
const GAMMA: f64 = 15.0;
const DZ: f64 = 0.1;

fn clay(c: f64, kv: f64, precon: Precon) -> Soil {
    Soil {
        name: "clay".into(),
        gamma_unsat: GAMMA,
        gamma_sat: GAMMA,
        model: Material::abc(0.02, 0.2, c),
        kv: Some(kv),
        kh: Some(kv),
        cv: None,
        ch: None,
        ck: None,
        precon,
        shansep: Some(Shansep { s: S, m: M }),
    }
}

/// 4 m of clay, water table at the surface, drained at both sides.
fn column(soil: Soil) -> Model {
    Model::new(&[Layer { thickness: 4.0, soil }], 0.0, DZ, StrainType::Natural, Bottom::Drained).unwrap()
}

/// Initial vertical effective stress at depth `z` [kPa].
fn se0(z: f64) -> f64 {
    (GAMMA - GAMMA_W) * z
}

fn profiles(m: &mut Model, times: &[f64]) -> Vec<Profile> {
    let t_end = times.iter().cloned().fold(0.0, f64::max);
    m.run_profiles(t_end, 1e-3, 1.05, 1e9, times).unwrap().1
}

fn su(c: &CellState) -> f64 {
    c.su.expect("the soil has shansep")
}

fn close(got: f64, want: f64, rel: f64) -> bool {
    (got - want).abs() <= rel * want.abs()
}

/// Normally consolidated clay under a uniform load `q`, after
/// consolidation: `su = S (s'0 + q)`, a gain of `S q` in every cell.
#[test]
fn normally_consolidated_gain_is_s_times_the_load() {
    let q = 50.0;
    let mut m = column(clay(0.0, 1e-3, Precon::Ocr(1.0)));
    m.add_uniform_load(0.0, q);
    let p = profiles(&mut m, &[0.0, 1e4]);
    for (start, end) in p[0].cells.iter().zip(&p[1].cells) {
        let z = start.z0;
        assert!(close(su(start), S * se0(z), 1e-12), "z={z}: {} at the start", su(start));
        assert!(close(su(end), S * (se0(z) + q), 1e-6), "z={z}: {} at the end", su(end));
        assert!(close(end.sig_yield, se0(z) + q, 1e-6));
    }
}

/// Overconsolidated clay loaded to below its yield stress: the yield
/// stress stays `s'0 + POP` and `su = S (s'0 + q)^(1-m) (s'0 + POP)^m`.
/// The gain per kPa of effective stress is `S (1-m) OCR^m`: below `S`
/// for `OCR < 7.5` with m = 0.8 and above `S` for a higher OCR.
#[test]
fn below_the_yield_stress_the_yield_stress_stays() {
    let (q, pop) = (50.0, 100.0);
    let mut m = column(clay(0.0, 1e-3, Precon::Pop(pop)));
    m.add_uniform_load(0.0, q);
    let p = profiles(&mut m, &[0.0, 1e4]);
    for (start, end) in p[0].cells.iter().zip(&p[1].cells) {
        let z = start.z0;
        let sigp = se0(z) + pop;
        assert!(close(su(start), S * se0(z).powf(1.0 - M) * sigp.powf(M), 1e-12));
        assert!(close(su(end), S * (se0(z) + q).powf(1.0 - M) * sigp.powf(M), 1e-6), "z={z}: {}", su(end));
        assert!(close(end.sig_yield, sigp, 1e-12));
    }
}

/// During consolidation, normally consolidated, Terzaghi model with one
/// drained side: `su(z, t) = S (s'0 + q - u(z, t))` with
///   u/q = sum 2/M sin(M z/H) exp(-M^2 Tv),  M = pi/2 (2k+1)
/// Tolerance as in `terzaghi_profile`: 1% of the load.
#[test]
fn during_consolidation_strength_follows_the_pore_pressure() {
    let (q, h, cv, tv) = (20.0, 5.0, 0.005, 0.2);
    let soil = Soil { kv: None, kh: None, cv: Some(cv), ..clay(0.0, 1.0, Precon::Ocr(1.0)) };
    let layers = [Layer { thickness: h, soil }];
    let mut m =
        Model::with_consolidation(&layers, 0.0, 0.05, StrainType::Linear, Bottom::Impervious, Consolidation::Terzaghi)
            .unwrap();
    m.add_uniform_load(0.0, q);
    let t = tv * h * h / cv;
    let (_, p) = m.run_profiles(t, 1e-3, 1.01, 1e9, &[t]).unwrap();
    let mut gains = Vec::new();
    for c in &p[0].cells {
        let u: f64 = (0..200)
            .map(|k| {
                let mk = (2 * k + 1) as f64 * FRAC_PI_2;
                q * 2.0 / mk * (mk * c.z0 / h).sin() * (-mk * mk * tv).exp()
            })
            .sum();
        let exact = S * (se0(c.z0) + q - u);
        assert!((su(c) - exact).abs() < S * 0.01 * q, "z={}: {} vs {exact}", c.z0, su(c));
        // the strength is that of the stress state in the same profile
        assert!(close(su(c), S * c.sig_eff, 1e-12));
        gains.push(su(c) - S * se0(c.z0));
    }
    // the gain is nearly complete at the drained top and far from it at the closed base
    assert!(gains[0] > 0.95 * S * q && *gains.last().unwrap() < 0.5 * S * q, "{gains:?}");
}

/// Load `q`, full consolidation, then the load is taken away and the clay
/// swells back to `s'0`: the yield stress stays `s'0 + q` and
/// `su = S s'0^(1-m) (s'0 + q)^m`.
#[test]
fn unloading_keeps_most_of_the_gain() {
    let q = 50.0;
    let mut m = column(clay(0.0, 1e-3, Precon::Ocr(1.0)));
    m.add_uniform_load(0.0, q);
    m.add_uniform_load(1e4, -q);
    let p = profiles(&mut m, &[1e4, 2e4]);
    for (loaded, unloaded) in p[0].cells.iter().zip(&p[1].cells) {
        let z = loaded.z0;
        assert!(close(su(loaded), S * (se0(z) + q), 1e-6));
        let exact = S * se0(z).powf(1.0 - M) * (se0(z) + q).powf(M);
        assert!(close(su(unloaded), exact, 1e-6), "z={z}: {} vs {exact}", su(unloaded));
        assert!(su(unloaded) < su(loaded) && su(unloaded) > S * se0(z));
    }
}

/// Ageing: creep at constant effective stress. The preconsolidation stress
/// on the reference isotache grows as
///   OCR(t) = ((t + t_eq)/tau0)^(c/(b-a)),  t_eq = tau0 OCR0^((b-a)/c)
/// which is the relation of `Precon::Age`. With `YieldStress::Isotache`
/// `su = S s' OCR(t)^m`; with the default the strength does not change.
#[test]
fn ageing_raises_the_strength_only_with_the_isotache_yield_stress() {
    let (a, b, c, ocr0) = (0.02, 0.2, 0.01, 1.5);
    let times = [0.0, 1e3, 1e5];
    let run = |rule: YieldStress| {
        // permeable enough that creep builds no pore pressure
        let mut m = column(clay(c, 1e4, Precon::Ocr(ocr0)));
        m.yield_stress = rule;
        profiles(&mut m, &times)
    };
    let (aged, plain) = (run(YieldStress::Isotache), run(YieldStress::MaxStress));
    let t_eq = ocr0.powf((b - a) / c);
    for (i, &t) in times.iter().enumerate() {
        let ocr = (t + t_eq).powf(c / (b - a));
        for (x, y) in aged[i].cells.iter().zip(&plain[i].cells) {
            let se = se0(x.z0);
            assert!(close(x.sig_eff, se, 1e-6), "the stress stays constant");
            assert!(close(su(x), S * se * ocr.powf(M), 1e-3), "t={t} z={}: {} vs {}", x.z0, su(x), S * se * ocr.powf(M));
            assert!(close(su(y), S * se * ocr0.powf(M), 1e-6));
            // the rule changes the strength, nothing else
            assert_eq!((x.u, x.sig_eff, x.eps, x.eps_vp), (y.u, y.sig_eff, y.eps, y.eps_vp));
        }
    }
    // a gain of about 20 % in 1e5 days for these parameters
    let gain = su(&aged[2].cells[20]) / su(&aged[0].cells[20]);
    assert!(close(gain, ((1e5 + t_eq) / t_eq).powf(M * c / (b - a)), 1e-3) && gain > 1.15, "{gain}");
}

/// The strength never acts on the calculation: the example section gives
/// the same settlement, time series and cell states, bit for bit, with and
/// without `shansep`, and with either yield stress.
#[test]
fn strength_does_not_change_the_calculation() {
    let run = |shansep: Option<Shansep>, rule: YieldStress| {
        let mut s = example_section();
        for l in &mut s.layers {
            l.soil.shansep = shansep;
        }
        s.yield_stress = rule;
        s.run(&[0.0, 12.0], &[100.0, 1000.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap()
    };
    let base = run(None, YieldStress::MaxStress);
    assert!(base.profiles.iter().flatten().all(|p| p.cells.iter().all(|c| c.su.is_none())));
    for rule in [YieldStress::MaxStress, YieldStress::Isotache] {
        let with = run(Some(Shansep { s: S, m: M }), rule);
        assert_eq!(base.settlement, with.settlement);
        for (a, b) in base.series.iter().flatten().zip(with.series.iter().flatten()) {
            assert_eq!((a.t, a.settlement, a.u_avg, a.u_max), (b.t, b.settlement, b.u_avg, b.u_max));
        }
        for (a, b) in base.profiles.iter().flatten().zip(with.profiles.iter().flatten()) {
            for (x, y) in a.cells.iter().zip(&b.cells) {
                assert_eq!((x.depth, x.u, x.sig_eff, x.eps, x.eps_vp), (y.depth, y.u, y.sig_eff, y.eps, y.eps_vp));
                let su = y.su.unwrap();
                assert!(su.is_finite() && su > 0.0 && y.sig_yield >= y.sig_eff);
            }
        }
    }
}

/// At an output time between two steps the strength is interpolated like
/// the other cell values.
#[test]
fn strength_at_an_output_time_lies_between_the_steps() {
    let mut m = column(clay(0.0, 1e-3, Precon::Ocr(1.0)));
    m.add_uniform_load(0.0, 50.0);
    let p = profiles(&mut m, &[30.0, 30.5, 31.0]);
    let mid = |i: usize| su(&p[i].cells[20]);
    assert!(mid(0) < mid(1) && mid(1) < mid(2));
}
