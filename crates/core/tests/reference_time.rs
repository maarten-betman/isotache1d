//! The reference time of the creep law (`Section::tau0`) and the
//! preconsolidation by equivalent age (`Precon::Age`), against closed
//! forms.
//!
//! A drained soil at constant effective stress creeps as
//!   eps(t) = c ln(1 + t/t_age)
//! with `t_age` its equivalent age at t = 0. A normally consolidated soil
//! (OCR = 1) has `t_age = tau0`.

use isotache1d::{Bottom, Consolidation, Material, Precon, Section, SectionLayer, Soil, StrainType};

const C: f64 = 0.01;
const THICKNESS: f64 = 2.0;

/// One drained layer without load, linear strain, so that the settlement
/// is the thickness times the creep strain.
fn layer(precon: Precon, tau0: f64) -> Section {
    let soil = Soil {
        name: "clay".into(),
        gamma_unsat: 15.0,
        gamma_sat: 15.0,
        model: Material::abc(0.01, 0.1, C),
        kv: Some(1e3),
        kh: Some(1e3),
        cv: None,
        ch: None,
        ck: None,
        precon,
        shansep: None,
    };
    Section {
        surface: vec![(-1.0, 0.0), (1.0, 0.0)],
        layers: vec![SectionLayer { soil, base: vec![(-1.0, -THICKNESS), (1.0, -THICKNESS)], head_base: None }],
        phreatic_level: 0.0,
        strain: StrainType::Linear,
        consolidation: Consolidation::Darcy,
        bottom: Bottom::Drained,
        drains: None,
        loads: Vec::new(),
        submergence: false,
        ck_natural_strain: false,
        yield_stress: Default::default(),
        dz: 0.25,
        tau0,
    }
}

const TIMES: [f64; 4] = [1.0, 30.0, 1000.0, 10_000.0];

fn settlements(s: &Section) -> Vec<f64> {
    s.run(&[0.0], &TIMES, 1e-3, 1.02, 1e9).unwrap().settlement[0].clone()
}

/// Normally consolidated soil: eps = c ln(1 + t/tau0), for two reference
/// times. The tolerance is that of the unit test `creep` (1%, time step).
#[test]
fn creep_follows_the_reference_time() {
    for tau0 in [1.0, 4.0] {
        let got = settlements(&layer(Precon::Ocr(1.0), tau0));
        for (s, t) in got.iter().zip(TIMES) {
            let exact = THICKNESS * C * (1.0 + t / tau0).ln();
            assert!((s / exact - 1.0).abs() < 0.01, "tau0 = {tau0}, t = {t}: {s} vs {exact}");
        }
    }
}

/// Equivalent age: eps = c ln(1 + t/t_age), whatever the reference time.
#[test]
fn creep_follows_the_equivalent_age() {
    for t_age in [10.0, 3000.0] {
        let one = settlements(&layer(Precon::Age(t_age), 1.0));
        let four = settlements(&layer(Precon::Age(t_age), 4.0));
        for ((s1, s4), t) in one.iter().zip(&four).zip(TIMES) {
            let exact = THICKNESS * C * (1.0 + t / t_age).ln();
            assert!((s1 / exact - 1.0).abs() < 0.01, "t_age = {t_age}, t = {t}: {s1} vs {exact}");
            // the reference time drops out of the result
            assert!((s1 - s4).abs() < 1e-9 * exact, "t_age = {t_age}, t = {t}: {s1} vs {s4}");
        }
    }
}

/// An equivalent age is the overconsolidation ratio (t_age/tau0)^(c/(b-a)).
#[test]
fn equivalent_age_is_an_ocr() {
    let (t_age, tau0) = (200.0f64, 4.0);
    let ocr = (t_age / tau0).powf(C / (0.1 - 0.01));
    let mut by_age = layer(Precon::Age(t_age), tau0);
    let mut by_ocr = layer(Precon::Ocr(ocr), tau0);
    for s in [&mut by_age, &mut by_ocr] {
        s.loads.push(isotache1d::StripLoad::uniform(0.0, -50.0, 50.0, 30.0));
    }
    assert_eq!(settlements(&by_age), settlements(&by_ocr));
}
