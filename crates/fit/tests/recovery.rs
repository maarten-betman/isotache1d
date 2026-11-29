//! Synthetic recovery: make plate readings with known multipliers, start
//! from the unchanged section and get the multipliers back.

use isotache1d::examples::{example_section, EXAMPLE_DT0, EXAMPLE_DT_MAX, EXAMPLE_GROWTH};
use isotache1d::{Error, Precon, Section};
use isotache_fit::{apply, fit, predict, FitParam, LmOptions, Observation, ParamKind, TimeGrid};

const GRID: TimeGrid = TimeGrid { dt0: EXAMPLE_DT0, growth: EXAMPLE_GROWTH, dt_max: EXAMPLE_DT_MAX };

/// The example, coarser so that the many runs of a fit stay quick.
fn section() -> Section {
    let mut s = example_section();
    s.dz = 0.25;
    s
}

fn peat_params(s: &Section) -> Vec<FitParam> {
    vec![
        FitParam::new(s, "peat", ParamKind::Permeability).unwrap(),
        FitParam::new(s, "peat", ParamKind::Pop).unwrap(),
    ]
}

/// Two plates (centre and slope), 20 readings each between 5 and 1500 days.
fn readings(truth: &Section) -> Vec<Observation> {
    let mut obs = Vec::new();
    for x in [0.0, 10.0] {
        for i in 0..20 {
            let t = 5.0 * (300.0f64).powf(i as f64 / 19.0);
            obs.push(Observation { x, t, settlement: 0.0, weight: 1.0 });
        }
    }
    let computed = predict(truth, &obs, &GRID).unwrap();
    for (o, c) in obs.iter_mut().zip(computed) {
        o.settlement = c;
    }
    obs
}

/// Standard normal numbers from a fixed seed (xorshift + Box-Muller).
struct Gauss(u64);

impl Gauss {
    fn uniform(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    fn next(&mut self) -> f64 {
        let (u1, u2) = (self.uniform(), self.uniform());
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}

/// Permeability x 2 and POP + 5 kPa on the peat, exact readings: recovered
/// within 2%.
#[test]
fn recovers_known_multipliers() {
    let base = section();
    let params = peat_params(&base);
    let truth = apply(&base, &params, &[2.0, 5.0]).unwrap();
    let obs = readings(&truth);

    let res = fit(&base, &obs, &params, &GRID, &LmOptions::default()).unwrap();
    assert!(res.converged, "{res:?}");
    assert!((res.values[0] / 2.0 - 1.0).abs() < 0.02, "k multiplier {}", res.values[0]);
    assert!((res.values[1] / 5.0 - 1.0).abs() < 0.02, "POP shift {}", res.values[1]);
    assert!(res.rms_start > 0.05, "the start must be clearly off, rms {}", res.rms_start);
    assert!(res.rms < 1e-4, "rms {}", res.rms);

    let corr = res.correlation.unwrap();
    assert!((corr[0][0] - 1.0).abs() < 1e-9 && (corr[1][1] - 1.0).abs() < 1e-9);
    assert!((corr[0][1] - corr[1][0]).abs() < 1e-9 && corr[0][1].abs() < 1.0);
}

/// The same with 1 cm of Gaussian noise on every reading: converges and
/// lands within 15%.
#[test]
fn recovers_with_noise() {
    let base = section();
    let params = peat_params(&base);
    let truth = apply(&base, &params, &[2.0, 5.0]).unwrap();
    let mut obs = readings(&truth);
    let mut noise = Gauss(0x2545_F491_4F6C_DD1D);
    for o in &mut obs {
        o.settlement += 0.01 * noise.next();
    }

    let res = fit(&base, &obs, &params, &GRID, &LmOptions::default()).unwrap();
    assert!(res.converged, "{res:?}");
    assert!((res.values[0] / 2.0 - 1.0).abs() < 0.15, "k multiplier {}", res.values[0]);
    assert!((res.values[1] / 5.0 - 1.0).abs() < 0.15, "POP shift {}", res.values[1]);
    // the fit cannot do better than the noise, and should not do much worse
    assert!(res.rms > 0.005 && res.rms < 0.02, "rms {}", res.rms);
}

/// b and c multipliers on the clay, to cover the other two parameter kinds.
#[test]
fn recovers_b_and_c() {
    let base = section();
    let params = vec![
        FitParam::new(&base, "clay", ParamKind::B).unwrap(),
        FitParam::new(&base, "clay", ParamKind::C).unwrap(),
    ];
    let truth = apply(&base, &params, &[1.3, 0.6]).unwrap();
    let obs = readings(&truth);
    let res = fit(&base, &obs, &params, &GRID, &LmOptions::default()).unwrap();
    assert!((res.values[0] / 1.3 - 1.0).abs() < 0.02 && (res.values[1] / 0.6 - 1.0).abs() < 0.02, "{:?}", res.values);
}

/// A weight of zero takes a reading out of the fit.
#[test]
fn zero_weight_ignores_a_reading() {
    let base = section();
    let params = peat_params(&base);
    let truth = apply(&base, &params, &[2.0, 5.0]).unwrap();
    let mut obs = readings(&truth);
    obs[7].settlement += 1.0; // a wild outlier
    obs[7].weight = 0.0;
    let res = fit(&base, &obs, &params, &GRID, &LmOptions::default()).unwrap();
    assert!((res.values[0] / 2.0 - 1.0).abs() < 0.02 && (res.values[1] / 5.0 - 1.0).abs() < 0.02, "{:?}", res.values);
}

#[test]
fn apply_changes_only_the_named_soil() {
    let base = section();
    let params = vec![
        FitParam::new(&base, "peat", ParamKind::Permeability).unwrap(),
        FitParam::new(&base, "peat", ParamKind::Pop).unwrap(),
    ];
    let out = apply(&base, &params, &[2.0, 5.0]).unwrap();
    let (peat0, peat1) = (&base.layers[0].soil, &out.layers[0].soil);
    assert_eq!((peat1.kv, peat1.kh), (peat0.kv.map(|k| 2.0 * k), peat0.kh.map(|k| 2.0 * k)));
    assert!(matches!(peat1.precon, Precon::Pop(p) if p == 15.0));
    assert_eq!(out.layers[1].soil.kv, base.layers[1].soil.kv);
    assert_eq!(out.layers[1].soil.model, base.layers[1].soil.model);
}

/// With Terzaghi consolidation the permeability multiplier acts on cv and
/// ch; a kv that is given moves along, so the storage ratio stays.
#[test]
fn permeability_multiplier_acts_on_cv_with_terzaghi() {
    let mut base = section();
    base.consolidation = isotache1d::Consolidation::Terzaghi;
    for (l, kv) in base.layers.iter_mut().zip([Some(1e-4), Some(2e-5)]) {
        l.soil.kv = kv;
        l.soil.kh = None;
        l.soil.cv = Some(4e-3);
    }
    base.layers[0].soil.ch = Some(8e-3);
    let params = vec![FitParam::new(&base, "peat", ParamKind::Permeability).unwrap()];
    let out = apply(&base, &params, &[2.0]).unwrap();
    let peat = &out.layers[0].soil;
    assert_eq!((peat.cv, peat.ch, peat.kv, peat.kh), (Some(8e-3), Some(1.6e-2), Some(2e-4), None));
    assert_eq!(out.layers[1].soil.cv, Some(4e-3));
    // twice the cv: less excess pore pressure left after 30 days
    let run = |s: &Section| s.run(&[0.0], &[30.0], GRID.dt0, GRID.growth, GRID.dt_max).unwrap().u_avg[0][0];
    assert!(run(&out) < run(&base));
}

#[test]
fn bad_fit_input_is_rejected() {
    let base = section();
    let params = peat_params(&base);
    let obs = readings(&base);
    let opts = LmOptions::default();
    let invalid = |r: Result<_, Error>| matches!(r, Err(Error::InvalidInput(_)));

    assert!(invalid(FitParam::new(&base, "sand", ParamKind::Permeability).map(|_| ())));
    assert!(invalid(fit(&base, &obs, &[], &GRID, &opts).map(|_| ())));
    assert!(invalid(fit(&base, &obs[..1], &params, &GRID, &opts).map(|_| ())));
    let twice = [params[0].clone(), params[0].clone()];
    assert!(invalid(fit(&base, &obs, &twice, &GRID, &opts).map(|_| ())));

    let mut early = obs.clone();
    early[0].t = 0.0;
    assert!(invalid(fit(&base, &early, &params, &GRID, &opts).map(|_| ())));
    let mut negative = obs.clone();
    negative[0].weight = -1.0;
    assert!(invalid(fit(&base, &negative, &params, &GRID, &opts).map(|_| ())));

    let mut bounds = params.clone();
    bounds[0].lower = 0.0; // a multiplier cannot reach zero in log space
    assert!(invalid(fit(&base, &obs, &bounds, &GRID, &opts).map(|_| ())));

    let mut ocr = base.clone();
    ocr.layers[0].soil.precon = Precon::Ocr(1.5);
    assert!(invalid(FitParam::new(&ocr, "peat", ParamKind::Pop).map(|_| ())));
}

/// A soil that lies under no plate (here a crust left of x = -5) does not
/// freeze the fit: the peat is still recovered, and the crust is reported
/// as without effect at its start value.
#[test]
fn soil_under_no_plate_is_left_out() {
    let mut base = section();
    let mut crust = base.layers[0].soil.clone();
    crust.name = "crust".into();
    let layer = isotache1d::SectionLayer { soil: crust, base: vec![(-40.0, -1.0), (-5.0, 0.0), (40.0, 0.0)], head_base: None };
    base.layers.insert(0, layer);
    assert!(base.profile(0.0).len() == 2 && base.profile(-20.0).len() == 3);

    let mut params = vec![FitParam::new(&base, "crust", ParamKind::Permeability).unwrap()];
    params.extend(peat_params(&base));
    let truth = apply(&base, &params, &[1.0, 2.0, 5.0]).unwrap();
    let obs = readings(&truth);

    let res = fit(&base, &obs, &params, &GRID, &LmOptions::default()).unwrap();
    assert!(res.converged && res.iterations > 0, "{res:?}");
    assert_eq!(res.no_effect, [true, false, false]);
    assert_eq!(res.values[0], 1.0);
    assert!((res.values[1] / 2.0 - 1.0).abs() < 0.02, "k multiplier {}", res.values[1]);
    assert!((res.values[2] / 5.0 - 1.0).abs() < 0.02, "POP shift {}", res.values[2]);
    assert!(res.rms < 1e-4, "rms {}", res.rms);

    // with only the crust there is nothing to fit
    let err = fit(&base, &obs, &params[..1], &GRID, &LmOptions::default()).unwrap_err();
    assert!(matches!(&err, Error::InvalidInput(m) if m.contains("none of the parameters")), "{err}");
}
