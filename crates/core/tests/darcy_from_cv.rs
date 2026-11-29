//! `darcy_from_cv`: the permeability and its change with strain that give
//! the Darcy model a constant coefficient of consolidation (D-Settlement
//! user manual, equation 17.8).
//!
//! Closed form: Davis and Raymond (1965). For a soil with
//! `eps = I ln(s'/s'0)` and a constant `cv`, so with `k` proportional to
//! `1/s'`, the quantity `ln(s'f/s')` follows Terzaghi's linear diffusion
//! equation. With `S(z, Tv)` Terzaghi's series for `u/q`:
//!
//!   s'(z, t) = s'f * (s'0/s'f)^S,   u = s'f - s'
//!
//! The pore pressure is then not Terzaghi's `q S`: for a load of three
//! times the initial stress it is up to a third higher.

use isotache1d::{
    darcy_from_cv, Bottom, Consolidation, Layer, Material, Model, Precon, Section, SectionLayer, Soil, StrainType,
    GAMMA_W,
};
use std::f64::consts::{FRAC_PI_2, LN_10};

/// Terzaghi's series for u/q at depth ratio `zd` from the drained side.
fn series(zd: f64, tv: f64) -> f64 {
    (0..400)
        .map(|k| (2 * k + 1) as f64 * FRAC_PI_2)
        .map(|m| 2.0 / m * (m * zd).sin() * (-m * m * tv).exp())
        .sum()
}

#[test]
fn constant_cv_gives_the_solution_of_davis_and_raymond() {
    let (h, cv, s0, q) = (4.0, 0.02, 50.0, 150.0);
    // without creep the model is elastic with index a; a = b makes the
    // virgin index of the formula the index of the soil
    let b = 0.1;
    let material = Material::abc(b * (1.0 - 1e-9), b, 0.0);
    let (k0, ck) = darcy_from_cv(&material, cv, s0, s0);
    assert!((k0 - b * GAMMA_W * cv / s0).abs() < 1e-15 && (ck - b * LN_10).abs() < 1e-15);

    let soil = Soil {
        name: "clay".into(),
        gamma_unsat: 15.0,
        gamma_sat: 15.0,
        model: material,
        kv: Some(k0),
        kh: Some(k0),
        cv: None,
        ch: None,
        ck: Some(ck),
        // the stress state is set below; ck with OCR is not accepted at the surface
        precon: Precon::Pop(0.0),
        shansep: None,
    };
    let tvs = [0.05, 0.2, 0.6];
    let times: Vec<f64> = tvs.iter().map(|tv| tv * h * h / cv).collect();
    let layers = [Layer { thickness: h, soil }];
    let mut m = Model::new(&layers, 0.0, 0.05, StrainType::Linear, Bottom::Impervious).unwrap();
    for c in &mut m.cells {
        c.sig_tot0 = s0 + c.u_hydro;
        c.sig_eff = s0;
        c.sigp0 = 1e9;
    }
    m.add_uniform_load(0.0, q);
    let (_, profiles) = m.run_profiles(times[2], 1e-3, 1.01, 1e9, &times).unwrap();

    let mut largest_gap_to_terzaghi: f64 = 0.0;
    for (p, tv) in profiles.iter().zip(tvs) {
        for cell in p.cells.iter().step_by(8) {
            let s = series(cell.z0 / h, tv);
            let exact = (s0 + q) * (1.0 - (s0 / (s0 + q)).powf(s));
            assert!((cell.u - exact).abs() < 0.01 * q, "Tv = {tv}, z = {}: u = {} vs {exact}", cell.z0, cell.u);
            largest_gap_to_terzaghi = largest_gap_to_terzaghi.max(exact - q * s);
        }
    }
    // the test tells the two solutions apart
    assert!(largest_gap_to_terzaghi > 0.15 * q, "{largest_gap_to_terzaghi}");
}

/// The section reports the values of the middle of each layer.
#[test]
fn section_reports_darcy_parameters_per_layer() {
    let soil = |name: &str, cv: f64, ch: f64, precon: Precon| Soil {
        name: name.into(),
        gamma_unsat: 15.0,
        gamma_sat: 15.0,
        model: Material::abc(0.02, 0.2, 0.01),
        kv: None,
        kh: None,
        cv: Some(cv),
        ch: Some(ch),
        ck: None,
        precon,
        shansep: None,
    };
    let flat = |y: f64| vec![(-10.0, y), (10.0, y)];
    let mut s = Section {
        surface: flat(0.0),
        layers: vec![
            SectionLayer { soil: soil("top", 0.01, 0.03, Precon::Ocr(1.5)), base: flat(-2.0), head_base: None },
            SectionLayer { soil: soil("deep", 0.004, 0.004, Precon::Pop(20.0)), base: flat(-6.0), head_base: None },
        ],
        phreatic_level: 0.0,
        strain: StrainType::Natural,
        consolidation: Consolidation::Terzaghi,
        bottom: Bottom::Drained,
        drains: None,
        loads: Vec::new(),
        submergence: false,
        ck_natural_strain: false,
        yield_stress: Default::default(),
        dz: 0.5,
        tau0: 1.0,
    };
    let rows = s.darcy_from_cv(0.0).unwrap();
    assert_eq!(rows.len(), 2);
    let buoyant = 15.0 - GAMMA_W;

    let top = &rows[0];
    let (se, sp) = (1.0 * buoyant, 1.5 * buoyant);
    assert!((top.sig_eff - se).abs() < 1e-12 && (top.sigp - sp).abs() < 1e-12);
    // the mean of the two cells next to the middle (z = 0.75 and 1.25 m); k is the same in both with OCR
    let kv = 0.2 * GAMMA_W * 0.01 / (1.5 * 0.75 * buoyant) * 1.5f64.powf(0.1);
    let kv = 0.5 * (kv + kv * 0.75 / 1.25);
    assert!((top.kv / kv - 1.0).abs() < 1e-12, "{} vs {kv}", top.kv);
    assert!((top.kh / top.kv - 3.0).abs() < 1e-12);
    assert!((top.ck - 0.2 * LN_10).abs() < 1e-15);
    assert!(top.ck_rejected && top.kv_top > top.kv && top.kv > top.kv_base);

    let deep = &rows[1];
    assert_eq!((deep.z_top, deep.z_base), (2.0, 6.0));
    assert!((deep.sig_eff - 4.0 * buoyant).abs() < 1e-12 && (deep.sigp - (4.0 * buoyant + 20.0)).abs() < 1e-12);
    assert!(!deep.ck_rejected && (deep.kh - deep.kv).abs() < 1e-18);

    s.consolidation = Consolidation::Darcy;
    assert!(s.darcy_from_cv(0.0).is_err());
}
