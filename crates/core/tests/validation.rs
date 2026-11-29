//! Bad input gives `Error::InvalidInput`, never a panic. One case per rule.

use isotache1d::examples::{example_section, EXAMPLE_DT0, EXAMPLE_DT_MAX, EXAMPLE_GROWTH};
use isotache1d::{AbcIsotache, Bottom, Consolidation, Error, Layer, Material, Model, Section, StrainType};

/// The example section with one thing broken must be rejected with a
/// message that contains `needle`.
fn rejected(needle: &str, spoil: impl FnOnce(&mut Section)) {
    let mut s = example_section();
    spoil(&mut s);
    match s.run(&[0.0], &[100.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX) {
        Err(Error::InvalidInput(msg)) => assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'"),
        other => panic!("expected InvalidInput about '{needle}', got {:?}", other.map(|r| r.settlement)),
    }
}

/// abc parameters of layer `i` of the example.
fn abc(s: &mut Section, i: usize) -> &mut AbcIsotache {
    match &mut s.layers[i].soil.model {
        Material::Abc(m) => m,
        other => panic!("the example uses abc, found {other:?}"),
    }
}

fn pvd(s: &mut Section) -> &mut isotache1d::Pvd {
    &mut s.drains.as_mut().unwrap().pvd
}

#[test]
fn example_is_valid() {
    assert_eq!(example_section().validate(), Ok(()));
}

#[test]
fn soil_a_must_be_positive() {
    rejected("0 < a < b", |s| abc(s, 0).a = 0.0);
}

#[test]
fn soil_a_must_be_below_b() {
    rejected("0 < a < b", |s| abc(s, 1).a = abc(s, 1).b);
}

#[test]
fn soil_c_must_not_be_negative() {
    rejected("c must be >= 0", |s| abc(s, 0).c = -0.01);
}

#[test]
fn nen_bjerrum_parameters_are_checked() {
    let linear = |s: &mut Section| s.strain = StrainType::Linear;
    rejected("linear strain only", |s| s.layers[0].soil.model = Material::nen_bjerrum(0.05, 0.4, 0.02));
    rejected("0 < RR < CR", |s| {
        linear(s);
        s.layers[0].soil.model = Material::nen_bjerrum(0.5, 0.4, 0.02)
    });
    rejected("C_alpha", |s| {
        linear(s);
        s.layers[0].soil.model = Material::nen_bjerrum(0.05, 0.4, -0.02)
    });
    let mut ok = example_section();
    linear(&mut ok);
    ok.layers[0].soil.model = Material::nen_bjerrum(0.05, 0.4, 0.02);
    assert_eq!(ok.validate(), Ok(()));
}

#[test]
fn soil_kv_must_be_positive() {
    rejected("permeabilities", |s| s.layers[0].soil.kv = Some(0.0));
}

#[test]
fn soil_kh_must_be_positive() {
    rejected("permeabilities", |s| s.layers[1].soil.kh = Some(-1e-4));
}

/// The example with Terzaghi consolidation: cv instead of kv and kh.
fn terzaghi_example() -> Section {
    let mut s = example_section();
    s.consolidation = Consolidation::Terzaghi;
    for (l, cv) in s.layers.iter_mut().zip([0.05, 0.004]) {
        l.soil.kv = None;
        l.soil.kh = None;
        l.soil.cv = Some(cv);
    }
    s
}

/// `rejected` for the Terzaghi example.
fn terzaghi_rejected(needle: &str, spoil: impl FnOnce(&mut Section)) {
    let mut s = terzaghi_example();
    spoil(&mut s);
    match s.run(&[0.0], &[100.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX) {
        Err(Error::InvalidInput(msg)) => assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'"),
        other => panic!("expected InvalidInput about '{needle}', got {:?}", other.map(|r| r.settlement)),
    }
}

#[test]
fn terzaghi_example_is_valid() {
    let s = terzaghi_example();
    assert_eq!(s.validate(), Ok(()));
    let res = s.run(&[0.0], &[100.0, 3000.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap();
    assert!(res.settlement[0][0] > 0.1 && res.settlement[0][1] > res.settlement[0][0]);
    assert!(res.u_avg[0][0] > res.u_avg[0][1]);
}

#[test]
fn darcy_needs_kv_and_kh() {
    rejected("kv and kh are required", |s| s.layers[0].soil.kv = None);
    rejected("kv and kh are required", |s| s.layers[1].soil.kh = None);
}

#[test]
fn darcy_rejects_cv_and_ch() {
    rejected("only used with Terzaghi", |s| s.layers[0].soil.cv = Some(0.01));
    rejected("only used with Terzaghi", |s| s.layers[1].soil.ch = Some(0.01));
}

#[test]
fn terzaghi_needs_cv() {
    terzaghi_rejected("cv is required", |s| s.layers[1].soil.cv = None);
    // ch alone does not replace it
    terzaghi_rejected("cv is required", |s| {
        s.layers[1].soil.cv = None;
        s.layers[1].soil.ch = Some(0.01)
    });
}

#[test]
fn soil_cv_must_be_positive() {
    for bad in [0.0, -0.01, f64::NAN, f64::INFINITY] {
        terzaghi_rejected("cv must be positive", |s| s.layers[0].soil.cv = Some(bad));
    }
}

#[test]
fn soil_ch_must_be_positive() {
    for bad in [0.0, -0.01, f64::NAN, f64::INFINITY] {
        terzaghi_rejected("ch must be positive", |s| s.layers[0].soil.ch = Some(bad));
    }
}

#[test]
fn terzaghi_rejects_ck() {
    terzaghi_rejected("ck cannot be used with Terzaghi", |s| s.layers[0].soil.ck = Some(0.5));
}

/// kv sets the storage ratio between layers: for every soil or for none.
#[test]
fn terzaghi_kv_for_all_soils_or_none() {
    terzaghi_rejected("for every soil", |s| s.layers[0].soil.kv = Some(1e-4));
    let mut all = terzaghi_example();
    all.layers[0].soil.kv = Some(1e-4);
    all.layers[1].soil.kv = Some(1e-5);
    assert_eq!(all.validate(), Ok(()));
    // the same rule for a column built directly
    let layers: Vec<Layer> = terzaghi_example().layers.iter().map(|l| Layer { thickness: 2.0, soil: l.soil.clone() }).collect();
    let build = |layers: &[Layer]| {
        Model::with_consolidation(layers, 0.5, 0.1, StrainType::Natural, Bottom::Drained, Consolidation::Terzaghi)
            .map(|_| ())
    };
    assert_eq!(build(&layers), Ok(()));
    let mut mixed = layers.clone();
    mixed[1].soil.kv = Some(1e-5);
    assert!(matches!(build(&mixed), Err(Error::InvalidInput(msg)) if msg.contains("for every soil")));
}

/// What is given must be positive, also where it is optional.
#[test]
fn terzaghi_checks_given_permeabilities() {
    terzaghi_rejected("permeabilities", |s| {
        s.layers[0].soil.kv = Some(-1e-4);
        s.layers[1].soil.kv = Some(1e-4)
    });
    terzaghi_rejected("permeabilities", |s| s.layers[0].soil.kh = Some(0.0));
}

/// Well resistance needs the permeability itself, not only ch.
#[test]
fn terzaghi_well_resistance_needs_kh() {
    terzaghi_rejected("needs kh", |s| pvd(s).qw = Some(50.0));
    let mut ok = terzaghi_example();
    pvd(&mut ok).qw = Some(50.0);
    for l in &mut ok.layers {
        l.soil.kh = Some(1e-4);
    }
    assert!(ok.run(&[0.0], &[100.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).is_ok());
    // outside the drains nothing asks for kh
    let mut outside = terzaghi_example();
    pvd(&mut outside).qw = Some(50.0);
    assert!(outside.run(&[30.0], &[100.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).is_ok());
}

/// A column built for one consolidation model does not run as the other.
#[test]
fn consolidation_is_fixed_when_the_column_is_built() {
    let mut m = example_section().column(0.0).unwrap();
    m.consolidation = Consolidation::Terzaghi;
    assert!(matches!(m.run(100.0, 0.01, 1.15, 250.0), Err(Error::InvalidInput(msg)) if msg.contains("needs cv")));
    let mut m = terzaghi_example().column(0.0).unwrap();
    m.consolidation = Consolidation::Darcy;
    assert!(matches!(m.run(100.0, 0.01, 1.15, 250.0), Err(Error::InvalidInput(msg)) if msg.contains("needs kv and kh")));
}

#[test]
fn soil_unit_weights_must_be_positive() {
    rejected("unit weights", |s| s.layers[0].soil.gamma_unsat = 0.0);
    rejected("unit weights", |s| s.layers[0].soil.gamma_sat = -10.0);
}

#[test]
fn soil_ck_must_be_positive() {
    rejected("ck", |s| s.layers[0].soil.ck = Some(0.0));
}

#[test]
fn soil_precon_must_be_sensible() {
    rejected("POP", |s| s.layers[0].soil.precon = isotache1d::Precon::Pop(-1.0));
    rejected("OCR", |s| s.layers[0].soil.precon = isotache1d::Precon::Ocr(0.9));
}

#[test]
fn nan_is_rejected() {
    rejected("0 < a < b", |s| abc(s, 0).b = f64::NAN);
    rejected("phreatic", |s| s.phreatic_level = f64::NAN);
}

#[test]
fn surface_x_must_not_decrease() {
    rejected("surface", |s| s.surface = vec![(40.0, 0.0), (-40.0, 0.0)]);
}

#[test]
fn layer_base_x_must_not_decrease() {
    rejected("base of layer 'clay'", |s| s.layers[1].base = vec![(0.0, -10.0), (-1.0, -10.0)]);
}

#[test]
fn polyline_must_have_points() {
    rejected("no points", |s| s.surface.clear());
}

#[test]
fn section_must_have_layers() {
    rejected("no layers", |s| s.layers.clear());
}

#[test]
fn vertical_must_meet_soil() {
    // all layer bases above the surface: nothing left at any x
    rejected("no soil at x", |s| s.surface = vec![(-40.0, -20.0), (40.0, -20.0)]);
}

#[test]
fn dz_must_be_positive() {
    rejected("dz", |s| s.dz = 0.0);
}

#[test]
fn dz_must_not_be_absurdly_small() {
    rejected("cells", |s| s.dz = 1e-9);
}

#[test]
fn drain_dw_must_be_positive() {
    rejected("0 < dw <= ds < De", |s| pvd(s).dw = 0.0);
}

#[test]
fn drain_dw_must_not_exceed_ds() {
    rejected("0 < dw <= ds < De", |s| pvd(s).ds = 0.5 * pvd(s).dw);
}

#[test]
fn drain_ds_must_be_below_de() {
    rejected("0 < dw <= ds < De", |s| pvd(s).ds = 2.0);
}

#[test]
fn drain_details_must_be_sensible() {
    rejected("spacing", |s| pvd(s).spacing = 0.0);
    rejected("kh_ks", |s| pvd(s).kh_ks = 0.0);
    rejected("qw", |s| pvd(s).qw = Some(0.0));
    rejected("length", |s| pvd(s).length = -1.0);
    rejected("installation time", |s| pvd(s).t_install = -1.0);
    rejected("vacuum", |s| pvd(s).vacuum = -5.0);
    rejected("x_min <= x_max", |s| s.drains.as_mut().unwrap().x_min = 30.0);
}

#[test]
fn load_time_must_not_be_negative() {
    rejected("time must be >= 0", |s| s.loads[0].time = -1.0);
}

#[test]
fn load_ramp_must_not_end_before_it_starts() {
    rejected("before it starts", |s| s.loads[1] = s.loads[1].clone().ramp_until(30.0));
}

#[test]
fn load_x_must_not_decrease() {
    rejected("x of the points", |s| s.loads[0].points.swap(0, 3));
}

#[test]
fn load_needs_two_points() {
    rejected("two (x, q) points", |s| s.loads[0].points.truncate(1));
}

#[test]
fn fill_unit_weights_must_be_positive() {
    rejected("fill", |s| s.loads[0] = s.loads[0].clone().with_fill(0.0, 20.0));
}

#[test]
fn output_times_must_be_sensible() {
    let s = example_section();
    let run = |times: &[f64]| s.run(&[0.0], times, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX);
    assert!(matches!(run(&[]), Err(Error::InvalidInput(_))));
    assert!(matches!(run(&[0.0]), Err(Error::InvalidInput(_))));
    assert!(matches!(run(&[-1.0, 10.0]), Err(Error::InvalidInput(_))));
    assert!(matches!(s.run_until(&[0.0], &[100.0], 50.0, 0.01, 1.15, 250.0), Err(Error::InvalidInput(_))));
}

#[test]
fn time_grid_must_be_sensible() {
    let s = example_section();
    for (dt0, growth, dt_max) in [(0.0, 1.15, 250.0), (0.01, 0.9, 250.0), (0.01, 1.15, 0.0), (f64::NAN, 1.15, 250.0)] {
        assert!(matches!(s.run(&[0.0], &[100.0], dt0, growth, dt_max), Err(Error::InvalidInput(_))));
    }
}

#[test]
fn x_must_be_finite() {
    assert!(matches!(example_section().column(f64::NAN), Err(Error::InvalidInput(_))));
}

#[test]
fn column_input_is_checked() {
    let soil = example_section().layers[0].soil.clone();
    let layer = |thickness: f64| [Layer { thickness, soil: soil.clone() }];
    let new = |layers: &[Layer], phreatic: f64, dz: f64| {
        Model::new(layers, phreatic, dz, StrainType::Natural, Bottom::Drained).map(|_| ())
    };
    assert_eq!(new(&layer(2.0), 0.5, 0.1), Ok(()));
    assert!(matches!(new(&[], 0.5, 0.1), Err(Error::InvalidInput(_))));
    assert!(matches!(new(&layer(0.0), 0.5, 0.1), Err(Error::InvalidInput(_))));
    assert!(matches!(new(&layer(2.0), -1.0, 0.1), Err(Error::InvalidInput(_))));
    assert!(matches!(new(&layer(2.0), 0.5, -0.1), Err(Error::InvalidInput(_))));

    // loads added straight to a column are checked when it runs
    let mut m = Model::new(&layer(2.0), 0.5, 0.1, StrainType::Natural, Bottom::Drained).unwrap();
    m.add_uniform_ramp(10.0, 5.0, 20.0);
    assert!(matches!(m.run(100.0, 0.01, 1.15, 250.0), Err(Error::InvalidInput(_))));
}

#[test]
fn error_messages_read_well() {
    let mut s = example_section();
    abc(&mut s, 0).a = 0.5;
    let msg = s.validate().unwrap_err().to_string();
    assert_eq!(msg, "invalid input: soil 'peat': need 0 < a < b, got a = 0.5, b = 0.3");
    assert_eq!(Error::NoConvergence { t: 12.5 }.to_string(), "no convergence at t = 12.5 days");
}
