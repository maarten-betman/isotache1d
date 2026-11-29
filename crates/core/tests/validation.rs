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

/// Several soils with cv and no kv are accepted, with a remark on the equal
/// compressibility that is then assumed. No remark with kv for every soil,
/// with one soil, or with Darcy.
#[test]
fn terzaghi_without_kv_warns_for_several_soils() {
    let s = terzaghi_example();
    let w = s.warnings();
    assert_eq!(w.len(), 1);
    assert!(w[0].contains("equal compressibility") && w[0].contains("kv"), "{}", w[0]);
    assert_eq!(s.validate(), Ok(()));

    let mut with_kv = terzaghi_example();
    for l in &mut with_kv.layers {
        l.soil.kv = Some(1e-4);
    }
    assert!(with_kv.warnings().is_empty());

    let mut one_soil = terzaghi_example();
    one_soil.layers[1].soil = one_soil.layers[0].soil.clone();
    assert!(one_soil.warnings().is_empty());

    assert!(example_section().warnings().is_empty());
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

/// The permeability law on natural strain belongs to `ck`, which the
/// Terzaghi model does not have. With Darcy it is accepted, also with
/// natural strain (where it changes nothing).
#[test]
fn terzaghi_rejects_ck_natural_strain() {
    terzaghi_rejected("ck_natural_strain cannot be used with Terzaghi", |s| s.ck_natural_strain = true);
    let mut s = example_section();
    s.ck_natural_strain = true;
    assert_eq!(s.validate(), Ok(()));
    // the same rule for a column whose consolidation model was changed after it was built
    let mut m = s.column(0.0).unwrap();
    m.consolidation = Consolidation::Terzaghi;
    let err = m.validate().unwrap_err();
    assert!(matches!(&err, Error::InvalidInput(msg) if msg.contains("ck_natural_strain")), "{err}");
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
    // the column checks it too, for drains that are set on it directly
    let mut m = terzaghi_example().column(0.0).unwrap();
    m.pvd.as_mut().unwrap().qw = Some(50.0);
    assert!(matches!(m.validate(), Err(Error::InvalidInput(msg)) if msg.contains("needs kh")));
}

/// The section finds the missing kh without a run, also for a vertical
/// outside the drains: the rule is about the drain zone, not about the
/// verticals that are asked for.
#[test]
fn terzaghi_well_resistance_is_checked_for_the_section() {
    let needs_kh = |s: &Section, soil: &str| match s.validate() {
        Err(Error::InvalidInput(msg)) => {
            assert!(msg.contains("needs kh") && msg.contains(&format!("soil '{soil}'")), "{msg}")
        }
        other => panic!("expected InvalidInput about kh of '{soil}', got {other:?}"),
    };
    let mut s = terzaghi_example();
    pvd(&mut s).qw = Some(50.0);
    needs_kh(&s, "peat");
    assert!(s.run(&[30.0], &[100.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).is_err());
    // without qw, or with Darcy, there is nothing to ask for
    assert_eq!(terzaghi_example().validate(), Ok(()));
    let mut darcy = example_section();
    pvd(&mut darcy).qw = Some(50.0);
    assert_eq!(darcy.validate(), Ok(()));

    // kh for the peat only: the drain reaches the clay, 10 m against a
    // peat base at 2.5 to 3.5 m in the zone
    s.layers[0].soil.kh = Some(1e-3);
    needs_kh(&s, "clay");
    // a drain that ends in the peat does not ask for the kh of the clay
    pvd(&mut s).length = 2.0;
    assert_eq!(s.validate(), Ok(()));
    assert!(s.run(&[0.0], &[100.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).is_ok());
    // the rule is the one of the column: a cell centre above the tip. The
    // peat base is at 2.5 m at x_min = -20, where it is highest; the first
    // clay cell is 0.1 m thick.
    // clay cell is 0.1 m thick, with its centre at 2.55 m.
    pvd(&mut s).length = 2.52;
    assert_eq!(s.validate(), Ok(()));
    pvd(&mut s).length = 2.58;
    needs_kh(&s, "clay");
    assert!(s.run(&[-20.0], &[100.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).is_err());
    // a narrower zone, where the peat is at least 2.75 m thick
    s.drains.as_mut().unwrap().x_min = -10.0;
    assert_eq!(s.validate(), Ok(()));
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

/// `ck` with OCR is rejected in the layer at the surface only: below
/// another layer it is fine, and so is `ck` with POP at the surface.
#[test]
fn ck_with_ocr_is_rejected_at_the_surface() {
    use isotache1d::Precon;
    let needle = "ck cannot be combined with OCR";
    rejected(needle, |s| {
        s.layers[0].soil.ck = Some(0.3);
        s.layers[0].soil.precon = Precon::Ocr(1.3);
    });
    // the clay comes to the surface right of x = 20, away from the vertical that is run
    rejected(needle, |s| {
        s.layers[1].soil.ck = Some(0.3);
        s.layers[1].soil.precon = Precon::Ocr(1.3);
        s.layers[0].base = vec![(-40.0, -2.0), (20.0, 0.0), (40.0, 0.0)];
    });

    let mut s = example_section();
    s.layers[0].soil.ck = Some(0.3);
    s.layers[1].soil.ck = Some(0.3);
    s.layers[1].soil.precon = Precon::Ocr(1.3);
    assert_eq!(s.validate(), Ok(()));

    // a column on its own applies the same rule
    let mut top = s.layers[0].soil.clone();
    top.precon = Precon::Ocr(1.3);
    let column = Model::new(&[Layer { thickness: 2.0, soil: top }], 0.5, 0.1, StrainType::Natural, Bottom::Drained);
    assert!(matches!(column, Err(Error::InvalidInput(msg)) if msg.contains(needle)));
}

/// What the rule above protects: with `ck` and POP in the layer at the
/// surface the settlement converges with the cell size.
#[test]
fn ck_with_pop_converges_with_dz() {
    let settlement = |dz: f64| {
        let mut s = example_section();
        s.layers[0].soil.ck = Some(0.3);
        s.dz = dz;
        s.run(&[0.0], &[10_000.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap().settlement[0][0]
    };
    let (coarse, fine, finer) = (settlement(0.2), settlement(0.1), settlement(0.05));
    assert!((fine / finer - 1.0).abs() < 0.01, "{coarse} {fine} {finer}");
    assert!((fine - finer).abs() < (coarse - fine).abs().max(1e-4), "{coarse} {fine} {finer}");
}

#[test]
fn tau0_must_be_positive() {
    rejected("tau0 must be positive", |s| s.tau0 = 0.0);
    rejected("tau0 must be positive", |s| s.tau0 = f64::NAN);
}

/// An equivalent age must be positive, needs creep, and cannot be below
/// the reference time (that would be an OCR below 1).
#[test]
fn equivalent_age_is_checked() {
    use isotache1d::Precon;
    rejected("equivalent age must be positive", |s| s.layers[0].soil.precon = Precon::Age(0.0));
    rejected("needs creep", |s| {
        abc(s, 0).c = 0.0;
        s.layers[0].soil.precon = Precon::Age(100.0);
    });
    rejected("equivalent age must be >= tau0", |s| {
        s.tau0 = 4.0;
        s.layers[0].soil.precon = Precon::Age(2.0);
    });
    let mut s = example_section();
    s.layers[0].soil.precon = Precon::Age(100.0);
    assert_eq!(s.validate(), Ok(()));
}

/// An equivalent age is an OCR, so the rule for `ck` at the surface holds.
#[test]
fn ck_with_equivalent_age_is_rejected_at_the_surface() {
    rejected("ck cannot be combined with OCR or an equivalent age", |s| {
        s.layers[0].soil.ck = Some(0.3);
        s.layers[0].soil.precon = isotache1d::Precon::Age(100.0);
    });
}

/// The preconsolidation stress of a soil with an equivalent age is set
/// from `tau0` when the column is built; changing `tau0` afterwards is
/// refused. Without such a soil it may be changed.
#[test]
fn tau0_is_fixed_when_a_soil_has_an_equivalent_age() {
    let mut s = example_section();
    let mut m = s.column(0.0).unwrap();
    m.tau0 = 4.0;
    assert!(m.run(10.0, 0.01, 1.15, 250.0).is_ok());

    s.layers[0].soil.precon = isotache1d::Precon::Age(100.0);
    let mut m = s.column(0.0).unwrap();
    m.tau0 = 4.0;
    assert!(
        matches!(m.run(10.0, 0.01, 1.15, 250.0), Err(Error::InvalidInput(msg)) if msg.contains("after the column was built"))
    );
}

#[test]
fn drain_dewatering_must_be_sensible() {
    rejected("water level in the drain", |s| pvd(s).water_depth = Some(-1.0));
    rejected("water_level must be a finite number", |s| s.drains.as_mut().unwrap().water_level = Some(f64::NAN));
    rejected("t_vacuum_start < t_vacuum_end", |s| pvd(s).t_vacuum_start = -1.0);
    rejected("t_vacuum_start < t_vacuum_end", |s| {
        pvd(s).t_vacuum_start = 50.0;
        pvd(s).t_vacuum_end = 50.0;
    });
    rejected("t_vacuum_start < t_vacuum_end", |s| pvd(s).t_vacuum_end = f64::NAN);
}

/// A piezometric level at a layer base must be a number, and one that
/// differs from the water table needs a drained bottom.
#[test]
fn head_base_is_checked() {
    rejected("head_base must be a finite number", |s| s.layers[0].head_base = Some(f64::NAN));
    rejected("needs a drained bottom", |s| {
        s.bottom = Bottom::Impervious;
        s.layers[1].head_base = Some(s.phreatic_level + 1.0);
    });
    let mut s = example_section();
    s.layers[1].head_base = Some(s.phreatic_level + 1.0);
    assert_eq!(s.validate(), Ok(()));
    s.bottom = Bottom::Impervious;
    s.layers[1].head_base = Some(s.phreatic_level);
    assert_eq!(s.validate(), Ok(()));
}

#[test]
fn shansep_parameters_are_checked() {
    use isotache1d::Shansep;
    let set = |s: f64, m: f64| move |sec: &mut Section| sec.layers[0].soil.shansep = Some(Shansep { s, m });
    rejected("shansep s must be positive", set(0.0, 0.8));
    rejected("shansep s must be positive", set(-0.25, 0.8));
    rejected("shansep s must be positive", set(f64::NAN, 0.8));
    rejected("shansep s must be positive", set(f64::INFINITY, 0.8));
    rejected("shansep m must be above 0 and at most 1", set(0.25, 0.0));
    rejected("shansep m must be above 0 and at most 1", set(0.25, 1.01));
    rejected("shansep m must be above 0 and at most 1", set(0.25, f64::NAN));
    // m = 1 is Mesri's su = S * yield stress
    let mut ok = example_section();
    set(0.22, 1.0)(&mut ok);
    assert_eq!(ok.validate(), Ok(()));
}
