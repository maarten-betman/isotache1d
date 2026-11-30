//! What a later calculation (slope stability) takes from a run: the extra
//! values per cell (initial pore pressure, total stress, layer), the state
//! just before and after a load step without interpolation, and the state
//! of a section at one time.

use isotache1d::examples::{example_section, EXAMPLE_DT0, EXAMPLE_DT_MAX, EXAMPLE_GROWTH};
use isotache1d::{
    Bottom, Fill, Layer, Material, Model, Precon, Profile, SectionLayer, Side, Soil, StrainType, StripLoad, GAMMA_W,
};

const GAMMA: f64 = 15.0;
const DT0: f64 = 1e-3;

/// Clay without creep, far below its yield stress, so the response is
/// elastic. With `kv` = 1e-5 m/day the pore pressure in the middle of 4 m
/// does not drain within the times used here.
fn clay() -> Soil {
    Soil {
        name: "clay".into(),
        gamma_unsat: GAMMA,
        gamma_sat: GAMMA,
        model: Material::abc(0.02, 0.2, 0.0),
        kv: Some(1e-5),
        kh: Some(1e-5),
        cv: None,
        ch: None,
        ck: None,
        precon: Precon::Pop(500.0),
        shansep: None,
    }
}

/// 4 m of clay, water table at the surface, drained at both sides.
fn column() -> Model {
    Model::new(&[Layer { thickness: 4.0, soil: clay() }], 0.0, 0.1, StrainType::Linear, Bottom::Drained).unwrap()
}

fn stress_balance(p: &Profile) {
    for c in &p.cells {
        let want = c.sig_tot - c.u_hydro - c.u;
        assert!((c.sig_eff - want).abs() < 1e-9, "t={} z={}: {} against {want}", p.t, c.z0, c.sig_eff);
    }
}

/// Two instant loads, 20 kPa at t = 0 and 30 kPa at t = 100. Undrained,
/// the pore pressure in the middle rises by the load. The state just
/// before a load step does not have the load, the state just after has all
/// of it; a profile asked half a time step after the load step is
/// interpolated and has half of it.
#[test]
fn load_step_states_are_not_interpolated() {
    let (q1, q2, t2) = (20.0, 30.0, 100.0);
    let build = || {
        let mut m = column();
        m.add_uniform_load(0.0, q1);
        m.add_uniform_load(t2, q2);
        m
    };
    let times = [t2 + 0.5 * DT0, 200.0];
    let (recs, profiles, steps) = build().run_load_steps(200.0, DT0, 1.1, 1e9, &times).unwrap();
    assert_eq!(steps.iter().map(|s| s.t).collect::<Vec<_>>(), [0.0, t2]);
    assert_eq!(steps.iter().map(|s| s.before.t).collect::<Vec<_>>(), [0.0, t2]);
    assert_eq!(steps.iter().map(|s| s.after.t).collect::<Vec<_>>(), [DT0, t2 + DT0]);

    let mid = 20;
    for (i, c) in steps[0].before.cells.iter().enumerate() {
        let z = (i as f64 + 0.5) * 0.1;
        assert_eq!(c.layer, 0);
        assert!((c.z0 - z).abs() < 1e-12);
        assert!((c.u_hydro - GAMMA_W * z).abs() < 1e-12);
        assert!((c.sig_tot - GAMMA * z).abs() < 1e-12);
        assert_eq!(c.u, 0.0);
    }
    let z = steps[0].before.cells[mid].z0;
    let (b0, a0, b1, a1) = (
        &steps[0].before.cells[mid],
        &steps[0].after.cells[mid],
        &steps[1].before.cells[mid],
        &steps[1].after.cells[mid],
    );
    assert!((a0.sig_tot - (GAMMA * z + q1)).abs() < 1e-12);
    assert!((a0.u - q1).abs() < 1e-6, "u = {} right after the first load", a0.u);
    assert!((a0.sig_eff - b0.sig_eff).abs() < 1e-6);
    assert!((b1.sig_tot - (GAMMA * z + q1)).abs() < 1e-12);
    assert!((a1.sig_tot - (GAMMA * z + q1 + q2)).abs() < 1e-12);
    assert!((a1.u - b1.u - q2).abs() < 1e-6, "u rises by {} at the second load", a1.u - b1.u);
    // the interpolated profile smears the step
    let half = &profiles[0].cells[mid];
    assert!((half.u - b1.u - 0.5 * q2).abs() < 1e-6);
    assert!((half.sig_tot - b1.sig_tot - 0.5 * q2).abs() < 1e-9);

    for s in &steps {
        stress_balance(&s.before);
        stress_balance(&s.after);
    }
    profiles.iter().for_each(stress_balance);

    // asking for the load steps changes nothing
    let (recs_plain, profiles_plain) = build().run_profiles(200.0, DT0, 1.1, 1e9, &times).unwrap();
    assert_eq!(profiles, profiles_plain);
    assert_eq!(recs.len(), recs_plain.len());
    for (a, b) in recs.iter().zip(&recs_plain) {
        assert_eq!((a.t, a.settlement, a.u_max, a.u_avg), (b.t, b.settlement, b.u_max, b.u_avg));
    }
}

/// A ramp from 10 to 20 days: load steps at its start and its end. The
/// first step of a ramp is 1/20 of its duration at most, here `DT0`, and
/// carries that part of the load.
#[test]
fn a_ramp_has_a_load_step_at_its_start_and_its_end() {
    let q = 40.0;
    let mut m = column();
    m.add_uniform_ramp(10.0, 20.0, q);
    let (_, _, steps) = m.run_load_steps(30.0, DT0, 1.1, 1e9, &[]).unwrap();
    assert_eq!(steps.iter().map(|s| s.t).collect::<Vec<_>>(), [10.0, 20.0]);
    let mid = 20;
    let z = steps[0].before.cells[mid].z0;
    assert!((steps[0].before.cells[mid].sig_tot - GAMMA * z).abs() < 1e-12);
    let part = q * (steps[0].after.t - 10.0) / 10.0;
    assert!((steps[0].after.cells[mid].sig_tot - GAMMA * z - part).abs() < 1e-9);
    assert!((steps[1].before.cells[mid].sig_tot - GAMMA * z - q).abs() < 1e-9);
    assert!((steps[1].after.cells[mid].sig_tot - GAMMA * z - q).abs() < 1e-9);
    // a stage that ends at the end time is no load step of this run
    let mut m = column();
    m.add_uniform_ramp(10.0, 20.0, q);
    assert_eq!(m.run_load_steps(20.0, DT0, 1.1, 1e9, &[]).unwrap().2.len(), 1);
}

/// Fill on a water table at the surface: what settles below the water
/// loses `gamma_unsat - gamma_sat + gamma_w` per metre. The total stress
/// of the cells is the initial stress plus the load minus that relief.
#[test]
fn total_stress_has_the_relief_by_submergence() {
    let (q, fill) = (60.0, Fill { gamma_unsat: 18.0, gamma_sat: 20.0 });
    let mut soil = clay();
    soil.precon = Precon::Pop(5.0);
    soil.kv = Some(1e-3);
    let mut m = Model::new(&[Layer { thickness: 4.0, soil }], 0.0, 0.1, StrainType::Linear, Bottom::Drained).unwrap();
    m.submergence = true;
    m.add_uniform_fill(0.0, 0.0, q, fill);
    let (recs, profiles) = m.run_profiles(1e4, DT0, 1.1, 1e9, &[1e4]).unwrap();
    let settlement = recs[recs.len() - 1].settlement;
    assert!(settlement > 0.1 && settlement < q / fill.gamma_unsat, "settlement {settlement}");
    let relief = (fill.gamma_unsat - fill.gamma_sat + GAMMA_W) * settlement;
    for c in &profiles[0].cells {
        let want = GAMMA * c.z0 + q - relief;
        assert!((c.sig_tot - want).abs() < 1e-6 * want, "z={}: {} against {want}", c.z0, c.sig_tot);
    }
    stress_balance(&profiles[0]);
}

/// The example section with a sand layer that is only there right of
/// x = 0. The layer of a cell is the index
/// in the layers of the section, also where a layer is missing.
#[test]
fn cells_name_the_layer_of_the_section() {
    let mut s = example_section();
    s.drains = None;
    let mut sand = s.layers[1].soil.clone();
    sand.name = "sand".into();
    // between peat and clay: nothing left of x = 0, 1 m at x = 40
    let base = vec![(-40.0, -2.0), (0.0, -3.0), (40.0, -5.0)];
    s.layers.insert(1, SectionLayer { soil: sand, base, head_base: None });
    let res = s.run(&[-20.0, 20.0], &[100.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap();
    let layers = |ix: usize| {
        let mut l: Vec<usize> = res.profiles[ix][0].cells.iter().map(|c| c.layer).collect();
        l.dedup();
        l
    };
    assert_eq!(layers(0), [0, 2]);
    assert_eq!(layers(1), [0, 1, 2]);
    // x = 20: peat to -3.5, sand to -4, clay to -10
    for c in &res.profiles[1][0].cells {
        let y = -c.z0;
        let want = if y > -3.5 { 0 } else if y > -4.0 { 1 } else { 2 };
        assert_eq!(c.layer, want, "y = {y}");
        assert!((c.u_hydro - GAMMA_W * (c.z0 - 0.5).max(0.0)).abs() < 1e-9);
    }
    for step in &res.load_steps[0] {
        assert!(step.before.cells.iter().chain(&step.after.cells).all(|c| c.layer == 0 || c.layer == 2));
    }
}

/// The state of the example section: surface, load and cells per vertical
/// at an output time and around the second load (36 kPa at t = 90 on top
/// of 54 kPa), and the fill height of a load that is fill.
#[test]
fn section_state_has_load_and_cells() {
    let mut s = example_section();
    s.surface = vec![(-40.0, 0.5), (40.0, 0.0)];
    s.loads.push(StripLoad::uniform(200.0, -5.0, 5.0, 9.0).ramp_until(300.0).with_fill(18.0, 20.0));
    let xs = [0.0, 9.5, 30.0];
    let res = s.run(&xs, &[50.0, 250.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap();
    // the ramp ends after the run: its end is no load step
    assert_eq!(res.load_step_times(), [0.0, 90.0, 200.0]);

    let st = res.state(&s, 0).unwrap();
    assert_eq!(st.verticals.len(), 3);
    for (v, (&x, q)) in st.verticals.iter().zip(xs.iter().zip([54.0, 27.0, 0.0])) {
        assert_eq!((v.x, v.t), (x, 50.0));
        assert!((v.surface - (0.25 - x / 160.0)).abs() < 1e-12);
        assert!((v.load - q).abs() < 1e-9, "x={x}: load {}", v.load);
        assert_eq!(v.fill_height, 0.0);
    }
    assert_eq!(st.verticals[0].cells, res.profiles[0][0].cells);

    // half of the ramp of fill is in place at t = 250
    let st = res.state(&s, 1).unwrap();
    assert!((st.verticals[0].load - (90.0 + 4.5)).abs() < 1e-9);
    assert!((st.verticals[0].fill_height - 0.25).abs() < 1e-12);
    assert_eq!(st.verticals[2].fill_height, 0.0);
    assert!(res.state(&s, 2).is_none());

    let before = res.load_step_state(&s, 1, Side::Before).unwrap();
    let after = res.load_step_state(&s, 1, Side::After).unwrap();
    assert_eq!(before.verticals[0].t, 90.0);
    assert_eq!(after.verticals[0].t, 90.0 + EXAMPLE_DT0);
    assert!((before.verticals[0].load - 54.0).abs() < 1e-9);
    assert!((after.verticals[0].load - 90.0).abs() < 1e-9);
    assert_eq!(after.verticals[1].cells, res.load_steps[1][1].after.cells);
    // right under the load the total stress of the top cell rises by all of it
    let (b, a) = (&before.verticals[0].cells[0], &after.verticals[0].cells[0]);
    assert!((a.sig_tot - b.sig_tot - 36.0).abs() < 1e-3, "rise {}", a.sig_tot - b.sig_tot);
    assert!(res.load_step_state(&s, 3, Side::After).is_none());
}
