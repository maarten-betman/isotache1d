//! Initial pore pressure that is not hydrostatic: a piezometric level at
//! the base of a layer that differs from the water table
//! (`SectionLayer::head_base`, `Model::with_heads`).
//!
//! Checks against hand calculations:
//! - the initial effective stress is the total stress minus
//!   `gamma_w * (z - piezometric depth)`, linear in a layer;
//! - a column in this state is at rest (it is a steady state);
//! - the drained settlement under a load is the sum of
//!   `h * a ln((s'0 + q)/s'0)` with that initial stress;
//! - a drain pulls the soil towards the water table.

use isotache1d::{
    Bottom, Consolidation, DrainPattern, DrainZone, Material, Precon, Pvd, Section, SectionLayer, Soil, StrainType,
    StripLoad, GAMMA_W,
};

const A: f64 = 0.01;
const GAMMA: f64 = 15.0;

/// Elastic soil (no creep), heavily overconsolidated, so that the strain
/// is `a ln(s'/s'0)`.
fn soil(name: &str, k: f64) -> Soil {
    Soil {
        name: name.into(),
        gamma_unsat: GAMMA,
        gamma_sat: GAMMA,
        model: Material::abc(A, 10.0 * A, 0.0),
        kv: Some(k),
        kh: Some(k),
        cv: None,
        ch: None,
        ck: None,
        precon: Precon::Pop(1e6),
        shansep: None,
    }
}

fn flat(y: f64) -> Vec<(f64, f64)> {
    vec![(-100.0, y), (100.0, y)]
}

/// 2 m of crust, 6 m of clay, 2 m of sand; water table 1 m below the
/// surface; the sand has a piezometric level `artesian` above the water
/// table, and the clay goes linearly from the one to the other.
fn section(artesian: f64) -> Section {
    Section {
        surface: flat(0.0),
        layers: vec![
            SectionLayer { soil: soil("crust", 1e-2), base: flat(-2.0), head_base: None },
            SectionLayer { soil: soil("clay", 1e-4), base: flat(-8.0), head_base: Some(-1.0 + artesian) },
            SectionLayer { soil: soil("sand", 1.0), base: flat(-10.0), head_base: None },
        ],
        phreatic_level: -1.0,
        strain: StrainType::Linear,
        consolidation: Consolidation::Darcy,
        bottom: Bottom::Drained,
        drains: None,
        loads: Vec::new(),
        submergence: false,
        ck_natural_strain: false,
        yield_stress: Default::default(),
        dz: 0.25,
        tau0: 1.0,
    }
}

/// Hand calculation of the initial pore pressure at depth z.
fn pore_pressure(z: f64, artesian: f64) -> f64 {
    let level = if z <= 2.0 {
        1.0
    } else if z <= 8.0 {
        1.0 - artesian * (z - 2.0) / 6.0
    } else {
        1.0 - artesian
    };
    if z <= 1.0 {
        0.0
    } else {
        GAMMA_W * (z - level)
    }
}

#[test]
fn initial_stress_follows_the_piezometric_level() {
    for artesian in [0.0, 1.5, -2.0] {
        let m = section(artesian).column(0.0).unwrap();
        for c in &m.cells {
            let u0 = pore_pressure(c.z0, artesian);
            assert!((c.u_hydro - u0).abs() < 1e-12, "artesian {artesian}, z = {}: {} vs {u0}", c.z0, c.u_hydro);
            assert!((c.sig_eff - (GAMMA * c.z0 - u0)).abs() < 1e-12);
        }
    }
    // a level equal to the water table is the hydrostatic state, to the last bit
    let mut plain = section(0.0);
    plain.layers[1].head_base = None;
    let (a, b) = (section(0.0).column(0.0).unwrap(), plain.column(0.0).unwrap());
    assert!(a.cells.iter().zip(&b.cells).all(|(x, y)| x.u_hydro == y.u_hydro && x.sig_eff == y.sig_eff));
}

/// The initial state is a steady state: nothing happens without a load.
#[test]
fn column_without_load_stays_at_rest() {
    let res = section(1.5).run(&[0.0], &[10.0, 1000.0], 0.01, 1.2, 250.0).unwrap();
    assert!(res.settlement[0].iter().all(|s| s.abs() < 1e-12), "{:?}", res.settlement[0]);
    assert!(res.u_avg[0].iter().all(|u| u.abs() < 1e-9), "{:?}", res.u_avg[0]);
}

/// Drained settlement under a wide load: sum of h a ln((s'0 + q)/s'0).
/// An artesian head lowers the initial stress and so raises the settlement.
#[test]
fn drained_settlement_uses_the_initial_stress() {
    let q = 40.0;
    let mut settled = Vec::new();
    for artesian in [0.0, 1.5] {
        let mut s = section(artesian);
        s.loads.push(StripLoad::uniform(0.0, -1e7, 1e7, q));
        let got = s.run(&[0.0], &[20_000.0], 0.01, 1.2, 1e9).unwrap().settlement[0][0];
        let exact: f64 = (0..40)
            .map(|i| 0.125 + 0.25 * i as f64)
            .map(|z| {
                let s0 = GAMMA * z - pore_pressure(z, artesian);
                0.25 * A * ((s0 + q) / s0).ln()
            })
            .sum();
        assert!((got / exact - 1.0).abs() < 1e-6, "artesian {artesian}: {got} vs {exact}");
        settled.push(got);
    }
    assert!(settled[1] > 1.02 * settled[0], "{settled:?}");
}

/// A drain is at the pressure of the water table. In a thick layer with a
/// higher piezometric level it takes that excess away: far from the layer
/// boundaries the pore pressure ends at the hydrostatic value of the water
/// table.
#[test]
fn drain_pulls_towards_the_water_table() {
    let artesian = 2.0;
    let mut s = section(artesian);
    // one clay layer of 30 m with the level 2 m above the water table over
    // most of it: it rises over the first metre and stays there
    s.layers = vec![
        SectionLayer { soil: soil("top", 1e-4), base: flat(-1.0), head_base: None },
        SectionLayer { soil: soil("rise", 1e-4), base: flat(-2.0), head_base: Some(-1.0 + artesian) },
        SectionLayer { soil: soil("clay", 1e-4), base: flat(-32.0), head_base: None },
    ];
    s.drains = Some(DrainZone {
        pvd: Pvd {
            spacing: 1.0,
            pattern: DrainPattern::Triangular,
            dw: 0.066,
            ds: 0.066,
            kh_ks: 1.0,
            qw: None,
            length: 32.0,
            t_install: 0.0,
            vacuum: 0.0,
            water_depth: None,
            t_vacuum_start: 0.0,
            t_vacuum_end: f64::INFINITY,
        },
        x_min: -10.0,
        x_max: 10.0,
        water_level: None,
    });
    let res = s.run(&[0.0], &[5000.0], 0.01, 1.2, 250.0).unwrap();
    let profile = &res.profiles[0][0];
    // leakage length sqrt(mu De^2/8) = 0.6 m: at 17 m depth the boundaries are far away
    let mid = profile.cells.iter().find(|c| c.z0 > 17.0).unwrap();
    assert!((mid.u + GAMMA_W * artesian).abs() < 0.01 * GAMMA_W * artesian, "u = {} kPa", mid.u);
    assert!(res.settlement[0][0] > 0.0);
}
