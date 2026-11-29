//! Example cases shared by the binary and the regression tests.
//!
//! Soil parameters are illustrative, not site data.

use crate::*;

/// Time grid used with [`example_section`]: first step, growth factor and
/// largest step, all in days.
pub const EXAMPLE_DT0: f64 = 0.01;
pub const EXAMPLE_GROWTH: f64 = 1.15;
pub const EXAMPLE_DT_MAX: f64 = 250.0;

/// Embankment on peat over soft clay over sand.
///
/// The peat base dips from -2 m on the left to -4 m on the right, so the
/// settlement trough is not symmetric. Two fill stages, drains under the
/// embankment footprint.
pub fn example_section() -> Section {
    let ms_to_md = 86400.0;
    let peat = Soil {
        name: "peat".into(),
        gamma_unsat: 10.5,
        gamma_sat: 10.5,
        model: Material::abc(0.03, 0.30, 0.020),
        kv: Some(1e-8 * ms_to_md),
        kh: Some(2e-8 * ms_to_md),
        cv: None,
        ch: None,
        ck: None,
        precon: Precon::Pop(10.0),
        shansep: None,
    };
    let clay = Soil {
        name: "clay".into(),
        gamma_unsat: 15.0,
        gamma_sat: 15.0,
        model: Material::abc(0.012, 0.12, 0.006),
        kv: Some(5e-10 * ms_to_md),
        kh: Some(1e-9 * ms_to_md),
        cv: None,
        ch: None,
        ck: None,
        precon: Precon::Pop(10.0),
        shansep: None,
    };

    Section {
        surface: vec![(-40.0, 0.0), (40.0, 0.0)],
        layers: vec![
            SectionLayer { soil: peat, base: vec![(-40.0, -2.0), (40.0, -4.0)], head_base: None },
            SectionLayer { soil: clay, base: vec![(-40.0, -10.0), (40.0, -10.0)], head_base: None },
        ],
        phreatic_level: -0.5,
        strain: StrainType::Natural,
        bottom: Bottom::Drained,
        drains: Some(DrainZone {
            pvd: Pvd {
                spacing: 1.0,
                pattern: DrainPattern::Triangular,
                dw: 0.066,
                ds: 0.132,
                kh_ks: 2.0,
                qw: None,
                length: 10.0,
                t_install: 0.0,
                vacuum: 0.0, water_depth: None, t_vacuum_start: 0.0, t_vacuum_end: f64::INFINITY,
            },
            x_min: -20.0,
            x_max: 20.0,
            water_level: None,
        }),
        loads: vec![
            // stage 1: 3 m of fill (18 kN/m3), crest 10 m, slopes 1:3
            StripLoad::trapezoid(0.0, -14.0, -5.0, 5.0, 14.0, 54.0),
            // stage 2: 2 m more on the same footprint
            StripLoad::trapezoid(90.0, -14.0, -5.0, 5.0, 14.0, 36.0),
        ],
        submergence: false,
        ck_natural_strain: false,
        yield_stress: YieldStress::MaxStress,
        consolidation: Consolidation::Darcy,
        dz: 0.1,
        tau0: 1.0,
    }
}
