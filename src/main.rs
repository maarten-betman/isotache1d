//! Example: embankment on peat over soft clay over sand.
//!
//! The peat base dips from -2 m on the left to -4 m on the right, so the
//! settlement trough is not symmetric. Two fill stages, drains under the
//! embankment footprint.

use isotache1d::*;
use std::fs::File;
use std::io::{BufWriter, Write};

fn main() -> std::io::Result<()> {
    let ms_to_md = 86400.0;
    let peat = Soil {
        name: "peat",
        gamma_unsat: 10.5,
        gamma_sat: 10.5,
        a: 0.03,
        b: 0.30,
        c: 0.020,
        kv: 1e-8 * ms_to_md,
        kh: 2e-8 * ms_to_md,
        ck: None,
        precon: Precon::Pop(10.0),
    };
    let clay = Soil {
        name: "clay",
        gamma_unsat: 15.0,
        gamma_sat: 15.0,
        a: 0.012,
        b: 0.12,
        c: 0.006,
        kv: 5e-10 * ms_to_md,
        kh: 1e-9 * ms_to_md,
        ck: None,
        precon: Precon::Pop(10.0),
    };

    let section = Section {
        surface: vec![(-40.0, 0.0), (40.0, 0.0)],
        layers: vec![
            SectionLayer { soil: peat, base: vec![(-40.0, -2.0), (40.0, -4.0)] },
            SectionLayer { soil: clay, base: vec![(-40.0, -10.0), (40.0, -10.0)] },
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
                vacuum: 0.0,
            },
            x_min: -20.0,
            x_max: 20.0,
        }),
        loads: vec![
            // stage 1: 3 m of fill (18 kN/m3), crest 10 m, slopes 1:3
            StripLoad::trapezoid(0.0, -14.0, -5.0, 5.0, 14.0, 54.0),
            // stage 2: 2 m more on the same footprint
            StripLoad::trapezoid(90.0, -14.0, -5.0, 5.0, 14.0, 36.0),
        ],
        dz: 0.1,
    };

    let xs: Vec<f64> = (-6..=6).map(|i| i as f64 * 5.0).collect();
    let times = [90.0, 365.0, 1000.0, 10_000.0];
    let res = section.run(&xs, &times, 0.01, 1.15, 250.0);

    print!("{:>7}", "x [m]");
    for t in times {
        print!("{:>10}", format!("{t} d"));
    }
    println!();
    for (ix, x) in res.xs.iter().enumerate() {
        print!("{x:>7.1}");
        for s in &res.settlement[ix] {
            print!("{s:>10.3}");
        }
        println!();
    }

    let mut f = BufWriter::new(File::create("section_settlement.csv")?);
    write!(f, "x_m")?;
    for t in times {
        write!(f, ",s_{t}d_m,u_avg_{t}d_kPa")?;
    }
    writeln!(f)?;
    for (ix, x) in res.xs.iter().enumerate() {
        write!(f, "{x}")?;
        for it in 0..times.len() {
            write!(f, ",{:.5},{:.3}", res.settlement[ix][it], res.u_avg[ix][it])?;
        }
        writeln!(f)?;
    }
    Ok(())
}
