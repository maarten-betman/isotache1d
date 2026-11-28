//! Example: embankment on peat over soft clay over sand.
//!
//! The peat base dips from -2 m on the left to -4 m on the right, so the
//! settlement trough is not symmetric. Two fill stages, drains under the
//! embankment footprint.

use isotache1d::examples::{example_section, EXAMPLE_DT0, EXAMPLE_DT_MAX, EXAMPLE_GROWTH};
use std::fs::File;
use std::io::{BufWriter, Write};

fn main() -> std::io::Result<()> {
    let section = example_section();

    let xs: Vec<f64> = (-6..=6).map(|i| i as f64 * 5.0).collect();
    let times = [90.0, 365.0, 1000.0, 10_000.0];
    let res = section.run(&xs, &times, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX);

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
