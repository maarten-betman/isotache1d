//! Result files and the settlement table.
//!
//! - `settlement.csv`              settlement [m], one row per x, one column per time
//! - `timeseries_x<x>.csv`         every time step of one vertical
//! - `profile_x<x>_t<t>.csv`       all cells of one vertical at one output time

use crate::CliError;
use isotache1d::SectionResult;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// Settlement per x and time as a text table.
pub fn settlement_table(res: &SectionResult) -> String {
    let mut out = String::new();
    // writing to a String cannot fail
    let _ = write!(out, "{:>8}", "x [m]");
    for t in &res.times {
        let _ = write!(out, "{:>11}", format!("{t} d"));
    }
    out.push('\n');
    for (x, row) in res.xs.iter().zip(&res.settlement) {
        let _ = write!(out, "{x:>8.1}");
        for s in row {
            let _ = write!(out, "{s:>11.3}");
        }
        out.push('\n');
    }
    out
}

fn settlement_csv(res: &SectionResult) -> String {
    let mut out = String::from("x_m");
    for t in &res.times {
        let _ = write!(out, ",s_{t}d_m");
    }
    out.push('\n');
    for (x, row) in res.xs.iter().zip(&res.settlement) {
        let _ = write!(out, "{x}");
        for s in row {
            let _ = write!(out, ",{s:.5}");
        }
        out.push('\n');
    }
    out
}

fn timeseries_csv(res: &SectionResult, ix: usize) -> String {
    let mut out = String::from("t_day,settlement_m,u_avg_kPa,u_max_kPa\n");
    for r in &res.series[ix] {
        let _ = writeln!(out, "{},{:.5},{:.3},{:.3}", r.t, r.settlement, r.u_avg, r.u_max);
    }
    out
}

fn profile_csv(res: &SectionResult, ix: usize, it: usize) -> String {
    let mut out = String::from("z0_m,depth_m,u_kPa,sig_eff_kPa,eps,eps_vp\n");
    for c in &res.profiles[ix][it].cells {
        let _ = writeln!(out, "{:.4},{:.4},{:.3},{:.3},{:.6},{:.6}", c.z0, c.depth, c.u, c.sig_eff, c.eps, c.eps_vp);
    }
    out
}

fn write(path: PathBuf, text: String, written: &mut Vec<PathBuf>) -> Result<(), CliError> {
    std::fs::write(&path, text).map_err(|source| CliError::Io { path: path.clone(), source })?;
    written.push(path);
    Ok(())
}

/// Write all result files into `dir` (created if needed). Returns the
/// paths written.
pub fn write_all(dir: &Path, res: &SectionResult) -> Result<Vec<PathBuf>, CliError> {
    std::fs::create_dir_all(dir).map_err(|source| CliError::Io { path: dir.to_path_buf(), source })?;
    let mut written = Vec::new();
    write(dir.join("settlement.csv"), settlement_csv(res), &mut written)?;
    for (ix, x) in res.xs.iter().enumerate() {
        write(dir.join(format!("timeseries_x{x}.csv")), timeseries_csv(res, ix), &mut written)?;
        for (it, t) in res.times.iter().enumerate() {
            write(dir.join(format!("profile_x{x}_t{t}.csv")), profile_csv(res, ix, it), &mut written)?;
        }
    }
    Ok(written)
}
