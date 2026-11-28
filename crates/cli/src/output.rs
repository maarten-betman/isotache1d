//! Result files and the settlement table.
//!
//! - `settlement.csv`              settlement [m], one row per x, one column per time
//! - `timeseries_x<x>.csv`         every time step of one vertical
//! - `profile_x<x>_t<t>.csv`       all cells of one vertical at one output time

use crate::CliError;
use isotache1d::SectionResult;
use isotache_fit::{FitResult, Observation};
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

/// Fitted values, residual RMS and parameter correlation as text.
pub fn fit_report(res: &FitResult, n_obs: usize) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "{:<12}{:<18}{:>10}{:>12}", "soil", "parameter", "start", "fitted");
    for (p, v) in res.params.iter().zip(&res.values) {
        let _ = writeln!(out, "{:<12}{:<18}{:>10.3}{:>12.4}", p.soil, p.kind.label(), p.start, v);
        if (v - p.lower).abs() < 1e-9 * (1.0 + p.lower.abs()) || (v - p.upper).abs() < 1e-9 * (1.0 + p.upper.abs()) {
            let _ = writeln!(out, "{:<12}  ^ at its bound ({} to {})", "", p.lower, p.upper);
        }
    }
    let _ = writeln!(out, "\nresidual RMS: {:.4} m, was {:.4} m at the start ({n_obs} readings)", res.rms, res.rms_start);
    let _ = writeln!(
        out,
        "{} after {} steps and {} model runs",
        if res.converged { "converged" } else { "NOT converged" },
        res.iterations,
        res.evaluations
    );
    match &res.correlation {
        Some(corr) => {
            let _ = writeln!(out, "\ncorrelation between the parameters (multipliers in log space):");
            for (i, row) in corr.iter().enumerate() {
                let _ = write!(out, "{:>4}", i + 1);
                for c in row {
                    let _ = write!(out, "{c:>8.3}");
                }
                out.push('\n');
            }
        }
        None => {
            let _ = writeln!(out, "\ncorrelation: not available, the readings cannot tell these parameters apart");
        }
    }
    out
}

/// Measured and computed settlement per reading.
pub fn write_fit_residuals(dir: &Path, obs: &[Observation], res: &FitResult) -> Result<PathBuf, CliError> {
    std::fs::create_dir_all(dir).map_err(|source| CliError::Io { path: dir.to_path_buf(), source })?;
    let mut text = String::from("x_m,t_day,measured_m,computed_m,residual_m,weight\n");
    for (o, c) in obs.iter().zip(&res.computed) {
        let _ = writeln!(text, "{},{},{:.5},{:.5},{:.5},{}", o.x, o.t, o.settlement, c, o.settlement - c, o.weight);
    }
    let mut written = Vec::new();
    write(dir.join("fit_residuals.csv"), text, &mut written)?;
    Ok(written.remove(0))
}
