//! Result files and the settlement table.
//!
//! - `settlement.csv`              settlement [m], one row per x, one column per time
//! - `timeseries_x<x>.csv`         every time step of one vertical
//! - `profile_x<x>_t<t>.csv`       all cells of one vertical at one output time; with `shansep` on a
//!   soil also the yield stress and the undrained shear strength
//! - `state_t<t>.csv`              with `output.state`: all cells of all verticals at one output time,
//!   with the load, for a calculation that continues from this one
//! - `state_step<t>_before.csv`, `state_step<t>_after.csv`   the same just before and after the load step at `<t>`
//! - `montecarlo.csv`              P5, P50 and P95 of settlement per x and time (`isotache mc`)
//! - `fit_residuals.csv`           measured and computed settlement per reading (`isotache fit`)

use crate::design::{largest, ResidualRow, Solution, Vary};
use crate::input::Design;
use crate::CliError;
use isotache1d::{DarcyFromCv, LevelFit, McResult, Section, SectionResult, SectionState, Side};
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

/// With `strength` two more columns: the yield stress, and the undrained
/// shear strength (empty for a soil without `shansep`).
fn profile_csv(res: &SectionResult, ix: usize, it: usize, strength: bool) -> String {
    let mut out = String::from("z0_m,depth_m,u_kPa,sig_eff_kPa,eps,eps_vp");
    out.push_str(if strength { ",sig_yield_kPa,su_kPa\n" } else { "\n" });
    for c in &res.profiles[ix][it].cells {
        let _ = write!(out, "{:.4},{:.4},{:.3},{:.3},{:.6},{:.6}", c.z0, c.depth, c.u, c.sig_eff, c.eps, c.eps_vp);
        if strength {
            let _ = write!(out, ",{:.3},", c.sig_yield);
            if let Some(su) = c.su {
                let _ = write!(out, "{su:.3}");
            }
        }
        out.push('\n');
    }
    out
}

/// True when a soil of the case has `shansep`: the profile files then get
/// the strength columns. Without it the files are as they always were.
fn has_strength(res: &SectionResult) -> bool {
    res.profiles.iter().flatten().any(|p| p.cells.iter().any(|c| c.su.is_some()))
}

fn write(path: PathBuf, text: String, written: &mut Vec<PathBuf>) -> Result<(), CliError> {
    std::fs::write(&path, text).map_err(|source| CliError::Io { path: path.clone(), source })?;
    written.push(path);
    Ok(())
}

/// Write all result files into `dir` (created if needed). Returns the
/// paths written.
/// Report of `isotache darcy-from-cv`: per layer of the vertical at `x`
/// the Darcy keys that give the consolidation coefficient of the case.
pub fn darcy_from_cv_report(x: f64, rows: &[DarcyFromCv]) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "vertical at x = {x} m: Darcy parameters for the cv and ch of each layer");
    let _ = writeln!(
        out,
        "{:<14}{:>14}{:>10}{:>10}{:>12}{:>12}{:>8}{:>24}",
        "soil", "depth [m]", "s' [kPa]", "s'p [kPa]", "kv [m/d]", "kh [m/d]", "ck", "kv top .. base [m/d]"
    );
    for r in rows {
        let depth = format!("{:.2}-{:.2}", r.z_top, r.z_base);
        let range = format!("{:.3e} .. {:.3e}", r.kv_top, r.kv_base);
        let _ = writeln!(
            out,
            "{:<14}{:>14}{:>10.2}{:>10.2}{:>12.3e}{:>12.3e}{:>8.4}{:>24}",
            r.soil, depth, r.sig_eff, r.sigp, r.kv, r.kh, r.ck, range
        );
    }
    let _ = writeln!(out, "kv, kh: for the middle of the layer. ck: permeability strain modulus.");
    let _ = writeln!(out, "With these keys and consolidation = \"darcy\" the layer has its cv during virgin compression.");
    for r in rows.iter().filter(|r| r.ck_rejected) {
        let _ = writeln!(
            out,
            "note: soil '{}' lies at the surface and has ocr or t_age; ck is not accepted there. Give pop instead.",
            r.soil
        );
    }
    out
}

pub fn write_all(dir: &Path, res: &SectionResult) -> Result<Vec<PathBuf>, CliError> {
    std::fs::create_dir_all(dir).map_err(|source| CliError::Io { path: dir.to_path_buf(), source })?;
    let mut written = Vec::new();
    let strength = has_strength(res);
    write(dir.join("settlement.csv"), settlement_csv(res), &mut written)?;
    for (ix, x) in res.xs.iter().enumerate() {
        write(dir.join(format!("timeseries_x{x}.csv")), timeseries_csv(res, ix), &mut written)?;
        for (it, t) in res.times.iter().enumerate() {
            write(dir.join(format!("profile_x{x}_t{t}.csv")), profile_csv(res, ix, it, strength), &mut written)?;
        }
    }
    Ok(written)
}

/// Header of the state files.
pub const STATE_HEADER: &str = "x_m,surface_m,t_day,load_kPa,fill_m,layer,soil,z0_m,depth_m,y_m,u_hydro_kPa,u_kPa,\
sig_tot_kPa,sig_eff_kPa,eps,eps_vp,sig_yield_kPa,su_kPa";

/// A soil name as a CSV field: in quotes when it has a comma or a quote.
fn csv_text(name: &str) -> String {
    if name.contains([',', '"', '\n']) {
        format!("\"{}\"", name.replace('"', "\"\""))
    } else {
        name.to_string()
    }
}

/// One row per cell, verticals in the order of `output.xs`, cells from top
/// to bottom. Numbers are written in full, so that reading the file gives
/// the values of the run. `su` is empty for a soil without `shansep`.
pub fn state_csv(section: &Section, state: &SectionState) -> String {
    let mut out = String::from(STATE_HEADER);
    out.push('\n');
    for v in &state.verticals {
        for c in &v.cells {
            let soil = section.layers.get(c.layer).map_or("", |l| l.soil.name.as_str());
            let _ = write!(
                out,
                "{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},",
                v.x,
                v.surface,
                v.t,
                v.load,
                v.fill_height,
                c.layer,
                csv_text(soil),
                c.z0,
                c.depth,
                v.surface - c.depth,
                c.u_hydro,
                c.u,
                c.sig_tot,
                c.sig_eff,
                c.eps,
                c.eps_vp,
                c.sig_yield
            );
            if let Some(su) = c.su {
                let _ = write!(out, "{su}");
            }
            out.push('\n');
        }
    }
    out
}

/// Write the state files into `dir`: one per output time and two per load
/// step. `section` must be the section of `res`. Returns the paths written.
pub fn write_states(dir: &Path, section: &Section, res: &SectionResult) -> Result<Vec<PathBuf>, CliError> {
    std::fs::create_dir_all(dir).map_err(|source| CliError::Io { path: dir.to_path_buf(), source })?;
    let mut written = Vec::new();
    for (it, t) in res.times.iter().enumerate() {
        if let Some(state) = res.state(section, it) {
            write(dir.join(format!("state_t{t}.csv")), state_csv(section, &state), &mut written)?;
        }
    }
    for (i, t) in res.load_step_times().iter().enumerate() {
        for (side, name) in [(Side::Before, "before"), (Side::After, "after")] {
            if let Some(state) = res.load_step_state(section, i, side) {
                write(dir.join(format!("state_step{t}_{name}.csv")), state_csv(section, &state), &mut written)?;
            }
        }
    }
    Ok(written)
}

/// Fitted values, residual RMS and parameter correlation as text.
pub fn fit_report(res: &FitResult, n_obs: usize) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "{:<12}{:<18}{:>10}{:>12}", "soil", "parameter", "start", "fitted");
    for ((p, v), no_effect) in res.params.iter().zip(&res.values).zip(&res.no_effect) {
        let _ = writeln!(out, "{:<12}{:<18}{:>10.3}{:>12.4}", p.soil, p.kind.label(), p.start, v);
        if *no_effect {
            let _ = writeln!(out, "{:<12}  ^ no effect on the readings: not fitted", "");
        } else if (v - p.lower).abs() < 1e-9 * (1.0 + p.lower.abs()) || (v - p.upper).abs() < 1e-9 * (1.0 + p.upper.abs()) {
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

/// P5, P50 and P95 of settlement per time, and of the residual settlement.
pub fn monte_carlo_report(res: &McResult, residual: Option<(f64, f64)>) -> String {
    let mut out = String::new();
    let mut block = |title: String, column: &dyn Fn(usize) -> isotache1d::Percentiles| {
        let _ = writeln!(out, "{title}");
        let _ = writeln!(out, "{:>8}{:>10}{:>10}{:>10}", "x [m]", "P5", "P50", "P95");
        for (ix, x) in res.xs.iter().enumerate() {
            let p = column(ix);
            let _ = writeln!(out, "{x:>8.1}{:>10.3}{:>10.3}{:>10.3}", p.p5, p.p50, p.p95);
        }
        out.push('\n');
    };
    for (it, t) in res.times.iter().enumerate() {
        block(format!("settlement [m] at {t} days"), &|ix| res.settlement[ix][it]);
    }
    if let (Some(r), Some((t1, t2))) = (&res.residual, residual) {
        block(format!("residual settlement [m] between {t1} and {t2} days"), &|ix| r[ix]);
    }
    let _ = writeln!(out, "{} realisations", res.realisations);
    if res.clamped > 0 {
        let _ = writeln!(
            out,
            "in {} of them b or POP was held at its limit (b just above a, POP at 0): the variation is wide",
            res.clamped
        );
    }
    out
}

/// One row per x and quantity: `what` is the output time in days, or
/// `residual`.
pub fn write_monte_carlo(dir: &Path, res: &McResult) -> Result<PathBuf, CliError> {
    std::fs::create_dir_all(dir).map_err(|source| CliError::Io { path: dir.to_path_buf(), source })?;
    let mut text = String::from("x_m,t_day,p5_m,p50_m,p95_m\n");
    for (ix, x) in res.xs.iter().enumerate() {
        for (t, p) in res.times.iter().zip(&res.settlement[ix]) {
            let _ = writeln!(text, "{x},{t},{:.5},{:.5},{:.5}", p.p5, p.p50, p.p95);
        }
        if let Some(r) = &res.residual {
            let _ = writeln!(text, "{x},residual,{:.5},{:.5},{:.5}", r[ix].p5, r[ix].p50, r[ix].p95);
        }
    }
    let mut written = Vec::new();
    write(dir.join("montecarlo.csv"), text, &mut written)?;
    Ok(written.remove(0))
}

/// The fit of the loads with `level`: a summary per stage as comments,
/// then the loads it found as `[[load]]` tables. Pasted into the case
/// file in place of the loads with `level`, they give the same run
/// without the fit.
pub fn levels_report(fit: &LevelFit) -> String {
    let mut out = format!(
        "# {} runs of the settlement model; the settlement changed {:.4} m in the last one\n",
        fit.runs, fit.change
    );
    for (k, (thick, settled)) in fit.thickness.iter().zip(&fit.settlement).enumerate() {
        let max = |v: &[f64]| v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let _ = writeln!(
            out,
            "# stage {}: fill up to {:.3} m thick, on ground that has settled up to {:.3} m when the level holds",
            k + 1,
            max(thick),
            max(settled)
        );
    }
    for (k, loads) in fit.stage_loads.iter().enumerate() {
        for l in loads {
            let _ = writeln!(out, "\n# stage {}, {}\n[[load]]\ntime = {:?}", k + 1, if l.fill.is_some() { "fill" } else { "fill placed in water" }, l.time);
            if let Some(t_end) = l.t_end {
                let _ = writeln!(out, "t_end = {t_end:?}");
            }
            let points: Vec<String> = l.points.iter().map(|p| format!("[{:?}, {:?}]", p.0, (p.1 * 1e4).round() / 1e4)).collect();
            let _ = writeln!(out, "points = [{}]", points.join(", "));
            if let Some(f) = l.fill {
                let _ = writeln!(out, "fill = {{ gamma_unsat = {:?}, gamma_sat = {:?} }}", f.gamma_unsat, f.gamma_sat);
            }
        }
    }
    out
}

/// The residual settlement per x against its target.
pub fn residual_report(design: &Design, rows: &[ResidualRow]) -> String {
    let mut out = format!(
        "settlement between day {} and day {} (at most {:.3} m)\n   x [m]  at start [m]    at end [m]  residual [m]\n",
        (design.from * 1e3).round() / 1e3,
        (design.to * 1e3).round() / 1e3,
        design.max
    );
    for r in rows {
        let mark = if r.residual() > design.max { "  too much" } else { "" };
        let _ = writeln!(out, "{:8.1}  {:12.3}  {:12.3}  {:12.3}{mark}", r.x, r.at_from, r.at_to, r.residual());
    }
    let worst = largest(rows);
    let verdict = if worst > design.max { "above" } else { "within" };
    let _ = writeln!(out, "largest: {worst:.3} m, {verdict} the target");
    out
}

/// The trials of `isotache design` and what they led to.
pub fn design_report(vary: Vary, solution: &Solution) -> String {
    let mut out = format!("{:>40}  largest residual settlement [m]\n", vary.describe());
    for (value, residual) in &solution.trials {
        let _ = writeln!(out, "{value:40.4}  {residual:.4}");
    }
    match solution.value {
        Some(v) => {
            let _ = writeln!(out, "\nthe residual settlement is {:.3} m with: {} = {v:.4}", solution.max, vary.describe());
        }
        None => {
            let side = if solution.trials[0].1 > solution.max { "above" } else { "below" };
            let _ = writeln!(out, "\nno value: over the whole interval the residual settlement stays {side} {:.3} m", solution.max);
        }
    }
    out
}
