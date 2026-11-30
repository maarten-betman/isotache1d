//! Residual settlement as a design target.
//!
//! The `[design]` table of a case gives a period and the most settlement
//! allowed in it. `residual` computes that settlement. `solve` changes
//! one thing in the case file until the largest residual settlement is
//! the allowed one: the spacing of the drains, the time they are
//! installed, the level of one load with `level` (the surcharge), or a
//! delay of everything from one load on (the waiting period before it).
//! Every trial reads the changed case anew, so loads with `level` are
//! fitted again for it.

use crate::input::{Case, Design};
use crate::CliError;
use isotache1d::Error;
use toml::{Table, Value};

/// `solve` stops when the residual settlement is this close to its target [m].
pub const RESIDUAL_TOLERANCE: f64 = 1e-3;
const MAX_TRIALS: usize = 30;

fn invalid(msg: String) -> CliError {
    CliError::Model(Error::InvalidInput(msg))
}

/// Settlement at one x at the start and the end of the period [m].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ResidualRow {
    pub x: f64,
    pub at_from: f64,
    pub at_to: f64,
}

impl ResidualRow {
    pub fn residual(&self) -> f64 {
        self.at_to - self.at_from
    }
}

fn target(case: &Case) -> Result<&Design, CliError> {
    case.design.as_ref().ok_or_else(|| invalid("the case has no [design] table".into()))
}

/// The settlement in the period of the `[design]` table, per x.
pub fn residual(case: &Case) -> Result<Vec<ResidualRow>, CliError> {
    let d = target(case)?;
    let res = case.section.run_until(&d.xs, &[d.from, d.to], d.to, case.dt0, case.growth, case.dt_max)?;
    Ok(d.xs.iter().zip(&res.settlement).map(|(&x, s)| ResidualRow { x, at_from: s[0], at_to: s[1] }).collect())
}

/// The largest residual settlement of `rows` [m].
pub fn largest(rows: &[ResidualRow]) -> f64 {
    rows.iter().map(ResidualRow::residual).fold(f64::NEG_INFINITY, f64::max)
}

/// What `solve` changes in the case file.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Vary {
    /// `drains.spacing` [m]
    Spacing,
    /// `drains.t_install` [day]
    Install,
    /// The level of the highest points of `level` of the load with this
    /// number (1 is the first `[[load]]` of the file) [m]
    Level(usize),
    /// A delay [day] of every time of the case at or after the start of
    /// the load with this number: the waiting period before it
    Wait(usize),
}

impl Vary {
    pub fn describe(&self) -> String {
        match self {
            Vary::Spacing => "drain spacing [m]".into(),
            Vary::Install => "installation of the drains [day]".into(),
            Vary::Level(n) => format!("level of load {n} [m]"),
            Vary::Wait(n) => format!("delay of load {n} and all after it [day]"),
        }
    }
}

fn number(v: &Value) -> Option<f64> {
    match v {
        Value::Float(f) => Some(*f),
        Value::Integer(i) => Some(*i as f64),
        _ => None,
    }
}

fn table<'a>(case: &'a mut Table, key: &str) -> Result<&'a mut Table, CliError> {
    case.get_mut(key).and_then(Value::as_table_mut).ok_or_else(|| invalid(format!("the case has no [{key}] table")))
}

fn load_mut(case: &mut Table, n: usize) -> Result<&mut Table, CliError> {
    let loads = case.get_mut("load").and_then(Value::as_array_mut).ok_or_else(|| invalid("the case has no loads".into()))?;
    let count = loads.len();
    n.checked_sub(1)
        .and_then(|i| loads.get_mut(i))
        .and_then(Value::as_table_mut)
        .ok_or_else(|| invalid(format!("there is no load {n}: the case has {count} loads, counted from 1")))
}

/// Add `delay` to a time of `t` under `key` when it is at or after `from`.
fn shift(t: &mut Table, key: &str, from: f64, delay: f64) {
    if let Some(v) = t.get_mut(key) {
        if let Some(time) = number(v).filter(|time| *time >= from - 1e-9) {
            *v = Value::Float(time + delay);
        }
    }
}

/// The case file with one thing changed.
pub fn apply(case: &Table, vary: Vary, value: f64) -> Result<Table, CliError> {
    let mut out = case.clone();
    match vary {
        Vary::Spacing => {
            table(&mut out, "drains")?.insert("spacing".into(), Value::Float(value));
        }
        Vary::Install => {
            table(&mut out, "drains")?.insert("t_install".into(), Value::Float(value));
        }
        Vary::Level(n) => {
            let load = load_mut(&mut out, n)?;
            let points = load.get_mut("level").and_then(Value::as_array_mut).ok_or_else(|| invalid(format!("load {n} has no `level`")))?;
            let levels: Vec<f64> = points.iter().filter_map(|p| p.as_array().and_then(|p| p.get(1)).and_then(number)).collect();
            if levels.len() != points.len() || levels.is_empty() {
                return Err(invalid(format!("load {n}: `level` must be points of [x, level]")));
            }
            let top = levels.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let below = levels.iter().cloned().filter(|y| *y < top - 1e-9).fold(f64::NEG_INFINITY, f64::max);
            if value <= below {
                return Err(invalid(format!("load {n}: a level of {value} is not above the other points of its `level` ({below})")));
            }
            for (p, y) in points.iter_mut().zip(&levels) {
                if *y >= top - 1e-9 {
                    if let Some(p) = p.as_array_mut() {
                        p[1] = Value::Float(value);
                    }
                }
            }
        }
        Vary::Wait(n) => {
            let start = load_mut(&mut out, n)?.get("time").and_then(number).ok_or_else(|| invalid(format!("load {n} has no time")))?;
            if let Some(loads) = out.get_mut("load").and_then(Value::as_array_mut) {
                for load in loads.iter_mut().filter_map(Value::as_table_mut) {
                    // a load that starts earlier keeps its placement; the time its level holds moves
                    if load.get("time").and_then(number).is_some_and(|t| t >= start - 1e-9) {
                        shift(load, "time", start, value);
                        shift(load, "t_end", start, value);
                    }
                    shift(load, "level_at", start, value);
                }
            }
            for (name, keys) in [
                ("design", &["residual_from", "residual_to"][..]),
                ("settings", &["t_end"][..]),
                ("drains", &["t_install", "t_vacuum_start", "t_vacuum_end"][..]),
            ] {
                if let Some(t) = out.get_mut(name).and_then(Value::as_table_mut) {
                    for key in keys {
                        shift(t, key, start, value);
                    }
                }
            }
            if let Some(times) = out.get_mut("output").and_then(Value::as_table_mut).and_then(|o| o.get_mut("times")).and_then(Value::as_array_mut) {
                for v in times.iter_mut() {
                    if let Some(time) = number(v).filter(|time| *time >= start - 1e-9) {
                        *v = Value::Float(time + value);
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The case of a case file as a table.
pub fn read(case: &Table) -> Result<Case, CliError> {
    Case::from_toml(&case.to_string())
}

/// Largest residual settlement of the case with `vary` at `value` [m].
pub fn trial(case: &Table, vary: Vary, value: f64) -> Result<f64, CliError> {
    Ok(largest(&residual(&read(&apply(case, vary, value)?)?)?))
}

/// Result of `solve`.
#[derive(Clone, Debug)]
pub struct Solution {
    /// The value at which the largest residual settlement is the allowed
    /// one; `None` when it is above or below it over the whole interval.
    pub value: Option<f64>,
    /// every trial in the order it was made: (value, largest residual settlement)
    pub trials: Vec<(f64, f64)>,
    /// the allowed residual settlement [m]
    pub max: f64,
}

/// The value of `vary` between `lo` and `hi` at which the largest
/// residual settlement of the case is the allowed one.
///
/// The two ends are tried first. If the target lies between their
/// results, the interval is halved (with a step of false position in
/// between) until the residual settlement is within
/// `RESIDUAL_TOLERANCE` of the target. The residual settlement is taken
/// to change one way over the interval.
pub fn solve(case: &Table, vary: Vary, lo: f64, hi: f64) -> Result<Solution, CliError> {
    if !(lo.is_finite() && hi.is_finite() && lo < hi) {
        return Err(invalid(format!("design: give an interval with min below max, got {lo} and {hi}")));
    }
    let max = target(&read(case)?)?.max;
    let mut trials = Vec::new();
    let miss = |v: f64, trials: &mut Vec<(f64, f64)>| -> Result<f64, CliError> {
        let r = trial(case, vary, v)?;
        trials.push((v, r));
        Ok(r - max)
    };
    let (mut a, mut b) = (lo, hi);
    let (mut fa, mut fb) = (miss(a, &mut trials)?, miss(b, &mut trials)?);
    for (v, f) in [(a, fa), (b, fb)] {
        if f.abs() <= RESIDUAL_TOLERANCE {
            return Ok(Solution { value: Some(v), trials, max });
        }
    }
    if fa * fb > 0.0 {
        return Ok(Solution { value: None, trials, max });
    }
    for n in 0..MAX_TRIALS {
        // false position, and the middle every third step so that the interval keeps shrinking
        let v = if n % 3 == 2 { 0.5 * (a + b) } else { a - fa * (b - a) / (fb - fa) };
        let f = miss(v, &mut trials)?;
        if f.abs() <= RESIDUAL_TOLERANCE || (b - a).abs() <= 1e-9 * (1.0 + a.abs() + b.abs()) {
            return Ok(Solution { value: Some(v), trials, max });
        }
        if f * fa > 0.0 {
            (a, fa) = (v, f);
        } else {
            (b, fb) = (v, f);
        }
    }
    Err(invalid(format!("design: no value found in {MAX_TRIALS} trials; the residual settlement does not change smoothly with the {}", vary.describe())))
}
