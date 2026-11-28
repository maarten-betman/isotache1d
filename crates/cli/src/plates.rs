//! Settlement plate readings from a CSV file.
//!
//! One reading per line: `x_m, t_day, settlement_m` and optionally a
//! fourth column `weight` (default 1; 0 leaves the reading out of the fit).
//! A header line, empty lines and lines starting with `#` are skipped.

use crate::CliError;
use isotache_fit::Observation;
use std::path::Path;

pub fn load(path: &Path) -> Result<Vec<Observation>, CliError> {
    let text =
        std::fs::read_to_string(path).map_err(|source| CliError::Io { path: path.to_path_buf(), source })?;
    parse(&text)
}

pub fn parse(text: &str) -> Result<Vec<Observation>, CliError> {
    let mut obs = Vec::new();
    let mut header_allowed = true;
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split([',', ';']).map(str::trim).collect();
        let numbers: Result<Vec<f64>, _> = fields.iter().map(|f| f.parse::<f64>()).collect();
        let first = std::mem::replace(&mut header_allowed, false);
        match numbers {
            Ok(v) if v.len() == 3 || v.len() == 4 => obs.push(Observation {
                x: v[0],
                t: v[1],
                settlement: v[2],
                weight: v.get(3).copied().unwrap_or(1.0),
            }),
            // the first line with content may be a header
            Err(_) if first => {}
            _ => {
                return Err(CliError::Parse(format!(
                    "plates file, line {}: expected x_m, t_day, settlement_m[, weight], got '{line}'",
                    i + 1
                )))
            }
        }
    }
    if obs.is_empty() {
        return Err(CliError::Parse("plates file has no readings".into()));
    }
    Ok(obs)
}
