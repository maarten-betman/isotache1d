//! Command line front end of the isotache1d settlement model.
//!
//! - `input`:  the TOML case file and its conversion to core types
//! - `design`: the residual settlement of a case and the value of one
//!   variable that brings it to its target
//! - `output`: CSV files, the settlement table and the fit report
//! - `plates`: settlement plate readings for `isotache fit`
//!
//! serde, toml and clap live here; the solver core has no dependencies.

pub mod design;
pub mod input;
pub mod output;
pub mod plates;

pub use input::Case;

use std::fmt;
use std::path::PathBuf;

#[derive(Debug)]
pub enum CliError {
    /// A file could not be read or written.
    Io { path: PathBuf, source: std::io::Error },
    /// The case file is not valid TOML or does not follow the schema.
    Parse(String),
    /// The model rejected the input or did not converge.
    Model(isotache1d::Error),
}

impl fmt::Display for CliError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CliError::Io { path, source } => write!(f, "{}: {source}", path.display()),
            CliError::Parse(msg) => write!(f, "cannot read case file: {msg}"),
            CliError::Model(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for CliError {}

impl From<isotache1d::Error> for CliError {
    fn from(e: isotache1d::Error) -> Self {
        CliError::Model(e)
    }
}
