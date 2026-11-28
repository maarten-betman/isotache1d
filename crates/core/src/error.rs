//! Errors returned by the model. Nothing in this crate panics on user input.

use std::fmt;

#[derive(Clone, Debug, PartialEq)]
pub enum Error {
    /// The input is outside what the model accepts. The message names the
    /// item and the rule it breaks.
    InvalidInput(String),
    /// The time step was halved down to nothing without Newton converging
    /// in the step that starts at `t` [day].
    NoConvergence { t: f64 },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::InvalidInput(msg) => write!(f, "invalid input: {msg}"),
            Error::NoConvergence { t } => write!(f, "no convergence at t = {t} days"),
        }
    }
}

impl std::error::Error for Error {}

/// `Err(InvalidInput)` unless `ok`. The message is only built on failure.
pub(crate) fn require(ok: bool, msg: impl FnOnce() -> String) -> Result<(), Error> {
    if ok {
        Ok(())
    } else {
        Err(Error::InvalidInput(msg()))
    }
}

/// Finite and strictly positive. NaN fails.
pub(crate) fn positive(v: f64) -> bool {
    v.is_finite() && v > 0.0
}

/// Finite and not negative. NaN fails.
pub(crate) fn non_negative(v: f64) -> bool {
    v.is_finite() && v >= 0.0
}
