//! abc-isotache settlement with PVDs, natural strain and backward Euler.
//!
//! - `column`:  one vertical (multilayer 1D consolidation + creep)
//! - `material`: constitutive models (abc-isotache, NEN-Bjerrum) behind a trait
//! - `montecarlo`: seeded Monte Carlo over soil parameters
//! - `load`:    strip loads and their stress distribution with depth
//! - `section`: 2D cross-section solved as a row of verticals
//! - `error`:   the error type; nothing here panics on user input
//! - `examples`: example cases shared by the binary and the tests
//!
//! Units: m, day, kPa, kN/m3.

pub mod column;
pub mod error;
pub mod examples;
pub mod levels;
pub mod load;
pub mod material;
pub mod montecarlo;
pub mod section;

pub use column::*;
pub use error::Error;
pub use levels::{fit_levels, LevelFit, LevelOptions, LevelStage};
pub use load::{Fill, StripLoad};
pub use material::{AbcIsotache, Constitutive, Increment, Material, MaterialState, NenBjerrum, Shansep};
pub use montecarlo::{monte_carlo, McResult, MonteCarlo, Percentiles, Variation};
pub use section::{DarcyFromCv, DrainZone, Section, SectionLayer, SectionResult, SectionState, Side, VerticalState};
