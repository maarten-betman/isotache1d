//! abc-isotache settlement with PVDs, natural strain and backward Euler.
//!
//! - `column`:  one vertical (multilayer 1D consolidation + creep)
//! - `load`:    strip loads and their stress distribution with depth
//! - `section`: 2D cross-section solved as a row of verticals
//! - `examples`: example cases shared by the binary and the tests
//!
//! Units: m, day, kPa, kN/m3.

pub mod column;
pub mod examples;
pub mod load;
pub mod section;

pub use column::*;
pub use load::{Fill, StripLoad};
pub use section::{DrainZone, Section, SectionLayer, SectionResult};
