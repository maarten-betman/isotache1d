//! Strip loads (plane strain) and load spreading.
//!
//! The vertical stress increase follows from integrating Flamant's line-load
//! solution for a homogeneous elastic half-space over a piecewise-linear
//! load. For a line load p at horizontal distance r and depth z:
//!   sigma_z = (2 p / pi) * z^3 / (r^2 + z^2)^2
//! Each linear segment is integrated in closed form.

use crate::error::{non_negative, positive, require, Error};
use std::f64::consts::PI;

/// Unit weights of a fill [kN/m3], needed to work out how much load is lost
/// when the fill settles below the water table.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Fill {
    pub gamma_unsat: f64,
    pub gamma_sat: f64,
}

impl Fill {
    pub fn validate(&self) -> Result<(), Error> {
        require(positive(self.gamma_unsat) && positive(self.gamma_sat), || {
            format!("fill: unit weights must be positive, got {} and {}", self.gamma_unsat, self.gamma_sat)
        })
    }
}

/// Load in the cross-section: surface pressure q [kPa] as a polyline over x,
/// zero outside the first and last point. Use negative q for unloading.
#[derive(Clone, Debug)]
pub struct StripLoad {
    /// start of placement [day]
    pub time: f64,
    /// end of placement [day]; `None` applies the load instantly at `time`
    pub t_end: Option<f64>,
    /// (x, q) points with non-decreasing x
    pub points: Vec<(f64, f64)>,
    /// Fill material. With `Some`, the fill height at x is
    /// `q(x) / gamma_unsat` and the load can submerge; `None` is a load
    /// that keeps its weight (a surcharge that is not soil).
    pub fill: Option<Fill>,
}

impl StripLoad {
    /// Embankment shape: zero at the toes, q between the crest points.
    pub fn trapezoid(time: f64, toe_l: f64, crest_l: f64, crest_r: f64, toe_r: f64, q: f64) -> Self {
        StripLoad {
            time,
            t_end: None,
            points: vec![(toe_l, 0.0), (crest_l, q), (crest_r, q), (toe_r, 0.0)],
            fill: None,
        }
    }

    /// Uniform strip between x1 and x2.
    pub fn uniform(time: f64, x1: f64, x2: f64, q: f64) -> Self {
        StripLoad { time, t_end: None, points: vec![(x1, q), (x2, q)], fill: None }
    }

    /// Fill of a given height profile (x, height [m]) and unit weight.
    pub fn from_fill(time: f64, profile: &[(f64, f64)], gamma: f64) -> Self {
        StripLoad {
            time,
            t_end: None,
            points: profile.iter().map(|&(x, h)| (x, h * gamma)).collect(),
            fill: None,
        }
    }

    /// Place the load linearly between `time` and `t_end` instead of
    /// instantly.
    pub fn ramp_until(mut self, t_end: f64) -> Self {
        self.t_end = Some(t_end);
        self
    }

    /// Mark the load as fill with these unit weights, so that it loses
    /// weight when it settles below the water table (see
    /// `Model::submergence`).
    pub fn with_fill(mut self, gamma_unsat: f64, gamma_sat: f64) -> Self {
        self.fill = Some(Fill { gamma_unsat, gamma_sat });
        self
    }

    /// Check times, points and fill. Called by `Section` before a run.
    pub fn validate(&self) -> Result<(), Error> {
        require(non_negative(self.time), || format!("load: time must be >= 0, got {}", self.time))?;
        if let Some(t_end) = self.t_end {
            require(t_end.is_finite() && t_end >= self.time, || {
                format!("load: ramp ends at {t_end}, before it starts at {}", self.time)
            })?;
        }
        require(self.points.len() >= 2, || "load: needs at least two (x, q) points".into())?;
        require(self.points.iter().all(|p| p.0.is_finite() && p.1.is_finite()), || {
            "load: points must be finite numbers".into()
        })?;
        require(self.points.windows(2).all(|w| w[1].0 >= w[0].0), || {
            "load: x of the points must not decrease".into()
        })?;
        match &self.fill {
            Some(f) => f.validate(),
            None => Ok(()),
        }
    }

    /// Surface pressure at x.
    pub fn q_at(&self, x: f64) -> f64 {
        for w in self.points.windows(2) {
            let ((x1, q1), (x2, q2)) = (w[0], w[1]);
            if x >= x1 && x <= x2 && x2 > x1 {
                return q1 + (q2 - q1) * (x - x1) / (x2 - x1);
            }
        }
        0.0
    }

    /// Vertical stress increase at position x and depth z > 0.
    pub fn sigma_z(&self, x: f64, z: f64) -> f64 {
        debug_assert!(z > 0.0, "depth must be positive");
        // antiderivatives in r = x - xi
        let f = |r: f64| 0.5 * ((r / z).atan() + r * z / (r * r + z * z));
        let g = |r: f64| -z.powi(3) / (2.0 * (r * r + z * z));
        let mut s = 0.0;
        for w in self.points.windows(2) {
            let ((x1, q1), (x2, q2)) = (w[0], w[1]);
            if x2 <= x1 {
                continue; // vertical edge
            }
            let m = (q2 - q1) / (x2 - x1);
            let qx = q1 + m * (x - x1); // segment load extrapolated to x
            let (r1, r2) = (x - x1, x - x2);
            s += qx * (f(r1) - f(r2)) - m * (g(r1) - g(r2));
        }
        2.0 / PI * s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Under the centre of a uniform strip: sigma_z/q = (alpha + sin alpha)/pi.
    #[test]
    fn uniform_strip_centre() {
        let l = StripLoad::uniform(0.0, -1.0, 1.0, 100.0);
        for z in [0.2f64, 1.0, 5.0] {
            let alpha = 2.0 * (1.0 / z).atan();
            let exact = 100.0 * (alpha + alpha.sin()) / PI;
            assert!((l.sigma_z(0.0, z) - exact).abs() < 1e-10);
        }
        // z = half width: the classic 0.818
        assert!((l.sigma_z(0.0, 1.0) / 100.0 - 0.8183).abs() < 1e-4);
    }

    /// Trapezoid against brute-force integration of the line-load solution.
    #[test]
    fn trapezoid_numerical() {
        let l = StripLoad::trapezoid(0.0, -14.0, -5.0, 5.0, 14.0, 54.0);
        for (x, z) in [(0.0, 0.5), (7.0, 2.0), (14.0, 4.0), (25.0, 8.0), (-9.0, 1.0)] {
            let n = 200_000;
            let (a, b) = (-14.0, 14.0);
            let dx = (b - a) / n as f64;
            let num: f64 = (0..n)
                .map(|i| {
                    let xi = a + (i as f64 + 0.5) * dx;
                    let r: f64 = x - xi;
                    2.0 * l.q_at(xi) / PI * z * z * z / (r * r + z * z).powi(2) * dx
                })
                .sum();
            let got = l.sigma_z(x, z);
            assert!((got - num).abs() < 1e-4, "x={x} z={z}: {got} vs {num}");
        }
    }

    /// Shallow depth returns the surface pressure; a wide load does not spread.
    #[test]
    fn limits() {
        let l = StripLoad::trapezoid(0.0, -14.0, -5.0, 5.0, 14.0, 54.0);
        assert!((l.sigma_z(0.0, 1e-3) - 54.0).abs() < 1e-2);
        assert!((l.sigma_z(-9.5, 1e-3) - 27.0).abs() < 1e-2);
        let wide = StripLoad::uniform(0.0, -1e6, 1e6, 10.0);
        assert!((wide.sigma_z(3.0, 20.0) - 10.0).abs() < 1e-3);
    }
}
