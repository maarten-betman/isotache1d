//! Constitutive models: the strain increment of one cell over one time step.
//!
//! A model implements `Constitutive`. The solver holds them in the
//! `Material` enum, which dispatches statically (no boxing in the Newton
//! loop). To add a model: write a struct, implement `Constitutive`, and
//! add a variant to `Material`.
//!
//! Every model here is integrated with backward Euler: `increment` returns
//! the strain over a step that *ends* at effective stress `se`.

use crate::column::StrainType;
use crate::error::{non_negative, positive, require, Error};

/// What a constitutive model may read from a cell at the start of a step.
#[derive(Clone, Copy, Debug)]
pub struct MaterialState {
    /// vertical effective stress at the start of the step [kPa]
    pub sig_eff: f64,
    /// initial preconsolidation stress [kPa]
    pub sigp0: f64,
    /// creep strain accumulated so far
    pub eps_vp: f64,
}

/// Strain increment over one step.
#[derive(Clone, Copy, Debug)]
pub struct Increment {
    /// total strain increment
    pub de: f64,
    /// derivative of `de` to the effective stress at the end of the step
    pub dde_dse: f64,
    /// creep part of `de`
    pub dvp: f64,
}

pub trait Constitutive {
    /// Backward Euler strain increment for a step of length `dt` that ends
    /// at effective stress `se`. `tau0` is the reference time [day].
    fn increment(&self, state: &MaterialState, se: f64, dt: f64, tau0: f64) -> Increment;

    /// Check the parameters for soil `name` and that the model may be used
    /// with this strain measure.
    fn validate(&self, name: &str, strain: StrainType) -> Result<(), Error>;
}

/// Solve y + ln(y) = l for y > 0, i.e. y = W(exp(l)), without overflow.
pub(crate) fn lambert_w_exp(l: f64) -> f64 {
    // v = ln(y): exp(v) + v = l. Convex and increasing; starting to the
    // right of the root makes Newton converge monotonically.
    let mut v = if l < 0.0 { l } else { (1.0 + l).ln() };
    for _ in 0..60 {
        let ev = v.exp();
        let dv = (ev + v - l) / (ev + 1.0);
        v -= dv;
        if dv.abs() < 1e-14 * (1.0 + v.abs()) {
            break;
        }
    }
    v.exp()
}

/// Den Haan's abc-isotache model:
///   d(eps)/dt = a * d(ln s')/dt + (c/tau0) * (s'/s'p0)^((b-a)/c) * exp(-eps_vp/c)
/// a, b, c belong to the strain measure of the calculation (natural or
/// linear) and are never converted.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AbcIsotache {
    /// reloading/swelling index
    pub a: f64,
    /// virgin compression index
    pub b: f64,
    /// secondary compression index (0 switches creep off)
    pub c: f64,
}

impl Constitutive for AbcIsotache {
    fn increment(&self, state: &MaterialState, se: f64, dt: f64, tau0: f64) -> Increment {
        let el = self.a * (se / state.sig_eff).ln();
        let mut de = el;
        let mut dde = self.a / se;
        let mut dvp = 0.0;
        if self.c > 0.0 {
            // x = dt * (c/tau0) * (se/sigp0)^beta * exp(-(eps_vp + x)/c)
            // with y = x/c:  y * exp(y) = exp(l)
            let beta = (self.b - self.a) / self.c;
            let l = (dt / tau0).ln() + beta * (se / state.sigp0).ln() - state.eps_vp / self.c;
            let y = lambert_w_exp(l);
            dvp = self.c * y;
            de += dvp;
            dde += dvp * beta / (se * (1.0 + y));
        }
        Increment { de, dde_dse: dde, dvp }
    }

    fn validate(&self, name: &str, _strain: StrainType) -> Result<(), Error> {
        require(positive(self.a) && self.b.is_finite() && self.a < self.b, || {
            format!("soil '{name}': need 0 < a < b, got a = {}, b = {}", self.a, self.b)
        })?;
        require(non_negative(self.c), || format!("soil '{name}': c must be >= 0, got {}", self.c))
    }
}

/// NEN-Bjerrum isotache model with the usual parameters on log10 and
/// linear strain:
///   eps = RR log(s'p/s'0) + CR log(s'/s'p) + C_alpha log(t/tau0)
/// It is the abc model in linear strain with a = RR/ln 10, b = CR/ln 10,
/// c = C_alpha/ln 10, and is only accepted with `StrainType::Linear`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NenBjerrum {
    /// reloading/swelling ratio
    pub rr: f64,
    /// compression ratio
    pub cr: f64,
    /// coefficient of secondary compression (0 switches creep off)
    pub c_alpha: f64,
}

impl NenBjerrum {
    /// The equivalent abc parameters for linear strain.
    pub fn abc(&self) -> AbcIsotache {
        let ln10 = std::f64::consts::LN_10;
        AbcIsotache { a: self.rr / ln10, b: self.cr / ln10, c: self.c_alpha / ln10 }
    }
}

impl Constitutive for NenBjerrum {
    fn increment(&self, state: &MaterialState, se: f64, dt: f64, tau0: f64) -> Increment {
        self.abc().increment(state, se, dt, tau0)
    }

    fn validate(&self, name: &str, strain: StrainType) -> Result<(), Error> {
        require(strain == StrainType::Linear, || {
            format!("soil '{name}': NEN-Bjerrum parameters are defined for linear strain only")
        })?;
        require(positive(self.rr) && self.cr.is_finite() && self.rr < self.cr, || {
            format!("soil '{name}': need 0 < RR < CR, got RR = {}, CR = {}", self.rr, self.cr)
        })?;
        require(non_negative(self.c_alpha), || {
            format!("soil '{name}': C_alpha must be >= 0, got {}", self.c_alpha)
        })
    }
}

/// SHANSEP parameters of a soil (Ladd and Foott 1974): the undrained
/// shear strength is `su = s * sig_eff * OCR^m` with
/// `OCR = sig_yield / sig_eff`. Output only: the strength never acts on
/// the settlement calculation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Shansep {
    /// normally consolidated strength ratio `su / sig_eff`
    pub s: f64,
    /// strength increase exponent, `0 < m <= 1`
    pub m: f64,
}

impl Shansep {
    /// Undrained shear strength [kPa] at vertical effective stress
    /// `sig_eff` with yield stress `sig_yield`, written as
    /// `s * sig_eff^(1-m) * sig_yield^m`.
    pub fn su(&self, sig_eff: f64, sig_yield: f64) -> f64 {
        self.s * sig_eff.powf(1.0 - self.m) * sig_yield.powf(self.m)
    }

    /// `s > 0` and `0 < m <= 1`.
    pub fn validate(&self, name: &str) -> Result<(), Error> {
        require(positive(self.s), || format!("soil '{name}': shansep s must be positive, got {}", self.s))?;
        require(self.m > 0.0 && self.m <= 1.0, || {
            format!("soil '{name}': shansep m must be above 0 and at most 1, got {}", self.m)
        })
    }
}

/// The constitutive model of a soil.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Material {
    Abc(AbcIsotache),
    NenBjerrum(NenBjerrum),
}

impl Material {
    pub fn abc(a: f64, b: f64, c: f64) -> Self {
        Material::Abc(AbcIsotache { a, b, c })
    }

    pub fn nen_bjerrum(rr: f64, cr: f64, c_alpha: f64) -> Self {
        Material::NenBjerrum(NenBjerrum { rr, cr, c_alpha })
    }

    /// The reloading and compression index on the natural logarithm:
    /// `(a, b)`, or `(RR, CR)/ln 10` for NEN-Bjerrum.
    pub fn ab(&self) -> (f64, f64) {
        match self {
            Material::Abc(m) => (m.a, m.b),
            Material::NenBjerrum(m) => {
                let abc = m.abc();
                (abc.a, abc.b)
            }
        }
    }

    /// `c/(b - a)`, the exponent that links overconsolidation and
    /// equivalent age: `OCR = (t_age/tau0)^(c/(b-a))`. The same number for
    /// NEN-Bjerrum, `C_alpha/(CR - RR)`.
    pub fn creep_ratio(&self) -> f64 {
        match self {
            Material::Abc(m) => m.c / (m.b - m.a),
            Material::NenBjerrum(m) => m.c_alpha / (m.cr - m.rr),
        }
    }
}

impl Material {
    /// Preconsolidation stress on the reference isotache [kPa] after a
    /// creep strain `eps_vp`: `sigp0 * exp(eps_vp/(b - a))`. It is the
    /// stress `sigp` with which the creep rate of the model reads
    /// `(c/tau0) * (s'/sigp)^((b-a)/c)`, so it grows while the soil
    /// creeps.
    pub fn sigp_reference(&self, sigp0: f64, eps_vp: f64) -> f64 {
        let (a, b) = self.ab();
        sigp0 * (eps_vp / (b - a)).exp()
    }
}

impl Constitutive for Material {
    fn increment(&self, state: &MaterialState, se: f64, dt: f64, tau0: f64) -> Increment {
        match self {
            Material::Abc(m) => m.increment(state, se, dt, tau0),
            Material::NenBjerrum(m) => m.increment(state, se, dt, tau0),
        }
    }

    fn validate(&self, name: &str, strain: StrainType) -> Result<(), Error> {
        match self {
            Material::Abc(m) => m.validate(name, strain),
            Material::NenBjerrum(m) => m.validate(name, strain),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lambert() {
        for l in [-50.0, -3.0, 0.0, 2.0, 40.0, 700.0] {
            let y = lambert_w_exp(l);
            assert!((y + y.ln() - l).abs() < 1e-9 * (1.0 + l.abs()));
        }
    }

    /// The analytic derivative of the increment matches a finite difference.
    #[test]
    fn increment_derivative() {
        let state = MaterialState { sig_eff: 40.0, sigp0: 55.0, eps_vp: 0.02 };
        for m in [Material::abc(0.02, 0.2, 0.01), Material::abc(0.02, 0.2, 0.0), Material::nen_bjerrum(0.04, 0.4, 0.02)] {
            for se in [20.0, 50.0, 200.0] {
                for dt in [1e-3, 1.0, 500.0] {
                    let h = 1e-5 * se;
                    let (lo, hi) = (m.increment(&state, se - h, dt, 1.0), m.increment(&state, se + h, dt, 1.0));
                    let numeric = (hi.de - lo.de) / (2.0 * h);
                    let analytic = m.increment(&state, se, dt, 1.0).dde_dse;
                    assert!((numeric - analytic).abs() < 1e-6 * analytic.abs(), "{m:?} se={se} dt={dt}");
                }
            }
        }
    }

    /// NEN-Bjerrum is abc on log10: the same increment, bit for bit, as abc
    /// with the converted parameters.
    #[test]
    fn nen_bjerrum_is_abc_on_log10() {
        let nen = NenBjerrum { rr: 0.03, cr: 0.25, c_alpha: 0.012 };
        let abc = nen.abc();
        assert!((abc.b * 10f64.ln() - 0.25).abs() < 1e-15);
        let state = MaterialState { sig_eff: 30.0, sigp0: 45.0, eps_vp: 0.01 };
        let (x, y) = (nen.increment(&state, 80.0, 3.0, 1.0), abc.increment(&state, 80.0, 3.0, 1.0));
        assert_eq!((x.de, x.dde_dse, x.dvp), (y.de, y.dde_dse, y.dvp));
    }
}
