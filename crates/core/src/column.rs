//! One vertical: 1D abc-isotache settlement with prefabricated vertical drains.
//!
//! Units: m, day, kPa, kN/m3. Permeability in m/day.
//!
//! Constitutive model, per cell (see `material`; the default is Den Haan's
//! abc-isotache):
//!   d(eps)/dt = a * d(ln s')/dt + (c/tau0) * (s'/s'p0)^((b-a)/c) * exp(-eps_vp/c)
//! with s' the vertical effective stress, s'p0 the initial preconsolidation
//! stress and eps_vp the accumulated creep strain. tau0 = 1 day.
//!
//! Storage equation, per cell (u = excess pore pressure):
//!   volume loss rate = vertical Darcy outflow + drain sink
//!   drain sink       = 8 kh / (gamma_w * mu * De^2) * h * (u - u_drain)   (Hansbo)
//!
//! Consolidation model (`Consolidation`): the above is Darcy, the default.
//! With Terzaghi the excess pore pressure follows linear diffusion with a
//! constant cv (ch towards the drains) per soil on the initial geometry,
//! and the constitutive model is integrated afterwards at the effective
//! stress that results; see `Model::step_terzaghi` and `storage_from_kv`.
//!
//! Strain measure:
//!   Natural: eps = ln(h0/h); a, b, c are natural parameters; cell thickness
//!            and drainage distances follow the deformed geometry.
//!   Linear : eps = (h0-h)/h0; a, b, c are linear-strain parameters; geometry
//!            stays fixed (classic small-strain calculation).
//!
//! Time integration: backward Euler. Every step solves the coupled nonlinear
//! system for u at t(n+1) with Newton; the creep increment inside each cell is
//! itself implicit and solved in closed form through a Lambert-W iteration.
//!
//! Submergence (optional, `Model::submergence`): fill and soil that started
//! above the water table and settle below it go from their unsaturated to
//! their buoyant weight. The stress relief is local to the vertical and is
//! updated every Newton iteration.
//!
//! Not included: drain shortening, lateral strain.

use crate::error::{non_negative, positive, require, Error};
use crate::load::{Fill, StripLoad};
use crate::material::{Constitutive, Increment, Material, MaterialState, Shansep};

pub const GAMMA_W: f64 = 9.81;
const SE_MIN: f64 = 1e-3; // lower bound on effective stress [kPa]
/// Minimum number of time steps over the duration of a load ramp.
const RAMP_STEPS: f64 = 20.0;
/// Newton also waits for the submergence relief to settle to this [kPa].
const RELIEF_TOL: f64 = 1e-7;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum StrainType {
    Linear,
    Natural,
}

/// How the excess pore pressure is computed.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum Consolidation {
    /// Darcy flow coupled to the constitutive model: storage follows from
    /// the strain of the cell, flow from the permeabilities `kv`, `kh`.
    #[default]
    Darcy,
    /// Terzaghi's theory: linear diffusion of the excess pore pressure with
    /// a constant coefficient of consolidation `cv` (`ch` towards drains)
    /// per soil. The strain does not feed back into the pore pressure.
    Terzaghi,
}

/// The yield stress in the undrained shear strength (`Shansep`).
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum YieldStress {
    /// The largest vertical effective stress the cell has had, and at
    /// least its initial preconsolidation stress.
    #[default]
    MaxStress,
    /// The larger of `MaxStress` and the preconsolidation stress on the
    /// reference isotache, `sigp0 * exp(eps_vp/(b - a))`: creep at constant
    /// stress (ageing) then raises the yield stress.
    Isotache,
}

#[derive(Clone, Copy, Debug)]
pub enum Precon {
    Ocr(f64),
    Pop(f64),
    /// Equivalent age [day]: the time the soil would have crept at its
    /// present stress to reach its present state, so that the creep rate
    /// at the start is `c/t_age`. The same as
    /// `Ocr((t_age/tau0)^(c/(b-a)))`; needs `c > 0` and `t_age >= tau0`.
    Age(f64),
}

impl Precon {
    /// The overconsolidation ratio that an equivalent age stands for.
    pub fn ocr_from_age(t_age: f64, tau0: f64, material: &Material) -> f64 {
        (t_age / tau0).powf(material.creep_ratio())
    }
}

/// Permeability `(k0, ck)` with which the Darcy model has the consolidation
/// coefficient `cv` during virgin compression, for a soil at effective
/// stress `sig_eff` with preconsolidation stress `sigp` (D-Settlement user
/// manual, equation 17.8):
///
///   k0 = b gamma_w cv / sigp * OCR^(a/b),   ck = b ln 10
///
/// On the virgin line the stiffness is `mv = b/s'`, so a constant
/// `cv = k/(gamma_w mv)` needs `k = b gamma_w cv / s'`. With
/// `eps = a ln OCR + b ln(s'/sigp)` that is `k0 * 10^(-eps/ck)`, the
/// permeability law of `Soil::ck`. Below the preconsolidation stress the
/// soil is stiffer and consolidates faster than `cv`.
pub fn darcy_from_cv(material: &Material, cv: f64, sig_eff: f64, sigp: f64) -> (f64, f64) {
    let (a, b) = material.ab();
    (b * GAMMA_W * cv / sigp * (sigp / sig_eff).powf(a / b), b * std::f64::consts::LN_10)
}

/// An equivalent age below the reference time would be an OCR below 1.
pub(crate) fn check_age(soil: &Soil, tau0: f64) -> Result<(), Error> {
    match soil.precon {
        Precon::Age(t) => require(t >= tau0, || {
            format!("soil '{}': the equivalent age must be >= tau0 ({tau0} day), got {t}", soil.name)
        }),
        _ => Ok(()),
    }
}

#[derive(Clone, Debug)]
pub struct Soil {
    pub name: String,
    pub gamma_unsat: f64,
    pub gamma_sat: f64,
    /// constitutive model and its parameters
    pub model: Material,
    /// vertical permeability [m/day]. Required with Darcy. With Terzaghi
    /// it is optional and only sets the storage ratio between soils, see
    /// `storage_weights`.
    pub kv: Option<f64>,
    /// horizontal permeability [m/day]. Required with Darcy. With Terzaghi
    /// it is only used for the well resistance of drains.
    pub kh: Option<f64>,
    /// coefficient of vertical consolidation [m2/day]; Terzaghi only
    pub cv: Option<f64>,
    /// coefficient of horizontal consolidation [m2/day], used by the
    /// drains; Terzaghi only, `cv` when not given
    pub ch: Option<f64>,
    /// optional permeability-strain modulus: k = k0 * 10^(-eps/ck); Darcy only
    pub ck: Option<f64>,
    pub precon: Precon,
    /// optional: parameters of the undrained shear strength, which is then
    /// part of the cell profiles (`CellState::su`)
    pub shansep: Option<Shansep>,
}

impl Soil {
    /// Valid model parameters for this strain measure, positive unit
    /// weights, `OCR >= 1` or `POP >= 0`, and the flow parameters that
    /// belong to the consolidation model: `kv` and `kh` with Darcy (`cv`
    /// and `ch` are rejected), `cv` with Terzaghi (`ck` is rejected). What
    /// is given must be positive.
    pub fn validate(&self, strain: StrainType, consolidation: Consolidation) -> Result<(), Error> {
        let name = &self.name;
        self.model.validate(name, strain)?;
        let ok = |v: Option<f64>| v.is_none_or(positive);
        require(ok(self.kv) && ok(self.kh), || {
            let show = |v: Option<f64>| v.map_or("none".to_string(), |x| x.to_string());
            format!("soil '{name}': permeabilities must be positive, got kv = {}, kh = {}", show(self.kv), show(self.kh))
        })?;
        if let Some(cv) = self.cv {
            require(positive(cv), || format!("soil '{name}': cv must be positive, got {cv}"))?;
        }
        if let Some(ch) = self.ch {
            require(positive(ch), || format!("soil '{name}': ch must be positive, got {ch}"))?;
        }
        match consolidation {
            Consolidation::Darcy => {
                require(self.cv.is_none() && self.ch.is_none(), || {
                    format!("soil '{name}': cv and ch are only used with Terzaghi consolidation; with Darcy give kv and kh")
                })?;
                require(self.kv.is_some() && self.kh.is_some(), || {
                    format!("soil '{name}': kv and kh are required with Darcy consolidation")
                })?;
            }
            Consolidation::Terzaghi => {
                require(self.cv.is_some(), || format!("soil '{name}': cv is required with Terzaghi consolidation"))?;
                require(self.ck.is_none(), || {
                    format!("soil '{name}': ck cannot be used with Terzaghi consolidation (cv is constant)")
                })?;
            }
        }
        require(positive(self.gamma_unsat) && positive(self.gamma_sat), || {
            format!(
                "soil '{name}': unit weights must be positive, got {} and {}",
                self.gamma_unsat, self.gamma_sat
            )
        })?;
        if let Some(ck) = self.ck {
            require(positive(ck), || format!("soil '{name}': ck must be positive, got {ck}"))?;
        }
        if let Some(shansep) = &self.shansep {
            shansep.validate(name)?;
        }
        match self.precon {
            Precon::Ocr(ocr) => {
                require(ocr.is_finite() && ocr >= 1.0, || format!("soil '{name}': OCR must be >= 1, got {ocr}"))
            }
            Precon::Pop(pop) => require(non_negative(pop), || format!("soil '{name}': POP must be >= 0, got {pop}")),
            Precon::Age(t) => {
                require(positive(t), || format!("soil '{name}': the equivalent age must be positive, got {t}"))?;
                let ratio = self.model.creep_ratio();
                require(ratio.is_finite() && ratio > 0.0, || {
                    format!("soil '{name}': an equivalent age needs creep (c or c_alpha > 0); give pop or ocr instead")
                })
            }
        }
    }
}

/// Terzaghi consolidation: the rule for the storage (`mv`) of the soils of
/// one column, which decides the flux at a boundary between two layers.
/// `cv` alone does not give the ratio of permeabilities there.
///
/// - No soil gives `kv`: all soils get the same `mv`, so the permeability
///   ratio at a boundary is the ratio of `cv`. `Ok(false)`.
/// - Every soil gives `kv`: `mv = kv / (cv * GAMMA_W)` per soil. `Ok(true)`.
/// - Some do and some do not: rejected.
///
/// Only ratios of `mv` matter; with one soil both give the same result.
pub fn storage_from_kv<'a>(soils: impl IntoIterator<Item = &'a Soil>) -> Result<bool, Error> {
    let (mut with, mut without) = (None, None);
    for s in soils {
        let slot = if s.kv.is_some() { &mut with } else { &mut without };
        slot.get_or_insert(&s.name);
    }
    match (with, without) {
        (Some(a), Some(b)) => Err(Error::InvalidInput(format!(
            "Terzaghi consolidation: give kv for every soil (it sets the storage ratio between layers) or for none \
             (equal storage in all layers); soil '{a}' has kv and soil '{b}' has not"
        ))),
        (with, _) => Ok(with.is_some()),
    }
}

/// `ck` on a layer that reaches the surface and is defined with OCR is
/// rejected. The preconsolidation stress `OCR * sigma'` goes to zero at
/// the surface, so the strain of the top cells under a load grows without
/// bound as the cells get smaller. With `ck` their permeability then
/// collapses, the drained surface seals itself and the settlement does not
/// converge with `dz`. With POP the strain stays bounded.
pub(crate) fn check_surface_layer(soil: &Soil) -> Result<(), Error> {
    require(!(soil.ck.is_some() && matches!(soil.precon, Precon::Ocr(_) | Precon::Age(_))), || {
        format!(
            "soil '{}': ck cannot be combined with OCR or an equivalent age in a layer at the surface \
             (the result would depend on dz); give POP instead, or leave ck out",
            soil.name
        )
    })
}

#[derive(Clone, Debug)]
pub struct Layer {
    pub thickness: f64,
    pub soil: Soil,
}

#[derive(Clone, Copy, Debug)]
pub enum DrainPattern {
    Triangular,
    Square,
}

#[derive(Clone, Debug)]
pub struct Pvd {
    /// centre-to-centre spacing [m]
    pub spacing: f64,
    pub pattern: DrainPattern,
    /// equivalent drain diameter [m], e.g. 2(w+t)/pi
    pub dw: f64,
    /// smear zone diameter [m]
    pub ds: f64,
    /// ratio kh / k_smear
    pub kh_ks: f64,
    /// discharge capacity [m3/day]; None = no well resistance
    pub qw: Option<f64>,
    /// drain tip depth below original surface [m]
    pub length: f64,
    /// installation time [day]
    pub t_install: f64,
    /// underpressure in the drain [kPa], 0 for no vacuum
    pub vacuum: f64,
    /// Water level in the drain during dewatering, as a depth below the
    /// original surface [m]. `None`: the water table. Above this level the
    /// drain holds no water and its pore pressure is `-vacuum`; below it
    /// the pressure is hydrostatic from this level, minus `vacuum`.
    pub water_depth: Option<f64>,
    /// Dewatering (`vacuum` and `water_depth`) acts in the steps that
    /// start at or after `t_vacuum_start` and end at or before
    /// `t_vacuum_end` [day]; outside that period the drain is at the
    /// hydrostatic pressure of the water table. Defaults: 0 and infinity.
    pub t_vacuum_start: f64,
    pub t_vacuum_end: f64,
}

impl Pvd {
    /// `0 < dw <= ds < De` and sensible values for the rest.
    pub fn validate(&self) -> Result<(), Error> {
        require(positive(self.spacing), || format!("drains: spacing must be positive, got {}", self.spacing))?;
        let de = self.de();
        require(positive(self.dw) && self.ds.is_finite() && self.dw <= self.ds && self.ds < de, || {
            format!("drains: need 0 < dw <= ds < De, got dw = {}, ds = {}, De = {de}", self.dw, self.ds)
        })?;
        require(positive(self.kh_ks), || format!("drains: kh_ks must be positive, got {}", self.kh_ks))?;
        if let Some(qw) = self.qw {
            require(positive(qw), || format!("drains: qw must be positive, got {qw}"))?;
        }
        require(positive(self.length), || format!("drains: length must be positive, got {}", self.length))?;
        require(non_negative(self.t_install), || {
            format!("drains: installation time must be >= 0, got {}", self.t_install)
        })?;
        require(non_negative(self.vacuum), || format!("drains: vacuum must be >= 0, got {}", self.vacuum))?;
        if let Some(d) = self.water_depth {
            require(non_negative(d), || format!("drains: depth of the water level in the drain must be >= 0, got {d}"))?;
        }
        require(non_negative(self.t_vacuum_start) && self.t_vacuum_end > self.t_vacuum_start, || {
            format!(
                "drains: need 0 <= t_vacuum_start < t_vacuum_end, got {} and {}",
                self.t_vacuum_start, self.t_vacuum_end
            )
        })
    }

    /// Excess pore pressure in the drain [kPa] at original depth `z0`, in
    /// the step that ends at `t_new`; `phreatic` is the depth of the water
    /// table. Excess is relative to the hydrostatic pressure of the water
    /// table, as `u` of the cells (D-Settlement:
    /// `phi_drain = max(y, y_water) - p_air/gamma_w`).
    ///
    /// `u_hydro` is the initial pore pressure of the cell. Where that is
    /// the hydrostatic pressure of the water table the result is exactly
    /// `-vacuum` or 0. Where the initial piezometric level differs from
    /// the water table, the drain pulls the soil towards the water table.
    pub fn drain_pressure(&self, t_new: f64, z0: f64, phreatic: f64, u_hydro: f64) -> f64 {
        let table = GAMMA_W * (z0 - phreatic).max(0.0);
        if !(t_new > self.t_vacuum_start && t_new <= self.t_vacuum_end) {
            return table - u_hydro;
        }
        let water = match self.water_depth {
            None => table,
            Some(d) => GAMMA_W * (z0 - d).max(0.0),
        };
        (water - u_hydro) - self.vacuum
    }

    pub fn de(&self) -> f64 {
        match self.pattern {
            DrainPattern::Triangular => 1.05 * self.spacing,
            DrainPattern::Square => 1.13 * self.spacing,
        }
    }

    /// Hansbo's mu at depth z along the drain, for soil with permeability kh.
    ///
    /// The full expression of Hansbo (1981) for equal strain with a smear
    /// zone, not the short form `ln(n/s) + (kh/ks) ln s - 3/4` that it
    /// tends to for large `n`. Without smear (`s = 1`) it is Barron's
    /// `n^2/(n^2-1) ln n - (3 n^2 - 1)/(4 n^2)`, which is also the leakage
    /// length of D-Settlement (benchmark 3-10).
    pub fn mu(&self, z: f64, kh: f64) -> f64 {
        let n = self.de() / self.dw;
        let s = self.ds / self.dw;
        let (n2, s2) = (n * n, s * s);
        let mut mu = n2 / (n2 - 1.0) * ((n / s).ln() + self.kh_ks * s.ln() - 0.75)
            + s2 / (n2 - 1.0) * (1.0 - s2 / (4.0 * n2))
            + self.kh_ks / (n2 - 1.0) * ((s2 * s2 - 1.0) / (4.0 * n2) - s2 + 1.0);
        if let Some(qw) = self.qw {
            mu += std::f64::consts::PI * z * (2.0 * self.length - z) * kh / qw;
        }
        mu
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Bottom {
    Drained,
    Impervious,
}

/// One load stage: the change in total vertical stress per cell [kPa],
/// applied linearly between `t_start` and `t_end`. With `t_end == t_start`
/// the stage is an instant load step.
#[derive(Clone, Debug)]
pub struct Stage {
    pub t_start: f64,
    pub t_end: f64,
    /// stress increase per cell once the stage is complete
    pub dsig: Vec<f64>,
    /// fill height at this vertical once the stage is complete [m] and its
    /// unit weights; `None` for a load that cannot submerge
    pub fill: Option<(f64, Fill)>,
}

impl Stage {
    /// Fraction of the stage that is in place at time `t`: 0 up to and
    /// including `t_start`, linear during the ramp, 1 from `t_end`. An
    /// instant stage is 1 for every `t > t_start`.
    pub fn factor(&self, t: f64) -> f64 {
        if t <= self.t_start {
            0.0
        } else if t >= self.t_end {
            1.0
        } else {
            (t - self.t_start) / (self.t_end - self.t_start)
        }
    }

    /// Largest time step allowed while this stage is being placed.
    fn ramp_dt(&self) -> f64 {
        (self.t_end - self.t_start) / RAMP_STEPS
    }
}

#[derive(Clone, Debug)]
pub struct Cell {
    pub h0: f64,
    /// depth of cell centre below original surface
    pub z0: f64,
    pub sig_tot0: f64,
    pub u_hydro: f64,
    pub sigp0: f64,
    pub material: Material,
    pub kv: Option<f64>,
    pub kh: Option<f64>,
    /// coefficients of consolidation [m2/day]; Terzaghi only
    pub cv: Option<f64>,
    pub ch: Option<f64>,
    /// Terzaghi: relative storage of the cell, see `storage_from_kv`. 1 with Darcy.
    pub mv: f64,
    pub ck: Option<f64>,
    pub gamma_unsat: f64,
    pub gamma_sat: f64,
    /// part of `h0` that starts above the water table
    pub dry0: f64,
    pub shansep: Option<Shansep>,
    // state
    pub sig_eff: f64,
    /// largest `sig_eff` of the committed steps, the initial one included
    pub sig_eff_max: f64,
    pub eps: f64,
    pub eps_vp: f64,
    pub u: f64,
    /// Net increase of total stress (load minus submergence relief) at
    /// the end of the last committed step [kPa]. Terzaghi reads it in the
    /// next step; Darcy only stores it, for `CellState::sig_tot`.
    pub dsig: f64,
    /// index of the layer of this cell in the layers the column was built from
    pub layer: usize,
}

impl Cell {
    /// Backward Euler strain increment for a step ending at effective
    /// stress `se`, with its derivative to `se`.
    fn increment(&self, se: f64, dt: f64, tau0: f64) -> Increment {
        let state = MaterialState { sig_eff: self.sig_eff, sigp0: self.sigp0, eps_vp: self.eps_vp };
        self.material.increment(&state, se, dt, tau0)
    }

    /// Yield stress [kPa]: the largest effective stress so far, at least
    /// the initial preconsolidation stress. With `YieldStress::Isotache`
    /// also at least the preconsolidation stress on the reference isotache.
    pub fn sig_yield(&self, rule: YieldStress) -> f64 {
        let max_stress = self.sigp0.max(self.sig_eff_max);
        match rule {
            YieldStress::MaxStress => max_stress,
            YieldStress::Isotache => max_stress.max(self.material.sigp_reference(self.sigp0, self.eps_vp)),
        }
    }

    /// Store the state at the end of a converged step.
    fn commit(&mut self, se: f64, inc: &Increment, u: f64) {
        self.eps += inc.de;
        self.eps_vp += inc.dvp;
        self.sig_eff = se;
        self.sig_eff_max = self.sig_eff_max.max(se);
        self.u = u;
    }

    /// Factor on the permeability at strain `eps`: `10^(-eps/ck)`. With
    /// `natural_of_linear` the linear strain `eps` is first turned into
    /// natural strain, `-ln(1 - eps)`, so the factor is
    /// `(1 - eps)^(ln 10 / ck)`.
    fn kfac(&self, eps: f64, natural_of_linear: bool) -> f64 {
        match self.ck {
            Some(ck) if natural_of_linear => 10f64.powf((1.0 - eps).max(CK_MIN_HEIGHT).ln() / ck),
            Some(ck) => 10f64.powf(-eps / ck),
            None => 1.0,
        }
    }
}

/// State of one cell at an output time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CellState {
    /// depth of the cell centre below the original surface at t = 0 [m]
    pub z0: f64,
    /// current depth of the cell centre below the original surface [m]
    pub depth: f64,
    /// excess pore pressure [kPa]
    pub u: f64,
    /// vertical effective stress [kPa]
    pub sig_eff: f64,
    /// total strain in the chosen strain measure
    pub eps: f64,
    /// creep part of the strain
    pub eps_vp: f64,
    /// yield stress [kPa], see `YieldStress`
    pub sig_yield: f64,
    /// undrained shear strength [kPa]; `None` for a soil without `shansep`
    pub su: Option<f64>,
    /// initial pore pressure [kPa]: the pore pressure is `u_hydro + u`
    pub u_hydro: f64,
    /// total vertical stress [kPa]: initial stress plus load, minus the
    /// relief by submergence. `sig_eff` is `sig_tot - u_hydro - u`, not
    /// below `SE_MIN`.
    pub sig_tot: f64,
    /// Index of the layer of the cell: in the layers of the column for a
    /// result of `Model`, in `Section::layers` for a result of `Section`.
    pub layer: usize,
}

/// State of all cells of a vertical at time `t`, top to bottom.
#[derive(Clone, Debug, PartialEq)]
pub struct Profile {
    pub t: f64,
    pub cells: Vec<CellState>,
}

/// State of a vertical around a load step: at the start or the end of a
/// load stage, time `t`. Both profiles are states of the time grid itself,
/// not interpolated.
#[derive(Clone, Debug, PartialEq)]
pub struct LoadStep {
    /// time of the start or the end of a stage [day]
    pub t: f64,
    /// state at `t`: a load that starts at `t` does not act yet
    pub before: Profile,
    /// State at the end of the first time step after `t`; `after.t` is
    /// that time. A load placed instantly at `t` is in place, and the pore
    /// pressure has had one time step (`dt0`, or less in a ramp) to drain.
    pub after: Profile,
}

/// What `Model::run_load_steps` returns: the time series, the profiles at
/// the times asked for, and the load steps.
pub type ColumnRun = (Vec<Record>, Vec<Profile>, Vec<LoadStep>);

impl Profile {
    /// Linear interpolation in time between two profiles of the same
    /// column, the same way `record_at` samples the result series.
    fn between(p0: &Profile, p1: &Profile, t: f64) -> Profile {
        let w = (t - p0.t) / (p1.t - p0.t);
        let mix = |a: f64, b: f64| a + (b - a) * w;
        let cells = p0
            .cells
            .iter()
            .zip(&p1.cells)
            .map(|(a, b)| CellState {
                z0: a.z0,
                depth: mix(a.depth, b.depth),
                u: mix(a.u, b.u),
                sig_eff: mix(a.sig_eff, b.sig_eff),
                eps: mix(a.eps, b.eps),
                eps_vp: mix(a.eps_vp, b.eps_vp),
                sig_yield: mix(a.sig_yield, b.sig_yield),
                su: a.su.zip(b.su).map(|(a, b)| mix(a, b)),
                u_hydro: a.u_hydro,
                sig_tot: mix(a.sig_tot, b.sig_tot),
                layer: a.layer,
            })
            .collect();
        Profile { t, cells }
    }
}

/// Thomas factorisation of a tridiagonal matrix, kept for several
/// right-hand sides.
struct Tridiag {
    /// elimination multipliers
    m: Vec<f64>,
    /// diagonal after elimination
    di: Vec<f64>,
    up: Vec<f64>,
}

impl Tridiag {
    fn new(lo: &[f64], di: &[f64], up: &[f64]) -> Self {
        let n = di.len();
        let (mut m, mut d) = (vec![0.0; n], di.to_vec());
        for i in 1..n {
            m[i] = lo[i] / d[i - 1];
            d[i] -= m[i] * up[i - 1];
        }
        Tridiag { m, di: d, up: up.to_vec() }
    }

    fn solve(&self, rhs: &mut [f64]) {
        let n = rhs.len();
        for i in 1..n {
            rhs[i] -= self.m[i] * rhs[i - 1];
        }
        rhs[n - 1] /= self.di[n - 1];
        for i in (0..n - 1).rev() {
            rhs[i] = (rhs[i] - self.up[i] * rhs[i + 1]) / self.di[i];
        }
    }
}

/// Solve a small dense system by Gaussian elimination with partial
/// pivoting. `None` when it is singular.
#[allow(clippy::needless_range_loop)] // matrix code reads best with explicit indices
fn solve_dense(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let pivot = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[pivot][col] == 0.0 || !a[pivot][col].is_finite() {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        for row in col + 1..n {
            let f = a[row][col] / a[col][col];
            for k in col..n {
                a[row][k] -= f * a[col][k];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let tail: f64 = (row + 1..n).map(|k| a[row][k] * x[k]).sum();
        x[row] = (b[row] - tail) / a[row][row];
    }
    Some(x)
}

/// One Newton step for excess pore pressure u and submergence relief r
/// together.
///
/// The two sets of equations are the storage equation `F(u, r) = 0` and
/// `r = R(settlement(u + r))`. Linearised:
///   A0 du + (D/dt) dr = F            A0: the tridiagonal matrix, D = diag(store)
///   dr + G N^T (du + dr) = gap       gap = R - r at the current iterate
/// Each partly submerged item k adds a column: `G[i][k] = w_k` and
/// `N[i][k] = dvol_i` for the cells i below the item, 0 above. `store` is
/// the storage of a cell per unit of pore pressure and `dvol` its volume
/// change per unit of effective stress: the same thing with Darcy, where
/// the constitutive model is the storage, and two different things with
/// Terzaghi. Eliminating
/// dr leaves the tridiagonal matrix plus a term of rank p (the number of
/// such items, rarely more than two), solved with the Woodbury identity
/// and p + 1 tridiagonal solves. Returns (du, dr).
fn newton_with_relief(
    tri: &Tridiag,
    f: &[f64],
    store: &[f64],
    dvol: &[f64],
    dt: f64,
    gap: &[f64],
    partly: &[(f64, usize)],
) -> Option<(Vec<f64>, Vec<f64>)> {
    let (n, p) = (f.len(), partly.len());
    // N^T v and G c
    let nt = |v: &[f64]| -> Vec<f64> { partly.iter().map(|&(_, from)| (from..n).map(|j| dvol[j] * v[j]).sum()).collect() };
    let g_times = |c: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; n];
        for (&(w, from), ck) in partly.iter().zip(c) {
            for o in &mut out[from..] {
                *o += w * ck;
            }
        }
        out
    };
    // K = (I + N^T G)^-1, applied by a dense solve
    let mut suffix = vec![0.0; n + 1];
    for j in (0..n).rev() {
        suffix[j] = suffix[j + 1] + dvol[j];
    }
    let ntg: Vec<Vec<f64>> = (0..p)
        .map(|a| {
            (0..p).map(|b| f64::from(u8::from(a == b)) + partly[b].0 * suffix[partly[a].1.max(partly[b].1)]).collect()
        })
        .collect();
    let k_times = |v: Vec<f64>| solve_dense(ntg.clone(), v);
    // (I + G N^T)^-1 v = v - G K N^T v
    let shrink = |v: &[f64]| -> Option<Vec<f64>> {
        let corr = g_times(&k_times(nt(v))?);
        Some(v.iter().zip(&corr).map(|(a, b)| a - b).collect())
    };

    // [A0 - (D/dt) G K N^T] du = F - (D/dt) (I + G N^T)^-1 gap
    let gap_in = shrink(gap)?;
    let mut du: Vec<f64> = (0..n).map(|i| f[i] - store[i] / dt * gap_in[i]).collect();
    tri.solve(&mut du);
    if p > 0 {
        let mut z = Vec::with_capacity(p);
        for b in 0..p {
            let mut unit = vec![0.0; p];
            unit[b] = 1.0;
            let col = g_times(&k_times(unit)?);
            let mut zb: Vec<f64> = (0..n).map(|i| store[i] / dt * col[i]).collect();
            tri.solve(&mut zb);
            z.push(zb);
        }
        let small: Vec<Vec<f64>> = (0..p)
            .map(|a| {
                let from = partly[a].1;
                (0..p).map(|b| f64::from(u8::from(a == b)) - (from..n).map(|j| dvol[j] * z[b][j]).sum::<f64>()).collect()
            })
            .collect();
        let c = solve_dense(small, nt(&du))?;
        for (zb, cb) in z.iter().zip(&c) {
            for (d, zi) in du.iter_mut().zip(zb) {
                *d += cb * zi;
            }
        }
    }
    // dr = (I + G N^T)^-1 (gap - G N^T du)
    let coupled = g_times(&nt(&du));
    let rhs: Vec<f64> = gap.iter().zip(&coupled).map(|(a, b)| a - b).collect();
    let dr = shrink(&rhs)?;
    (du.iter().chain(&dr).all(|v| v.is_finite())).then_some((du, dr))
}

/// Smallest relative thickness `1 - eps` used by the permeability law with
/// `ck_natural_strain`; keeps the logarithm finite when a cell is squeezed flat.
const CK_MIN_HEIGHT: f64 = 1e-9;

/// Upper bound on the number of cells in one vertical.
const MAX_CELLS: f64 = 1e6;

#[derive(Clone, Copy, Debug)]
pub struct Record {
    pub t: f64,
    pub settlement: f64,
    pub u_max: f64,
    pub u_avg: f64,
}

pub struct Model {
    pub cells: Vec<Cell>,
    pub strain: StrainType,
    pub bottom: Bottom,
    pub pvd: Option<Pvd>,
    /// horizontal position of this vertical in the cross-section [m]
    pub x: f64,
    pub stages: Vec<Stage>,
    /// Reference time of the creep law [day]. A soil with an equivalent
    /// age (`Precon::Age`) gets its preconsolidation stress from the value
    /// given to `with_tau0`; `validate` refuses a different value here.
    pub tau0: f64,
    /// `tau0` when the column was built, if a soil has an equivalent age
    age_tau0: Option<f64>,
    /// depth of the water table below the original surface [m]
    pub phreatic: f64,
    /// Account for fill and soil that settle below the water table.
    /// Off by default.
    pub submergence: bool,
    /// Evaluate the permeability law of `ck` with natural strain,
    /// `-ln(1 - eps)`, while the calculation is in linear strain. Off by
    /// default. No effect with natural strain (the strain is natural
    /// already) or without `ck`. Darcy only.
    pub ck_natural_strain: bool,
    /// Which yield stress the undrained shear strength uses. Only read for
    /// soils with `shansep`; it never changes the settlement.
    pub yield_stress: YieldStress,
    /// Consolidation model. Set by `new` (Darcy) or `with_consolidation`;
    /// the soils are checked for it there, so do not change it afterwards.
    pub consolidation: Consolidation,
}

impl Model {
    /// Build the column with Darcy consolidation. `phreatic` is the depth
    /// of the water table below the surface, `dz` the target cell size.
    pub fn new(
        layers: &[Layer],
        phreatic: f64,
        dz: f64,
        strain: StrainType,
        bottom: Bottom,
    ) -> Result<Self, Error> {
        Self::with_consolidation(layers, phreatic, dz, strain, bottom, Consolidation::Darcy)
    }

    /// As `new`, with the consolidation model given.
    pub fn with_consolidation(
        layers: &[Layer],
        phreatic: f64,
        dz: f64,
        strain: StrainType,
        bottom: Bottom,
        consolidation: Consolidation,
    ) -> Result<Self, Error> {
        Self::with_tau0(layers, phreatic, dz, strain, bottom, consolidation, 1.0)
    }

    /// As `with_consolidation`, with the reference time of the creep law
    /// [day]. Needed at this point when a soil has an equivalent age,
    /// because its preconsolidation stress depends on it.
    pub fn with_tau0(
        layers: &[Layer],
        phreatic: f64,
        dz: f64,
        strain: StrainType,
        bottom: Bottom,
        consolidation: Consolidation,
        tau0: f64,
    ) -> Result<Self, Error> {
        Self::with_heads(layers, None, phreatic, dz, strain, bottom, consolidation, tau0)
    }

    /// As `with_tau0`, with an initial pore pressure that is not
    /// hydrostatic. `heads` gives, per layer, the depth of the piezometric
    /// level below the surface at the top and at the base of the layer
    /// [m]; in between it is linear. `None` is the water table everywhere.
    ///
    /// The initial pore pressure of a cell below the water table is
    /// `gamma_w * (z - piezometric depth)`, not below zero. It takes the
    /// place of the hydrostatic pressure in the effective stress. The
    /// unknown `u` stays the excess over this initial state, which is taken
    /// to be a steady state: the flow that belongs to it is not computed
    /// and does not change. That needs a drained bottom.
    #[allow(clippy::too_many_arguments)]
    pub fn with_heads(
        layers: &[Layer],
        heads: Option<&[(f64, f64)]>,
        phreatic: f64,
        dz: f64,
        strain: StrainType,
        bottom: Bottom,
        consolidation: Consolidation,
        tau0: f64,
    ) -> Result<Self, Error> {
        require(positive(tau0), || format!("tau0 must be positive, got {tau0}"))?;
        if let Some(h) = heads {
            require(h.len() == layers.len(), || {
                format!("{} layers but piezometric levels for {}", layers.len(), h.len())
            })?;
            require(h.iter().all(|(t, b)| t.is_finite() && b.is_finite()), || {
                "piezometric levels must be finite numbers".to_string()
            })?;
            require(bottom == Bottom::Drained || h.iter().all(|(t, b)| *t == phreatic && *b == phreatic), || {
                "a piezometric level that differs from the water table needs a drained bottom: \
                 the initial state is a steady flow"
                    .to_string()
            })?;
        }
        require(!layers.is_empty(), || "column has no layers".into())?;
        require(positive(dz), || format!("cell size dz must be positive, got {dz}"))?;
        require(non_negative(phreatic), || format!("depth of the water table must be >= 0, got {phreatic}"))?;
        for layer in layers {
            layer.soil.validate(strain, consolidation)?;
            check_age(&layer.soil, tau0)?;
            require(positive(layer.thickness), || {
                format!("layer '{}': thickness must be positive, got {}", layer.soil.name, layer.thickness)
            })?;
        }
        check_surface_layer(&layers[0].soil)?;
        let n_cells: f64 = layers.iter().map(|l| (l.thickness / dz).ceil()).sum();
        require(n_cells <= MAX_CELLS, || format!("dz = {dz} gives {n_cells} cells, more than {MAX_CELLS}"))?;

        let kv_storage =
            consolidation == Consolidation::Terzaghi && storage_from_kv(layers.iter().map(|l| &l.soil))?;

        let mut cells = Vec::new();
        let mut z_top = 0.0;
        let mut sig_top = 0.0;
        for (i_layer, layer) in layers.iter().enumerate() {
            let n = (layer.thickness / dz).ceil().max(1.0) as usize;
            let h = layer.thickness / n as f64;
            let s = &layer.soil;
            let mv = match (kv_storage, s.kv, s.cv) {
                (true, Some(kv), Some(cv)) => kv / (cv * GAMMA_W),
                _ => 1.0,
            };
            // total stress at depth z inside this layer
            let sig_at = |z: f64| -> f64 {
                let dry = (z.min(phreatic) - z_top).max(0.0);
                let wet = (z - z_top.max(phreatic)).max(0.0);
                sig_top + dry * s.gamma_unsat + wet * s.gamma_sat
            };
            for i in 0..n {
                let z = z_top + (i as f64 + 0.5) * h;
                let sig = sig_at(z);
                let uh = match heads {
                    None => GAMMA_W * (z - phreatic).max(0.0),
                    Some(_) if z <= phreatic => 0.0,
                    Some(h) => {
                        let (top, base) = h[i_layer];
                        let level = top + (base - top) * (z - z_top) / layer.thickness;
                        GAMMA_W * (z - level).max(0.0)
                    }
                };
                let se = (sig - uh).max(SE_MIN);
                let sigp = match s.precon {
                    Precon::Ocr(ocr) => se * ocr,
                    Precon::Pop(pop) => se + pop,
                    Precon::Age(t) => se * Precon::ocr_from_age(t, tau0, &s.model),
                };
                cells.push(Cell {
                    h0: h,
                    z0: z,
                    sig_tot0: sig,
                    u_hydro: uh,
                    sigp0: sigp,
                    material: s.model,
                    kv: s.kv,
                    kh: s.kh,
                    cv: s.cv,
                    ch: s.ch,
                    mv,
                    ck: s.ck,
                    gamma_unsat: s.gamma_unsat,
                    gamma_sat: s.gamma_sat,
                    dry0: (phreatic - (z - 0.5 * h)).clamp(0.0, h),
                    shansep: s.shansep,
                    sig_eff: se,
                    sig_eff_max: se,
                    eps: 0.0,
                    eps_vp: 0.0,
                    u: 0.0,
                    dsig: 0.0,
                    layer: i_layer,
                });
            }
            sig_top = sig_at(z_top + layer.thickness);
            z_top += layer.thickness;
        }
        Ok(Model {
            cells,
            strain,
            bottom,
            pvd: None,
            x: 0.0,
            stages: Vec::new(),
            tau0,
            age_tau0: layers.iter().any(|l| matches!(l.soil.precon, Precon::Age(_))).then_some(tau0),
            phreatic,
            submergence: false,
            ck_natural_strain: false,
            yield_stress: YieldStress::MaxStress,
            consolidation,
        })
    }

    /// Check what can be set after `new`: load stages, drains and `tau0`.
    /// `run` calls this first.
    pub fn validate(&self) -> Result<(), Error> {
        require(positive(self.tau0), || format!("tau0 must be positive, got {}", self.tau0))?;
        if let Some(built) = self.age_tau0 {
            require(self.tau0 == built, || {
                format!(
                    "tau0 was changed from {built} to {} after the column was built, but a soil has an \
                     equivalent age; give tau0 to Model::with_tau0",
                    self.tau0
                )
            })?;
        }
        if let Some(p) = &self.pvd {
            p.validate()?;
        }
        // The soils were checked when the column was built. This catches a
        // `consolidation` that was changed afterwards, and what depends on
        // the drains.
        match self.consolidation {
            Consolidation::Darcy => {
                require(self.cells.iter().all(|c| c.kv.is_some() && c.kh.is_some()), || {
                    "Darcy consolidation needs kv and kh for every soil".into()
                })?;
            }
            Consolidation::Terzaghi => {
                require(!self.ck_natural_strain, || {
                    "ck_natural_strain cannot be used with Terzaghi consolidation (there is no ck)".into()
                })?;
                require(self.cells.iter().all(|c| c.cv.is_some() && c.ck.is_none() && positive(c.mv)), || {
                    "Terzaghi consolidation needs cv for every soil and no ck; build the column with \
                     Model::with_consolidation"
                        .into()
                })?;
                if let Some(p) = self.pvd.as_ref().filter(|p| p.qw.is_some()) {
                    require(self.cells.iter().all(|c| c.z0 >= p.length || c.kh.is_some()), || {
                        "drains: well resistance (qw) with Terzaghi consolidation needs kh for every soil the drain \
                         crosses"
                            .into()
                    })?;
                }
            }
        }
        for s in &self.stages {
            require(non_negative(s.t_start), || format!("load: time must be >= 0, got {}", s.t_start))?;
            require(s.t_end.is_finite() && s.t_end >= s.t_start, || {
                format!("load: ramp ends at {}, before it starts at {}", s.t_end, s.t_start)
            })?;
            require(s.dsig.len() == self.cells.len() && s.dsig.iter().all(|d| d.is_finite()), || {
                "load: stress increase must be a finite number per cell".into()
            })?;
            if let Some((height, fill)) = &s.fill {
                fill.validate()?;
                require(height.is_finite(), || "load: fill height must be finite".into())?;
            }
        }
        Ok(())
    }

    /// Uniform load of infinite extent, applied instantly at `time`: no
    /// spreading with depth.
    pub fn add_uniform_load(&mut self, time: f64, dsigma: f64) {
        self.add_uniform_ramp(time, time, dsigma);
    }

    /// Uniform load of infinite extent, placed linearly between `t_start`
    /// and `t_end`.
    pub fn add_uniform_ramp(&mut self, t_start: f64, t_end: f64, dsigma: f64) {
        let dsig = vec![dsigma; self.cells.len()];
        self.push_stage(t_start, t_end, dsig, None);
    }

    /// Uniform fill of infinite extent with surface pressure `dsigma`,
    /// placed linearly between `t_start` and `t_end`. Its height is
    /// `dsigma / fill.gamma_unsat`. Use a negative `dsigma` to remove fill.
    pub fn add_uniform_fill(&mut self, t_start: f64, t_end: f64, dsigma: f64, fill: Fill) {
        let dsig = vec![dsigma; self.cells.len()];
        self.push_stage(t_start, t_end, dsig, Some((dsigma / fill.gamma_unsat, fill)));
    }

    fn push_stage(&mut self, t_start: f64, t_end: f64, dsig: Vec<f64>, fill: Option<(f64, Fill)>) {
        self.stages.push(Stage { t_start, t_end, dsig, fill });
    }

    /// Strip load, spread through the subsoil as an elastic half-space.
    /// Uses the position `x` of this vertical and the initial cell depths.
    pub fn add_strip_load(&mut self, load: &StripLoad) {
        let dsig = self.cells.iter().map(|c| load.sigma_z(self.x, c.z0)).collect();
        let fill = load.fill.map(|f| (load.q_at(self.x) / f.gamma_unsat, f));
        self.push_stage(load.time, load.t_end.unwrap_or(load.time), dsig, fill);
    }

    /// Fill lifts in place at time `t`, bottom to top, as (height, unit
    /// weights). A stage with negative height removes fill from the top.
    fn fill_stack(&self, t: f64) -> Vec<(f64, Fill)> {
        let mut stack: Vec<(f64, Fill)> = Vec::new();
        for s in &self.stages {
            let Some((height, fill)) = s.fill else { continue };
            let h = s.factor(t) * height;
            if h > 0.0 {
                stack.push((h, fill));
            } else {
                let mut remove = -h;
                while remove > 0.0 {
                    let Some(top) = stack.last_mut() else { break };
                    let cut = remove.min(top.0);
                    top.0 -= cut;
                    remove -= cut;
                    if top.0 <= 0.0 {
                        stack.pop();
                    }
                }
            }
        }
        stack
    }

    /// Reduction of total stress per cell [kPa] because material that
    /// started above the water table now lies below it, for the current
    /// cell thicknesses `thick` and the fill in place at time `t`.
    ///
    /// Every submerged metre goes from its unsaturated to its buoyant
    /// weight: `gamma_unsat - (gamma_sat - GAMMA_W)`. Soil that starts
    /// below the water table keeps its buoyant weight when it compresses,
    /// so it does not appear here. The relief acts on everything below the
    /// submerged material, without spreading.
    ///
    /// Also returns the items that are partly submerged, as (weight change
    /// per metre, first cell below the item). Only for those does the
    /// relief change with settlement; Newton needs them for the Jacobian.
    fn submergence_relief(&self, t: f64, thick: &[f64]) -> (Vec<f64>, Vec<(f64, usize)>) {
        let n = self.cells.len();
        // settlement of the bottom of each cell
        let mut s_bot = vec![0.0; n];
        for i in (0..n - 1).rev() {
            s_bot[i] = s_bot[i + 1] + self.cells[i + 1].h0 - thick[i + 1];
        }
        let s_surf = s_bot[0] + self.cells[0].h0 - thick[0];

        // fill: the base of the first lift starts `phreatic` above the water
        let mut acc = 0.0;
        let mut base = self.phreatic;
        let mut partly = Vec::new();
        for (height, f) in self.fill_stack(t) {
            let sub = (s_surf - base).clamp(0.0, height);
            let w = f.gamma_unsat - f.gamma_sat + GAMMA_W;
            acc += sub * w;
            if sub > 0.0 && sub < height {
                partly.push((w, 0));
            }
            base += height;
        }

        // soil above the water table, from the surface down
        let mut relief = vec![0.0; n];
        for (i, c) in self.cells.iter().enumerate() {
            relief[i] = acc;
            if c.dry0 > 0.0 {
                let dist = (self.phreatic - (c.z0 + 0.5 * c.h0)).max(0.0);
                let dry = c.dry0 * thick[i] / c.h0;
                let sub = (s_bot[i] - dist).clamp(0.0, dry.max(0.0));
                let w = c.gamma_unsat - c.gamma_sat + GAMMA_W;
                acc += sub * w;
                if sub > 0.0 && sub < dry {
                    partly.push((w, i + 1));
                }
            }
        }
        (relief, partly)
    }

    /// Stress increase per cell at time `t`: every stage weighted by the
    /// fraction that is in place at `t`. `step()` evaluates this at the end
    /// of the step (backward Euler).
    fn load_at(&self, t: f64) -> Vec<f64> {
        let mut d = vec![0.0; self.cells.len()];
        for s in &self.stages {
            let f = s.factor(t);
            if f > 0.0 {
                for (di, si) in d.iter_mut().zip(&s.dsig) {
                    *di += f * si;
                }
            }
        }
        d
    }

    /// Current thickness of a cell for a given strain.
    fn thickness(&self, h0: f64, eps: f64) -> f64 {
        match self.strain {
            StrainType::Natural => h0 * (-eps).exp(),
            StrainType::Linear => h0 * (1.0 - eps),
        }
    }

    pub fn settlement(&self) -> f64 {
        self.cells.iter().map(|c| c.h0 - self.thickness(c.h0, c.eps)).sum()
    }

    /// State of every cell, labelled with time `t`.
    pub fn snapshot(&self, t: f64) -> Profile {
        let mut top = self.settlement();
        let cells = self
            .cells
            .iter()
            .map(|c| {
                let h = self.thickness(c.h0, c.eps);
                let depth = top + 0.5 * h;
                top += h;
                let sig_yield = c.sig_yield(self.yield_stress);
                CellState {
                    z0: c.z0,
                    depth,
                    u: c.u,
                    sig_eff: c.sig_eff,
                    eps: c.eps,
                    eps_vp: c.eps_vp,
                    sig_yield,
                    su: c.shansep.map(|p| p.su(c.sig_eff, sig_yield)),
                    u_hydro: c.u_hydro,
                    sig_tot: c.sig_tot0 + c.dsig,
                    layer: c.layer,
                }
            })
            .collect();
        Profile { t, cells }
    }

    pub fn record(&self, t: f64) -> Record {
        let htot: f64 = self.cells.iter().map(|c| c.h0).sum();
        Record {
            t,
            settlement: self.settlement(),
            u_max: self.cells.iter().map(|c| c.u).fold(f64::MIN, f64::max),
            u_avg: self.cells.iter().map(|c| c.u * c.h0).sum::<f64>() / htot,
        }
    }

    /// One backward Euler step ending at `t_new`. State is only committed
    /// when Newton converges. Returns the number of iterations.
    pub fn step(&mut self, t_new: f64, dt: f64) -> Result<usize, String> {
        if self.consolidation == Consolidation::Terzaghi {
            return self.step_terzaghi(t_new, dt);
        }
        let n = self.cells.len();
        let load = self.load_at(t_new);
        let natural = self.strain == StrainType::Natural;
        // with natural strain the strain of the law is natural already
        let ck_natural = self.ck_natural_strain && !natural;
        // Net stress change: load minus submergence relief. The relief is a
        // second unknown next to u: Newton solves both together, see
        // `newton_with_relief`.
        let mut dsig = load.clone();
        let mut thick = vec![0.0; n];
        let mut relief = vec![0.0; n];
        if self.submergence {
            for (th, c) in thick.iter_mut().zip(&self.cells) {
                *th = self.thickness(c.h0, c.eps);
            }
            relief = self.submergence_relief(t_new, &thick).0;
        }
        let mut u: Vec<f64> = self.cells.iter().map(|c| c.u).collect();

        let (mut vol, mut dvol) = (vec![0.0; n], vec![0.0; n]);
        let (mut h, mut kv) = (vec![0.0; n], vec![0.0; n]);
        let (mut sink, mut ud) = (vec![0.0; n], vec![0.0; n]);
        let (mut de, mut dvp, mut se) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let (mut lo, mut di, mut up, mut rhs) =
            (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);

        for it in 1..=60 {
            if self.submergence {
                for i in 0..n {
                    dsig[i] = load[i] - relief[i];
                }
            }
            // --- cell quantities at the current iterate
            for i in 0..n {
                let c = &self.cells[i];
                se[i] = (c.sig_tot0 + dsig[i] - c.u_hydro - u[i]).max(SE_MIN);
                let inc = c.increment(se[i], dt, self.tau0);
                de[i] = inc.de;
                dvp[i] = inc.dvp;
                let eps_new = c.eps + inc.de;
                thick[i] = self.thickness(c.h0, eps_new);
                let kf = c.kfac(eps_new, ck_natural);
                // `validate` makes sure that kv and kh are there; without it
                // the step fails instead of using a made-up value
                kv[i] = c.kv.unwrap_or(f64::NAN) * kf;
                if natural {
                    // exact volume change over the step
                    let h_old = c.h0 * (-c.eps).exp();
                    h[i] = h_old * (-inc.de).exp();
                    vol[i] = h_old - h[i];
                    dvol[i] = h[i] * inc.dde_dse;
                } else {
                    h[i] = c.h0;
                    vol[i] = c.h0 * inc.de;
                    dvol[i] = c.h0 * inc.dde_dse;
                }
                sink[i] = 0.0;
                if let Some(p) = &self.pvd {
                    if t_new > p.t_install && c.z0 < p.length {
                        let kh = c.kh.unwrap_or(f64::NAN) * kf;
                        let de_ = p.de();
                        sink[i] = 8.0 * kh / (GAMMA_W * p.mu(c.z0, kh) * de_ * de_) * h[i];
                        ud[i] = p.drain_pressure(t_new, c.z0, self.phreatic, c.u_hydro);
                    }
                }
            }

            // --- submergence at this iterate: how far the relief in use is
            // from the relief that belongs to the settlement it produces
            let mut drelief: f64 = 0.0;
            let (mut gap, mut partly) = (Vec::new(), Vec::new());
            if self.submergence {
                let (r, items) = self.submergence_relief(t_new, &thick);
                gap = r.iter().zip(&relief).map(|(a, b)| a - b).collect();
                drelief = gap.iter().fold(0.0, |m: f64, g| m.max(g.abs()));
                partly = items;
            }

            // --- residual F and matrix A = -dF/du (tridiagonal, M-matrix)
            // F_i = vol_i/dt - sum_j T_ij (u_i - u_j) - sink_i (u_i - ud_i)
            for i in 0..n {
                let mut f = vol[i] / dt - sink[i] * (u[i] - ud[i]);
                let mut d = dvol[i] / dt + sink[i];
                lo[i] = 0.0;
                up[i] = 0.0;
                // upward neighbour or drained surface
                if i == 0 {
                    let t = 2.0 * kv[0] / (GAMMA_W * h[0]);
                    f -= t * u[0];
                    d += t;
                } else {
                    let t = 2.0
                        / (GAMMA_W * (h[i] / kv[i] + h[i - 1] / kv[i - 1]));
                    f -= t * (u[i] - u[i - 1]);
                    d += t;
                    lo[i] = -t;
                }
                // downward neighbour or bottom boundary
                if i == n - 1 {
                    if self.bottom == Bottom::Drained {
                        let t = 2.0 * kv[i] / (GAMMA_W * h[i]);
                        f -= t * u[i];
                        d += t;
                    }
                } else {
                    let t = 2.0
                        / (GAMMA_W * (h[i] / kv[i] + h[i + 1] / kv[i + 1]));
                    f -= t * (u[i] - u[i + 1]);
                    d += t;
                    up[i] = -t;
                }
                di[i] = d;
                rhs[i] = f;
            }

            // --- with submergence: u and the relief together
            let mut relief_step = Vec::new();
            if self.submergence {
                let tri = Tridiag::new(&lo, &di, &up);
                match newton_with_relief(&tri, &rhs, &dvol, &dvol, dt, &gap, &partly) {
                    Some((du, dr)) => {
                        rhs.copy_from_slice(&du);
                        relief_step = dr;
                    }
                    None => return Err("singular submergence coupling".into()),
                }
            }
            // --- Thomas solve A * du = F
            for i in 1..n {
                if self.submergence {
                    break;
                }
                let m = lo[i] / di[i - 1];
                di[i] -= m * up[i - 1];
                rhs[i] -= m * rhs[i - 1];
            }
            if !self.submergence {
                rhs[n - 1] /= di[n - 1];
                for i in (0..n - 1).rev() {
                    rhs[i] = (rhs[i] - up[i] * rhs[i + 1]) / di[i];
                }
            }

            let mut dmax: f64 = 0.0;
            for i in 0..n {
                let c = &self.cells[i];
                let u_cap = c.sig_tot0 + dsig[i] - c.u_hydro - SE_MIN;
                let u_new = (u[i] + rhs[i]).min(u_cap);
                dmax = dmax.max((u_new - u[i]).abs());
                u[i] = u_new;
            }
            if !dmax.is_finite() {
                return Err("Newton diverged".into());
            }
            if dmax < 1e-9 && drelief < RELIEF_TOL {
                // commit, re-evaluating the increment at the converged u
                for i in 0..n {
                    let c = &mut self.cells[i];
                    let s = (c.sig_tot0 + dsig[i] - c.u_hydro - u[i]).max(SE_MIN);
                    let inc = c.increment(s, dt, self.tau0);
                    c.commit(s, &inc, u[i]);
                    c.dsig = dsig[i];
                }
                return Ok(it);
            }
            for (r, dr) in relief.iter_mut().zip(&relief_step) {
                *r += dr;
            }
        }
        Err("Newton did not converge".into())
    }

    /// One step with Terzaghi consolidation, backward Euler:
    ///   mv_i h_i (u_i - u_i_old - dsig_step_i)/dt
    ///       = -sum_j T_ij (u_i - u_j) - sink_i (u_i - u_drain)
    /// with `dsig_step` the change of the net total stress over the step,
    /// `T` built as in the Darcy step with `cv*mv` in place of `k/gamma_w`,
    /// and `sink_i = 8 ch_i mv_i/(mu De^2) h_i`. The geometry is the
    /// initial one, whatever the strain measure. The system is linear in u:
    /// one Thomas solve. The constitutive model is then integrated at the
    /// effective stress that follows from u; strain does not act on u.
    ///
    /// With submergence the relief changes the total stress and depends on
    /// the settlement, so u and the relief are solved together with the
    /// same Newton step as in the Darcy model (`newton_with_relief`).
    fn step_terzaghi(&mut self, t_new: f64, dt: f64) -> Result<usize, String> {
        let n = self.cells.len();
        let load = self.load_at(t_new);
        let (mut lo, mut di, mut up) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let (mut store, mut base) = (vec![0.0; n], vec![0.0; n]);
        // resistance of half a cell: (h/2) / (cv mv)
        let mut half = vec![0.0; n];
        for (hf, c) in half.iter_mut().zip(&self.cells) {
            let Some(cv) = c.cv else { return Err("Terzaghi consolidation without cv".into()) };
            *hf = 0.5 * c.h0 / (cv * c.mv);
        }
        for i in 0..n {
            let c = &self.cells[i];
            store[i] = c.mv * c.h0;
            let mut d = store[i] / dt;
            // what the cell holds when nothing flows: old u plus the load of the step
            let mut b = d * (c.u + load[i] - c.dsig);
            if let Some(p) = &self.pvd {
                if t_new > p.t_install && c.z0 < p.length {
                    let Some(ch) = c.ch.or(c.cv) else { return Err("Terzaghi consolidation without cv".into()) };
                    // kh enters mu through the well resistance only;
                    // `validate` asks for it when the drain has a qw
                    let mu = p.mu(c.z0, c.kh.unwrap_or(f64::NAN));
                    let de_ = p.de();
                    let sink = 8.0 * ch * c.mv / (mu * de_ * de_) * c.h0;
                    d += sink;
                    b += sink * p.drain_pressure(t_new, c.z0, self.phreatic, c.u_hydro);
                }
            }
            // upward neighbour or drained surface
            if i == 0 {
                d += 1.0 / half[0];
            } else {
                let t = 1.0 / (half[i] + half[i - 1]);
                d += t;
                lo[i] = -t;
            }
            // downward neighbour or bottom boundary
            if i == n - 1 {
                if self.bottom == Bottom::Drained {
                    d += 1.0 / half[i];
                }
            } else {
                let t = 1.0 / (half[i] + half[i + 1]);
                d += t;
                up[i] = -t;
            }
            di[i] = d;
            base[i] = b;
        }
        let tri = Tridiag::new(&lo, &di, &up);

        if !self.submergence {
            let mut u = base;
            tri.solve(&mut u);
            if u.iter().any(|v| !v.is_finite()) {
                return Err("Terzaghi solve failed".into());
            }
            self.commit_terzaghi(&u, &load, dt);
            return Ok(1);
        }

        let natural = self.strain == StrainType::Natural;
        let mut thick: Vec<f64> = self.cells.iter().map(|c| self.thickness(c.h0, c.eps)).collect();
        let mut relief = self.submergence_relief(t_new, &thick).0;
        let mut u: Vec<f64> = self.cells.iter().map(|c| c.u).collect();
        let (mut dsig, mut dvol, mut f) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        for it in 1..=60 {
            for i in 0..n {
                let c = &self.cells[i];
                dsig[i] = load[i] - relief[i];
                let se = (c.sig_tot0 + dsig[i] - c.u_hydro - u[i]).max(SE_MIN);
                let inc = c.increment(se, dt, self.tau0);
                thick[i] = self.thickness(c.h0, c.eps + inc.de);
                dvol[i] = if natural { thick[i] * inc.dde_dse } else { c.h0 * inc.dde_dse };
            }
            let (r, partly) = self.submergence_relief(t_new, &thick);
            let gap: Vec<f64> = r.iter().zip(&relief).map(|(a, b)| a - b).collect();
            let drelief = gap.iter().fold(0.0, |m: f64, g| m.max(g.abs()));
            // residual of the linear system at this iterate
            for i in 0..n {
                let mut au = di[i] * u[i];
                if i > 0 {
                    au += lo[i] * u[i - 1];
                }
                if i < n - 1 {
                    au += up[i] * u[i + 1];
                }
                f[i] = base[i] - store[i] / dt * relief[i] - au;
            }
            let Some((du, dr)) = newton_with_relief(&tri, &f, &store, &dvol, dt, &gap, &partly) else {
                return Err("singular submergence coupling".into());
            };
            let mut dmax: f64 = 0.0;
            for (ui, d) in u.iter_mut().zip(&du) {
                *ui += d;
                dmax = dmax.max(d.abs());
            }
            if !dmax.is_finite() {
                return Err("Newton diverged".into());
            }
            if dmax < 1e-9 && drelief < RELIEF_TOL {
                self.commit_terzaghi(&u, &dsig, dt);
                return Ok(it);
            }
            for (r, d) in relief.iter_mut().zip(&dr) {
                *r += d;
            }
        }
        Err("Newton did not converge".into())
    }

    /// Integrate the constitutive model of every cell over the step at the
    /// effective stress that belongs to `u` and `dsig`, and store the state.
    fn commit_terzaghi(&mut self, u: &[f64], dsig: &[f64], dt: f64) {
        let tau0 = self.tau0;
        for ((c, &ui), &ds) in self.cells.iter_mut().zip(u).zip(dsig) {
            let s = (c.sig_tot0 + ds - c.u_hydro - ui).max(SE_MIN);
            let inc = c.increment(s, dt, tau0);
            c.commit(s, &inc, ui);
            c.dsig = ds;
        }
    }

    fn advance(&mut self, t: f64, end: f64, dt: f64, depth: u32) -> Result<(), Error> {
        if self.step(end, dt).is_err() {
            if depth >= 30 {
                return Err(Error::NoConvergence { t });
            }
            let half = 0.5 * dt;
            let midpoint = t + half;
            self.advance(t, midpoint, half, depth + 1)?;
            self.advance(midpoint, end, half, depth + 1)?;
        }
        Ok(())
    }

    /// Run to `t_end` on a geometric time grid that restarts at the start
    /// and end of every load stage and at drain installation. While a stage
    /// is being placed the step is capped at 1/20 of its duration.
    pub fn run(&mut self, t_end: f64, dt0: f64, growth: f64, dt_max: f64) -> Result<Vec<Record>, Error> {
        Ok(self.run_profiles(t_end, dt0, growth, dt_max, &[])?.0)
    }

    /// As `run`, and also return the state of all cells at each of
    /// `profile_times` (in that order). Profiles are interpolated linearly
    /// between the two steps around the requested time, so asking for them
    /// does not change the time grid or the results.
    pub fn run_profiles(
        &mut self,
        t_end: f64,
        dt0: f64,
        growth: f64,
        dt_max: f64,
        profile_times: &[f64],
    ) -> Result<(Vec<Record>, Vec<Profile>), Error> {
        let (records, profiles, _) = self.run_inner(t_end, dt0, growth, dt_max, profile_times, false)?;
        Ok((records, profiles))
    }

    /// As `run_profiles`, and also return the state just before and just
    /// after every load step: the start and the end of every load stage
    /// before `t_end`, in order of time. The time loop has a break point
    /// at each of these times, so these states are exact; asking for them
    /// does not change the time grid or the results.
    pub fn run_load_steps(
        &mut self,
        t_end: f64,
        dt0: f64,
        growth: f64,
        dt_max: f64,
        profile_times: &[f64],
    ) -> Result<ColumnRun, Error> {
        self.run_inner(t_end, dt0, growth, dt_max, profile_times, true)
    }

    fn run_inner(
        &mut self,
        t_end: f64,
        dt0: f64,
        growth: f64,
        dt_max: f64,
        profile_times: &[f64],
        load_steps: bool,
    ) -> Result<ColumnRun, Error> {
        self.validate()?;
        require(positive(t_end), || format!("end time must be positive, got {t_end}"))?;
        require(positive(dt0) && positive(dt_max), || {
            format!("time steps must be positive, got dt0 = {dt0}, dt_max = {dt_max}")
        })?;
        require(growth.is_finite() && growth >= 1.0, || format!("time step growth must be >= 1, got {growth}"))?;
        require(profile_times.iter().all(|&tp| tp >= 0.0 && tp <= t_end), || {
            format!("output times must lie between 0 and the end time {t_end}")
        })?;

        let mut breaks: Vec<f64> = self.stages.iter().flat_map(|l| [l.t_start, l.t_end]).collect();
        if let Some(p) = &self.pvd {
            breaks.extend([p.t_install, p.t_vacuum_start, p.t_vacuum_end]);
        }
        breaks.retain(|&t| t > 0.0 && t < t_end);
        breaks.push(t_end);
        breaks.sort_by(f64::total_cmp);
        breaks.dedup();

        let mut out = vec![self.record(0.0)];
        let mut profiles: Vec<Option<Profile>> = vec![None; profile_times.len()];
        let mut before = (!profiles.is_empty()).then(|| self.snapshot(0.0));
        if let Some(p0) = &before {
            for (slot, &tp) in profiles.iter_mut().zip(profile_times) {
                if tp <= 0.0 {
                    *slot = Some(Profile { t: tp, cells: p0.cells.clone() });
                }
            }
        }
        let mut stage_times: Vec<f64> = Vec::new();
        if load_steps {
            stage_times = self.stages.iter().flat_map(|l| [l.t_start, l.t_end]).filter(|&t| t < t_end).collect();
        }
        let mut steps: Vec<LoadStep> = Vec::new();
        let mut t = 0.0;
        for tb in breaks {
            // `t` is 0 or a break point here: a load step when a stage
            // starts or ends at it
            let mut open = stage_times.contains(&t).then(|| self.snapshot(t));
            // Every ramp starts and ends on a break point, so a ramp is
            // either active during this whole interval or not at all.
            let cap = self
                .stages
                .iter()
                .filter(|l| l.t_start <= t && t < l.t_end)
                .map(Stage::ramp_dt)
                .fold(dt_max, f64::min);
            let mut dt = dt0.min(cap);
            while t < tb {
                let proposed = t + dt;
                let last = proposed >= tb * (1.0 - 1e-12);
                let step = if last { tb - t } else { dt };
                // Use the exact breakpoint for stage activation, even when
                // adding the step length back to t would round past it.
                let end = if last { tb } else { proposed };
                self.advance(t, end, step, 0)?;
                t = end;
                out.push(self.record(t));
                if let Some(start) = open.take() {
                    steps.push(LoadStep { t: start.t, before: start, after: self.snapshot(t) });
                }
                if let Some(p0) = &mut before {
                    let p1 = self.snapshot(t);
                    for (slot, &tp) in profiles.iter_mut().zip(profile_times) {
                        if slot.is_none() && tp <= t {
                            *slot = Some(Profile::between(p0, &p1, tp));
                        }
                    }
                    *p0 = p1;
                }
                dt = (dt * growth).min(cap);
            }
        }
        // every requested time is <= t_end, so every slot is filled
        Ok((out, profiles.into_iter().flatten().collect(), steps))
    }
}

/// Linear interpolation of a result series at time `t`. A series from
/// `run` always has at least two records; a shorter one is returned as is
/// (NaN when empty).
pub fn record_at(recs: &[Record], t: f64) -> Record {
    if recs.len() < 2 {
        let nan = Record { t, settlement: f64::NAN, u_max: f64::NAN, u_avg: f64::NAN };
        return recs.first().map_or(nan, |r| Record { t, ..*r });
    }
    let i = recs.partition_point(|r| r.t < t).clamp(1, recs.len() - 1);
    let (r0, r1) = (&recs[i - 1], &recs[i]);
    let w = (t - r0.t) / (r1.t - r0.t);
    let mix = |a: f64, b: f64| a + (b - a) * w;
    Record {
        t,
        settlement: mix(r0.settlement, r1.settlement),
        u_max: mix(r0.u_max, r1.u_max),
        u_avg: mix(r0.u_avg, r1.u_avg),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn soil(a: f64, b: f64, c: f64, kv: f64, kh: f64, ocr: f64) -> Soil {
        Soil {
            name: "test".into(),
            gamma_unsat: 15.0,
            gamma_sat: 15.0,
            model: Material::abc(a, b, c),
            kv: Some(kv),
            kh: Some(kh),
            cv: None,
            ch: None,
            ck: None,
            precon: Precon::Ocr(ocr),
            shansep: None,
        }
    }

    /// Uniform effective stress, so the elastic model has a constant cv.
    fn uniform(m: &mut Model, se: f64) {
        for c in &mut m.cells {
            c.sig_tot0 = se + c.u_hydro;
            c.sig_eff = se;
            c.sigp0 = 1e9;
        }
    }

    #[test]
    fn terzaghi() {
        let (a, kv, se, hd) = (0.01, 1e-4, 100.0, 5.0);
        let layers = [Layer { thickness: hd, soil: soil(a, 0.1, 0.0, kv, kv, 1.0) }];
        let cv = kv * se / (GAMMA_W * a);
        for tv in [0.05, 0.2, 0.8] {
            let mut m = Model::new(&layers, 0.0, 0.05, StrainType::Linear, Bottom::Impervious).unwrap();
            uniform(&mut m, se);
            m.add_uniform_load(0.0, 1.0);
            let recs = m.run(tv * hd * hd / cv, 1e-4, 1.03, 1e9).unwrap();
            let exact: f64 = (0..200)
                .map(|k| {
                    let mk = (2 * k + 1) as f64 * std::f64::consts::FRAC_PI_2;
                    2.0 / (mk * mk) * (-mk * mk * tv).exp()
                })
                .sum();
            let got = recs.last().unwrap().u_avg;
            assert!((got - exact).abs() < 0.01, "Tv={tv}: {got} vs {exact}");
        }
    }

    /// `ck_natural_strain`: late in the consolidation of an elastic layer
    /// under a large load the strain is the final one, `eps = a ln(s1/s0)`,
    /// and the excess pore pressure decays as `exp(-pi^2 cv t / (4 H^2))`
    /// with `cv = k s1 / (gamma_w a)`. With the option the permeability is
    /// `k0 (1 - eps)^(ln 10 / ck)`, without it `k0 10^(-eps/ck)`.
    #[test]
    fn ck_on_natural_strain_sets_the_late_decay_rate() {
        let (a, kv, se, hd, q, ck): (f64, f64, f64, f64, f64, f64) = (0.2, 1e-4, 10.0, 5.0, 90.0, 0.5);
        let mut s = soil(a, 0.3, 0.0, kv, kv, 1.0);
        s.ck = Some(ck);
        s.precon = Precon::Pop(0.0); // `uniform` sets the stresses
        let layers = [Layer { thickness: hd, soil: s }];
        let eps = a * ((se + q) / se).ln();
        let factors = [(false, 10f64.powf(-eps / ck)), (true, (1.0 - eps).powf(std::f64::consts::LN_10 / ck))];
        assert!(factors[1].1 < 0.6 * factors[0].1, "the two laws must differ clearly in this test");
        for (on, factor) in factors {
            let cv = kv * factor * (se + q) / (GAMMA_W * a);
            let rate = std::f64::consts::PI.powi(2) * cv / (4.0 * hd * hd);
            let (t1, t2) = (3.0 * hd * hd / cv, 4.0 * hd * hd / cv);
            let mut u = [0.0; 2];
            for (k, t) in [t1, t2].into_iter().enumerate() {
                let mut m = Model::new(&layers, 0.0, 0.05, StrainType::Linear, Bottom::Impervious).unwrap();
                uniform(&mut m, se);
                m.ck_natural_strain = on;
                m.add_uniform_load(0.0, q);
                u[k] = m.run(t, 1e-4, 1.02, 0.002 * hd * hd / cv).unwrap().last().unwrap().u_avg;
            }
            let got = (u[0] / u[1]).ln() / (t2 - t1);
            assert!((got / rate - 1.0).abs() < 0.01, "option {on}: decay rate {got} vs {rate}");
        }
    }

    /// With natural strain the strain of the permeability law is natural
    /// already, so the option changes nothing, bit for bit.
    #[test]
    fn ck_natural_strain_changes_nothing_with_natural_strain() {
        let mut s = soil(0.02, 0.2, 0.01, 1e-4, 1e-4, 1.2);
        s.precon = Precon::Pop(10.0);
        s.ck = Some(0.5);
        let layers = [Layer { thickness: 5.0, soil: s }];
        let run = |on: bool| {
            let mut m = Model::new(&layers, 0.0, 0.25, StrainType::Natural, Bottom::Drained).unwrap();
            m.ck_natural_strain = on;
            m.add_uniform_load(0.0, 50.0);
            m.run(200.0, 0.01, 1.2, 1e9).unwrap().last().unwrap().settlement
        };
        assert_eq!(run(false).to_bits(), run(true).to_bits());
    }

    /// Olson (1977): Terzaghi consolidation under a load that increases
    /// linearly up to time tc, single drainage. Average excess pore
    /// pressure over the final load.
    #[test]
    fn olson_ramp() {
        let (a, kv, se, hd) = (0.01, 1e-4, 100.0, 5.0);
        let layers = [Layer { thickness: hd, soil: soil(a, 0.1, 0.0, kv, kv, 1.0) }];
        let cv = kv * se / (GAMMA_W * a);
        let tc_dimless = 0.2;
        let days = |tv: f64| tv * hd * hd / cv;
        for tv in [0.5 * tc_dimless, tc_dimless, 2.0 * tc_dimless] {
            let mut m = Model::new(&layers, 0.0, 0.05, StrainType::Linear, Bottom::Impervious).unwrap();
            uniform(&mut m, se);
            m.add_uniform_ramp(0.0, days(tc_dimless), 1.0);
            let recs = m.run(days(tv), 1e-4, 1.03, 1e9).unwrap();
            let exact: f64 = (0..200)
                .map(|k| {
                    let mk = (2 * k + 1) as f64 * std::f64::consts::FRAC_PI_2;
                    let m2 = mk * mk;
                    let decay = if tv <= tc_dimless {
                        1.0 - (-m2 * tv).exp()
                    } else {
                        // (exp(M^2 Tc) - 1) * exp(-M^2 T), written without the large exponent
                        (-m2 * (tv - tc_dimless)).exp() - (-m2 * tv).exp()
                    };
                    2.0 / (m2 * m2) * decay
                })
                .sum::<f64>()
                / tc_dimless;
            let got = recs.last().unwrap().u_avg;
            assert!((got - exact).abs() < 0.01, "Tv={tv}: {got} vs {exact}");
        }
    }

    #[test]
    fn stage_factor() {
        let ramp = Stage { t_start: 10.0, t_end: 30.0, dsig: vec![], fill: None };
        for (t, want) in [(0.0, 0.0), (10.0, 0.0), (15.0, 0.25), (30.0, 1.0), (99.0, 1.0)] {
            assert_eq!(ramp.factor(t), want, "t = {t}");
        }
        // instant stage: active in the step that starts at its time
        let step = Stage { t_start: 10.0, t_end: 10.0, dsig: vec![], fill: None };
        assert_eq!(step.factor(10.0), 0.0);
        assert_eq!(step.factor(10.0 + 1e-9), 1.0);
    }

    /// A ramp never builds up the full load as excess pore pressure, lags
    /// behind the instant step in settlement, and ends at the same final
    /// settlement in an elastic soil.
    #[test]
    fn ramp_lowers_pore_pressure() {
        let layers = [Layer { thickness: 5.0, soil: soil(0.01, 0.1, 0.0, 1e-4, 1e-4, 1.0) }];
        let run = |t_ramp: f64| {
            let mut m = Model::new(&layers, 0.0, 0.1, StrainType::Linear, Bottom::Impervious).unwrap();
            uniform(&mut m, 100.0);
            m.add_uniform_ramp(0.0, t_ramp, 10.0);
            m.run(5000.0, 1e-3, 1.1, 100.0).unwrap()
        };
        let (step, ramp) = (run(0.0), run(50.0));
        let peak = |r: &[Record]| r.iter().map(|x| x.u_avg).fold(0.0, f64::max);
        assert!(peak(&step) > 9.0, "step peak {}", peak(&step));
        assert!(peak(&ramp) < 0.8 * peak(&step), "ramp peak {}", peak(&ramp));
        assert!(record_at(&ramp, 50.0).settlement < record_at(&step, 50.0).settlement);
        let (s_step, s_ramp) = (step.last().unwrap().settlement, ramp.last().unwrap().settlement);
        assert!((s_step - s_ramp).abs() < 1e-6 * s_step, "{s_step} vs {s_ramp}");
    }

    /// Root of `s = f(s)` for a decreasing `f`, by bisection on [0, hi].
    fn fixed_point(f: impl Fn(f64) -> f64, hi: f64) -> f64 {
        let (mut lo, mut hi) = (0.0, hi);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid < f(mid) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    const TEST_FILL: Fill = Fill { gamma_unsat: 18.0, gamma_sat: 20.0 };

    /// Elastic, drained layer with the water table at the surface under a
    /// uniform fill. The final settlement satisfies
    ///   s = f(q - (gamma_unsat - gamma_sat + GAMMA_W) * min(s, h_fill))
    /// with f the elastic compression of the layer. Checked for a fill that
    /// submerges partly (5 m high) and completely (0.5 m high under an
    /// extra surcharge), in both strain measures.
    #[test]
    fn submerged_fill() {
        let (a, se, hl) = (0.1, 50.0, 10.0);
        let layers = [Layer { thickness: hl, soil: soil(a, 0.2, 0.0, 10.0, 10.0, 1.0) }];
        let dgam = TEST_FILL.gamma_unsat - TEST_FILL.gamma_sat + GAMMA_W;
        for strain in [StrainType::Linear, StrainType::Natural] {
            for (q_fill, q_extra) in [(90.0, 0.0), (9.0, 80.0)] {
                let mut m = Model::new(&layers, 0.0, 0.1, strain, Bottom::Drained).unwrap();
                uniform(&mut m, se);
                m.submergence = true;
                m.add_uniform_fill(0.0, 0.0, q_fill, TEST_FILL);
                m.add_uniform_load(0.0, q_extra);
                let got = m.run(1000.0, 0.01, 1.2, 100.0).unwrap().last().unwrap().settlement;

                let h_fill = q_fill / TEST_FILL.gamma_unsat;
                let compression = |q: f64| {
                    let eps = a * ((se + q) / se).ln();
                    match strain {
                        StrainType::Linear => hl * eps,
                        StrainType::Natural => hl * (1.0 - (-eps).exp()),
                    }
                };
                let exact = fixed_point(|s| compression(q_fill + q_extra - dgam * s.min(h_fill)), hl);
                let dry = compression(q_fill + q_extra);
                assert!(exact < 0.99 * dry, "test must have a real submergence effect");
                assert!((got - exact).abs() < 1e-3 * exact, "{strain:?} q={q_fill}: {got} vs {exact}");
            }
        }
    }

    /// Soil above the water table submerges too. A stiff 1 m crust above
    /// the water table on a soft elastic layer behaves like a 1 m fill
    /// standing at the water table.
    #[test]
    fn submerged_crust() {
        let (a, se, hl, q) = (0.1, 50.0, 10.0, 90.0);
        let layers = [
            Layer { thickness: 1.0, soil: soil(1e-9, 0.2, 0.0, 10.0, 10.0, 1.0) },
            Layer { thickness: hl, soil: soil(a, 0.2, 0.0, 10.0, 10.0, 1.0) },
        ];
        let mut m = Model::new(&layers, 1.0, 0.1, StrainType::Linear, Bottom::Drained).unwrap();
        uniform(&mut m, se);
        m.submergence = true;
        m.add_uniform_load(0.0, q);
        let got = m.run(1000.0, 0.01, 1.2, 100.0).unwrap().last().unwrap().settlement;
        // soil() uses gamma_unsat = gamma_sat, so a submerged metre loses GAMMA_W
        let exact = fixed_point(|s| hl * a * ((se + q - GAMMA_W * s.min(1.0)) / se).ln(), hl);
        assert!((got - exact).abs() < 1e-3 * exact, "{got} vs {exact}");
    }

    /// With the water table below the column nothing can submerge and the
    /// switch has no effect at all. (A water table inside the column always
    /// submerges some soil: the cells just above it sink into it.)
    #[test]
    fn deep_water_table_no_submergence() {
        let layers = [Layer { thickness: 6.0, soil: soil(0.02, 0.2, 0.01, 1e-3, 1e-3, 1.3) }];
        let run = |on: bool| {
            let mut m = Model::new(&layers, 50.0, 0.1, StrainType::Natural, Bottom::Drained).unwrap();
            m.submergence = on;
            m.add_uniform_fill(0.0, 20.0, 90.0, TEST_FILL);
            m.run(3000.0, 0.01, 1.15, 250.0).unwrap()
        };
        let (off, on) = (run(false), run(true));
        assert!(off.last().unwrap().settlement > 0.5 && off.last().unwrap().settlement < 4.0);
        for (a, b) in off.iter().zip(&on) {
            assert_eq!((a.settlement, a.u_avg, a.u_max), (b.settlement, b.u_avg, b.u_max));
        }
    }

    /// Removing fill takes it from the top of the stack.
    #[test]
    fn fill_stack_order() {
        let layers = [Layer { thickness: 1.0, soil: soil(0.01, 0.1, 0.0, 1.0, 1.0, 1.0) }];
        let mut m = Model::new(&layers, 0.0, 0.5, StrainType::Linear, Bottom::Drained).unwrap();
        let sand = Fill { gamma_unsat: 18.0, gamma_sat: 20.0 };
        let clay = Fill { gamma_unsat: 15.0, gamma_sat: 16.0 };
        m.add_uniform_fill(0.0, 0.0, 36.0, sand); // 2 m
        m.add_uniform_fill(10.0, 20.0, 30.0, clay); // 2 m, ramped
        m.add_uniform_fill(30.0, 30.0, -45.0, clay); // remove 3 m
        assert_eq!(m.fill_stack(5.0), vec![(2.0, sand)]);
        assert_eq!(m.fill_stack(15.0), vec![(2.0, sand), (1.0, clay)]);
        assert_eq!(m.fill_stack(25.0), vec![(2.0, sand), (2.0, clay)]);
        assert_eq!(m.fill_stack(40.0), vec![(1.0, sand)]);
    }

    /// Pore pressure profile against Terzaghi's series, top drained:
    ///   u(z)/q = sum 2/M * sin(M z/H) * exp(-M^2 Tv)
    /// and the bookkeeping of a profile: fixed base, effective stress, and
    /// no influence of the profile request on the run itself.
    #[test]
    fn terzaghi_profile() {
        let (a, kv, se, hd, tv) = (0.01, 1e-4, 100.0, 5.0, 0.2);
        let layers = [Layer { thickness: hd, soil: soil(a, 0.1, 0.0, kv, kv, 1.0) }];
        let t_end = tv * hd * hd / (kv * se / (GAMMA_W * a));
        let build = || {
            let mut m = Model::new(&layers, 0.0, 0.05, StrainType::Linear, Bottom::Impervious).unwrap();
            uniform(&mut m, se);
            m.add_uniform_load(0.0, 1.0);
            m
        };
        let plain = build().run(t_end, 1e-4, 1.03, 1e9).unwrap();
        let (recs, profiles) = build().run_profiles(t_end, 1e-4, 1.03, 1e9, &[t_end, 0.0, 0.5 * t_end]).unwrap();
        assert_eq!(profiles.iter().map(|p| p.t).collect::<Vec<_>>(), [t_end, 0.0, 0.5 * t_end]);
        for (r, q) in plain.iter().zip(&recs) {
            assert_eq!((r.t, r.settlement, r.u_avg), (q.t, q.settlement, q.u_avg));
        }

        let end = &profiles[0];
        for c in &end.cells {
            let exact: f64 = (0..200)
                .map(|k| {
                    let mk = (2 * k + 1) as f64 * std::f64::consts::FRAC_PI_2;
                    2.0 / mk * (mk * c.z0 / hd).sin() * (-mk * mk * tv).exp()
                })
                .sum();
            assert!((c.u - exact).abs() < 0.01, "z={}: {} vs {exact}", c.z0, c.u);
            assert!((c.sig_eff - (se + 1.0 - c.u)).abs() < 1e-9);
            assert_eq!(c.eps_vp, 0.0);
        }
        // the surface has come down by the settlement, the base has not moved
        let s = recs.last().unwrap().settlement;
        let (top, base) = (end.cells[0], end.cells[end.cells.len() - 1]);
        assert!((top.depth - (top.z0 + s)).abs() < 1e-4 && (base.depth - base.z0).abs() < 1e-4);
        assert!(top.depth > top.z0 && base.depth > base.z0);

        // t = 0 is the initial state; a time between steps lies between its neighbours
        assert!(profiles[1].cells.iter().all(|c| c.u == 0.0 && c.eps == 0.0 && (c.depth - c.z0).abs() < 1e-12));
        let mid = &profiles[2].cells[50];
        assert!(mid.u > end.cells[50].u && mid.u < 1.0);
    }

    #[test]
    fn hansbo() {
        let (a, kh, se) = (0.01, 2e-4, 100.0);
        let layers = [Layer { thickness: 5.0, soil: soil(a, 0.1, 0.0, 1e-12, kh, 1.0) }];
        let pvd = Pvd {
            spacing: 1.2,
            pattern: DrainPattern::Triangular,
            dw: 0.066,
            ds: 0.15,
            kh_ks: 3.0,
            qw: None,
            length: 5.0,
            t_install: 0.0,
            vacuum: 0.0, water_depth: None, t_vacuum_start: 0.0, t_vacuum_end: f64::INFINITY,
        };
        let ch = kh * se / (GAMMA_W * a);
        let rate = 8.0 * ch / (pvd.mu(1.0, kh) * pvd.de().powi(2));
        for uh in [0.3, 0.9] {
            let t = -(1.0f64 - uh).ln() / rate;
            let mut m = Model::new(&layers, 0.0, 0.25, StrainType::Linear, Bottom::Impervious).unwrap();
            uniform(&mut m, se);
            m.add_uniform_load(0.0, 1.0);
            m.pvd = Some(pvd.clone());
            let recs = m.run(t, 1e-4, 1.03, 1e9).unwrap();
            let got = recs.last().unwrap().u_avg;
            assert!((got - (1.0 - uh)).abs() < 0.01, "Uh={uh}: {got}");
        }
    }

    /// `Pvd::mu` against the radial flow solution it stands for, integrated
    /// numerically: with equal strain the flow through a cylinder of radius
    /// r is the volume change outside it, `du/dr = (re^2 - r^2)/(2 k r)`
    /// per unit of `gamma_w * strain rate`, with `k = ks` inside the smear
    /// zone. The mean of `u` over the soil between drain and outer radius
    /// is `mu De^2/(8 kh)`. Also the two limits: Barron's expression
    /// without smear and Hansbo's short form for large n.
    #[test]
    fn mu_is_the_mean_of_the_radial_solution() {
        for (spacing, dw, ds, kh_ks) in [(1.2, 0.066, 0.15, 3.0), (0.5, 0.066, 0.2, 5.0), (2.5, 0.25, 0.25, 1.0)] {
            let pvd = Pvd {
                spacing,
                pattern: DrainPattern::Triangular,
                dw,
                ds,
                kh_ks,
                qw: None,
                length: 5.0,
                t_install: 0.0,
                vacuum: 0.0, water_depth: None, t_vacuum_start: 0.0, t_vacuum_end: f64::INFINITY,
            };
            pvd.validate().unwrap();
            let (rw, rs, re) = (0.5 * dw, 0.5 * ds, 0.5 * pvd.de());
            let steps = 200_000;
            let dr = (re - rw) / steps as f64;
            let (mut u, mut sum) = (0.0, 0.0);
            for i in 0..steps {
                let r = rw + (i as f64 + 0.5) * dr;
                let k = if r < rs { 1.0 / kh_ks } else { 1.0 };
                let du = (re * re - r * r) / (2.0 * k * r) * dr;
                sum += (u + 0.5 * du) * 2.0 * r * dr;
                u += du;
            }
            let numeric = 8.0 * sum / (re * re - rw * rw) / pvd.de().powi(2);
            let mu = pvd.mu(0.0, 1.0);
            assert!((mu / numeric - 1.0).abs() < 1e-4, "spacing {spacing}: mu {mu} vs {numeric}");

            let n = pvd.de() / dw;
            if ds == dw {
                let barron = n * n / (n * n - 1.0) * n.ln() - (3.0 * n * n - 1.0) / (4.0 * n * n);
                assert!((mu - barron).abs() < 1e-12, "{mu} vs {barron}");
            }
        }
        // large n: the short form
        let wide =
            Pvd { spacing: 200.0, pattern: DrainPattern::Square, dw: 0.05, ds: 0.1, kh_ks: 2.0, qw: None, length: 5.0, t_install: 0.0, vacuum: 0.0, water_depth: None, t_vacuum_start: 0.0, t_vacuum_end: f64::INFINITY };
        let short = (wide.de() / 0.1).ln() + 2.0 * 2.0f64.ln() - 0.75;
        assert!((wide.mu(0.0, 1.0) - short).abs() < 1e-5);
    }

    /// Drained creep at s' = s'p follows eps = c ln(1 + t/tau0).
    #[test]
    fn creep() {
        let c = 0.01;
        let layers = [Layer { thickness: 1.0, soil: soil(0.01, 0.1, c, 1e3, 1e3, 1.0) }];
        for strain in [StrainType::Linear, StrainType::Natural] {
            let mut m = Model::new(&layers, 0.0, 0.25, strain, Bottom::Drained).unwrap();
            m.run(1000.0, 1e-3, 1.05, 1e9).unwrap();
            let exact = c * (1001.0f64).ln();
            for cell in &m.cells {
                assert!((cell.eps - exact).abs() < 0.02 * exact, "{} vs {exact}", cell.eps);
            }
        }
    }

    /// NEN-Bjerrum creep on log10: drained at s' = s'p the strain follows
    ///   eps = C_alpha * log10(1 + t/tau0)
    #[test]
    fn nen_bjerrum_creep() {
        let c_alpha = 0.02;
        let mut s = soil(0.01, 0.1, 0.0, 1e3, 1e3, 1.0);
        s.model = Material::nen_bjerrum(0.02, 0.25, c_alpha);
        let layers = [Layer { thickness: 1.0, soil: s }];
        let mut m = Model::new(&layers, 0.0, 0.25, StrainType::Linear, Bottom::Drained).unwrap();
        m.run(1000.0, 1e-3, 1.05, 1e9).unwrap();
        let exact = c_alpha * (1001.0f64).log10();
        for cell in &m.cells {
            assert!((cell.eps - exact).abs() < 0.02 * exact, "{} vs {exact}", cell.eps);
        }
    }

    /// NEN-Bjerrum with RR, CR, C_alpha gives the same result as abc with
    /// a = RR/ln 10, b = CR/ln 10, c = C_alpha/ln 10 in linear strain, in a
    /// full calculation with consolidation, drains and two load stages.
    #[test]
    fn nen_bjerrum_matches_abc() {
        let (rr, cr, c_alpha) = (0.04, 0.35, 0.015);
        let ln10 = std::f64::consts::LN_10;
        let run = |model: Material| {
            let mut s = soil(0.01, 0.1, 0.0, 2e-4, 4e-4, 1.3);
            s.model = model;
            let layers = [Layer { thickness: 6.0, soil: s }];
            let mut m = Model::new(&layers, 0.5, 0.2, StrainType::Linear, Bottom::Drained).unwrap();
            m.pvd = Some(Pvd {
                spacing: 1.5,
                pattern: DrainPattern::Square,
                dw: 0.066,
                ds: 0.15,
                kh_ks: 3.0,
                qw: None,
                length: 5.0,
                t_install: 10.0,
                vacuum: 0.0, water_depth: None, t_vacuum_start: 0.0, t_vacuum_end: f64::INFINITY,
            });
            m.add_uniform_load(0.0, 40.0);
            m.add_uniform_ramp(60.0, 90.0, 30.0);
            m.run(2000.0, 0.01, 1.15, 100.0).unwrap()
        };
        let nen = run(Material::nen_bjerrum(rr, cr, c_alpha));
        let abc = run(Material::abc(rr / ln10, cr / ln10, c_alpha / ln10));
        assert!(nen.last().unwrap().settlement > 0.3, "the case must be a real one");
        assert_eq!(nen.len(), abc.len());
        for (x, y) in nen.iter().zip(&abc) {
            assert!((x.settlement - y.settlement).abs() < 1e-12 && (x.u_avg - y.u_avg).abs() < 1e-9);
        }
    }

    /// NEN-Bjerrum parameters do not exist in natural strain.
    #[test]
    fn nen_bjerrum_needs_linear_strain() {
        let mut s = soil(0.01, 0.1, 0.0, 1e-3, 1e-3, 1.0);
        s.model = Material::nen_bjerrum(0.04, 0.35, 0.015);
        let layers = [Layer { thickness: 1.0, soil: s }];
        let natural = Model::new(&layers, 0.0, 0.25, StrainType::Natural, Bottom::Drained);
        assert!(matches!(natural, Err(Error::InvalidInput(msg)) if msg.contains("linear strain")));
        assert!(Model::new(&layers, 0.0, 0.25, StrainType::Linear, Bottom::Drained).is_ok());
    }

    /// Natural strain can never compress a cell beyond its thickness.
    #[test]
    fn natural_strain_bounded() {
        let layers = [Layer { thickness: 2.0, soil: soil(0.05, 0.5, 0.03, 1e-3, 1e-3, 1.0) }];
        let mut m = Model::new(&layers, 0.0, 0.1, StrainType::Natural, Bottom::Drained).unwrap();
        m.add_uniform_load(0.0, 500.0);
        let recs = m.run(10_000.0, 0.01, 1.2, 500.0).unwrap();
        let s = recs.last().unwrap().settlement;
        assert!(s > 1.0 && s < 2.0, "settlement {s}");
    }
}
