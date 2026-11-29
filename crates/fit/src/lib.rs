//! Calibration of a cross-section on settlement plates.
//!
//! Fit parameters act per soil:
//! - `Permeability`: multiplier on `kv` and `kh` together; with Terzaghi
//!   consolidation on `cv` and `ch` (and on a `kv`, `kh` that is given)
//! - `B`: multiplier on b (or CR)
//! - `C`: multiplier on c (or C_alpha)
//! - `Pop`: shift added to POP [kPa]
//!
//! Multipliers are fitted in log space, so they stay positive and a factor
//! 2 up counts the same as a factor 2 down. The POP shift is fitted as it
//! is. The residual per observation is measured minus computed settlement
//! at the plate's x, times its weight.

pub mod lm;

pub use lm::LmOptions;

use isotache1d::{Error, Material, Precon, Section};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ParamKind {
    Permeability,
    B,
    C,
    Pop,
}

impl ParamKind {
    /// Multipliers are fitted in log space; the POP shift is not.
    pub fn is_multiplier(self) -> bool {
        self != ParamKind::Pop
    }

    pub fn label(self) -> &'static str {
        match self {
            ParamKind::Permeability => "k multiplier",
            ParamKind::B => "b multiplier",
            ParamKind::C => "c multiplier",
            ParamKind::Pop => "POP shift [kPa]",
        }
    }
}

/// One parameter to fit. `start`, `lower` and `upper` are a multiplier
/// (1 = unchanged) or, for `Pop`, a shift in kPa (0 = unchanged).
#[derive(Clone, Debug, PartialEq)]
pub struct FitParam {
    pub soil: String,
    pub kind: ParamKind,
    pub start: f64,
    pub lower: f64,
    pub upper: f64,
}

impl FitParam {
    /// Start from the values in the section, with wide default bounds:
    /// multipliers between 0.01 and 100 (b no lower than keeps b > a), POP
    /// shift between minus the current POP and +100 kPa.
    pub fn new(section: &Section, soil: &str, kind: ParamKind) -> Result<FitParam, Error> {
        let s = section
            .layers
            .iter()
            .map(|l| &l.soil)
            .find(|s| s.name == soil)
            .ok_or_else(|| Error::InvalidInput(format!("fit: no layer uses soil '{soil}'")))?;
        let (start, lower, upper) = match kind {
            ParamKind::Permeability | ParamKind::C => (1.0, 0.01, 100.0),
            ParamKind::B => {
                let (a, b) = match s.model {
                    Material::Abc(m) => (m.a, m.b),
                    Material::NenBjerrum(m) => (m.rr, m.cr),
                };
                (1.0, (1.001 * a / b).max(0.01), 100.0)
            }
            ParamKind::Pop => match s.precon {
                Precon::Pop(pop) => (0.0, -pop, 100.0),
                Precon::Ocr(_) | Precon::Age(_) => {
                    return Err(Error::InvalidInput(format!(
                        "fit: soil '{soil}' is defined with OCR or an equivalent age, so its POP cannot be fitted"
                    )))
                }
            },
        };
        Ok(FitParam { soil: soil.to_string(), kind, start, lower, upper })
    }
}

/// One reading of a settlement plate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Observation {
    pub x: f64,
    /// time [day], > 0
    pub t: f64,
    /// measured settlement [m]
    pub settlement: f64,
    /// weight of the residual; 1 for an ordinary reading
    pub weight: f64,
}

/// Time grid of the calculations, as in `Section::run`.
#[derive(Clone, Copy, Debug)]
pub struct TimeGrid {
    pub dt0: f64,
    pub growth: f64,
    pub dt_max: f64,
}

#[derive(Clone, Debug)]
pub struct FitResult {
    pub params: Vec<FitParam>,
    /// fitted multiplier or shift per parameter
    pub values: Vec<f64>,
    /// computed settlement per observation with the fitted values [m]
    pub computed: Vec<f64>,
    /// root mean square of measured minus computed, unweighted [m]
    pub rms: f64,
    /// the same before fitting, at the start values [m]
    pub rms_start: f64,
    /// Correlation between the fitted parameters (multipliers in log
    /// space), from `(J^T J)^-1`. `None` when the plates cannot tell the
    /// parameters apart.
    pub correlation: Option<Vec<Vec<f64>>>,
    /// Per parameter: true when it has no effect on any reading, for
    /// instance a soil that lies under no plate. Such a parameter keeps its
    /// start value.
    pub no_effect: Vec<bool>,
    pub iterations: usize,
    pub converged: bool,
    /// number of model runs
    pub evaluations: usize,
}

fn invalid<T>(msg: String) -> Result<T, Error> {
    Err(Error::InvalidInput(msg))
}

/// The section with the fit values applied to its soils.
pub fn apply(section: &Section, params: &[FitParam], values: &[f64]) -> Result<Section, Error> {
    let mut out = section.clone();
    for (p, &v) in params.iter().zip(values) {
        let mut found = false;
        for soil in out.layers.iter_mut().map(|l| &mut l.soil).filter(|s| s.name == p.soil) {
            found = true;
            match p.kind {
                ParamKind::Permeability => {
                    // with Terzaghi the rate is set by cv and ch
                    for k in [&mut soil.kv, &mut soil.kh, &mut soil.cv, &mut soil.ch].into_iter().flatten() {
                        *k *= v;
                    }
                }
                ParamKind::B => match &mut soil.model {
                    Material::Abc(m) => m.b *= v,
                    Material::NenBjerrum(m) => m.cr *= v,
                },
                ParamKind::C => match &mut soil.model {
                    Material::Abc(m) => m.c *= v,
                    Material::NenBjerrum(m) => m.c_alpha *= v,
                },
                ParamKind::Pop => match &mut soil.precon {
                    Precon::Pop(pop) => *pop += v,
                    Precon::Ocr(_) | Precon::Age(_) => {
                        return invalid(format!(
                            "fit: soil '{}' is defined with OCR or an equivalent age, so its POP cannot be fitted",
                            p.soil
                        ))
                    }
                },
            }
        }
        if !found {
            return invalid(format!("fit: no layer uses soil '{}'", p.soil));
        }
    }
    Ok(out)
}

/// Computed settlement at every observation.
pub fn predict(section: &Section, obs: &[Observation], grid: &TimeGrid) -> Result<Vec<f64>, Error> {
    let mut xs: Vec<f64> = obs.iter().map(|o| o.x).collect();
    let mut times: Vec<f64> = obs.iter().map(|o| o.t).collect();
    for v in [&mut xs, &mut times] {
        v.sort_by(f64::total_cmp);
        v.dedup();
    }
    let res = section.run(&xs, &times, grid.dt0, grid.growth, grid.dt_max)?;
    let index = |sorted: &[f64], v: f64| sorted.partition_point(|&s| s < v);
    Ok(obs.iter().map(|o| res.settlement[index(&xs, o.x)][index(&times, o.t)]).collect())
}

fn rms(obs: &[Observation], computed: &[f64]) -> f64 {
    let sum: f64 = obs.iter().zip(computed).map(|(o, c)| (o.settlement - c).powi(2)).sum();
    (sum / obs.len() as f64).sqrt()
}

/// Fit `params` so that the section reproduces the plate readings.
pub fn fit(
    section: &Section,
    obs: &[Observation],
    params: &[FitParam],
    grid: &TimeGrid,
    opts: &LmOptions,
) -> Result<FitResult, Error> {
    if params.is_empty() {
        return invalid("fit: no parameters to fit".into());
    }
    if obs.len() < params.len() {
        return invalid(format!("fit: {} readings cannot determine {} parameters", obs.len(), params.len()));
    }
    for o in obs {
        if !(o.x.is_finite() && o.settlement.is_finite() && o.t.is_finite() && o.t > 0.0) {
            return invalid(format!("fit: bad reading at x = {}, t = {}: need finite numbers and t > 0", o.x, o.t));
        }
        if !(o.weight.is_finite() && o.weight >= 0.0) {
            return invalid(format!("fit: weight must be >= 0, got {}", o.weight));
        }
    }
    for (i, p) in params.iter().enumerate() {
        if params[..i].iter().any(|q| q.soil == p.soil && q.kind == p.kind) {
            return invalid(format!("fit: {} of soil '{}' is listed twice", p.kind.label(), p.soil));
        }
        let ordered = p.lower <= p.start && p.start <= p.upper && p.lower < p.upper;
        let positive = !p.kind.is_multiplier() || p.lower > 0.0;
        if !(ordered && positive && p.lower.is_finite() && p.upper.is_finite()) {
            return invalid(format!(
                "fit: {} of soil '{}' needs lower <= start <= upper (multipliers > 0), got {} <= {} <= {}",
                p.kind.label(),
                p.soil,
                p.lower,
                p.start,
                p.upper
            ));
        }
    }

    // internal variables: ln(multiplier) or the POP shift itself
    let inward = |p: &FitParam, v: f64| if p.kind.is_multiplier() { v.ln() } else { v };
    let outward = |q: &[f64]| -> Vec<f64> {
        params.iter().zip(q).map(|(p, &v)| if p.kind.is_multiplier() { v.exp() } else { v }).collect()
    };
    let x0: Vec<f64> = params.iter().map(|p| inward(p, p.start)).collect();
    let lower: Vec<f64> = params.iter().map(|p| inward(p, p.lower)).collect();
    let upper: Vec<f64> = params.iter().map(|p| inward(p, p.upper)).collect();

    let computed_at = |q: &[f64]| predict(&apply(section, params, &outward(q))?, obs, grid);
    let residuals = |q: &[f64]| -> Result<Vec<f64>, Error> {
        let computed = computed_at(q)?;
        Ok(obs.iter().zip(&computed).map(|(o, c)| o.weight * (o.settlement - c)).collect())
    };

    let rms_start = rms(obs, &computed_at(&x0)?);
    let res = lm::minimize(residuals, &x0, &lower, &upper, opts)?;
    if res.insensitive.iter().all(|&d| d) {
        return invalid(
            "fit: none of the parameters has an effect on the readings; \
             check that the fitted soils lie under the plates"
                .into(),
        );
    }
    let computed = computed_at(&res.x)?;
    Ok(FitResult {
        params: params.to_vec(),
        values: outward(&res.x),
        rms: rms(obs, &computed),
        rms_start,
        computed,
        correlation: lm::correlation(&res.jacobian, params.len()),
        no_effect: res.insensitive,
        iterations: res.iterations,
        converged: res.converged,
        evaluations: res.evaluations + 2,
    })
}
