//! The TOML case file.
//!
//! The serde types below mirror the file. They are converted to the core
//! types in `Case::from_toml`; the core then validates the numbers.

use crate::CliError;
use isotache1d::{
    fit_levels, Bottom, Consolidation, DrainPattern, DrainZone, Error, Fill, LevelFit, LevelOptions, LevelStage, Material, McResult, MonteCarlo, Precon, Pvd, Section, SectionLayer, SectionResult, Soil,
    Shansep, StrainType, StripLoad, Variation, YieldStress,
};
use serde::Deserialize;
use std::path::Path;

type Point = (f64, f64);

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct CaseFile {
    surface: Vec<Point>,
    phreatic_level: f64,
    settings: SettingsIn,
    soil: Vec<SoilIn>,
    layer: Vec<LayerIn>,
    drains: Option<DrainsIn>,
    #[serde(default)]
    load: Vec<LoadIn>,
    output: OutputIn,
    monte_carlo: Option<MonteCarloIn>,
    design: Option<DesignIn>,
}

/// Design targets next to the levels of the loads.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct DesignIn {
    // the settlement between these two times [day] ...
    residual_from: f64,
    residual_to: f64,
    // ... is at most this [m]
    residual_max: f64,
    // where; `output.xs` without it
    xs: Option<Vec<f64>>,
}

/// The residual settlement target of a case: the settlement between
/// `from` and `to` is at most `max`, at every x of `xs`.
#[derive(Clone, Debug, PartialEq)]
pub struct Design {
    pub from: f64,
    pub to: f64,
    pub max: f64,
    pub xs: Vec<f64>,
}

/// Coefficients of variation of a soil, for Monte Carlo.
#[derive(Debug, Default, Deserialize)]
#[serde(deny_unknown_fields, default)]
struct VariationIn {
    kv: f64,
    kh: f64,
    b: f64,
    c: f64,
    pop: f64,
}

fn default_realisations() -> usize {
    200
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct MonteCarloIn {
    #[serde(default = "default_realisations")]
    realisations: usize,
    #[serde(default)]
    seed: u64,
    /// [t1, t2]: also report the settlement between these times
    residual: Option<(f64, f64)>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "lowercase")]
enum StrainIn {
    Natural,
    Linear,
}

#[derive(Debug, Default, Deserialize)]
#[serde(rename_all = "lowercase")]
enum ConsolidationIn {
    #[default]
    Darcy,
    Terzaghi,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "lowercase")]
enum BottomIn {
    Drained,
    Impervious,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "lowercase")]
enum PatternIn {
    Triangular,
    Square,
}

fn default_dt0() -> f64 {
    0.01
}
fn default_growth() -> f64 {
    1.15
}
fn default_dt_max() -> f64 {
    250.0
}
fn default_level_spacing() -> f64 {
    LevelOptions::default().spacing
}

fn default_tau0() -> f64 {
    1.0
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct SettingsIn {
    strain: StrainIn,
    bottom: BottomIn,
    dz: f64,
    t_end: Option<f64>,
    #[serde(default = "default_dt0")]
    dt0: f64,
    #[serde(default = "default_growth")]
    growth: f64,
    #[serde(default = "default_dt_max")]
    dt_max: f64,
    #[serde(default)]
    submergence: bool,
    // permeability law of ck on natural strain in a linear-strain calculation
    #[serde(default)]
    ck_natural_strain: bool,
    #[serde(default)]
    consolidation: ConsolidationIn,
    // reference time of the creep law [day]
    #[serde(default = "default_tau0")]
    tau0: f64,
    // yield stress of the undrained shear strength (soils with shansep)
    #[serde(default)]
    yield_stress: YieldStressIn,
    // largest distance between the points of a load with `level` [m]
    #[serde(default = "default_level_spacing")]
    level_spacing: f64,
}

#[derive(Debug, Default, Deserialize)]
enum YieldStressIn {
    #[default]
    #[serde(rename = "max-stress")]
    MaxStress,
    #[serde(rename = "isotache")]
    Isotache,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct ShansepIn {
    s: f64,
    m: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct SoilIn {
    name: String,
    gamma_unsat: f64,
    gamma_sat: f64,
    // abc-isotache, in the strain measure of the calculation
    a: Option<f64>,
    b: Option<f64>,
    c: Option<f64>,
    // or NEN-Bjerrum on log10 (linear strain only)
    rr: Option<f64>,
    cr: Option<f64>,
    c_alpha: Option<f64>,
    // permeabilities [m/day]: required with consolidation = "darcy"
    kv: Option<f64>,
    kh: Option<f64>,
    // coefficients of consolidation [m2/day]: consolidation = "terzaghi"
    cv: Option<f64>,
    ch: Option<f64>,
    ck: Option<f64>,
    pop: Option<f64>,
    ocr: Option<f64>,
    // equivalent age [day]
    t_age: Option<f64>,
    // undrained shear strength: su = s * sig_eff * OCR^m
    shansep: Option<ShansepIn>,
    variation: Option<VariationIn>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct LayerIn {
    soil: String,
    base: Vec<Point>,
    // elevation of the piezometric level at the base of the layer [m]
    head_base: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct DrainsIn {
    x_min: f64,
    x_max: f64,
    spacing: f64,
    pattern: PatternIn,
    dw: f64,
    ds: f64,
    kh_ks: f64,
    qw: Option<f64>,
    length: f64,
    #[serde(default)]
    t_install: f64,
    #[serde(default)]
    vacuum: f64,
    // elevation of the water level in the drain during dewatering [m]
    water_level: Option<f64>,
    #[serde(default)]
    t_vacuum_start: f64,
    t_vacuum_end: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct FillIn {
    gamma_unsat: f64,
    gamma_sat: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct LoadIn {
    time: f64,
    t_end: Option<f64>,
    // the load as (x, q), or the top of the fill as (x, level)
    points: Option<Vec<Point>>,
    level: Option<Vec<Point>>,
    // when the level holds; the end of placement without it
    level_at: Option<f64>,
    fill: Option<FillIn>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct OutputIn {
    xs: Vec<f64>,
    times: Vec<f64>,
    // also write the state files
    #[serde(default)]
    state: bool,
}

/// A case ready to run: the section, where and when to report, and the
/// time grid.
#[derive(Clone, Debug)]
pub struct Case {
    pub section: Section,
    pub xs: Vec<f64>,
    pub times: Vec<f64>,
    /// `isotache run` also writes the state files, see `output::write_states`
    pub state: bool,
    pub t_end: f64,
    pub dt0: f64,
    pub growth: f64,
    pub dt_max: f64,
    /// Monte Carlo settings: the soils with a `variation`, and the
    /// `[monte_carlo]` table (defaults when the file has none).
    pub monte_carlo: MonteCarlo,
    /// The fit of the loads with `level`, whose loads are in
    /// `section.loads`. `None` when the case has no such load.
    pub levels: Option<LevelFit>,
    /// The `[design]` table: the residual settlement target.
    pub design: Option<Design>,
}

fn invalid(msg: String) -> CliError {
    CliError::Model(Error::InvalidInput(msg))
}

impl SoilIn {
    fn into_soil(self) -> Result<Soil, CliError> {
        let precon = match (self.pop, self.ocr, self.t_age) {
            (Some(pop), None, None) => Precon::Pop(pop),
            (None, Some(ocr), None) => Precon::Ocr(ocr),
            (None, None, Some(t_age)) => Precon::Age(t_age),
            _ => return Err(invalid(format!("soil '{}': give exactly one of pop, ocr and t_age", self.name))),
        };
        let model = match (self.a, self.b, self.c, self.rr, self.cr, self.c_alpha) {
            (Some(a), Some(b), Some(c), None, None, None) => Material::abc(a, b, c),
            (None, None, None, Some(rr), Some(cr), Some(c_alpha)) => Material::nen_bjerrum(rr, cr, c_alpha),
            _ => {
                return Err(invalid(format!(
                    "soil '{}': give either a, b, c (abc-isotache) or rr, cr, c_alpha (NEN-Bjerrum)",
                    self.name
                )))
            }
        };
        Ok(Soil {
            name: self.name,
            gamma_unsat: self.gamma_unsat,
            gamma_sat: self.gamma_sat,
            model,
            kv: self.kv,
            kh: self.kh,
            cv: self.cv,
            ch: self.ch,
            ck: self.ck,
            precon,
            shansep: self.shansep.map(|p| Shansep { s: p.s, m: p.m }),
        })
    }
}

impl Case {
    /// Read and convert a case file.
    pub fn load(path: &Path) -> Result<Case, CliError> {
        let text = std::fs::read_to_string(path)
            .map_err(|source| CliError::Io { path: path.to_path_buf(), source })?;
        Case::from_toml(&text)
    }

    /// Convert the text of a case file and validate it.
    pub fn from_toml(text: &str) -> Result<Case, CliError> {
        Case::from_deserializer(toml::Deserializer::parse(text).map_err(|e| CliError::Parse(e.to_string()))?)
    }

    /// Convert a case in any serde format with the layout of the TOML
    /// file (the Python bindings pass a dict) and validate it.
    pub fn from_deserializer<'de, D>(de: D) -> Result<Case, CliError>
    where
        D: serde::Deserializer<'de>,
        D::Error: std::fmt::Display,
    {
        let file = CaseFile::deserialize(de).map_err(|e| CliError::Parse(e.to_string()))?;

        let mut soils: Vec<Soil> = Vec::new();
        let mut variations = Vec::new();
        for mut s in file.soil {
            if let Some(v) = s.variation.take() {
                variations.push((s.name.clone(), Variation { kv: v.kv, kh: v.kh, b: v.b, c: v.c, pop: v.pop }));
            }
            let soil = s.into_soil()?;
            if soils.iter().any(|other| other.name == soil.name) {
                return Err(invalid(format!("soil '{}' is defined twice", soil.name)));
            }
            soils.push(soil);
        }

        let mut layers = Vec::new();
        for l in file.layer {
            let soil = soils
                .iter()
                .find(|s| s.name == l.soil)
                .ok_or_else(|| invalid(format!("layer refers to unknown soil '{}'", l.soil)))?;
            layers.push(SectionLayer { soil: soil.clone(), base: l.base, head_base: l.head_base });
        }

        let drains = file.drains.map(|d| DrainZone {
            pvd: Pvd {
                spacing: d.spacing,
                pattern: match d.pattern {
                    PatternIn::Triangular => DrainPattern::Triangular,
                    PatternIn::Square => DrainPattern::Square,
                },
                dw: d.dw,
                ds: d.ds,
                kh_ks: d.kh_ks,
                qw: d.qw,
                length: d.length,
                t_install: d.t_install,
                vacuum: d.vacuum,
                water_depth: None,
                t_vacuum_start: d.t_vacuum_start,
                t_vacuum_end: d.t_vacuum_end.unwrap_or(f64::INFINITY),
            },
            x_min: d.x_min,
            x_max: d.x_max,
            water_level: d.water_level,
        });

        let mut loads = Vec::new();
        let mut stages = Vec::new();
        for l in file.load {
            let fill = l.fill.map(|f| Fill { gamma_unsat: f.gamma_unsat, gamma_sat: f.gamma_sat });
            match (l.points, l.level) {
                (Some(points), None) => {
                    if l.level_at.is_some() {
                        return Err(invalid("load: `level_at` needs `level`".into()));
                    }
                    loads.push(StripLoad { time: l.time, t_end: l.t_end, points, fill });
                }
                (None, Some(level)) => {
                    let fill = fill.ok_or_else(|| invalid("load: a load with `level` needs `fill`".into()))?;
                    stages.push(LevelStage { time: l.time, t_end: l.t_end, level, at: l.level_at, fill });
                }
                _ => return Err(invalid("load: give either `points` or `level`".into())),
            }
        }

        let set = file.settings;
        let section = Section {
            surface: file.surface,
            layers,
            phreatic_level: file.phreatic_level,
            strain: match set.strain {
                StrainIn::Natural => StrainType::Natural,
                StrainIn::Linear => StrainType::Linear,
            },
            consolidation: match set.consolidation {
                ConsolidationIn::Darcy => Consolidation::Darcy,
                ConsolidationIn::Terzaghi => Consolidation::Terzaghi,
            },
            bottom: match set.bottom {
                BottomIn::Drained => Bottom::Drained,
                BottomIn::Impervious => Bottom::Impervious,
            },
            drains,
            loads,
            submergence: set.submergence,
            ck_natural_strain: set.ck_natural_strain,
            yield_stress: match set.yield_stress {
                YieldStressIn::MaxStress => YieldStress::MaxStress,
                YieldStressIn::Isotache => YieldStress::Isotache,
            },
            dz: set.dz,
            tau0: set.tau0,
        };
        section.validate()?;
        let mc = file.monte_carlo;
        let monte_carlo = MonteCarlo {
            realisations: mc.as_ref().map_or_else(default_realisations, |m| m.realisations),
            seed: mc.as_ref().map_or(0, |m| m.seed),
            variations,
            residual: mc.and_then(|m| m.residual),
        };
        monte_carlo.validate(&section)?;

        let last = file.output.times.iter().cloned().fold(0.0, f64::max);
        let end = set.t_end.unwrap_or(last);
        let mut section = section;
        let levels = if stages.is_empty() {
            None
        } else {
            for s in &stages {
                s.validate()?;
                let at = s.at.unwrap_or(s.t_end.unwrap_or(s.time));
                if at > end {
                    return Err(invalid(format!("load: the level holds at {at}, beyond the end time {end}")));
                }
            }
            let opts = LevelOptions { spacing: set.level_spacing, ..LevelOptions::default() };
            let fit = fit_levels(&section, &stages, &opts, set.dt0, set.growth, set.dt_max)?;
            section.loads = fit.loads.clone();
            Some(fit)
        };
        let design = match file.design {
            None => None,
            Some(d) => {
                let ok = d.residual_from.is_finite() && d.residual_from >= 0.0 && d.residual_to.is_finite() && d.residual_to > d.residual_from;
                if !ok {
                    return Err(invalid(format!(
                        "design: the residual settlement runs from {} to {}; give times with 0 <= residual_from < residual_to",
                        d.residual_from, d.residual_to
                    )));
                }
                if d.residual_to > end {
                    return Err(invalid(format!("design: residual_to is {}, beyond the end time {end}", d.residual_to)));
                }
                if !(d.residual_max.is_finite() && d.residual_max > 0.0) {
                    return Err(invalid(format!("design: residual_max must be positive, got {}", d.residual_max)));
                }
                let xs = d.xs.unwrap_or_else(|| file.output.xs.clone());
                if xs.is_empty() || xs.iter().any(|x| !x.is_finite()) {
                    return Err(invalid("design: xs must be finite numbers, at least one (or give output.xs)".into()));
                }
                Some(Design { from: d.residual_from, to: d.residual_to, max: d.residual_max, xs })
            }
        };
        Ok(Case {
            section,
            xs: file.output.xs,
            times: file.output.times,
            state: file.output.state,
            t_end: end,
            dt0: set.dt0,
            growth: set.growth,
            dt_max: set.dt_max,
            monte_carlo,
            levels,
            design,
        })
    }

    /// Monte Carlo over the soils that have a `variation`.
    pub fn run_monte_carlo(&self) -> Result<McResult, CliError> {
        if self.monte_carlo.variations.is_empty() {
            return Err(invalid("monte carlo: no soil has a variation table".into()));
        }
        Ok(isotache1d::monte_carlo(
            &self.section,
            &self.xs,
            &self.times,
            self.dt0,
            self.growth,
            self.dt_max,
            &self.monte_carlo,
        )?)
    }

    /// Solve all verticals.
    pub fn run(&self) -> Result<SectionResult, CliError> {
        if self.xs.is_empty() {
            return Err(invalid("output: no x positions given".into()));
        }
        Ok(self.section.run_until(&self.xs, &self.times, self.t_end, self.dt0, self.growth, self.dt_max)?)
    }
}
