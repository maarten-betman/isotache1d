//! Fill that is placed, or trimmed, to a level.
//!
//! A load is an amount of fill. A design gives a level: the top of the
//! fill at a time, on ground that has settled by then. The thickness that
//! takes follows from the settlement, and the settlement from the
//! thickness. `fit_levels` runs the section until the two fit and returns
//! the loads that do it.
//!
//! Thickness and load. With `d` the depth of water above the original
//! surface at an x (zero on land), the first `d` metres of fill are placed
//! in water and are a load of `gamma_sat - GAMMA_W` per metre without
//! `fill`; the model has no free water, so that is their effective
//! weight. What comes above is a load of `gamma_unsat` per metre with
//! `fill`, which submerges with the settlement. All load in place at the
//! start of a stage is read back as fill the same way.

use crate::column::GAMMA_W;
use crate::error::{non_negative, positive, require, Error};
use crate::load::{Fill, StripLoad};
use crate::section::{interp, Section};

/// Offset [m] of the stations on both sides of the edge of a drain zone,
/// where the settlement jumps, and outside the two ends of a level,
/// where the load of its stage goes to zero.
const EDGE_OFFSET: f64 = 1e-3;

/// A stage of fill that is placed or trimmed to a level.
#[derive(Clone, Debug)]
pub struct LevelStage {
    /// start of placement [day]
    pub time: f64,
    /// end of placement [day]; `None` places the stage instantly at `time`
    pub t_end: Option<f64>,
    /// Top of the fill as (x, elevation) with non-decreasing x. The stage
    /// leaves the fill as it is outside its first and last point. A level
    /// below the settled surface means no fill there; a level at the
    /// original surface fills the settlement up to it.
    pub level: Vec<(f64, f64)>,
    /// time at which the level holds [day]; `None` is the end of placement
    pub at: Option<f64>,
    pub fill: Fill,
}

impl LevelStage {
    fn end(&self) -> f64 {
        self.t_end.unwrap_or(self.time)
    }

    fn at(&self) -> f64 {
        self.at.unwrap_or(self.end())
    }

    pub fn validate(&self) -> Result<(), Error> {
        require(non_negative(self.time), || format!("level stage: time must be >= 0, got {}", self.time))?;
        if let Some(t_end) = self.t_end {
            require(t_end.is_finite() && t_end >= self.time, || {
                format!("level stage: placement ends at {t_end}, before it starts at {}", self.time)
            })?;
        }
        require(self.level.len() >= 2, || "level stage: needs at least two (x, level) points".into())?;
        require(self.level.iter().all(|p| p.0.is_finite() && p.1.is_finite()), || {
            "level stage: points must be finite numbers".into()
        })?;
        require(self.level.windows(2).all(|w| w[1].0 >= w[0].0), || "level stage: x of the points must not decrease".into())?;
        require(self.at().is_finite() && self.at() >= self.end() && self.at() > 0.0, || {
            format!("level stage: the level must hold at or after the end of placement ({}) and after t = 0, got {}", self.end(), self.at())
        })?;
        self.fill.validate()?;
        require(self.fill.gamma_sat > GAMMA_W, || {
            format!("level stage: fill placed in water needs gamma_sat above {GAMMA_W}, got {}", self.fill.gamma_sat)
        })
    }

    /// Level at `x`, `None` outside the first and last point.
    fn level_at(&self, x: f64) -> Option<f64> {
        let (first, last) = (self.level[0].0, self.level[self.level.len() - 1].0);
        (x >= first && x <= last).then(|| interp(&self.level, x))
    }
}

/// How `fit_levels` works: where it reads the settlement and when it stops.
#[derive(Clone, Copy, Debug)]
pub struct LevelOptions {
    /// largest distance between two stations [m]
    pub spacing: f64,
    /// stop when the settlement at the stations changes less than this
    /// between two runs [m]; the levels then hold to this
    pub tolerance: f64,
    pub max_runs: usize,
}

impl Default for LevelOptions {
    fn default() -> Self {
        LevelOptions { spacing: 2.5, tolerance: 1e-3, max_runs: 40 }
    }
}

/// Result of `fit_levels`.
#[derive(Clone, Debug)]
pub struct LevelFit {
    /// All loads of the section, those of the stages included, in order
    /// of their start. Put them in `Section::loads`.
    pub loads: Vec<StripLoad>,
    /// the loads of every stage alone: `stage_loads[k]`
    pub stage_loads: Vec<Vec<StripLoad>>,
    /// where the settlement was read [m]
    pub stations: Vec<f64>,
    /// thickness of the fill in place after every stage [m]: `thickness[k][i]`
    pub thickness: Vec<Vec<f64>>,
    /// settlement of the original surface when the level of a stage holds [m]: `settlement[k][i]`
    pub settlement: Vec<Vec<f64>>,
    /// number of runs of the section
    pub runs: usize,
    /// largest change of settlement between the last two runs [m]
    pub change: f64,
}

/// Thickness of fill [m] that a load [kPa] stands for on a surface `water`
/// below the water table, and back.
fn thickness_of(load: f64, water: f64, fill: &Fill) -> f64 {
    let submerged = fill.gamma_sat - GAMMA_W;
    let wet = (load / submerged).clamp(0.0, water);
    wet + (load - wet * submerged).max(0.0) / fill.gamma_unsat
}

/// Load of the part of a thickness of fill that is placed in water, and of the part above it [kPa].
fn load_of(thickness: f64, water: f64, fill: &Fill) -> (f64, f64) {
    ((fill.gamma_sat - GAMMA_W) * thickness.min(water), fill.gamma_unsat * (thickness - water).max(0.0))
}

fn stations(section: &Section, stages: &[LevelStage], spacing: f64) -> Vec<f64> {
    let lo = stages.iter().map(|s| s.level[0].0).fold(f64::INFINITY, f64::min);
    let hi = stages.iter().map(|s| s.level[s.level.len() - 1].0).fold(f64::NEG_INFINITY, f64::max);
    let mut xs: Vec<f64> = stages.iter().flat_map(|s| s.level.iter().map(|p| p.0)).collect();
    xs.extend(stages.iter().flat_map(|s| [s.level[0].0 - EDGE_OFFSET, s.level[s.level.len() - 1].0 + EDGE_OFFSET]));
    xs.extend(section.surface.iter().map(|p| p.0));
    xs.extend(section.layers.iter().flat_map(|l| l.base.iter().map(|p| p.0)));
    xs.extend(section.loads.iter().flat_map(|l| l.points.iter().map(|p| p.0)));
    if let Some(d) = &section.drains {
        xs.extend([d.x_min - EDGE_OFFSET, d.x_min + EDGE_OFFSET, d.x_max - EDGE_OFFSET, d.x_max + EDGE_OFFSET]);
    }
    xs.retain(|x| x.is_finite() && *x >= lo - EDGE_OFFSET && *x <= hi + EDGE_OFFSET);
    xs.sort_by(f64::total_cmp);
    xs.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    // fill the gaps, inside the surface only: beyond its ends every vertical is the same
    let (s0, s1) = (section.surface[0].0, section.surface[section.surface.len() - 1].0);
    let mut out = Vec::with_capacity(xs.len());
    for (i, &x) in xs.iter().enumerate() {
        if i > 0 {
            let (a, b) = (xs[i - 1].max(s0), x.min(s1));
            if b > a {
                let n = ((b - a) / spacing).ceil() as usize;
                out.extend((1..n).map(|j| a + (b - a) * j as f64 / n as f64));
            }
        }
        out.push(x);
    }
    out.sort_by(f64::total_cmp);
    out.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    out
}

/// The loads of one stage: the change of the part in water and of the
/// part above it. Placing, the part in water comes first; trimming, last.
///
/// The load goes to zero over `EDGE_OFFSET` outside the two ends of the
/// level, on stations that every stage has. A later stage that takes
/// this fill away is then its exact opposite at every x, not only at
/// the stations.
fn stage_loads(stage: &LevelStage, xs: &[f64], wet: &[f64], dry: &[f64]) -> Vec<StripLoad> {
    let (first, last) = (stage.level[0].0 - EDGE_OFFSET, stage.level[stage.level.len() - 1].0 + EDGE_OFFSET);
    let inside: Vec<usize> = (0..xs.len()).filter(|&i| xs[i] >= first - 1e-9 && xs[i] <= last + 1e-9).collect();
    let sum = |q: &[f64]| inside.iter().map(|&i| q[i].abs()).sum::<f64>();
    let mut parts = vec![(wet, None), (dry, Some(stage.fill))];
    if inside.iter().map(|&i| wet[i] + dry[i]).sum::<f64>() < 0.0 {
        parts.reverse();
    }
    parts.retain(|(q, _)| inside.iter().any(|&i| q[i].abs() > 1e-9));
    let total: f64 = parts.iter().map(|(q, _)| sum(q)).sum();
    let mut out = Vec::new();
    let mut start = stage.time;
    for (n, (q, fill)) in parts.iter().enumerate() {
        let (time, t_end) = match stage.t_end {
            None => (stage.time, None),
            Some(t_end) => {
                let end = if n + 1 == parts.len() { t_end } else { start + (t_end - stage.time) * sum(q) / total };
                let span = (start, Some(end));
                start = end;
                span
            }
        };
        out.push(StripLoad { time, t_end, points: inside.iter().map(|&i| (xs[i], q[i])).collect(), fill: *fill });
    }
    out
}

/// The loads that bring the fill of `stages` to their levels at their
/// times, on `section` with the loads it has.
///
/// The stages follow each other: one starts when the one before it is
/// complete and its level has held. The section is run to the last of
/// those times, `opts.max_runs` times at most.
pub fn fit_levels(
    section: &Section,
    stages: &[LevelStage],
    opts: &LevelOptions,
    dt0: f64,
    growth: f64,
    dt_max: f64,
) -> Result<LevelFit, Error> {
    section.validate()?;
    require(positive(opts.spacing), || format!("levels: spacing must be positive, got {}", opts.spacing))?;
    require(positive(opts.tolerance), || format!("levels: tolerance must be positive, got {}", opts.tolerance))?;
    require(!stages.is_empty(), || "levels: no stage given".into())?;
    for s in stages {
        s.validate()?;
    }
    for w in stages.windows(2) {
        require(w[1].time >= w[0].at(), || {
            format!(
                "level stages: a stage starts at {}, before the level of the stage before it holds at {}",
                w[1].time,
                w[0].at()
            )
        })?;
    }

    let xs = stations(section, stages, opts.spacing);
    let (s0, s1) = (section.surface[0].0, section.surface[section.surface.len() - 1].0);
    let columns: Vec<f64> = xs.iter().map(|x| x.clamp(s0, s1)).collect();
    let surface: Vec<f64> = columns.iter().map(|&x| interp(&section.surface, x)).collect();
    let water: Vec<f64> = surface.iter().map(|y| (section.phreatic_level - y).max(0.0)).collect();
    let times: Vec<f64> = stages.iter().map(|s| s.at()).collect();

    let mut settlement = vec![vec![0.0; xs.len()]; stages.len()];
    let mut runs = 0;
    loop {
        // the loads that fit the settlement of the run before
        let mut work = section.clone();
        let mut per_stage = Vec::with_capacity(stages.len());
        let mut thickness = Vec::with_capacity(stages.len());
        for (k, stage) in stages.iter().enumerate() {
            let (mut wet, mut dry, mut thick) = (vec![0.0; xs.len()], vec![0.0; xs.len()], vec![0.0; xs.len()]);
            for i in 0..xs.len() {
                let before = thickness_of(work.surface_load(xs[i], stage.time).0, water[i], &stage.fill);
                thick[i] = match stage.level_at(xs[i]) {
                    Some(level) => (level - surface[i] + settlement[k][i]).max(0.0),
                    None => before,
                };
                let (w0, d0) = load_of(before, water[i], &stage.fill);
                let (w1, d1) = load_of(thick[i], water[i], &stage.fill);
                (wet[i], dry[i]) = (w1 - w0, d1 - d0);
            }
            let loads = stage_loads(stage, &xs, &wet, &dry);
            work.loads.extend(loads.iter().cloned());
            per_stage.push(loads);
            thickness.push(thick);
        }
        work.loads.sort_by(|a, b| a.time.total_cmp(&b.time));

        let res = work.run(&columns, &times, dt0, growth, dt_max)?;
        runs += 1;
        let mut change: f64 = 0.0;
        for k in 0..stages.len() {
            for i in 0..xs.len() {
                change = change.max((res.settlement[i][k] - settlement[k][i]).abs());
                settlement[k][i] = res.settlement[i][k];
            }
        }
        if change < opts.tolerance {
            return Ok(LevelFit { loads: work.loads, stage_loads: per_stage, stations: xs, thickness, settlement, runs, change });
        }
        require(runs < opts.max_runs, || {
            format!("levels: the thickness of the fill did not settle in {runs} runs (last change of settlement {change} m)")
        })?;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thickness_and_load_are_each_other_s_inverse() {
        let f = Fill { gamma_unsat: 18.0, gamma_sat: 20.0 };
        assert_eq!(thickness_of(36.0, 0.0, &f), 2.0);
        assert_eq!(load_of(2.0, 0.0, &f), (0.0, 36.0));
        // 4 m of water: 4 m at 10.19 kPa per metre, then 18
        let (wet, dry) = load_of(5.5, 4.0, &f);
        assert!((wet - 4.0 * 10.19).abs() < 1e-12 && (dry - 27.0).abs() < 1e-12);
        for t in [0.0, 1.0, 4.0, 5.5] {
            let (wet, dry) = load_of(t, 4.0, &f);
            assert!((thickness_of(wet + dry, 4.0, &f) - t).abs() < 1e-12);
        }
        assert_eq!(thickness_of(-5.0, 4.0, &f), 0.0);
    }
}
