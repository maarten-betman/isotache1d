//! 2D cross-section solved as a row of verticals.
//!
//! Geometry is given as polylines in (x, y) with y positive upwards: the
//! surface and the base of every layer. Layers may change thickness with x
//! and may pinch out. Each vertical is an independent 1D column; verticals
//! interact only through the spread of the strip loads. There is no
//! horizontal flow between verticals and no lateral deformation.

use crate::column::{check_age, darcy_from_cv, Precon, 
    check_surface_layer, record_at, storage_from_kv, Bottom, CellState, ColumnRun, Consolidation, Layer, LoadStep, Model, Profile, Pvd, Record, Soil,
    StrainType, YieldStress,
};
use crate::error::{non_negative, positive, require, Error};
use crate::load::StripLoad;

pub type Polyline = Vec<(f64, f64)>;

/// Linear interpolation on a polyline, constant beyond its ends. NaN for
/// an empty polyline (`Section::validate` rejects those).
pub fn interp(p: &[(f64, f64)], x: f64) -> f64 {
    let Some(&(x0, y0)) = p.first() else { return f64::NAN };
    if x <= x0 {
        return y0;
    }
    for w in p.windows(2) {
        if x <= w[1].0 {
            let ((x1, y1), (x2, y2)) = (w[0], w[1]);
            return if x2 > x1 { y1 + (y2 - y1) * (x - x1) / (x2 - x1) } else { y2 };
        }
    }
    p[p.len() - 1].1
}

#[derive(Clone, Debug)]
pub struct SectionLayer {
    pub soil: Soil,
    /// elevation of the layer base
    pub base: Polyline,
    /// Elevation of the piezometric level at the base of the layer in the
    /// initial state [m]. `None`: the same as at its top. The level at the
    /// top of a layer is that at the base of the layer above, and the
    /// water table for the first layer; inside a layer it is linear.
    pub head_base: Option<f64>,
}

/// Drains installed between x_min and x_max. `pvd.length` is the tip depth
/// below the local surface.
#[derive(Clone, Debug)]
pub struct DrainZone {
    pub pvd: Pvd,
    pub x_min: f64,
    pub x_max: f64,
    /// Elevation of the water level in the drains during dewatering.
    /// `None`: the water table. Sets `pvd.water_depth` of every vertical.
    pub water_level: Option<f64>,
}

/// Darcy parameters for one layer of a vertical that give its
/// consolidation coefficient during virgin compression, see
/// `Section::darcy_from_cv`.
#[derive(Clone, Debug, PartialEq)]
pub struct DarcyFromCv {
    pub soil: String,
    /// depth of the top and the base of the layer below the surface [m]
    pub z_top: f64,
    pub z_base: f64,
    /// initial effective stress and preconsolidation stress in the middle
    /// of the layer [kPa]
    pub sig_eff: f64,
    pub sigp: f64,
    /// permeabilities for the middle of the layer [m/day]
    pub kv: f64,
    pub kh: f64,
    /// permeability strain modulus, the same over the layer
    pub ck: f64,
    /// `kv` for the top and the bottom cell of the layer: how far one
    /// value per layer is from the value per depth
    pub kv_top: f64,
    pub kv_base: f64,
    /// `ck` is not accepted for this layer: it lies at the surface and
    /// the soil is defined with OCR or an equivalent age
    pub ck_rejected: bool,
}

#[derive(Clone, Debug)]
pub struct Section {
    pub surface: Polyline,
    /// layers from top to bottom
    pub layers: Vec<SectionLayer>,
    /// elevation of the water table
    pub phreatic_level: f64,
    pub strain: StrainType,
    /// consolidation model of all verticals
    pub consolidation: Consolidation,
    pub bottom: Bottom,
    pub drains: Option<DrainZone>,
    pub loads: Vec<StripLoad>,
    /// account for fill and soil that settle below the water table
    pub submergence: bool,
    /// permeability law of `ck` on natural strain while the calculation is
    /// in linear strain, see `Model::ck_natural_strain`
    pub ck_natural_strain: bool,
    /// yield stress of the undrained shear strength, see `Model::yield_stress`
    pub yield_stress: YieldStress,
    /// target cell size [m]
    pub dz: f64,
    /// reference time of the creep law [day], 1 unless the parameters were
    /// derived with another value
    pub tau0: f64,
}

#[derive(Clone, Debug)]
pub struct SectionResult {
    pub xs: Vec<f64>,
    pub times: Vec<f64>,
    /// settlement[ix][it] in m
    pub settlement: Vec<Vec<f64>>,
    /// thickness-averaged excess pore pressure[ix][it] in kPa
    pub u_avg: Vec<Vec<f64>>,
    /// full time series per vertical: series[ix] holds every time step
    pub series: Vec<Vec<Record>>,
    /// state of all cells: profiles[ix][it]
    pub profiles: Vec<Vec<Profile>>,
    /// State just before and just after every load step, not
    /// interpolated: load_steps[ix][i], the same times for every vertical
    /// (the start and the end of every load before the end time).
    pub load_steps: Vec<Vec<LoadStep>>,
}

/// One vertical in a `SectionState`.
#[derive(Clone, Debug, PartialEq)]
pub struct VerticalState {
    pub x: f64,
    /// elevation of the original surface [m]
    pub surface: f64,
    /// time of this state [day]
    pub t: f64,
    /// load on the surface at this time, as given: before spreading and
    /// before the relief by submergence [kPa]
    pub load: f64,
    /// height of the fill in place, `q / gamma_unsat` summed over the
    /// loads with `fill` [m]
    pub fill_height: f64,
    /// Cells from top to bottom; `layer` is the index in `Section::layers`.
    /// The elevation of a cell centre is `surface - depth`.
    pub cells: Vec<CellState>,
}

/// Everything a later calculation needs from the section at one time:
/// see `SectionResult::state`.
#[derive(Clone, Debug, PartialEq)]
pub struct SectionState {
    pub verticals: Vec<VerticalState>,
}

/// Which state of a load step, see `SectionResult::load_step_state`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Before,
    After,
}

impl SectionResult {
    /// The state of all verticals at output time `it`. `section` must be
    /// the section of this result. `None` when there is no such time.
    pub fn state(&self, section: &Section, it: usize) -> Option<SectionState> {
        (it < self.times.len()).then(|| self.state_of(section, |ix| &self.profiles[ix][it]))
    }

    /// The state of all verticals just before or just after load step `i`
    /// (see `LoadStep`). `None` when there is no such step.
    pub fn load_step_state(&self, section: &Section, i: usize, side: Side) -> Option<SectionState> {
        let n = self.load_steps.first().map_or(0, Vec::len);
        (i < n).then(|| {
            self.state_of(section, |ix| match side {
                Side::Before => &self.load_steps[ix][i].before,
                Side::After => &self.load_steps[ix][i].after,
            })
        })
    }

    /// Times of the load steps [day].
    pub fn load_step_times(&self) -> Vec<f64> {
        self.load_steps.first().map_or_else(Vec::new, |steps| steps.iter().map(|s| s.t).collect())
    }

    fn state_of<'a>(&'a self, section: &Section, profile: impl Fn(usize) -> &'a Profile) -> SectionState {
        let verticals = self
            .xs
            .iter()
            .enumerate()
            .map(|(ix, &x)| {
                let p = profile(ix);
                let (load, fill_height) = section.surface_load(x, p.t);
                VerticalState { x, surface: interp(&section.surface, x), t: p.t, load, fill_height, cells: p.cells.clone() }
            })
            .collect();
        SectionState { verticals }
    }
}

impl Section {
    /// Layer thicknesses met by the vertical at x (pinched-out layers dropped).
    pub fn profile(&self, x: f64) -> Vec<Layer> {
        let mut top = interp(&self.surface, x);
        let mut out = Vec::new();
        for l in &self.layers {
            let base = interp(&l.base, x).min(top);
            if top - base > 1e-6 {
                out.push(Layer { thickness: top - base, soil: l.soil.clone() });
            }
            top = base;
        }
        out
    }

    /// Index in `layers` of every layer of `profile(x)`.
    fn layer_indices(&self, x: f64) -> Vec<usize> {
        let mut top = interp(&self.surface, x);
        let mut out = Vec::new();
        for (i, l) in self.layers.iter().enumerate() {
            let base = interp(&l.base, x).min(top);
            if top - base > 1e-6 {
                out.push(i);
            }
            top = base;
        }
        out
    }

    /// Load on the surface at `x` and time `t` [kPa], and the height of
    /// the fill in place [m]: every load weighted by the fraction that is
    /// in place at `t`, as in the calculation (an instant load counts
    /// after its time, not at it). The fill height is `q / gamma_unsat` of
    /// the loads with `fill`; the load is not reduced for submergence.
    pub fn surface_load(&self, x: f64, t: f64) -> (f64, f64) {
        let (mut q, mut height) = (0.0, 0.0);
        for l in &self.loads {
            let t_end = l.t_end.unwrap_or(l.time);
            let f = if t <= l.time {
                0.0
            } else if t >= t_end {
                1.0
            } else {
                (t - l.time) / (t_end - l.time)
            };
            let part = f * l.q_at(x);
            q += part;
            if let Some(fill) = l.fill {
                height += part / fill.gamma_unsat;
            }
        }
        (q, height)
    }

    /// Remarks on a valid section: input that is accepted but rests on an
    /// assumption the user should know about. Empty for most cases.
    ///
    /// - Terzaghi consolidation with more than one soil and no `kv`: the
    ///   same compressibility is assumed in all soils, so the permeability
    ///   ratio at a layer boundary is the ratio of `cv`.
    pub fn warnings(&self) -> Vec<String> {
        let mut out = Vec::new();
        if self.consolidation == Consolidation::Terzaghi {
            let mut names: Vec<&str> = self.layers.iter().map(|l| l.soil.name.as_str()).collect();
            names.sort_unstable();
            names.dedup();
            if names.len() > 1 && self.layers.iter().all(|l| l.soil.kv.is_none()) {
                out.push(
                    "Terzaghi consolidation with several soils and no kv: equal compressibility is assumed in all \
                     soils, so the permeability ratio at a layer boundary is the ratio of cv; give kv for every \
                     soil to set it"
                        .into(),
                );
            }
        }
        out
    }

    /// Check the whole section: geometry, soils, drains and loads.
    pub fn validate(&self) -> Result<(), Error> {
        require(positive(self.tau0), || format!("tau0 must be positive, got {}", self.tau0))?;
        require(!(self.ck_natural_strain && self.consolidation == Consolidation::Terzaghi), || {
            "ck_natural_strain cannot be used with Terzaghi consolidation (there is no ck)".into()
        })?;
        check_polyline("surface", &self.surface)?;
        require(!self.layers.is_empty(), || "section has no layers".into())?;
        for l in &self.layers {
            l.soil.validate(self.strain, self.consolidation)?;
            check_age(&l.soil, self.tau0)?;
            require(l.head_base.is_none_or(f64::is_finite), || {
                format!("layer '{}': head_base must be a finite number", l.soil.name)
            })?;
            check_polyline(&format!("base of layer '{}'", l.soil.name), &l.base)?;
        }
        if self.consolidation == Consolidation::Terzaghi {
            // one rule for the whole section, so that all verticals agree
            storage_from_kv(self.layers.iter().map(|l| &l.soil))?;
        }
        // The layer at the surface, at every point of the polylines. A layer
        // that comes to the surface only between two points is caught when
        // its vertical is built.
        let points = self.layers.iter().map(|l| &l.base).chain([&self.surface]).flatten();
        for &(x, _) in points {
            if let Some(top) = self.profile(x).first() {
                check_surface_layer(&top.soil)?;
            }
        }
        require(self.phreatic_level.is_finite(), || "phreatic level must be a finite number".into())?;
        require(
            self.bottom == Bottom::Drained
                || self.layers.iter().all(|l| l.head_base.is_none_or(|h| h == self.phreatic_level)),
            || {
                "head_base: a piezometric level that differs from the water table needs a drained bottom \
                 (the initial state is a steady flow)"
                    .to_string()
            },
        )?;
        require(positive(self.dz), || format!("cell size dz must be positive, got {}", self.dz))?;
        if let Some(d) = &self.drains {
            d.pvd.validate()?;
            require(d.water_level.is_none_or(f64::is_finite), || {
                "drains: water_level must be a finite number".to_string()
            })?;
            require(d.x_min.is_finite() && d.x_max.is_finite() && d.x_min <= d.x_max, || {
                format!("drains: need x_min <= x_max, got {} and {}", d.x_min, d.x_max)
            })?;
            if self.consolidation == Consolidation::Terzaghi && d.pvd.qw.is_some() {
                self.check_well_resistance(d)?;
            }
        }
        self.loads.iter().try_for_each(StripLoad::validate)
    }

    /// Terzaghi with well resistance: every soil that the drain crosses
    /// needs `kh`. The rule is that of `Model::validate` (a cell with its
    /// centre above the drain tip), applied to verticals in the drain zone:
    /// its two ends, every point of the surface and of the layer bases in
    /// between, and the middle of each interval between those. A vertical
    /// that is rejected here would be rejected when it is run; a layer
    /// that the drain reaches only between the verticals tried is left to
    /// that check.
    fn check_well_resistance(&self, d: &DrainZone) -> Result<(), Error> {
        let inside = |x: &f64| *x > d.x_min && *x < d.x_max;
        let lines = std::iter::once(&self.surface).chain(self.layers.iter().map(|l| &l.base));
        let mut xs: Vec<f64> = lines.flatten().map(|p| p.0).filter(inside).chain([d.x_min, d.x_max]).collect();
        xs.sort_by(f64::total_cmp);
        xs.dedup();
        let mid: Vec<f64> = xs.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        for x in xs.into_iter().chain(mid) {
            // top of the layer below the surface, as the column is built
            let mut z_top = 0.0;
            for l in self.profile(x) {
                let cell = l.thickness / (l.thickness / self.dz).ceil().max(1.0);
                require(z_top + 0.5 * cell >= d.pvd.length || l.soil.kh.is_some(), || {
                    format!(
                        "drains: well resistance (qw) with Terzaghi consolidation needs kh for every soil the drain \
                         crosses; soil '{}' has none (x = {x})",
                        l.soil.name
                    )
                })?;
                z_top += l.thickness;
            }
        }
        Ok(())
    }

    /// Build the 1D model for the vertical at x, with all loads applied.
    pub fn column(&self, x: f64) -> Result<Model, Error> {
        self.validate()?;
        self.column_unchecked(x)
    }

    /// For a section with Terzaghi consolidation: per layer of the
    /// vertical at `x`, the `kv`, `kh` and `ck` with which the Darcy model
    /// has the layer's `cv` and `ch` during virgin compression
    /// (`darcy_from_cv`, D-Settlement's "Darcy with a consolidation
    /// coefficient"). D-Settlement applies the formula at every depth; a
    /// case file has one value per soil, here that of the middle of the
    /// layer.
    pub fn darcy_from_cv(&self, x: f64) -> Result<Vec<DarcyFromCv>, Error> {
        require(self.consolidation == Consolidation::Terzaghi, || {
            "darcy_from_cv needs a case with Terzaghi consolidation (cv per soil)".to_string()
        })?;
        let m = self.column(x)?;
        let mut out = Vec::new();
        let mut z_top = 0.0;
        for (i, layer) in self.profile(x).iter().enumerate() {
            let z_base = z_top + layer.thickness;
            let cells: Vec<_> = m.cells.iter().filter(|c| c.z0 > z_top && c.z0 < z_base).collect();
            let kv_at = |c: &crate::column::Cell| darcy_from_cv(&c.material, c.cv.unwrap_or(f64::NAN), c.sig_eff, c.sigp0);
            let mid = cells[cells.len() / 2];
            // an odd number of cells has a cell in the middle; otherwise take the mean of the two next to it
            let pair = if cells.len() % 2 == 1 { [mid, mid] } else { [cells[cells.len() / 2 - 1], mid] };
            let mean = |f: &dyn Fn(&crate::column::Cell) -> f64| 0.5 * (f(pair[0]) + f(pair[1]));
            let kv = mean(&|c| kv_at(c).0);
            let cv = mid.cv.unwrap_or(f64::NAN);
            out.push(DarcyFromCv {
                soil: layer.soil.name.clone(),
                z_top,
                z_base,
                sig_eff: mean(&|c| c.sig_eff),
                sigp: mean(&|c| c.sigp0),
                kv,
                kh: kv * mid.ch.unwrap_or(cv) / cv,
                ck: kv_at(mid).1,
                kv_top: kv_at(cells[0]).0,
                kv_base: kv_at(cells[cells.len() - 1]).0,
                ck_rejected: i == 0 && matches!(layer.soil.precon, Precon::Ocr(_) | Precon::Age(_)),
            });
            z_top = z_base;
        }
        Ok(out)
    }

    /// Piezometric level at the top and the base of each layer of
    /// `profile(x)`, as a depth below the surface at `x`. `None` when no
    /// layer has a `head_base`: the pore pressure is hydrostatic.
    fn heads(&self, x: f64) -> Option<Vec<(f64, f64)>> {
        if self.layers.iter().all(|l| l.head_base.is_none()) {
            return None;
        }
        let surface = interp(&self.surface, x);
        let mut top = surface;
        let mut level = self.phreatic_level;
        let mut out = Vec::new();
        for l in &self.layers {
            let base = interp(&l.base, x).min(top);
            let level_base = l.head_base.unwrap_or(level);
            if top - base > 1e-6 {
                out.push((surface - level, surface - level_base));
            }
            // a layer that is pinched out here still passes its level on
            level = level_base;
            top = base;
        }
        Some(out)
    }

    /// `column` for a section that has been validated already.
    fn column_unchecked(&self, x: f64) -> Result<Model, Error> {
        require(x.is_finite(), || format!("x must be a finite number, got {x}"))?;
        let layers = self.profile(x);
        require(!layers.is_empty(), || format!("no soil at x = {x}"))?;
        let phreatic = (interp(&self.surface, x) - self.phreatic_level).max(0.0);
        let heads = self.heads(x);
        let mut m = Model::with_heads(
            &layers,
            heads.as_deref(),
            phreatic,
            self.dz,
            self.strain,
            self.bottom,
            self.consolidation,
            self.tau0,
        )?;
        m.x = x;
        m.submergence = self.submergence;
        m.ck_natural_strain = self.ck_natural_strain;
        m.yield_stress = self.yield_stress;
        if let Some(d) = &self.drains {
            if x >= d.x_min && x <= d.x_max {
                let mut pvd = d.pvd.clone();
                if let Some(level) = d.water_level {
                    pvd.water_depth = Some((interp(&self.surface, x) - level).max(0.0));
                }
                m.pvd = Some(pvd);
            }
        }
        for l in &self.loads {
            m.add_strip_load(l);
        }
        Ok(m)
    }

    /// Solve all verticals (in parallel) up to the last of `times` and
    /// sample them at `times`.
    pub fn run(
        &self,
        xs: &[f64],
        times: &[f64],
        dt0: f64,
        growth: f64,
        dt_max: f64,
    ) -> Result<SectionResult, Error> {
        let t_end = times.iter().cloned().fold(0.0, f64::max);
        self.run_until(xs, times, t_end, dt0, growth, dt_max)
    }

    /// As `run`, but continue to `t_end`, which may lie beyond the last
    /// output time. The time series in the result then run to `t_end`.
    pub fn run_until(
        &self,
        xs: &[f64],
        times: &[f64],
        t_end: f64,
        dt0: f64,
        growth: f64,
        dt_max: f64,
    ) -> Result<SectionResult, Error> {
        let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
        self.run_on(xs, times, t_end, dt0, growth, dt_max, threads)
    }

    /// `run_until` on at most `threads` threads. Monte Carlo runs its
    /// realisations in parallel and each of them on one thread.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn run_on(
        &self,
        xs: &[f64],
        times: &[f64],
        t_end: f64,
        dt0: f64,
        growth: f64,
        dt_max: f64,
        threads: usize,
    ) -> Result<SectionResult, Error> {
        self.validate()?;
        require(!times.is_empty(), || "no output times given".into())?;
        require(times.iter().all(|&t| non_negative(t)), || "output times must be >= 0".into())?;
        require(positive(t_end), || format!("end time must be positive, got {t_end}"))?;
        require(times.iter().all(|&t| t <= t_end), || {
            format!("output times must not lie beyond the end time {t_end}")
        })?;

        let chunk = xs.len().div_ceil(threads.max(1)).max(1);
        let solve = |x: f64| -> Result<ColumnRun, Error> {
            let (recs, mut profiles, mut steps) =
                self.column_unchecked(x)?.run_load_steps(t_end, dt0, growth, dt_max, times)?;
            // layer of the column -> layer of the section
            let layers = self.layer_indices(x);
            let all = profiles.iter_mut().chain(steps.iter_mut().flat_map(|s| [&mut s.before, &mut s.after]));
            for c in all.flat_map(|p| p.cells.iter_mut()) {
                c.layer = layers[c.layer];
            }
            Ok((recs, profiles, steps))
        };
        let solve = &solve;

        let columns: Vec<Result<_, Error>> = std::thread::scope(|s| {
            let handles: Vec<_> =
                xs.chunks(chunk).map(|part| s.spawn(move || part.iter().map(|&x| solve(x)).collect::<Vec<_>>())).collect();
            handles
                .into_iter()
                .flat_map(|h| match h.join() {
                    Ok(rows) => rows,
                    // a panic in a worker is a bug in the solver, not bad input
                    Err(cause) => std::panic::resume_unwind(cause),
                })
                .collect()
        });

        let mut res = SectionResult {
            xs: xs.to_vec(),
            times: times.to_vec(),
            settlement: Vec::new(),
            u_avg: Vec::new(),
            series: Vec::new(),
            profiles: Vec::new(),
            load_steps: Vec::new(),
        };
        for column in columns {
            let (recs, profiles, steps) = column?;
            let at: Vec<Record> = times.iter().map(|&t| record_at(&recs, t)).collect();
            res.settlement.push(at.iter().map(|r| r.settlement).collect());
            res.u_avg.push(at.iter().map(|r| r.u_avg).collect());
            res.series.push(recs);
            res.profiles.push(profiles);
            res.load_steps.push(steps);
        }
        Ok(res)
    }
}

/// A polyline needs at least one point, finite numbers and non-decreasing x.
fn check_polyline(what: &str, p: &[(f64, f64)]) -> Result<(), Error> {
    require(!p.is_empty(), || format!("{what}: polyline has no points"))?;
    require(p.iter().all(|q| q.0.is_finite() && q.1.is_finite()), || {
        format!("{what}: polyline points must be finite numbers")
    })?;
    require(p.windows(2).all(|w| w[1].0 >= w[0].0), || format!("{what}: x of the polyline must not decrease"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::column::Precon;
    use crate::material::Material;

    fn soil(b: f64, kv: f64) -> Soil {
        Soil {
            name: "t".into(),
            gamma_unsat: 15.0,
            gamma_sat: 15.0,
            model: Material::abc(b / 10.0, b, b / 20.0),
            kv: Some(kv),
            kh: Some(kv),
            cv: None,
            ch: None,
            ck: None,
            precon: Precon::Pop(10.0),
            shansep: None,
        }
    }

    fn section(load: StripLoad) -> Section {
        Section {
            surface: vec![(-50.0, 0.0), (50.0, 0.0)],
            layers: vec![
                SectionLayer { soil: soil(0.3, 1e-3), base: vec![(-50.0, -1.0), (0.0, -3.0), (50.0, -1.0)], head_base: None },
                SectionLayer { soil: soil(0.1, 1e-4), base: vec![(-50.0, -8.0), (50.0, -8.0)], head_base: None },
            ],
            phreatic_level: -0.5,
            strain: StrainType::Natural,
            bottom: Bottom::Drained,
            drains: None,
            loads: vec![load],
            submergence: false,
            ck_natural_strain: false,
            yield_stress: YieldStress::MaxStress,
            consolidation: Consolidation::Darcy,
            dz: 0.25,
            tau0: 1.0,
        }
    }

    #[test]
    fn profile_follows_boundaries() {
        let s = section(StripLoad::uniform(0.0, -5.0, 5.0, 50.0));
        let p = s.profile(-25.0);
        assert!((p[0].thickness - 2.0).abs() < 1e-12 && (p[1].thickness - 6.0).abs() < 1e-12);
        let p = s.profile(0.0);
        assert!((p[0].thickness - 3.0).abs() < 1e-12 && (p[1].thickness - 5.0).abs() < 1e-12);
    }

    /// A very wide strip must reproduce the 1D uniform-load answer.
    #[test]
    fn wide_load_matches_1d() {
        let s = section(StripLoad::uniform(0.0, -1e6, 1e6, 50.0));
        let res = s.run(&[10.0], &[100.0, 3000.0], 0.01, 1.15, 250.0).unwrap();
        let mut m = Model::new(&s.profile(10.0), 0.5, s.dz, s.strain, s.bottom).unwrap();
        m.add_uniform_load(0.0, 50.0);
        let recs = m.run(3000.0, 0.01, 1.15, 250.0).unwrap();
        for (i, t) in [100.0, 3000.0].into_iter().enumerate() {
            let want = record_at(&recs, t).settlement;
            assert!((res.settlement[0][i] - want).abs() < 1e-4 * want);
        }
    }

    /// A ramp of zero length is the same thing as an instant load step.
    #[test]
    fn zero_length_ramp_is_step() {
        let load = StripLoad::trapezoid(30.0, -14.0, -5.0, 5.0, 14.0, 54.0);
        let (xs, times) = ([-10.0, 0.0], [30.0, 31.0, 100.0, 1000.0]);
        let step = section(load.clone()).run(&xs, &times, 0.01, 1.15, 250.0).unwrap();
        let ramp = section(load.ramp_until(30.0)).run(&xs, &times, 0.01, 1.15, 250.0).unwrap();
        assert_eq!(step.settlement, ramp.settlement);
        assert_eq!(step.u_avg, ramp.u_avg);
    }

    /// A strip load placed over 60 days: nothing but creep before it starts,
    /// less settlement than the instant load during and shortly after
    /// placement, and nearly the same in the long run.
    #[test]
    fn ramped_strip_load() {
        let load = StripLoad::trapezoid(30.0, -14.0, -5.0, 5.0, 14.0, 54.0);
        let times = [30.0, 60.0, 90.0, 5000.0];
        // zero load with the same timing, so the time grid is identical
        let unloaded = StripLoad::uniform(30.0, -5.0, 5.0, 0.0).ramp_until(90.0);
        let none = section(unloaded).run(&[0.0], &times, 0.01, 1.15, 250.0).unwrap();
        let step = section(load.clone()).run(&[0.0], &times, 0.01, 1.15, 250.0).unwrap();
        let ramp = section(load.ramp_until(90.0)).run(&[0.0], &times, 0.01, 1.15, 250.0).unwrap();
        let (n, s, r) = (&none.settlement[0], &step.settlement[0], &ramp.settlement[0]);
        assert!((r[0] - n[0]).abs() < 1e-12, "before placement: {} vs {}", r[0], n[0]);
        assert!(r[1] > n[1] && r[1] < s[1] && r[2] < s[2]);
        assert!((r[3] - s[3]).abs() < 0.01 * s[3], "long term: {} vs {}", r[3], s[3]);
    }

    /// Submergence takes load away, so settlement is strictly smaller with
    /// it than without: under the fill, and also beyond the toe, where the
    /// soil just above the water table sinks into it.
    #[test]
    fn submergence_reduces_settlement() {
        let load = StripLoad::trapezoid(0.0, -14.0, -5.0, 5.0, 14.0, 90.0).with_fill(18.0, 20.0);
        let xs = [0.0, 10.0, 30.0];
        let mut s = section(load);
        let off = s.run(&xs, &[3000.0], 0.01, 1.15, 250.0).unwrap();
        s.submergence = true;
        let on = s.run(&xs, &[3000.0], 0.01, 1.15, 250.0).unwrap();
        let loss: Vec<f64> = (0..3).map(|i| off.settlement[i][0] - on.settlement[i][0]).collect();
        assert!(off.settlement[0][0] > 0.5, "the fill must reach the water table");
        assert!(loss[0] > 0.01 && loss[1] > 0.01 && loss[2] > 0.0, "{loss:?}");
        assert!(loss[2] < 0.1 * loss[0], "{loss:?}");
    }

    /// Symmetric section and load give a symmetric trough that is deepest
    /// at the centre and fades beyond the toes.
    #[test]
    fn symmetric_trough() {
        let s = section(StripLoad::trapezoid(0.0, -14.0, -5.0, 5.0, 14.0, 54.0));
        let xs = [-30.0, -10.0, 0.0, 10.0, 30.0];
        let r = s.run(&xs, &[1000.0], 0.01, 1.15, 250.0).unwrap();
        let z: Vec<f64> = r.settlement.iter().map(|v| v[0]).collect();
        assert!((z[0] - z[4]).abs() < 1e-9 && (z[1] - z[3]).abs() < 1e-9);
        assert!(z[2] > z[1] && z[1] > z[0] && z[0] > 0.0);
    }
}
