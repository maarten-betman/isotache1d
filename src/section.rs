//! 2D cross-section solved as a row of verticals.
//!
//! Geometry is given as polylines in (x, y) with y positive upwards: the
//! surface and the base of every layer. Layers may change thickness with x
//! and may pinch out. Each vertical is an independent 1D column; verticals
//! interact only through the spread of the strip loads. There is no
//! horizontal flow between verticals and no lateral deformation.

use crate::column::{record_at, Bottom, Layer, Model, Pvd, Soil, StrainType};
use crate::load::StripLoad;

pub type Polyline = Vec<(f64, f64)>;

/// Linear interpolation on a polyline, constant beyond its ends.
pub fn interp(p: &[(f64, f64)], x: f64) -> f64 {
    if x <= p[0].0 {
        return p[0].1;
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
}

/// Drains installed between x_min and x_max. `pvd.length` is the tip depth
/// below the local surface.
#[derive(Clone, Debug)]
pub struct DrainZone {
    pub pvd: Pvd,
    pub x_min: f64,
    pub x_max: f64,
}

#[derive(Clone, Debug)]
pub struct Section {
    pub surface: Polyline,
    /// layers from top to bottom
    pub layers: Vec<SectionLayer>,
    /// elevation of the water table
    pub phreatic_level: f64,
    pub strain: StrainType,
    pub bottom: Bottom,
    pub drains: Option<DrainZone>,
    pub loads: Vec<StripLoad>,
    /// account for fill and soil that settle below the water table
    pub submergence: bool,
    /// target cell size [m]
    pub dz: f64,
}

#[derive(Clone, Debug)]
pub struct SectionResult {
    pub xs: Vec<f64>,
    pub times: Vec<f64>,
    /// settlement[ix][it] in m
    pub settlement: Vec<Vec<f64>>,
    /// thickness-averaged excess pore pressure[ix][it] in kPa
    pub u_avg: Vec<Vec<f64>>,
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

    /// Build the 1D model for the vertical at x, with all loads applied.
    pub fn column(&self, x: f64) -> Model {
        let layers = self.profile(x);
        assert!(!layers.is_empty(), "no soil at x = {x}");
        let phreatic = (interp(&self.surface, x) - self.phreatic_level).max(0.0);
        let mut m = Model::new(&layers, phreatic, self.dz, self.strain, self.bottom);
        m.x = x;
        m.submergence = self.submergence;
        if let Some(d) = &self.drains {
            if x >= d.x_min && x <= d.x_max {
                m.pvd = Some(d.pvd.clone());
            }
        }
        for l in &self.loads {
            m.add_strip_load(l);
        }
        m
    }

    /// Solve all verticals (in parallel) and sample them at `times`.
    pub fn run(&self, xs: &[f64], times: &[f64], dt0: f64, growth: f64, dt_max: f64) -> SectionResult {
        let t_end = times.iter().cloned().fold(0.0, f64::max);
        let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
        let chunk = xs.len().div_ceil(threads).max(1);

        let rows: Vec<(Vec<f64>, Vec<f64>)> = std::thread::scope(|s| {
            let handles: Vec<_> = xs
                .chunks(chunk)
                .map(|part| {
                    s.spawn(move || {
                        part.iter()
                            .map(|&x| {
                                let recs = self.column(x).run(t_end, dt0, growth, dt_max);
                                let at: Vec<_> = times.iter().map(|&t| record_at(&recs, t)).collect();
                                (
                                    at.iter().map(|r| r.settlement).collect(),
                                    at.iter().map(|r| r.u_avg).collect(),
                                )
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
        });

        let (settlement, u_avg) = rows.into_iter().unzip();
        SectionResult { xs: xs.to_vec(), times: times.to_vec(), settlement, u_avg }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::column::Precon;

    fn soil(b: f64, kv: f64) -> Soil {
        Soil {
            name: "t",
            gamma_unsat: 15.0,
            gamma_sat: 15.0,
            a: b / 10.0,
            b,
            c: b / 20.0,
            kv,
            kh: kv,
            ck: None,
            precon: Precon::Pop(10.0),
        }
    }

    fn section(load: StripLoad) -> Section {
        Section {
            surface: vec![(-50.0, 0.0), (50.0, 0.0)],
            layers: vec![
                SectionLayer { soil: soil(0.3, 1e-3), base: vec![(-50.0, -1.0), (0.0, -3.0), (50.0, -1.0)] },
                SectionLayer { soil: soil(0.1, 1e-4), base: vec![(-50.0, -8.0), (50.0, -8.0)] },
            ],
            phreatic_level: -0.5,
            strain: StrainType::Natural,
            bottom: Bottom::Drained,
            drains: None,
            loads: vec![load],
            submergence: false,
            dz: 0.25,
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
        let res = s.run(&[10.0], &[100.0, 3000.0], 0.01, 1.15, 250.0);
        let mut m = Model::new(&s.profile(10.0), 0.5, s.dz, s.strain, s.bottom);
        m.add_uniform_load(0.0, 50.0);
        let recs = m.run(3000.0, 0.01, 1.15, 250.0);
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
        let step = section(load.clone()).run(&xs, &times, 0.01, 1.15, 250.0);
        let ramp = section(load.ramp_until(30.0)).run(&xs, &times, 0.01, 1.15, 250.0);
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
        let none = section(unloaded).run(&[0.0], &times, 0.01, 1.15, 250.0);
        let step = section(load.clone()).run(&[0.0], &times, 0.01, 1.15, 250.0);
        let ramp = section(load.ramp_until(90.0)).run(&[0.0], &times, 0.01, 1.15, 250.0);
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
        let off = s.run(&xs, &[3000.0], 0.01, 1.15, 250.0);
        s.submergence = true;
        let on = s.run(&xs, &[3000.0], 0.01, 1.15, 250.0);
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
        let r = s.run(&xs, &[1000.0], 0.01, 1.15, 250.0);
        let z: Vec<f64> = r.settlement.iter().map(|v| v[0]).collect();
        assert!((z[0] - z[4]).abs() < 1e-9 && (z[1] - z[3]).abs() < 1e-9);
        assert!(z[2] > z[1] && z[1] > z[0] && z[0] > 0.0);
    }
}
