//! One vertical: 1D abc-isotache settlement with prefabricated vertical drains.
//!
//! Units: m, day, kPa, kN/m3. Permeability in m/day.
//!
//! Constitutive model (Den Haan abc-isotache), per cell:
//!   d(eps)/dt = a * d(ln s')/dt + (c/tau0) * (s'/s'p0)^((b-a)/c) * exp(-eps_vp/c)
//! with s' the vertical effective stress, s'p0 the initial preconsolidation
//! stress and eps_vp the accumulated creep strain. tau0 = 1 day.
//!
//! Storage equation, per cell (u = excess pore pressure):
//!   volume loss rate = vertical Darcy outflow + drain sink
//!   drain sink       = 8 kh / (gamma_w * mu * De^2) * (u - u_drain)   (Hansbo)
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
//! Not included: submergence of fill, drain shortening, lateral strain.

use crate::load::StripLoad;

pub const GAMMA_W: f64 = 9.81;
const SE_MIN: f64 = 1e-3; // lower bound on effective stress [kPa]
/// Minimum number of time steps over the duration of a load ramp.
const RAMP_STEPS: f64 = 20.0;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum StrainType {
    Linear,
    Natural,
}

#[derive(Clone, Copy, Debug)]
pub enum Precon {
    Ocr(f64),
    Pop(f64),
}

#[derive(Clone, Debug)]
pub struct Soil {
    pub name: &'static str,
    pub gamma_unsat: f64,
    pub gamma_sat: f64,
    /// reloading/swelling index
    pub a: f64,
    /// virgin compression index
    pub b: f64,
    /// secondary compression index (0 switches creep off)
    pub c: f64,
    /// vertical permeability [m/day]
    pub kv: f64,
    /// horizontal permeability [m/day]
    pub kh: f64,
    /// optional permeability-strain modulus: k = k0 * 10^(-eps/ck)
    pub ck: Option<f64>,
    pub precon: Precon,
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
}

impl Pvd {
    pub fn de(&self) -> f64 {
        match self.pattern {
            DrainPattern::Triangular => 1.05 * self.spacing,
            DrainPattern::Square => 1.13 * self.spacing,
        }
    }

    /// Hansbo's mu at depth z along the drain, for soil with permeability kh.
    pub fn mu(&self, z: f64, kh: f64) -> f64 {
        let n = self.de() / self.dw;
        let s = self.ds / self.dw;
        let mut mu = (n / s).ln() + self.kh_ks * s.ln() - 0.75;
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
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub kv: f64,
    pub kh: f64,
    pub ck: Option<f64>,
    // state
    pub sig_eff: f64,
    pub eps: f64,
    pub eps_vp: f64,
    pub u: f64,
}

struct Increment {
    de: f64,
    dde_dse: f64,
    dvp: f64,
}

/// Solve y + ln(y) = l for y > 0, i.e. y = W(exp(l)), without overflow.
fn lambert_w_exp(l: f64) -> f64 {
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

impl Cell {
    /// Backward Euler strain increment for a step ending at effective
    /// stress `se`, with its derivative to `se`.
    fn increment(&self, se: f64, dt: f64, tau0: f64) -> Increment {
        let el = self.a * (se / self.sig_eff).ln();
        let mut de = el;
        let mut dde = self.a / se;
        let mut dvp = 0.0;
        if self.c > 0.0 {
            // x = dt * (c/tau0) * (se/sigp0)^beta * exp(-(eps_vp + x)/c)
            // with y = x/c:  y * exp(y) = exp(l)
            let beta = (self.b - self.a) / self.c;
            let l = (dt / tau0).ln() + beta * (se / self.sigp0).ln() - self.eps_vp / self.c;
            let y = lambert_w_exp(l);
            dvp = self.c * y;
            de += dvp;
            dde += dvp * beta / (se * (1.0 + y));
        }
        Increment { de, dde_dse: dde, dvp }
    }

    fn kfac(&self, eps: f64) -> f64 {
        match self.ck {
            Some(ck) => 10f64.powf(-eps / ck),
            None => 1.0,
        }
    }
}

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
    pub tau0: f64,
}

impl Model {
    /// Build the column. `phreatic` is the depth of the water table below
    /// the surface, `dz` the target cell size.
    pub fn new(
        layers: &[Layer],
        phreatic: f64,
        dz: f64,
        strain: StrainType,
        bottom: Bottom,
    ) -> Self {
        let mut cells = Vec::new();
        let mut z_top = 0.0;
        let mut sig_top = 0.0;
        for layer in layers {
            let n = (layer.thickness / dz).ceil().max(1.0) as usize;
            let h = layer.thickness / n as f64;
            let s = &layer.soil;
            // total stress at depth z inside this layer
            let sig_at = |z: f64| -> f64 {
                let dry = (z.min(phreatic) - z_top).max(0.0);
                let wet = (z - z_top.max(phreatic)).max(0.0);
                sig_top + dry * s.gamma_unsat + wet * s.gamma_sat
            };
            for i in 0..n {
                let z = z_top + (i as f64 + 0.5) * h;
                let sig = sig_at(z);
                let uh = GAMMA_W * (z - phreatic).max(0.0);
                let se = (sig - uh).max(SE_MIN);
                let sigp = match s.precon {
                    Precon::Ocr(ocr) => se * ocr,
                    Precon::Pop(pop) => se + pop,
                };
                cells.push(Cell {
                    h0: h,
                    z0: z,
                    sig_tot0: sig,
                    u_hydro: uh,
                    sigp0: sigp,
                    a: s.a,
                    b: s.b,
                    c: s.c,
                    kv: s.kv,
                    kh: s.kh,
                    ck: s.ck,
                    sig_eff: se,
                    eps: 0.0,
                    eps_vp: 0.0,
                    u: 0.0,
                });
            }
            sig_top = sig_at(z_top + layer.thickness);
            z_top += layer.thickness;
        }
        Model { cells, strain, bottom, pvd: None, x: 0.0, stages: Vec::new(), tau0: 1.0 }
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
        self.push_stage(t_start, t_end, dsig);
    }

    fn push_stage(&mut self, t_start: f64, t_end: f64, dsig: Vec<f64>) {
        assert!(t_end >= t_start, "load stage ends at {t_end}, before it starts at {t_start}");
        self.stages.push(Stage { t_start, t_end, dsig });
    }

    /// Strip load, spread through the subsoil as an elastic half-space.
    /// Uses the position `x` of this vertical and the initial cell depths.
    pub fn add_strip_load(&mut self, load: &StripLoad) {
        let dsig = self.cells.iter().map(|c| load.sigma_z(self.x, c.z0)).collect();
        self.push_stage(load.time, load.t_end.unwrap_or(load.time), dsig);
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
        let n = self.cells.len();
        let dsig = self.load_at(t_new);
        let natural = self.strain == StrainType::Natural;
        let mut u: Vec<f64> = self.cells.iter().map(|c| c.u).collect();

        let (mut vol, mut dvol) = (vec![0.0; n], vec![0.0; n]);
        let (mut h, mut kv) = (vec![0.0; n], vec![0.0; n]);
        let (mut sink, mut ud) = (vec![0.0; n], vec![0.0; n]);
        let (mut de, mut dvp, mut se) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let (mut lo, mut di, mut up, mut rhs) =
            (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);

        for it in 1..=60 {
            // --- cell quantities at the current iterate
            for i in 0..n {
                let c = &self.cells[i];
                se[i] = (c.sig_tot0 + dsig[i] - c.u_hydro - u[i]).max(SE_MIN);
                let inc = c.increment(se[i], dt, self.tau0);
                de[i] = inc.de;
                dvp[i] = inc.dvp;
                let eps_new = c.eps + inc.de;
                let kf = c.kfac(eps_new);
                kv[i] = c.kv * kf;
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
                        let kh = c.kh * kf;
                        let de_ = p.de();
                        sink[i] = 8.0 * kh / (GAMMA_W * p.mu(c.z0, kh) * de_ * de_) * h[i];
                        ud[i] = -p.vacuum;
                    }
                }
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

            // --- Thomas solve A * du = F
            for i in 1..n {
                let m = lo[i] / di[i - 1];
                di[i] -= m * up[i - 1];
                rhs[i] -= m * rhs[i - 1];
            }
            rhs[n - 1] /= di[n - 1];
            for i in (0..n - 1).rev() {
                rhs[i] = (rhs[i] - up[i] * rhs[i + 1]) / di[i];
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
            if dmax < 1e-9 {
                // commit, re-evaluating the increment at the converged u
                for i in 0..n {
                    let c = &mut self.cells[i];
                    let s = (c.sig_tot0 + dsig[i] - c.u_hydro - u[i]).max(SE_MIN);
                    let inc = c.increment(s, dt, self.tau0);
                    c.eps += inc.de;
                    c.eps_vp += inc.dvp;
                    c.sig_eff = s;
                    c.u = u[i];
                }
                return Ok(it);
            }
        }
        Err("Newton did not converge".into())
    }

    fn advance(&mut self, t: f64, dt: f64, depth: u32) {
        if self.step(t + dt, dt).is_err() {
            assert!(depth < 30, "time step collapsed at t = {t}");
            self.advance(t, 0.5 * dt, depth + 1);
            self.advance(t + 0.5 * dt, 0.5 * dt, depth + 1);
        }
    }

    /// Run to `t_end` on a geometric time grid that restarts at the start
    /// and end of every load stage and at drain installation. While a stage
    /// is being placed the step is capped at 1/20 of its duration.
    pub fn run(&mut self, t_end: f64, dt0: f64, growth: f64, dt_max: f64) -> Vec<Record> {
        let mut breaks: Vec<f64> = self.stages.iter().flat_map(|l| [l.t_start, l.t_end]).collect();
        if let Some(p) = &self.pvd {
            breaks.push(p.t_install);
        }
        breaks.retain(|&t| t > 0.0 && t < t_end);
        breaks.push(t_end);
        breaks.sort_by(|a, b| a.partial_cmp(b).unwrap());
        breaks.dedup();

        let mut out = vec![self.record(0.0)];
        let mut t = 0.0;
        for tb in breaks {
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
                let last = t + dt >= tb * (1.0 - 1e-12);
                let step = if last { tb - t } else { dt };
                self.advance(t, step, 0);
                t = if last { tb } else { t + step };
                out.push(self.record(t));
                dt = (dt * growth).min(cap);
            }
        }
        out
    }
}

/// Linear interpolation of a result series at time `t`.
pub fn record_at(recs: &[Record], t: f64) -> Record {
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
            name: "test",
            gamma_unsat: 15.0,
            gamma_sat: 15.0,
            a,
            b,
            c,
            kv,
            kh,
            ck: None,
            precon: Precon::Ocr(ocr),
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
    fn lambert() {
        for l in [-50.0, -3.0, 0.0, 2.0, 40.0, 700.0] {
            let y = lambert_w_exp(l);
            assert!((y + y.ln() - l).abs() < 1e-9 * (1.0 + l.abs()));
        }
    }

    #[test]
    fn terzaghi() {
        let (a, kv, se, hd) = (0.01, 1e-4, 100.0, 5.0);
        let layers = [Layer { thickness: hd, soil: soil(a, 0.1, 0.0, kv, kv, 1.0) }];
        let cv = kv * se / (GAMMA_W * a);
        for tv in [0.05, 0.2, 0.8] {
            let mut m = Model::new(&layers, 0.0, 0.05, StrainType::Linear, Bottom::Impervious);
            uniform(&mut m, se);
            m.add_uniform_load(0.0, 1.0);
            let recs = m.run(tv * hd * hd / cv, 1e-4, 1.03, 1e9);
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
            let mut m = Model::new(&layers, 0.0, 0.05, StrainType::Linear, Bottom::Impervious);
            uniform(&mut m, se);
            m.add_uniform_ramp(0.0, days(tc_dimless), 1.0);
            let recs = m.run(days(tv), 1e-4, 1.03, 1e9);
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
        let ramp = Stage { t_start: 10.0, t_end: 30.0, dsig: vec![] };
        for (t, want) in [(0.0, 0.0), (10.0, 0.0), (15.0, 0.25), (30.0, 1.0), (99.0, 1.0)] {
            assert_eq!(ramp.factor(t), want, "t = {t}");
        }
        // instant stage: active in the step that starts at its time
        let step = Stage { t_start: 10.0, t_end: 10.0, dsig: vec![] };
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
            let mut m = Model::new(&layers, 0.0, 0.1, StrainType::Linear, Bottom::Impervious);
            uniform(&mut m, 100.0);
            m.add_uniform_ramp(0.0, t_ramp, 10.0);
            m.run(5000.0, 1e-3, 1.1, 100.0)
        };
        let (step, ramp) = (run(0.0), run(50.0));
        let peak = |r: &[Record]| r.iter().map(|x| x.u_avg).fold(0.0, f64::max);
        assert!(peak(&step) > 9.0, "step peak {}", peak(&step));
        assert!(peak(&ramp) < 0.8 * peak(&step), "ramp peak {}", peak(&ramp));
        assert!(record_at(&ramp, 50.0).settlement < record_at(&step, 50.0).settlement);
        let (s_step, s_ramp) = (step.last().unwrap().settlement, ramp.last().unwrap().settlement);
        assert!((s_step - s_ramp).abs() < 1e-6 * s_step, "{s_step} vs {s_ramp}");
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
            vacuum: 0.0,
        };
        let ch = kh * se / (GAMMA_W * a);
        let rate = 8.0 * ch / (pvd.mu(1.0, kh) * pvd.de().powi(2));
        for uh in [0.3, 0.9] {
            let t = -(1.0f64 - uh).ln() / rate;
            let mut m = Model::new(&layers, 0.0, 0.25, StrainType::Linear, Bottom::Impervious);
            uniform(&mut m, se);
            m.add_uniform_load(0.0, 1.0);
            m.pvd = Some(pvd.clone());
            let recs = m.run(t, 1e-4, 1.03, 1e9);
            let got = recs.last().unwrap().u_avg;
            assert!((got - (1.0 - uh)).abs() < 0.01, "Uh={uh}: {got}");
        }
    }

    /// Drained creep at s' = s'p follows eps = c ln(1 + t/tau0).
    #[test]
    fn creep() {
        let c = 0.01;
        let layers = [Layer { thickness: 1.0, soil: soil(0.01, 0.1, c, 1e3, 1e3, 1.0) }];
        for strain in [StrainType::Linear, StrainType::Natural] {
            let mut m = Model::new(&layers, 0.0, 0.25, strain, Bottom::Drained);
            m.run(1000.0, 1e-3, 1.05, 1e9);
            let exact = c * (1001.0f64).ln();
            for cell in &m.cells {
                assert!((cell.eps - exact).abs() < 0.02 * exact, "{} vs {exact}", cell.eps);
            }
        }
    }

    /// Natural strain can never compress a cell beyond its thickness.
    #[test]
    fn natural_strain_bounded() {
        let layers = [Layer { thickness: 2.0, soil: soil(0.05, 0.5, 0.03, 1e-3, 1e-3, 1.0) }];
        let mut m = Model::new(&layers, 0.0, 0.1, StrainType::Natural, Bottom::Drained);
        m.add_uniform_load(0.0, 500.0);
        let recs = m.run(10_000.0, 0.01, 1.2, 500.0);
        let s = recs.last().unwrap().settlement;
        assert!(s > 1.0 && s < 2.0, "settlement {s}");
    }
}
