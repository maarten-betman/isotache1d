//! Monte Carlo over soil parameters.
//!
//! Per soil and per realisation one value is drawn for each of: the
//! permeability (kv and kh move together; with Terzaghi consolidation the
//! same factors act on cv and ch), b, c and POP. The value in the
//! section is the mean; the spread is a coefficient of variation.
//!
//! - kv, kh, b, c: lognormal with the given mean and coefficient of
//!   variation, i.e. the value times `exp(s z - s^2/2)` with
//!   `s^2 = ln(1 + cov^2)` and z standard normal. For a NEN-Bjerrum soil b
//!   and c stand for CR and C_alpha.
//! - POP: normal with standard deviation `cov * POP`, cut off at zero.
//! - b is kept above a (or CR above RR).
//!
//! A soil has the same parameters everywhere in the section within one
//! realisation. The generator is seeded: the same seed gives the same
//! result, whatever the number of threads.

use crate::error::{non_negative, require, Error};
use crate::material::Material;
use crate::section::Section;
use crate::Precon;

/// xorshift64* generator, seeded through splitmix64 so that any seed
/// (also 0) gives a good starting state.
#[derive(Clone, Debug)]
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        let mut z = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        Rng(if z == 0 { 0x2545_F491_4F6C_DD1D } else { z })
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    /// Uniform on the open interval (0, 1).
    pub fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }

    /// Standard normal (Box-Muller).
    pub fn normal(&mut self) -> f64 {
        let (u1, u2) = (self.uniform(), self.uniform());
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}

/// Factor with mean 1 and the given coefficient of variation, lognormal,
/// for a standard normal `z`. Exactly 1 when `cov` is 0.
pub fn lognormal_factor(cov: f64, z: f64) -> f64 {
    let s2 = (1.0 + cov * cov).ln();
    (s2.sqrt() * z - 0.5 * s2).exp()
}

/// Coefficients of variation of one soil. 0 keeps a parameter fixed.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Variation {
    /// vertical permeability
    pub kv: f64,
    /// horizontal permeability; drawn with the same random number as kv
    pub kh: f64,
    /// b, or CR
    pub b: f64,
    /// c, or C_alpha
    pub c: f64,
    /// POP
    pub pop: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MonteCarlo {
    /// number of realisations
    pub realisations: usize,
    pub seed: u64,
    /// (soil name, its coefficients of variation)
    pub variations: Vec<(String, Variation)>,
    /// Also report the settlement between these two times [day]
    /// (residual settlement), per vertical.
    pub residual: Option<(f64, f64)>,
}

/// 5%, 50% and 95% quantiles over the realisations.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Percentiles {
    pub p5: f64,
    pub p50: f64,
    pub p95: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct McResult {
    pub xs: Vec<f64>,
    pub times: Vec<f64>,
    /// settlement[ix][it] in m
    pub settlement: Vec<Vec<Percentiles>>,
    /// residual settlement per vertical, when asked for
    pub residual: Option<Vec<Percentiles>>,
    pub realisations: usize,
    /// realisations in which b or POP had to be held at its limit
    pub clamped: usize,
}

/// Quantile `q` (0 to 1) of sorted values, linear between neighbours.
pub fn quantile(sorted: &[f64], q: f64) -> f64 {
    match sorted.len() {
        0 => f64::NAN,
        1 => sorted[0],
        n => {
            let pos = q.clamp(0.0, 1.0) * (n - 1) as f64;
            let i = (pos.floor() as usize).min(n - 2);
            sorted[i] + (sorted[i + 1] - sorted[i]) * (pos - i as f64)
        }
    }
}

fn percentiles(mut values: Vec<f64>) -> Percentiles {
    values.sort_by(f64::total_cmp);
    Percentiles { p5: quantile(&values, 0.05), p50: quantile(&values, 0.5), p95: quantile(&values, 0.95) }
}

/// Standard normal numbers of one soil in one realisation.
#[derive(Clone, Copy, Debug)]
struct Draw {
    k: f64,
    b: f64,
    c: f64,
    pop: f64,
}

impl MonteCarlo {
    pub fn validate(&self, section: &Section) -> Result<(), Error> {
        require(self.realisations >= 1, || "monte carlo: needs at least one realisation".into())?;
        for (i, (name, v)) in self.variations.iter().enumerate() {
            require(self.variations[..i].iter().all(|(other, _)| other != name), || {
                format!("monte carlo: soil '{name}' is listed twice")
            })?;
            let soil = section
                .layers
                .iter()
                .map(|l| &l.soil)
                .find(|s| &s.name == name)
                .ok_or_else(|| Error::InvalidInput(format!("monte carlo: no layer uses soil '{name}'")))?;
            require([v.kv, v.kh, v.b, v.c, v.pop].into_iter().all(non_negative), || {
                format!("monte carlo: coefficients of variation of soil '{name}' must be >= 0")
            })?;
            require(v.pop == 0.0 || matches!(soil.precon, Precon::Pop(_)), || {
                format!("monte carlo: soil '{name}' is defined with OCR or an equivalent age, so its POP cannot vary")
            })?;
        }
        if let Some((t1, t2)) = self.residual {
            require(non_negative(t1) && t2.is_finite() && t1 < t2, || {
                format!("monte carlo: residual settlement needs 0 <= t1 < t2, got {t1} and {t2}")
            })?;
        }
        Ok(())
    }

    /// The section of one realisation. The flag tells whether b or POP was
    /// held at its limit.
    fn realise(&self, section: &Section, draws: &[Draw]) -> (Section, bool) {
        let mut out = section.clone();
        let mut clamped = false;
        for ((name, v), d) in self.variations.iter().zip(draws) {
            for soil in out.layers.iter_mut().map(|l| &mut l.soil).filter(|s| &s.name == name) {
                // The permeability variation acts on whatever sets the rate
                // of consolidation: kv and kh, and with Terzaghi cv and ch.
                // kv and cv move together, so their ratio (the storage) stays.
                let (fv, fh) = (lognormal_factor(v.kv, d.k), lognormal_factor(v.kh, d.k));
                // A soil without ch uses cv for its drains. The kh variation
                // must still act on that horizontal coefficient, so it is
                // written out before cv gets its own factor.
                if soil.ch.is_none() {
                    soil.ch = soil.cv;
                }
                for k in soil.kv.iter_mut().chain(&mut soil.cv) {
                    *k *= fv;
                }
                for k in soil.kh.iter_mut().chain(&mut soil.ch) {
                    *k *= fh;
                }
                let (a, b, c) = match &mut soil.model {
                    Material::Abc(m) => (m.a, &mut m.b, &mut m.c),
                    Material::NenBjerrum(m) => (m.rr, &mut m.cr, &mut m.c_alpha),
                };
                *b *= lognormal_factor(v.b, d.b);
                if *b < 1.001 * a {
                    *b = 1.001 * a;
                    clamped = true;
                }
                *c *= lognormal_factor(v.c, d.c);
                if let Precon::Pop(pop) = &mut soil.precon {
                    *pop += v.pop * *pop * d.pop;
                    if *pop < 0.0 {
                        *pop = 0.0;
                        clamped = true;
                    }
                }
            }
        }
        (out, clamped)
    }
}

/// Run `mc.realisations` sections with randomly drawn soil parameters and
/// return the quantiles of settlement at `xs` and `times`.
pub fn monte_carlo(
    section: &Section,
    xs: &[f64],
    times: &[f64],
    dt0: f64,
    growth: f64,
    dt_max: f64,
    mc: &MonteCarlo,
) -> Result<McResult, Error> {
    section.validate()?;
    mc.validate(section)?;
    require(!xs.is_empty(), || "monte carlo: no x positions given".into())?;
    require(!times.is_empty(), || "no output times given".into())?;

    // the residual times ride along as two extra output times
    let mut all_times = times.to_vec();
    if let Some((t1, t2)) = mc.residual {
        all_times.extend([t1, t2]);
    }
    let t_end = all_times.iter().cloned().fold(0.0, f64::max);

    // Draw everything first, in a fixed order, so that the result does not
    // depend on how the realisations are spread over threads. Four numbers
    // per soil whether they are used or not: switching one variation on
    // leaves the draws of the others as they were.
    let mut rng = Rng::new(mc.seed);
    let sections: Vec<(Section, bool)> = (0..mc.realisations)
        .map(|_| {
            let draws: Vec<Draw> = mc
                .variations
                .iter()
                .map(|_| Draw { k: rng.normal(), b: rng.normal(), c: rng.normal(), pop: rng.normal() })
                .collect();
            mc.realise(section, &draws)
        })
        .collect();
    let clamped = sections.iter().filter(|s| s.1).count();

    let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    let chunk = sections.len().div_ceil(threads).max(1);
    let all_times = &all_times;
    let runs: Vec<Result<Vec<Vec<f64>>, Error>> = std::thread::scope(|s| {
        let handles: Vec<_> = sections
            .chunks(chunk)
            .map(|part| {
                s.spawn(move || {
                    part.iter()
                        .map(|(sec, _)| sec.run_on(xs, all_times, t_end, dt0, growth, dt_max, 1).map(|r| r.settlement))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| match h.join() {
                Ok(rows) => rows,
                Err(cause) => std::panic::resume_unwind(cause),
            })
            .collect()
    });
    let runs: Vec<Vec<Vec<f64>>> = runs.into_iter().collect::<Result<_, _>>()?;

    let over_runs = |ix: usize, value: &dyn Fn(&[f64]) -> f64| percentiles(runs.iter().map(|r| value(&r[ix])).collect());
    let nt = times.len();
    let settlement =
        (0..xs.len()).map(|ix| (0..nt).map(|it| over_runs(ix, &|row: &[f64]| row[it])).collect()).collect();
    let residual =
        mc.residual.map(|_| (0..xs.len()).map(|ix| over_runs(ix, &|row: &[f64]| row[nt + 1] - row[nt])).collect());

    Ok(McResult {
        xs: xs.to_vec(),
        times: times.to_vec(),
        settlement,
        residual,
        realisations: mc.realisations,
        clamped,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::examples::{example_section, EXAMPLE_DT0, EXAMPLE_DT_MAX, EXAMPLE_GROWTH};

    fn mean_sd(v: &[f64]) -> (f64, f64) {
        let m = v.iter().sum::<f64>() / v.len() as f64;
        let var = v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() - 1) as f64;
        (m, var.sqrt())
    }

    /// The generator gives standard normal numbers: mean 0, sd 1, and 5% of
    /// them below -1.645.
    #[test]
    fn normal_numbers() {
        let mut rng = Rng::new(42);
        let z: Vec<f64> = (0..200_000).map(|_| rng.normal()).collect();
        let (m, sd) = mean_sd(&z);
        assert!(m.abs() < 0.01 && (sd - 1.0).abs() < 0.01, "mean {m}, sd {sd}");
        let tail = z.iter().filter(|&&v| v < -1.645).count() as f64 / z.len() as f64;
        assert!((tail - 0.05).abs() < 0.003, "{tail}");
        // seeds give different, reproducible streams; seed 0 works
        assert_eq!(Rng::new(7).next_u64(), Rng::new(7).next_u64());
        assert_ne!(Rng::new(7).next_u64(), Rng::new(8).next_u64());
        assert!(Rng::new(0).uniform() > 0.0);
    }

    /// The lognormal factor has mean 1 and the requested coefficient of
    /// variation, and its median is 1/sqrt(1 + cov^2).
    #[test]
    fn lognormal_factor_statistics() {
        assert_eq!(lognormal_factor(0.0, 1.7), 1.0);
        for cov in [0.1, 0.5, 1.0] {
            let mut rng = Rng::new(3);
            let f: Vec<f64> = (0..400_000).map(|_| lognormal_factor(cov, rng.normal())).collect();
            let (m, sd) = mean_sd(&f);
            assert!((m - 1.0).abs() < 0.01, "cov {cov}: mean {m}");
            assert!((sd / m - cov).abs() < 0.03 * cov, "cov {cov}: got {}", sd / m);
            let median = percentiles(f).p50;
            assert!((median * (1.0 + cov * cov).sqrt() - 1.0).abs() < 0.01, "cov {cov}: median {median}");
        }
    }

    #[test]
    fn quantiles() {
        let v: Vec<f64> = (0..=100).map(f64::from).collect();
        assert_eq!((quantile(&v, 0.05), quantile(&v, 0.5), quantile(&v, 0.95)), (5.0, 50.0, 95.0));
        assert_eq!(quantile(&[1.0, 2.0], 0.25), 1.25);
        assert_eq!(quantile(&[3.0], 0.95), 3.0);
        let p = percentiles(vec![4.0, 1.0, 3.0, 2.0, 5.0]);
        assert_eq!((p.p5, p.p50, p.p95), (1.2, 3.0, 4.8));
    }

    fn section() -> Section {
        let mut s = example_section();
        s.dz = 0.25;
        s
    }

    const XS: [f64; 2] = [0.0, 10.0];
    const TIMES: [f64; 2] = [365.0, 3000.0];

    fn run(mc: &MonteCarlo) -> McResult {
        monte_carlo(&section(), &XS, &TIMES, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX, mc).unwrap()
    }

    fn mild() -> MonteCarlo {
        MonteCarlo {
            realisations: 200,
            seed: 1,
            variations: vec![
                ("peat".into(), Variation { kv: 0.3, kh: 0.3, b: 0.05, c: 0.1, pop: 0.1 }),
                ("clay".into(), Variation { kv: 0.3, kh: 0.3, b: 0.05, c: 0.1, pop: 0.1 }),
            ],
            residual: Some((365.0, 3000.0)),
        }
    }

    /// Without variation every realisation is the deterministic run.
    #[test]
    fn zero_variation_is_deterministic() {
        let mc = MonteCarlo {
            realisations: 8,
            seed: 5,
            variations: vec![("peat".into(), Variation::default()), ("clay".into(), Variation::default())],
            residual: Some((365.0, 3000.0)),
        };
        let res = run(&mc);
        let det = section().run(&XS, &TIMES, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap();
        for ix in 0..XS.len() {
            for it in 0..TIMES.len() {
                let (p, want) = (res.settlement[ix][it], det.settlement[ix][it]);
                assert_eq!((p.p5, p.p50, p.p95), (want, want, want));
            }
            let want = det.settlement[ix][1] - det.settlement[ix][0];
            assert_eq!(res.residual.as_ref().unwrap()[ix].p50, want);
        }
        assert_eq!(res.clamped, 0);
    }

    /// The same seed gives the same result, another seed another one.
    #[test]
    fn fixed_seed_is_reproducible() {
        let mc = MonteCarlo { realisations: 40, ..mild() };
        let first = run(&mc);
        assert_eq!(first, run(&mc));
        let other = run(&MonteCarlo { seed: 2, ..mc });
        assert_ne!(first.settlement, other.settlement);
    }

    /// Mild variation: the median stays within 5% of the deterministic
    /// result, and the band P5..P95 is ordered and has a real width.
    #[test]
    fn median_near_deterministic() {
        let res = run(&mild());
        let det = section().run(&XS, &TIMES, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap();
        for (ix, x) in XS.iter().enumerate() {
            for (it, t) in TIMES.iter().enumerate() {
                let (p, want) = (res.settlement[ix][it], det.settlement[ix][it]);
                assert!((p.p50 / want - 1.0).abs() < 0.05, "x={x} t={t}: {} vs {want}", p.p50);
                assert!(p.p5 < p.p50 && p.p50 < p.p95);
                assert!(p.p95 - p.p5 > 0.02 * want, "band too narrow: {p:?}");
            }
            let r = res.residual.as_ref().unwrap()[ix];
            let want = det.settlement[ix][1] - det.settlement[ix][0];
            assert!(r.p5 < r.p50 && r.p50 < r.p95 && (r.p50 / want - 1.0).abs() < 0.15, "{r:?} vs {want}");
        }
        assert_eq!(res.realisations, 200);
    }

    /// Switching on one variation leaves the random numbers of the others
    /// alone: only permeability varies, so the long-term settlement, which
    /// permeability hardly touches, keeps a narrow band.
    #[test]
    fn permeability_alone_changes_rate_not_end_value() {
        let only_k = Variation { kv: 0.5, kh: 0.5, ..Variation::default() };
        let mc = MonteCarlo {
            realisations: 60,
            seed: 1,
            variations: vec![("peat".into(), only_k), ("clay".into(), only_k)],
            residual: None,
        };
        let res = monte_carlo(&section(), &[0.0], &[60.0, 10_000.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX, &mc)
            .unwrap();
        let (early, late) = (res.settlement[0][0], res.settlement[0][1]);
        let width = |p: Percentiles| (p.p95 - p.p5) / p.p50;
        assert!(width(early) > 3.0 * width(late), "early {early:?}, late {late:?}");
        assert!(res.residual.is_none());
    }

    /// The example with Terzaghi consolidation.
    fn terzaghi_section() -> Section {
        let mut s = section();
        s.consolidation = crate::Consolidation::Terzaghi;
        for (l, (cv, kv)) in s.layers.iter_mut().zip([(0.05, 2e-4), (0.004, 1e-5)]) {
            l.soil.kv = Some(kv);
            l.soil.kh = None;
            l.soil.cv = Some(cv);
        }
        s.layers[0].soil.ch = Some(0.1);
        s
    }

    /// With Terzaghi the permeability variation acts on cv and ch. kv, when
    /// given, moves with cv, so the storage ratio between the layers stays.
    /// The other parameters get the factors they get with Darcy.
    #[test]
    fn permeability_variation_acts_on_cv_with_terzaghi() {
        let v = Variation { kv: 0.5, kh: 0.3, b: 0.1, c: 0.1, pop: 0.1 };
        let mc = MonteCarlo { realisations: 1, seed: 3, variations: vec![("peat".into(), v)], residual: None };
        let d = Draw { k: 0.7, b: -0.2, c: 0.4, pop: 1.1 };
        let base = terzaghi_section();
        let (out, _) = mc.realise(&base, &[d]);
        let (p0, p1) = (&base.layers[0].soil, &out.layers[0].soil);
        let (fv, fh) = (lognormal_factor(0.5, 0.7), lognormal_factor(0.3, 0.7));
        assert!(fv != 1.0 && fh != fv);
        assert_eq!(p1.cv, Some(0.05 * fv));
        assert_eq!(p1.ch, Some(0.1 * fh));
        assert_eq!(p1.kv, Some(2e-4 * fv));
        assert_eq!(p1.kh, None);
        assert!((p1.kv.unwrap() / p1.cv.unwrap() / (p0.kv.unwrap() / p0.cv.unwrap()) - 1.0).abs() < 1e-14);
        // a soil without ch: the kh factor acts on the cv its drains use
        let mc2 = MonteCarlo { variations: vec![("clay".into(), v)], ..mc.clone() };
        let (out2, _) = mc2.realise(&base, &[d]);
        assert_eq!(base.layers[1].soil.ch, None);
        assert_eq!(out2.layers[1].soil.cv, Some(0.004 * fv));
        assert_eq!(out2.layers[1].soil.ch, Some(0.004 * fh));
        // b, c and POP as in a Darcy section with the same draw
        let (darcy, _) = mc.realise(&section(), &[d]);
        assert_eq!(p1.model, darcy.layers[0].soil.model);
        assert!(matches!((p1.precon, darcy.layers[0].soil.precon), (Precon::Pop(x), Precon::Pop(y)) if x == y));
        // the clay has no variation
        assert_eq!((out.layers[1].soil.cv, out.layers[1].soil.kv), (base.layers[1].soil.cv, base.layers[1].soil.kv));
    }

    /// Terzaghi: no variation is the deterministic run, bit for bit, and
    /// permeability alone changes the rate, not the end value.
    #[test]
    fn terzaghi_zero_variation_and_rate() {
        let s = terzaghi_section();
        let times = [60.0, 10_000.0];
        let go = |v: Variation| {
            let mc = MonteCarlo {
                realisations: 40,
                seed: 1,
                variations: vec![("peat".into(), v), ("clay".into(), v)],
                residual: None,
            };
            monte_carlo(&s, &[0.0], &times, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX, &mc).unwrap()
        };
        let det = s.run(&[0.0], &times, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap();
        let fixed = go(Variation::default());
        for (p, want) in fixed.settlement[0].iter().zip(&det.settlement[0]) {
            assert_eq!((p.p5, p.p50, p.p95), (*want, *want, *want));
        }
        let res = go(Variation { kv: 0.5, kh: 0.5, ..Variation::default() });
        let width = |p: Percentiles| (p.p95 - p.p5) / p.p50;
        let (early, late) = (res.settlement[0][0], res.settlement[0][1]);
        assert!(width(early) > 0.02 && width(early) > 3.0 * width(late), "early {early:?}, late {late:?}");
    }

    /// Extreme spread pushes b and POP against their limits; that is
    /// counted, not an error.
    #[test]
    fn limits_are_counted() {
        let wild = Variation { b: 3.0, pop: 2.0, ..Variation::default() };
        let mc = MonteCarlo { realisations: 30, seed: 9, variations: vec![("peat".into(), wild)], residual: None };
        let res = monte_carlo(&section(), &[0.0], &[100.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX, &mc).unwrap();
        assert!(res.clamped > 0 && res.clamped < 30, "{}", res.clamped);
    }

    #[test]
    fn bad_input_is_rejected() {
        let s = section();
        let check = |change: &dyn Fn(&mut MonteCarlo), needle: &str| {
            let mut mc = mild();
            change(&mut mc);
            match monte_carlo(&s, &XS, &TIMES, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX, &mc) {
                Err(Error::InvalidInput(msg)) => assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'"),
                other => panic!("expected InvalidInput about '{needle}', got {:?}", other.map(|r| r.realisations)),
            }
        };
        check(&|mc| mc.realisations = 0, "at least one realisation");
        check(&|mc| mc.variations[0].0 = "sand".into(), "no layer uses soil 'sand'");
        check(&|mc| mc.variations[1].0 = "peat".into(), "listed twice");
        check(&|mc| mc.variations[0].1.b = -0.1, "must be >= 0");
        check(&|mc| mc.variations[0].1.kv = f64::NAN, "must be >= 0");
        check(&|mc| mc.residual = Some((500.0, 100.0)), "t1 < t2");

        let mut ocr = section();
        ocr.layers[0].soil.precon = Precon::Ocr(1.5);
        let err = monte_carlo(&ocr, &XS, &TIMES, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX, &mild()).unwrap_err();
        assert!(matches!(err, Error::InvalidInput(msg) if msg.contains("OCR")));
        let none = monte_carlo(&s, &[], &TIMES, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX, &mild());
        assert!(matches!(none, Err(Error::InvalidInput(_))));
    }
}
