//! Fill placed to a level (`fit_levels`): the level holds in an
//! independent run of the loads it returns, the thickness is the root an
//! independent search finds, fill in water has its submerged weight, and
//! trimming takes fill away. One case per rule.

use isotache1d::examples::{example_section, EXAMPLE_DT0, EXAMPLE_DT_MAX, EXAMPLE_GROWTH};
use isotache1d::{fit_levels, Error, Fill, LevelOptions, LevelStage, Section, StripLoad, GAMMA_W};

const FILL: Fill = Fill { gamma_unsat: 18.0, gamma_sat: 20.0 };

/// The example section without its loads, with submergence.
fn ground() -> Section {
    let mut s = example_section();
    s.loads.clear();
    s.submergence = true;
    s
}

fn stage(time: f64, t_end: f64, at: f64, level: &[(f64, f64)]) -> LevelStage {
    LevelStage { time, t_end: Some(t_end), level: level.to_vec(), at: Some(at), fill: FILL }
}

fn fit(section: &Section, stages: &[LevelStage]) -> isotache1d::LevelFit {
    fit_levels(section, stages, &LevelOptions::default(), EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap()
}

/// Top of the fill at `xs` and `t` in a run of the section as it is:
/// surface, minus settlement, plus the fill height of the loads.
fn top(section: &Section, xs: &[f64], t: f64) -> Vec<f64> {
    let res = section.run(xs, &[t], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap();
    // just after t an instant load is in place; the loads of these tests are complete by then
    xs.iter().enumerate().map(|(i, &x)| isotache1d::section::interp(&section.surface, x) - res.settlement[i][0] + section.surface_load(x, t + 1e-6).1).collect()
}

/// An embankment to +3 m with slopes, on peat that dips and with drains
/// under part of it: the settlement differs from x to x, and the top is
/// at its level at day 300 in a run of the loads alone.
#[test]
fn a_level_holds_at_its_time() {
    let mut section = ground();
    let level = [(-14.0, 0.0), (-5.0, 3.0), (5.0, 3.0), (14.0, 0.0)];
    let fitted = fit(&section, &[stage(0.0, 30.0, 300.0, &level)]);
    assert!(fitted.runs > 2 && fitted.change < 1e-3);
    section.loads = fitted.loads.clone();
    // the stations of the level; the two just outside it have no fill
    let on: Vec<f64> = fitted.stations.iter().cloned().filter(|x| x.abs() <= 14.0).collect();
    assert_eq!(on.len() + 2, fitted.stations.len());
    let tops = top(&section, &on, 300.0);
    assert!(on.len() > 12);
    for (x, y) in on.iter().zip(&tops) {
        let want = isotache1d::section::interp(&level, *x);
        assert!((y - want).abs() < 2e-3, "x = {x}: top at {y}, level {want}");
    }
    // between two stations the load is linear and the settlement is not:
    // a few centimetres near the toe with stations 2.25 m apart
    let between = [-12.0, -1.0, 7.7];
    for (x, y) in between.iter().zip(top(&section, &between, 300.0)) {
        let want = isotache1d::section::interp(&level, *x);
        assert!((y - want).abs() < 0.05, "x = {x}: top at {y}, level {want}");
    }
    // the fill is thicker than 3 m by the settlement, which is real and not the same everywhere
    let i = fitted.stations.iter().position(|&x| x == 0.0).unwrap();
    let j = fitted.stations.iter().position(|&x| x == 5.0).unwrap();
    assert!(fitted.settlement[0][i] > 0.5 && (fitted.thickness[0][i] - 3.0 - fitted.settlement[0][i]).abs() < 1e-3);
    assert!((fitted.settlement[0][i] - fitted.settlement[0][j]).abs() > 0.01);
    // nothing outside the stage; at the toe the fill makes up for the settlement only
    assert_eq!(section.surface_load(-20.0, 300.0).0, 0.0);
    let toe = fitted.stations.iter().position(|&x| x == -14.0).unwrap();
    assert!(fitted.thickness[0][toe] > 0.0 && (fitted.thickness[0][toe] - fitted.settlement[0][toe]).abs() < 1e-3, "{}", fitted.thickness[0][toe]);
}

/// A wide fill: every vertical is the same, and the thickness T is the
/// root of `T - settlement(T) = level`. Found here by bisection on runs
/// with a plain uniform fill.
#[test]
fn the_thickness_is_the_root_of_an_independent_search() {
    let mut section = ground();
    section.drains = None;
    section.layers[0].base = vec![(-40.0, -3.0), (40.0, -3.0)];
    let fitted = fit(&section, &[stage(10.0, 40.0, 500.0, &[(-3000.0, 2.0), (3000.0, 2.0)])]);
    let i = fitted.stations.iter().position(|&x| x == 0.0).unwrap();
    let miss = |t: f64| {
        let mut s = section.clone();
        s.loads = vec![StripLoad::uniform(10.0, -3000.0, 3000.0, 18.0 * t).ramp_until(40.0).with_fill(18.0, 20.0)];
        t - s.run(&[0.0], &[500.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap().settlement[0][0] - 2.0
    };
    let (mut lo, mut hi) = (2.0, 6.0);
    assert!(miss(lo) < 0.0 && miss(hi) > 0.0);
    for _ in 0..30 {
        let mid = 0.5 * (lo + hi);
        if miss(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let root = 0.5 * (lo + hi);
    assert!(root > 2.3, "the test needs a real settlement, root {root}");
    assert!((fitted.thickness[0][i] - root).abs() < 2e-3, "fitted {}, root {root}", fitted.thickness[0][i]);
}

/// The surface 4 m under water: the first 4 m of fill are a load of the
/// submerged weight without `fill`, placed first; the rest is fill. The
/// top is at +1.5 m in a run of those loads.
#[test]
fn fill_in_water_has_its_submerged_weight() {
    let mut section = ground();
    section.drains = None;
    section.layers[0].base = vec![(-40.0, -3.0), (40.0, -3.0)];
    section.phreatic_level = 4.0;
    let fitted = fit(&section, &[stage(0.0, 50.0, 400.0, &[(-3000.0, 5.5), (3000.0, 5.5)])]);
    let [wet, dry] = &fitted.stage_loads[0][..] else { panic!("two loads expected, got {}", fitted.stage_loads[0].len()) };
    let i = fitted.stations.iter().position(|&x| x == 0.0).unwrap();
    let (thick, settled) = (fitted.thickness[0][i], fitted.settlement[0][i]);
    assert!(settled > 0.3 && (thick - 5.5 - settled).abs() < 1e-3, "thickness {thick}, settled {settled}");
    assert!(wet.fill.is_none() && (wet.q_at(0.0) - 4.0 * (20.0 - GAMMA_W)).abs() < 1e-9);
    assert!(dry.fill == Some(FILL) && (dry.q_at(0.0) - 18.0 * (thick - 4.0)).abs() < 1e-9);
    // in water first, in proportion to the load
    let split = 50.0 * wet.q_at(0.0) / (wet.q_at(0.0) + dry.q_at(0.0));
    assert_eq!((wet.time, dry.t_end), (0.0, Some(50.0)));
    assert!((wet.t_end.unwrap() - split).abs() < 1e-9 && (dry.time - split).abs() < 1e-9);
    // the level holds: 4 m of fill in water, the rest above the surface of the model
    section.loads = fitted.loads.clone();
    let res = section.run(&[0.0], &[400.0], EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap();
    let top = 0.0 - res.settlement[0][0] + 4.0 + section.surface_load(0.0, 400.0).1;
    assert!((top - 5.5).abs() < 2e-3, "top at {top}");
}

/// A surcharge to +4 m at day 200, then trimmed to +3 m at day 2000 over
/// the middle only. The second stage takes fill away where it is, leaves
/// the rest, and both levels hold at their times.
#[test]
fn trimming_takes_fill_away() {
    let mut section = ground();
    let stages = [
        stage(0.0, 30.0, 200.0, &[(-14.0, 0.0), (-5.0, 4.0), (5.0, 4.0), (14.0, 0.0)]),
        stage(200.0, 210.0, 2000.0, &[(-5.0, 3.0), (5.0, 3.0)]),
    ];
    let fitted = fit(&section, &stages);
    section.loads = fitted.loads.clone();
    assert!((top(&section, &[0.0], 200.0)[0] - 4.0).abs() < 2e-3);
    assert!((top(&section, &[0.0], 2000.0)[0] - 3.0).abs() < 2e-3);
    let trim = &fitted.stage_loads[1];
    assert!(trim.len() == 1 && trim[0].q_at(0.0) < -1.0 && trim[0].q_at(-8.0) == 0.0);
    let i = fitted.stations.iter().position(|&x| x == -14.0).unwrap();
    assert!((fitted.thickness[1][i] - fitted.thickness[0][i]).abs() < 1e-12);
    // a stage that takes all fill away leaves no load anywhere, also not
    // between the stations and just outside the ends of the first level
    let mut gone = ground();
    let all = [
        stage(0.0, 30.0, 200.0, &[(-14.0, 0.0), (-5.0, 4.0), (5.0, 4.0), (14.0, 0.0)]),
        stage(200.0, 210.0, 400.0, &[(-30.0, -5.0), (30.0, -5.0)]),
    ];
    gone.loads = fit(&gone, &all).loads;
    for i in 0..=6000 {
        let x = -15.0 + 0.005 * i as f64;
        assert!(gone.surface_load(x, 300.0).0.abs() < 1e-9, "x = {x}: {}", gone.surface_load(x, 300.0).0);
    }
    for x in [-14.001, -14.0005, -14.0, 13.9995, 14.0, 14.0005, 14.001] {
        assert!(gone.surface_load(x, 100.0).0 >= 0.0);
    }

    // a load that was there before the stages counts as fill in place
    let mut with_load = ground();
    with_load.loads = vec![StripLoad::uniform(0.0, -5.0, 5.0, 18.0).with_fill(18.0, 20.0)];
    let fitted = fit(&with_load, &[stage(50.0, 60.0, 300.0, &[(-5.0, 3.0), (5.0, 3.0)])]);
    let i = fitted.stations.iter().position(|&x| x == 0.0).unwrap();
    assert!((fitted.stage_loads[0][0].q_at(0.0) - 18.0 * (fitted.thickness[0][i] - 1.0)).abs() < 1e-9);
    with_load.loads = fitted.loads;
    assert!((top(&with_load, &[0.0], 300.0)[0] - 3.0).abs() < 2e-3);
}

fn rejected(needle: &str, spoil: impl FnOnce(&mut Vec<LevelStage>, &mut LevelOptions)) {
    let mut stages = vec![stage(0.0, 30.0, 100.0, &[(-5.0, 2.0), (5.0, 2.0)]), stage(100.0, 110.0, 300.0, &[(-5.0, 1.5), (5.0, 1.5)])];
    let mut opts = LevelOptions::default();
    spoil(&mut stages, &mut opts);
    match fit_levels(&ground(), &stages, &opts, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX) {
        Err(Error::InvalidInput(msg)) => assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'"),
        other => panic!("expected InvalidInput about '{needle}', got {:?}", other.map(|f| f.runs)),
    }
}

#[test]
fn level_stages_are_checked() {
    rejected("time must be >= 0", |s, _| s[0].time = -1.0);
    rejected("before it starts", |s, _| s[0].t_end = Some(-0.5));
    rejected("at least two", |s, _| s[0].level.truncate(1));
    rejected("finite", |s, _| s[0].level[0].1 = f64::NAN);
    rejected("must not decrease", |s, _| s[0].level[1].0 = -6.0);
    rejected("at or after the end of placement", |s, _| s[0].at = Some(20.0));
    rejected("after t = 0", |s, _| (s[0].t_end, s[0].at) = (None, None));
    rejected("unit weights must be positive", |s, _| s[0].fill.gamma_unsat = 0.0);
    rejected("gamma_sat above", |s, _| s[0].fill.gamma_sat = 9.0);
    rejected("before the level of the stage before it holds", |s, _| s[1].time = 90.0);
    rejected("no stage", |s, _| s.clear());
    rejected("spacing must be positive", |_, o| o.spacing = 0.0);
    rejected("tolerance must be positive", |_, o| o.tolerance = -1.0);
    rejected("did not settle in 1 runs", |_, o| o.max_runs = 1);
}
