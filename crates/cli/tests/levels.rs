//! Loads that give a level (`level`, `level_at`): the example case, the
//! loads `isotache levels` prints, and the rules of the case file.

use isotache1d::Error;
use isotache_cli::{Case, CliError};
use std::path::Path;
use std::process::Command;

fn example_text() -> String {
    std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/levels.toml")).unwrap()
}

/// Top of the fill at x and t: surface, settlement, fill height.
fn top(case: &Case, x: f64, t: f64) -> f64 {
    let res = case.section.run(&[x], &[t], case.dt0, case.growth, case.dt_max).unwrap();
    isotache1d::section::interp(&case.section.surface, x) - res.settlement[0][0] + case.section.surface_load(x, t).1
}

/// The example: the surcharge is at +3.5 m after a year and the graded
/// crest at +3.0 m after 10 000 days, in a run of the case as it was read.
#[test]
fn example_reaches_its_levels() {
    let case = Case::from_toml(&example_text()).unwrap();
    let fit = case.levels.as_ref().unwrap();
    assert!(fit.runs >= 3 && fit.change < 1e-3);
    assert_eq!(case.section.loads.len(), 2);
    for x in [-5.0, 0.0, 5.0] {
        assert!((top(&case, x, 365.0) - 3.5).abs() < 2e-3, "x = {x}: {}", top(&case, x, 365.0));
        assert!((top(&case, x, 10000.0) - 3.0).abs() < 2e-3, "x = {x}: {}", top(&case, x, 10000.0));
    }
    // more than the 3.5 m a load of 63 kPa would be, by the settlement
    let res = case.run().unwrap();
    let centre = res.xs.iter().position(|&x| x == 0.0).unwrap();
    assert!(res.settlement[centre][1] > 2.0);
    assert!((case.section.surface_load(0.0, 365.0).1 - 3.5 - res.settlement[centre][1]).abs() < 2e-3);
}

/// `isotache levels` prints the loads; with those in place of the loads
/// with `level` the case gives the same settlement.
#[test]
fn printed_loads_give_the_same_run() {
    let text = example_text();
    let dir = std::env::temp_dir().join(format!("isotache_levels_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("levels.toml");
    std::fs::write(&file, &text).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_isotache")).arg("levels").arg(&file).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let loads = String::from_utf8(out.stdout).unwrap();
    assert_eq!(loads.matches("[[load]]").count(), 2);
    let (head, rest) = text.split_at(text.find("# A load with `level`").unwrap());
    let fixed = format!("{head}{loads}\n{}", &rest[rest.find("[output]").unwrap()..]);
    let (a, b) = (Case::from_toml(&text).unwrap(), Case::from_toml(&fixed).unwrap());
    assert!(b.levels.is_none());
    let (ra, rb) = (a.run().unwrap(), b.run().unwrap());
    for (x, y) in ra.settlement.iter().flatten().zip(rb.settlement.iter().flatten()) {
        assert!((x - y).abs() < 1e-5, "{x} against {y}");
    }
    // a case without such a load has nothing to print
    let plain = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/embankment.toml");
    let out = Command::new(env!("CARGO_BIN_EXE_isotache")).arg("levels").arg(plain).output().unwrap();
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("no load of the case gives a `level`"));
    std::fs::remove_dir_all(&dir).unwrap();
}

fn expect_invalid(text: &str, needle: &str) {
    match Case::from_toml(text) {
        Err(CliError::Model(Error::InvalidInput(msg))) => assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'"),
        other => panic!("expected InvalidInput about '{needle}', got {:?}", other.map(|c| c.xs)),
    }
}

#[test]
fn level_mistakes_are_reported() {
    let text = example_text();
    let stage1 = "level = [[-15.5, 0.0], [-5.0, 3.5], [5.0, 3.5], [15.5, 0.0]]";
    assert!(text.contains(stage1));
    expect_invalid(&text.replace(stage1, &format!("{stage1}\npoints = [[-5.0, 10.0], [5.0, 10.0]]")), "either `points` or `level`");
    expect_invalid(&text.replace(stage1, ""), "either `points` or `level`");
    expect_invalid(&text.replace(stage1, "points = [[-5.0, 10.0], [5.0, 10.0]]"), "`level_at` needs `level`");
    expect_invalid(&text.replacen("fill = { gamma_unsat = 18.0, gamma_sat = 20.0 }\n", "", 1), "needs `fill`");
    expect_invalid(&text.replace("level_at = 10000.0", "level_at = 20000.0"), "beyond the end time");
    expect_invalid(&text.replace("level_at = 365.0 ", "level_at = 30.0 "), "at or after the end of placement");
    expect_invalid(&text.replace("time = 365.0", "time = 300.0"), "before the level of the stage before it holds");
    expect_invalid(&text.replace("dz = 0.1 ", "level_spacing = 0.0\ndz = 0.1 "), "spacing must be positive");
}
