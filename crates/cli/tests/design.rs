//! The residual settlement target (`[design]`): the settlement in the
//! period against a plain run, the value `solve` finds against a case
//! changed by hand, what `apply` changes, and the rules.

use isotache1d::Error;
use isotache_cli::design::{apply, largest, read, residual, solve, trial, Vary, RESIDUAL_TOLERANCE};
use isotache_cli::{Case, CliError};
use std::path::Path;
use std::process::Command;
use toml::Table;

fn example_path() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/levels.toml")
}

fn example_text() -> String {
    std::fs::read_to_string(example_path()).unwrap()
}

fn example() -> Table {
    example_text().parse().unwrap()
}

/// The residual settlement is the difference of two columns of a plain
/// run of the case; in the example it is above its target of 0.20 m.
#[test]
fn residual_is_the_settlement_between_the_two_times() {
    let case = Case::from_toml(&example_text()).unwrap();
    let rows = residual(&case).unwrap();
    let run = case.run().unwrap();
    let (i375, i10000) = (run.times.iter().position(|&t| t == 375.0).unwrap(), run.times.iter().position(|&t| t == 10000.0).unwrap());
    assert_eq!(rows.iter().map(|r| r.x).collect::<Vec<_>>(), [-5.0, 0.0, 5.0]);
    for r in &rows {
        let ix = run.xs.iter().position(|&x| x == r.x).unwrap();
        assert!((r.at_from - run.settlement[ix][i375]).abs() < 1e-9 && (r.at_to - run.settlement[ix][i10000]).abs() < 1e-9);
        assert!((r.residual() - (run.settlement[ix][i10000] - run.settlement[ix][i375])).abs() < 1e-9);
    }
    let worst = largest(&rows);
    assert!(worst > 0.20 && worst < 0.25, "{worst}");
    assert_eq!(worst, rows.iter().map(|r| r.residual()).fold(0.0, f64::max));
}

/// A higher surcharge leaves less settlement. `solve` finds the level at
/// which the residual settlement is 0.20 m; the case file with that
/// level typed in by hand gives 0.20 m in a run of its own.
#[test]
fn solve_finds_the_surcharge_level() {
    let solution = solve(&example(), Vary::Level(1), 3.2, 6.0).unwrap();
    let level = solution.value.unwrap();
    assert!(level > 3.5 && level < 4.5, "{level}");
    assert_eq!(solution.max, 0.20);
    let (low, high) = (solution.trials[0], solution.trials[1]);
    assert!(low.0 == 3.2 && high.0 == 6.0 && low.1 > 0.20 && high.1 < 0.20);
    assert!(solution.trials.len() <= 12, "{} trials", solution.trials.len());

    let text = example_text();
    let stage = "level = [[-15.5, 0.0], [-5.0, 3.5], [5.0, 3.5], [15.5, 0.0]]";
    assert!(text.contains(stage));
    let by_hand = text.replace(stage, &format!("level = [[-15.5, 0.0], [-5.0, {level}], [5.0, {level}], [15.5, 0.0]]"));
    let worst = largest(&residual(&Case::from_toml(&by_hand).unwrap()).unwrap());
    assert!((worst - 0.20).abs() <= RESIDUAL_TOLERANCE + 1e-6, "{worst}");
}

/// The other things that can change: closer drains and a longer wait
/// leave less settlement, later drains more. A target outside the
/// interval gives no value.
#[test]
fn the_other_variables() {
    let case = example();
    let base = largest(&residual(&read(&case).unwrap()).unwrap());
    assert!(trial(&case, Vary::Spacing, 0.8).unwrap() < base && trial(&case, Vary::Spacing, 1.3).unwrap() > base);
    assert!(trial(&case, Vary::Install, 60.0).unwrap() > base);
    assert!((trial(&case, Vary::Wait(2), 0.0).unwrap() - base).abs() < 1e-12);
    let wait = solve(&case, Vary::Wait(2), 0.0, 400.0).unwrap();
    let delay = wait.value.unwrap();
    assert!(delay > 20.0 && delay < 200.0, "{delay}");
    assert!((trial(&case, Vary::Wait(2), delay).unwrap() - 0.20).abs() <= RESIDUAL_TOLERANCE);
    let none = solve(&case, Vary::Spacing, 1.2, 1.5).unwrap();
    assert!(none.value.is_none() && none.trials.len() == 2 && none.trials.iter().all(|t| t.1 > 0.20));
}

fn num(v: &toml::Value) -> f64 {
    v.as_float().or(v.as_integer().map(|i| i as f64)).unwrap()
}

/// What `apply` writes into the case file.
#[test]
fn apply_changes_one_thing() {
    let case = example();
    let get = |t: &Table, path: &[&str]| -> f64 {
        let mut v = &toml::Value::Table(t.clone());
        for key in path {
            v = match key.parse::<usize>() {
                Ok(i) => &v.as_array().unwrap()[i],
                Err(_) => &v.as_table().unwrap()[*key],
            };
        }
        num(v)
    };
    assert_eq!(get(&apply(&case, Vary::Spacing, 0.9).unwrap(), &["drains", "spacing"]), 0.9);
    assert_eq!(get(&apply(&case, Vary::Install, 12.0).unwrap(), &["drains", "t_install"]), 12.0);

    // the level: the highest points only
    let raised = apply(&case, Vary::Level(1), 4.25).unwrap();
    let levels: Vec<f64> = (0..4).map(|i| get(&raised, &["load", "0", "level", &i.to_string(), "1"])).collect();
    assert_eq!(levels, [0.0, 4.25, 4.25, 0.0]);
    assert_eq!(get(&raised, &["load", "1", "level", "0", "1"]), 3.0);

    // the wait before load 2: everything from day 365 on moves, load 1 keeps its placement
    let late = apply(&case, Vary::Wait(2), 100.0).unwrap();
    assert_eq!((get(&late, &["load", "0", "time"]), get(&late, &["load", "0", "t_end"]), get(&late, &["load", "0", "level_at"])), (0.0, 60.0, 465.0));
    assert_eq!((get(&late, &["load", "1", "time"]), get(&late, &["load", "1", "t_end"]), get(&late, &["load", "1", "level_at"])), (465.0, 475.0, 10100.0));
    assert_eq!((get(&late, &["design", "residual_from"]), get(&late, &["design", "residual_to"])), (475.0, 10100.0));
    let times: Vec<f64> = (0..5).map(|i| get(&late, &["output", "times", &i.to_string()])).collect();
    assert_eq!(times, [60.0, 465.0, 475.0, 1100.0, 10100.0]);
    read(&late).unwrap();
}

fn expect_invalid<T>(result: Result<T, CliError>, needle: &str) {
    match result {
        Err(CliError::Model(Error::InvalidInput(msg))) => assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'"),
        Err(other) => panic!("expected InvalidInput about '{needle}', got {other}"),
        Ok(_) => panic!("expected InvalidInput about '{needle}', got a result"),
    }
}

#[test]
fn design_mistakes_are_reported() {
    let (text, case) = (example_text(), example());
    for (old, new, needle) in [
        ("residual_from = 375.0", "residual_from = 20000.0", "residual_from < residual_to"),
        ("residual_from = 375.0", "residual_from = -1.0", "residual_from < residual_to"),
        ("residual_to = 10000.0", "residual_to = 20000.0", "beyond the end time"),
        ("residual_max = 0.20", "residual_max = 0.0", "residual_max must be positive"),
        ("xs = [-5.0, 0.0, 5.0]", "xs = []", "xs must be finite numbers"),
    ] {
        assert!(text.contains(old));
        expect_invalid(Case::from_toml(&text.replace(old, new)), needle);
    }
    let without = Case::from_toml(&text[..text.find("[design]").unwrap()]).unwrap();
    assert!(without.design.is_none());
    expect_invalid(residual(&without), "no [design] table");
    expect_invalid(apply(&case, Vary::Level(3), 4.0), "there is no load 3");
    expect_invalid(apply(&case, Vary::Level(0), 4.0), "there is no load 0");
    expect_invalid(apply(&case, Vary::Wait(7), 10.0), "there is no load 7");
    expect_invalid(apply(&case, Vary::Level(1), 0.0), "not above the other points");
    expect_invalid(solve(&case, Vary::Spacing, 1.5, 1.0), "min below max");
    let mut plain: Table = std::fs::read_to_string(example_path().with_file_name("embankment.toml")).unwrap().parse().unwrap();
    expect_invalid(apply(&plain, Vary::Level(1), 4.0), "load 1 has no `level`");
    plain.remove("drains");
    expect_invalid(apply(&plain, Vary::Spacing, 1.0), "no [drains] table");
    // a value the model refuses comes back as its own message
    expect_invalid(trial(&case, Vary::Spacing, -1.0), "spacing");
}

fn isotache(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_isotache")).args(args).output().unwrap()
}

#[test]
fn binary_reports_and_solves() {
    let path = example_path();
    let path = path.to_str().unwrap();
    let out = isotache(&["residual", path]);
    let text = String::from_utf8(out.stdout).unwrap();
    assert!(out.status.success() && text.contains("too much") && text.contains("above the target"), "{text}");
    let out = isotache(&["design", path, "--vary", "spacing", "--min", "0.7", "--max", "1.5"]);
    let text = String::from_utf8(out.stdout).unwrap();
    assert!(out.status.success() && text.contains("the residual settlement is 0.200 m with: drain spacing [m] = 0.7") && text.contains("within the target"), "{text}");
    let out = isotache(&["design", path, "--vary", "install", "--min", "0", "--max", "60", "--table", "3"]);
    assert!(out.status.success() && String::from_utf8(out.stdout).unwrap().lines().count() == 4);
    let out = isotache(&["design", path, "--vary", "level", "--min", "3", "--max", "4"]);
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("give --load"));
    let out = isotache(&["design", path, "--vary", "spacing", "--min", "1.2", "--max", "1.5"]);
    assert!(out.status.success() && String::from_utf8(out.stdout).unwrap().contains("no value: over the whole interval the residual settlement stays above"));
}
