//! `isotache fit` end to end, and the plates file format.

use isotache_cli::{plates, Case, CliError};
use isotache_fit::{apply, predict, FitParam, Observation, ParamKind, TimeGrid};
use std::path::{Path, PathBuf};
use std::process::Command;

fn example_path() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/embankment.toml")
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("isotache-fit-test-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn plates_format() {
    let obs = plates::parse("x_m,t_day,settlement_m,weight\n# plate 1\n0, 10, 0.25\n\n0;100;0.9;0.5\n").unwrap();
    assert_eq!(
        obs,
        [
            Observation { x: 0.0, t: 10.0, settlement: 0.25, weight: 1.0 },
            Observation { x: 0.0, t: 100.0, settlement: 0.9, weight: 0.5 },
        ]
    );
    // no header is fine too
    assert_eq!(plates::parse("5,10,0.1\n").unwrap().len(), 1);

    let bad = |text: &str, needle: &str| match plates::parse(text) {
        Err(CliError::Parse(msg)) => assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'"),
        other => panic!("expected a parse error, got {other:?}"),
    };
    bad("x,t,s\n0,10,0.25\n0,abc,0.3\n", "line 3");
    bad("0,10\n", "line 1");
    bad("x,t,s\n", "no readings");
    bad("0,10,0.25\nx,t,s\n", "line 2");
}

/// Readings made with peat k x 2 and POP + 5 kPa; the CLI finds them back
/// from the unchanged example file.
#[test]
fn binary_fits_the_example() {
    let case = Case::load(&example_path()).unwrap();
    let params = [
        FitParam::new(&case.section, "peat", ParamKind::Permeability).unwrap(),
        FitParam::new(&case.section, "peat", ParamKind::Pop).unwrap(),
    ];
    let truth = apply(&case.section, &params, &[2.0, 5.0]).unwrap();
    let mut obs = Vec::new();
    for x in [0.0, 10.0] {
        for t in [10.0, 30.0, 60.0, 120.0, 200.0, 400.0, 800.0] {
            obs.push(Observation { x, t, settlement: 0.0, weight: 1.0 });
        }
    }
    let grid = TimeGrid { dt0: case.dt0, growth: case.growth, dt_max: case.dt_max };
    let computed = predict(&truth, &obs, &grid).unwrap();

    let dir = scratch("example");
    let plates_path = dir.join("plates.csv");
    let mut text = String::from("x_m,t_day,settlement_m\n");
    for (o, s) in obs.iter().zip(&computed) {
        text += &format!("{},{},{}\n", o.x, o.t, s);
    }
    std::fs::write(&plates_path, text).unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_isotache"))
        .args(["fit", example_path().to_str().unwrap(), plates_path.to_str().unwrap()])
        .args(["--soil", "peat", "--out", dir.to_str().unwrap()])
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));

    let fitted = |label: &str| -> f64 {
        let line = stdout.lines().find(|l| l.starts_with("peat") && l.contains(label)).unwrap();
        line.split_whitespace().last().unwrap().parse().unwrap()
    };
    assert!((fitted("k multiplier") / 2.0 - 1.0).abs() < 0.02, "{stdout}");
    assert!((fitted("POP shift") / 5.0 - 1.0).abs() < 0.02, "{stdout}");
    assert!(stdout.contains("converged after") && stdout.contains("correlation between"), "{stdout}");

    let residuals = std::fs::read_to_string(dir.join("fit_residuals.csv")).unwrap();
    assert_eq!(residuals.lines().next().unwrap(), "x_m,t_day,measured_m,computed_m,residual_m,weight");
    assert_eq!(residuals.lines().count(), 1 + obs.len());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn binary_reports_fit_errors() {
    let dir = scratch("errors");
    let plates_path = dir.join("plates.csv");
    std::fs::write(&plates_path, "0,10,0.3\n0,100,1.0\n0,300,1.5\n").unwrap();
    let run = |extra: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_isotache"))
            .args(["fit", example_path().to_str().unwrap(), plates_path.to_str().unwrap()])
            .args(extra)
            .output()
            .unwrap();
        (out.status.code(), String::from_utf8_lossy(&out.stderr).to_string())
    };
    let (code, stderr) = run(&["--soil", "sand"]);
    assert_eq!(code, Some(1));
    assert_eq!(stderr.trim(), "error: invalid input: fit: no layer uses soil 'sand'");
    // default: k and POP for both soils is four parameters, three readings are too few
    let (code, stderr) = run(&[]);
    assert_eq!(code, Some(1));
    assert!(stderr.contains("3 readings cannot determine 4 parameters"), "{stderr}");
    std::fs::remove_dir_all(&dir).unwrap();
}
