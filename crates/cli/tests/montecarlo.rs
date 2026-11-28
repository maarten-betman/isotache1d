//! `isotache mc` and the Monte Carlo part of the case file.

use isotache1d::Error;
use isotache_cli::{output, Case, CliError};
use std::path::{Path, PathBuf};
use std::process::Command;

fn example_path() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/embankment.toml")
}

fn example_text() -> String {
    std::fs::read_to_string(example_path()).unwrap()
}

/// The example, cut down so that a few dozen realisations run quickly.
fn small_case() -> Case {
    let mut case = Case::load(&example_path()).unwrap();
    case.section.dz = 0.5;
    case.xs = vec![0.0, 10.0];
    case.times = vec![365.0, 10_000.0];
    case.monte_carlo.realisations = 30;
    case
}

#[test]
fn example_file_has_monte_carlo_settings() {
    let mc = Case::load(&example_path()).unwrap().monte_carlo;
    assert_eq!((mc.realisations, mc.seed, mc.residual), (200, 1, Some((365.0, 10_000.0))));
    let names: Vec<&str> = mc.variations.iter().map(|v| v.0.as_str()).collect();
    assert_eq!(names, ["peat", "clay"]);
    assert_eq!((mc.variations[0].1.kv, mc.variations[0].1.b, mc.variations[0].1.pop), (0.5, 0.1, 0.2));
}

#[test]
fn report_and_file() {
    let case = small_case();
    let res = case.run_monte_carlo().unwrap();
    let det = case.run().unwrap();
    // the band brackets the deterministic result at the centre line
    let (p, want) = (res.settlement[0][1], det.settlement[0][1]);
    assert!(p.p5 < want && want < p.p95, "{p:?} vs {want}");

    let report = output::monte_carlo_report(&res, case.monte_carlo.residual);
    assert!(report.contains("settlement [m] at 365 days") && report.contains("settlement [m] at 10000 days"));
    assert!(report.contains("residual settlement [m] between 365 and 10000 days"));
    assert!(report.contains("30 realisations"));

    let dir = std::env::temp_dir().join(format!("isotache-mc-test-{}", std::process::id()));
    let path = output::write_monte_carlo(&dir, &res).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let rows: Vec<&str> = text.lines().collect();
    assert_eq!(rows[0], "x_m,t_day,p5_m,p50_m,p95_m");
    // per x: two times and the residual
    assert_eq!(rows.len(), 1 + 2 * 3);
    assert!(rows[1].starts_with("0,365,") && rows[3].starts_with("0,residual,"));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn case_file_mistakes_are_reported() {
    let text = example_text();
    let invalid = |t: String, needle: &str| match Case::from_toml(&t) {
        Err(CliError::Model(Error::InvalidInput(msg))) => {
            assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'")
        }
        other => panic!("expected InvalidInput about '{needle}', got {:?}", other.map(|c| c.xs)),
    };
    invalid(text.replace("b = 0.1, c = 0.2, pop = 0.2 }\n# Instead", "b = -0.1, c = 0.2, pop = 0.2 }\n# Instead"), "must be >= 0");
    invalid(text.replace("realisations = 200", "realisations = 0"), "at least one realisation");
    invalid(text.replace("residual = [365.0, 10000.0]", "residual = [5000.0, 100.0]"), "t1 < t2");
    assert!(matches!(
        Case::from_toml(&text.replace("variation = { kv = 0.5", "variation = { kz = 0.5")),
        Err(CliError::Parse(msg)) if msg.contains("kz")
    ));

    // a file without any variation still runs, but has nothing to vary
    let plain: String = text.lines().filter(|l| !l.starts_with("variation")).collect::<Vec<_>>().join("\n");
    let case = Case::from_toml(&plain).unwrap();
    assert!(case.run_monte_carlo().unwrap_err().to_string().contains("no soil has a variation"));
}

#[test]
fn binary_runs_monte_carlo() {
    let run = |seed: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_isotache"))
            .args(["mc", example_path().to_str().unwrap(), "-n", "12", "--seed", seed])
            .output()
            .unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        String::from_utf8_lossy(&out.stdout).to_string()
    };
    let first = run("3");
    assert!(first.contains("12 realisations") && first.contains("P50"), "{first}");
    assert_eq!(first, run("3"));
    assert_ne!(first, run("4"));
}
