//! The shipped example file, end to end.

use isotache1d::examples::{example_section, EXAMPLE_DT0, EXAMPLE_DT_MAX, EXAMPLE_GROWTH};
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

/// A fresh, empty directory under the system temp directory.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("isotache-test-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    dir
}

/// WP0 regression numbers, now through the TOML file.
#[test]
fn example_file_reproduces_regression_numbers() {
    let case = Case::load(&example_path()).unwrap();
    let res = case.run().unwrap();
    let it = res.times.iter().position(|&t| t == 10_000.0).unwrap();
    for (x, want) in [(0.0, 2.845), (-10.0, 2.087), (10.0, 2.232)] {
        let ix = res.xs.iter().position(|&v| v == x).unwrap();
        let got = res.settlement[ix][it];
        assert!((got - want).abs() < 1e-3, "x = {x} m: settlement {got:.4} m, expected {want:.3} m");
    }
}

/// The file describes the same section as `example_section()` in the core.
#[test]
fn example_file_equals_core_example() {
    let case = Case::load(&example_path()).unwrap();
    assert_eq!((case.dt0, case.growth, case.dt_max), (EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX));
    let from_file = case.run().unwrap();
    let from_code = example_section().run(&case.xs, &case.times, EXAMPLE_DT0, EXAMPLE_GROWTH, EXAMPLE_DT_MAX).unwrap();
    for (a, b) in from_file.settlement.iter().flatten().zip(from_code.settlement.iter().flatten()) {
        assert!((a - b).abs() < 1e-9, "{a} vs {b}");
    }
}

/// The example as a Terzaghi case: `consolidation = "terzaghi"`, cv (and
/// ch for the peat) instead of kv and kh.
fn terzaghi_text() -> String {
    let text = example_text()
        .replace("dz = 0.1 ", "consolidation = \"terzaghi\"\ndz = 0.1 ")
        .replace("kv = 8.64e-4 ", "cv = 0.05 ")
        .replace("kh = 1.728e-3 ", "ch = 0.1 ")
        .replace("kv = 4.32e-5 ", "cv = 0.004 ")
        .replace("kh = 8.64e-5 ", "# no ch: cv is used ");
    assert!(text.contains("terzaghi") && text.matches("cv = ").count() == 2 && !text.contains("\nkv = "));
    text
}

/// A Terzaghi case file gives the section that the core would build, and
/// the settings and soil keys are checked against each other.
#[test]
fn terzaghi_case_file() {
    let case = Case::from_toml(&terzaghi_text()).unwrap();
    assert_eq!(case.section.consolidation, isotache1d::Consolidation::Terzaghi);
    let (peat, clay) = (&case.section.layers[0].soil, &case.section.layers[1].soil);
    assert_eq!((peat.cv, peat.ch, peat.kv, peat.kh), (Some(0.05), Some(0.1), None, None));
    assert_eq!((clay.cv, clay.ch, clay.kv, clay.kh), (Some(0.004), None, None, None));

    let mut section = example_section();
    section.consolidation = isotache1d::Consolidation::Terzaghi;
    for (l, (cv, ch)) in section.layers.iter_mut().zip([(0.05, Some(0.1)), (0.004, None)]) {
        l.soil.kv = None;
        l.soil.kh = None;
        l.soil.cv = Some(cv);
        l.soil.ch = ch;
    }
    let from_file = case.run().unwrap();
    let from_code = section.run(&case.xs, &case.times, case.dt0, case.growth, case.dt_max).unwrap();
    assert_eq!(from_file.settlement, from_code.settlement);
    assert!(from_file.settlement[6][3] > 1.0);
    // Monte Carlo runs on it: the variation of kv and kh acts on cv and ch
    assert!(case.run_monte_carlo().is_ok());

    // the default is Darcy, and each model rejects the keys of the other
    assert_eq!(Case::load(&example_path()).unwrap().section.consolidation, isotache1d::Consolidation::Darcy);
    let message = |text: &str| match Case::from_toml(text) {
        Err(CliError::Model(Error::InvalidInput(msg))) => msg,
        other => panic!("expected InvalidInput, got {:?}", other.map(|c| c.xs)),
    };
    assert!(message(&example_text().replace("kv = 8.64e-4 ", "cv = 0.05 ")).contains("only used with Terzaghi"));
    assert!(message(&terzaghi_text().replace("cv = 0.004 ", "")).contains("cv is required"));
    assert!(message(&terzaghi_text().replace("cv = 0.05 ", "cv = 0.05\nck = 0.5 ")).contains("ck cannot be used"));
    assert!(message(&terzaghi_text().replace("cv = 0.05 ", "cv = 0.05\nkv = 1e-4 ")).contains("for every soil"));
    let unknown = Case::from_toml(&terzaghi_text().replace("\"terzaghi\"", "\"biot\""));
    assert!(matches!(unknown, Err(CliError::Parse(msg)) if msg.contains("darcy") && msg.contains("terzaghi")));
}

#[test]
fn output_files() {
    let mut case = Case::load(&example_path()).unwrap();
    case.xs = vec![-10.0, 0.0, 2.5];
    case.times = vec![365.0, 10_000.0];
    let res = case.run().unwrap();
    let dir = scratch("files");
    let written = output::write_all(&dir, &res).unwrap();
    // 1 settlement + per x: 1 time series + 2 profiles
    assert_eq!(written.len(), 1 + 3 * (1 + 2));
    let read = |name: &str| std::fs::read_to_string(dir.join(name)).unwrap();

    let settlement = read("settlement.csv");
    let rows: Vec<&str> = settlement.lines().collect();
    assert_eq!(rows[0], "x_m,s_365d_m,s_10000d_m");
    assert_eq!(rows.len(), 4);
    let centre: Vec<f64> = rows[2].split(',').map(|v| v.parse().unwrap()).collect();
    assert_eq!(centre[0], 0.0);
    assert!((centre[2] - 2.845).abs() < 1e-3);

    let series = read("timeseries_x0.csv");
    assert_eq!(series.lines().next().unwrap(), "t_day,settlement_m,u_avg_kPa,u_max_kPa");
    assert_eq!(series.lines().count(), 1 + res.series[1].len());
    assert!(series.lines().last().unwrap().starts_with("10000,2.84"));

    let profile = read("profile_x2.5_t10000.csv");
    assert_eq!(profile.lines().next().unwrap(), "z0_m,depth_m,u_kPa,sig_eff_kPa,eps,eps_vp");
    // 10 m of soil in cells of at most 0.1 m, each layer rounded up
    let n_cells = res.profiles[2][1].cells.len();
    assert!((100..=102).contains(&n_cells));
    assert_eq!(profile.lines().count(), 1 + n_cells);
    assert!(dir.join("profile_x-10_t365.csv").exists());

    // the cells of a profile add up to the settlement of the vertical
    let cells = &res.profiles[1][1].cells;
    let top = cells[0];
    assert!((top.depth - top.z0 - res.settlement[1][1]).abs() < 0.05 * res.settlement[1][1]);
    std::fs::remove_dir_all(&dir).unwrap();
}

fn expect_invalid(text: &str, needle: &str) {
    match Case::from_toml(text) {
        Err(CliError::Model(Error::InvalidInput(msg))) => {
            assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'")
        }
        other => panic!("expected InvalidInput about '{needle}', got {:?}", other.map(|c| c.xs)),
    }
}

fn expect_parse_error(text: &str, needle: &str) {
    match Case::from_toml(text) {
        Err(CliError::Parse(msg)) => assert!(msg.contains(needle), "'{msg}' does not mention '{needle}'"),
        other => panic!("expected a parse error about '{needle}', got {:?}", other.map(|c| c.xs)),
    }
}

#[test]
fn case_file_mistakes_are_reported() {
    let text = example_text();
    expect_invalid(&text.replace("soil = \"clay\"", "soil = \"klei\""), "unknown soil 'klei'");
    expect_invalid(&text.replace("name = \"clay\"", "name = \"peat\""), "defined twice");
    expect_invalid(&text.replace("pop = 10.0              #", "pop = 10.0\nocr = 1.2 #"), "exactly one of pop, ocr and t_age");
    expect_invalid(&text.replace("a = 0.012", "a = 0.5"), "0 < a < b");
    expect_invalid(&text.replace("time = 90.0", "time = -90.0"), "time must be >= 0");
    expect_parse_error(&text.replace("dz = 0.1", "dzz = 0.1"), "dzz");
    expect_parse_error(&text.replace("strain = \"natural\"", "strain = \"cubic\""), "cubic");
    expect_parse_error(&text.replace("phreatic_level = -0.5", ""), "phreatic_level");
    expect_parse_error("this is not toml", "");
}

/// A soil can be given with NEN-Bjerrum parameters instead of a, b, c.
#[test]
fn nen_bjerrum_soil() {
    let linear = example_text().replace("strain = \"natural\"", "strain = \"linear\"");
    // peat: a = 0.03, b = 0.30, c = 0.020 times ln 10
    let ln10 = std::f64::consts::LN_10;
    let nen = linear.replace(
        "a = 0.03\nb = 0.30\nc = 0.020",
        &format!("rr = {}\ncr = {}\nc_alpha = {}", 0.03 * ln10, 0.30 * ln10, 0.020 * ln10),
    );
    assert_ne!(nen, linear);
    let run = |text: &str| {
        let mut case = Case::from_toml(text).unwrap();
        case.xs = vec![0.0];
        case.times = vec![1000.0];
        case.run().unwrap().settlement[0][0]
    };
    let (s_abc, s_nen) = (run(&linear), run(&nen));
    assert!(s_abc > 1.0 && (s_abc - s_nen).abs() < 1e-9, "{s_abc} vs {s_nen}");

    expect_invalid(&nen.replace("strain = \"linear\"", "strain = \"natural\""), "linear strain only");
    expect_invalid(&linear.replace("a = 0.012", "rr = 0.03\na = 0.012"), "either a, b, c");
    expect_invalid(&linear.replace("a = 0.012\n", ""), "either a, b, c");
}

#[test]
fn whole_numbers_are_accepted() {
    let text = example_text()
        .replace("surface = [[-40.0, 0.0], [40.0, 0.0]]", "surface = [[-40, 0], [40, 0]]")
        .replace("pop = 10.0", "pop = 10")
        .replace("time = 90.0", "time = 90");
    assert!(Case::from_toml(&text).is_ok());
}

#[test]
fn optional_settings() {
    let text = example_text().replace("dz = 0.1", "dz = 0.5\nt_end = 20000.0\ndt_max = 100.0");
    let mut case = Case::from_toml(&text).unwrap();
    assert_eq!((case.t_end, case.dt0, case.dt_max), (20_000.0, 0.01, 100.0));
    case.xs = vec![0.0];
    let res = case.run().unwrap();
    assert_eq!(res.series[0].last().unwrap().t, 20_000.0);

    // an end time before the last output time is refused
    let early = example_text().replace("dz = 0.1", "dz = 0.5\nt_end = 500.0");
    let err = Case::from_toml(&early).unwrap().run().unwrap_err();
    assert!(matches!(err, CliError::Model(Error::InvalidInput(_))), "{err}");
}

/// `settings.tau0` and `soil.t_age` reach the model: an equivalent age
/// gives the same result as the OCR it stands for, (t_age/tau0)^(c/(b-a)).
#[test]
fn reference_time_and_equivalent_age() {
    // without the variation of POP, which needs a soil defined with POP
    let text = example_text().replace(", pop = 0.2 }", " }");
    assert!(text.contains("pop = 10.0              #"), "the example changed; adapt this test");
    let case = Case::from_toml(&text).unwrap();
    assert_eq!(case.section.tau0, 1.0);

    let with = |precon: &str| {
        let t = text.replace("dz = 0.1", "dz = 0.5\ntau0 = 4.0").replacen("pop = 10.0              #", precon, 1);
        let mut case = Case::from_toml(&t).unwrap();
        assert_eq!(case.section.tau0, 4.0);
        case.xs = vec![0.0];
        case.run().unwrap().settlement[0].clone()
    };
    let peat = &case.section.layers[0].soil.model;
    let ocr = (400.0f64 / 4.0).powf(peat.creep_ratio());
    assert_eq!(with("t_age = 400.0 #"), with(&format!("ocr = {ocr:?} #")));

    expect_invalid(&text.replacen("pop = 10.0              #", "t_age = 0.5 #", 1), "equivalent age must be >= tau0");
    expect_invalid(&text.replace("dz = 0.1", "dz = 0.1\ntau0 = 0.0"), "tau0 must be positive");
}

/// `settings.ck_natural_strain` reaches the model: in a linear-strain case
/// with `ck` the permeability falls faster, so the settlement is behind
/// during consolidation and the same at the end. Rejected with Terzaghi.
#[test]
fn ck_natural_strain_key() {
    let text = example_text()
        .replace("strain = \"natural\"", "strain = \"linear\"")
        .replace("dz = 0.1", "dz = 0.5")
        .replace("# ck = 0.5", "ck = 0.5");
    assert!(text.contains("\nck = 0.5"), "the example changed; adapt this test");
    let run = |text: &str| {
        let mut case = Case::from_toml(text).unwrap();
        case.xs = vec![0.0];
        case.times = vec![100.0, case.t_end];
        (case.section.ck_natural_strain, case.run().unwrap().settlement[0].clone())
    };
    let (off, base) = run(&text);
    let (on, slow) = run(&text.replace("dz = 0.5", "dz = 0.5\nck_natural_strain = true"));
    assert!(!off && on);
    assert!(slow[0] < base[0] - 0.005, "day 100: {} against {}", slow[0], base[0]);
    assert!((slow[1] - base[1]).abs() < 0.05 * base[1], "end: {} against {}", slow[1], base[1]);

    let terzaghi = terzaghi_text().replace("consolidation = \"terzaghi\"", "consolidation = \"terzaghi\"\nck_natural_strain = true");
    expect_invalid(&terzaghi, "ck_natural_strain cannot be used with Terzaghi");
}

/// Dewatering of the drains: `water_level`, `t_vacuum_start` and
/// `t_vacuum_end` reach the model.
#[test]
fn drain_dewatering_keys() {
    let text = example_text();
    assert!(text.contains("length = 10.0"), "the example changed; adapt this test");
    let run = |keys: &str| {
        let t = text.replace("dz = 0.1", "dz = 0.5").replacen("length = 10.0", &format!("length = 10.0\n{keys}"), 1);
        let mut case = Case::from_toml(&t).unwrap();
        case.xs = vec![0.0];
        case.run().unwrap().settlement[0].clone()
    };
    let plain = run("");
    let vacuum = run("vacuum = 40.0");
    assert!(vacuum[0] > plain[0] + 0.05, "a vacuum speeds up the settlement: {vacuum:?} vs {plain:?}");

    // a water level in the drain at the water table is no dewatering
    let level = Case::from_toml(&text).unwrap().section.phreatic_level;
    let same = run(&format!("vacuum = 40.0\nwater_level = {level:?}"));
    for (a, b) in same.iter().zip(&vacuum) {
        assert!((a - b).abs() < 1e-9, "{same:?} vs {vacuum:?}");
    }
    // a lower water level in the drain adds to the vacuum
    let lowered = run(&format!("vacuum = 40.0\nwater_level = {:?}", level - 3.0));
    assert!(lowered[0] > vacuum[0] + 0.01, "{lowered:?} vs {vacuum:?}");

    // a vacuum that ends before the first output time leaves less settlement there than one that stays
    let early = run("vacuum = 40.0\nt_vacuum_start = 10.0\nt_vacuum_end = 30.0");
    assert!(early[0] > plain[0] && early[0] < vacuum[0], "{early:?} between {plain:?} and {vacuum:?}");

    expect_invalid(
        &text.replacen("length = 10.0", "length = 10.0\nt_vacuum_start = 5.0\nt_vacuum_end = 5.0", 1),
        "t_vacuum_start < t_vacuum_end",
    );
}

fn isotache(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_isotache")).args(args).output().unwrap()
}

/// `head_base` of a layer reaches the model: a piezometric level above the
/// water table at the base of the clay lowers the effective stress there.
#[test]
fn layer_head_base() {
    let text = example_text();
    let key = "base = [[-40.0, -10.0], [40.0, -10.0]]";
    assert!(text.contains(key), "the example changed; adapt this test");
    let plain = Case::from_toml(&text).unwrap().section.column(0.0).unwrap();
    let raised = Case::from_toml(&text.replace(key, &format!("{key}\nhead_base = 1.5"))).unwrap();
    assert_eq!(raised.section.layers[1].head_base, Some(1.5));
    let raised = raised.section.column(0.0).unwrap();
    let (a, b) = (plain.cells.last().unwrap(), raised.cells.last().unwrap());
    // the level rises from -0.5 m to 1.5 m over the clay: almost 2 m of water more at its base
    let more = b.u_hydro - a.u_hydro;
    assert!(more > 1.9 * 9.81 && more < 2.0 * 9.81, "{more}");
    assert!((a.sig_eff - b.sig_eff - more).abs() < 1e-9);
    assert_eq!(plain.cells[0].u_hydro, raised.cells[0].u_hydro);

    expect_invalid(
        &text.replace(key, &format!("{key}\nhead_base = 1.5")).replace("bottom = \"drained\"", "bottom = \"impervious\""),
        "needs a drained bottom",
    );
}

/// `darcy-from-cv` prints one row per layer for a Terzaghi case and
/// refuses a Darcy case.
#[test]
fn binary_converts_cv_to_darcy_parameters() {
    let terzaghi = example_path().with_file_name("terzaghi.toml");
    let out = isotache(&["darcy-from-cv", terzaghi.to_str().unwrap(), "-x", "0"]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("x = 0 m") && stdout.contains("peat") && stdout.contains("clay"), "{stdout}");
    // ck = b ln 10 for the peat of the example (b = 0.3)
    assert!(stdout.contains("0.6908"), "{stdout}");

    let out = isotache(&["darcy-from-cv", example_path().to_str().unwrap()]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("Terzaghi consolidation"));
}

#[test]
fn binary_runs_the_example() {
    let dir = scratch("bin");
    let out = isotache(&["run", example_path().to_str().unwrap(), "--out", dir.to_str().unwrap()]);
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("10000 d") && stdout.contains("2.845"), "{stdout}");
    assert!(dir.join("settlement.csv").exists());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn binary_reports_errors_without_panicking() {
    let missing = isotache(&["run", "no-such-file.toml"]);
    assert_eq!(missing.status.code(), Some(1));
    let stderr = String::from_utf8_lossy(&missing.stderr);
    assert!(stderr.starts_with("error: no-such-file.toml:") && !stderr.contains("panicked"), "{stderr}");

    let dir = scratch("bad");
    std::fs::create_dir_all(&dir).unwrap();
    let bad = dir.join("bad.toml");
    std::fs::write(&bad, example_text().replace("b = 0.30", "b = 0.01")).unwrap();
    for command in ["run", "check"] {
        let out = isotache(&[command, bad.to_str().unwrap()]);
        assert_eq!(out.status.code(), Some(1));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(stderr.trim(), "error: invalid input: soil 'peat': need 0 < a < b, got a = 0.03, b = 0.01");
    }
    let ok = isotache(&["check", example_path().to_str().unwrap()]);
    assert!(ok.status.success() && String::from_utf8_lossy(&ok.stdout).contains("ok (2 layers, 2 loads"));
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `shansep` on a soil and `settings.yield_stress` reach the model, and
/// the profile files then have the two strength columns: the yield stress
/// for every cell, the strength only for the soil with `shansep`. The
/// settlement does not change.
#[test]
fn shansep_keys() {
    let text = example_text().replace("dz = 0.1", "dz = 0.5");
    let with = text.replacen("name = \"peat\"", "name = \"peat\"\nshansep = { s = 0.3, m = 0.8 }", 1);
    assert_ne!(text, with, "the example changed; adapt this test");
    let run = |text: &str| {
        let mut case = Case::from_toml(text).unwrap();
        case.xs = vec![0.0];
        case.times = vec![1000.0];
        let res = case.run().unwrap();
        (case, res)
    };
    let (plain_case, plain) = run(&text);
    let (case, res) = run(&with);
    assert!(plain_case.section.layers.iter().all(|l| l.soil.shansep.is_none()));
    assert_eq!(case.section.layers[0].soil.shansep, Some(isotache1d::Shansep { s: 0.3, m: 0.8 }));
    assert_eq!(case.section.yield_stress, isotache1d::YieldStress::MaxStress);
    assert_eq!(plain.settlement, res.settlement);

    let dir = scratch("shansep");
    output::write_all(&dir, &res).unwrap();
    let profile = std::fs::read_to_string(dir.join("profile_x0_t1000.csv")).unwrap();
    let mut lines = profile.lines();
    assert_eq!(lines.next().unwrap(), "z0_m,depth_m,u_kPa,sig_eff_kPa,eps,eps_vp,sig_yield_kPa,su_kPa");
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    let cells = &res.profiles[0][0].cells;
    assert_eq!(rows.len(), cells.len());
    for (row, cell) in rows.iter().zip(cells) {
        assert_eq!(row.len(), 8);
        assert!((row[6].parse::<f64>().unwrap() - cell.sig_yield).abs() < 1e-3);
        match cell.su {
            Some(su) => assert!((row[7].parse::<f64>().unwrap() - su).abs() < 1e-3),
            None => assert_eq!(row[7], ""),
        }
    }
    // peat on top with a strength, clay below without
    assert!(cells[0].su.is_some() && cells.last().unwrap().su.is_none());
    std::fs::remove_dir_all(&dir).unwrap();

    // the isotache yield stress is at least the default one, and higher after creep
    let aged = run(&with.replace("dz = 0.5", "dz = 0.5\nyield_stress = \"isotache\"")).1;
    assert_eq!(plain.settlement, aged.settlement);
    let pairs = || cells.iter().zip(&aged.profiles[0][0].cells);
    assert!(pairs().all(|(a, b)| b.sig_yield >= a.sig_yield));
    assert!(pairs().any(|(a, b)| b.su > a.su));

    expect_invalid(&with.replace("s = 0.3", "s = 0.0"), "shansep s must be positive");
    expect_invalid(&with.replace("m = 0.8", "m = 1.2"), "shansep m must be above 0 and at most 1");
    expect_parse_error(&with.replace("m = 0.8 }", "m = 0.8, k = 1.0 }"), "unknown field");
    expect_parse_error(&text.replace("dz = 0.5", "dz = 0.5\nyield_stress = \"highest\""), "max-stress");
}

/// `output.state = true`: one state file per output time and two per load
/// step. Read back, a file gives the cells of the run exactly, and the
/// rows of a vertical balance: `sig_eff = sig_tot - u_hydro - u`.
#[test]
fn state_files() {
    let text = example_text().replace("[output]", "[output]\nstate = true");
    let mut case = Case::from_toml(&text).unwrap();
    assert!(case.state && !Case::load(&example_path()).unwrap().state);
    case.xs = vec![-10.0, 0.0];
    case.times = vec![365.0];
    let res = case.run().unwrap();
    let dir = scratch("state");
    let written = output::write_states(&dir, &case.section, &res).unwrap();
    // the example has loads at t = 0 and t = 90
    let names: Vec<String> = written.iter().map(|p| p.file_name().unwrap().to_string_lossy().into_owned()).collect();
    assert_eq!(
        names,
        ["state_t365.csv", "state_step0_before.csv", "state_step0_after.csv", "state_step90_before.csv", "state_step90_after.csv"]
    );

    let read = |name: &str| -> Vec<Vec<String>> {
        let text = std::fs::read_to_string(dir.join(name)).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next().unwrap(), output::STATE_HEADER);
        lines.map(|l| l.split(',').map(str::to_string).collect()).collect()
    };
    let num = |row: &[String], i: usize| row[i].parse::<f64>().unwrap();

    let rows = read("state_t365.csv");
    let cells: Vec<_> = res.profiles.iter().flat_map(|p| &p[0].cells).collect();
    assert_eq!(rows.len(), cells.len());
    for (row, c) in rows.iter().zip(&cells) {
        assert_eq!(row.len(), 18);
        assert_eq!(num(row, 2), 365.0);
        assert_eq!(row[6], ["peat", "clay"][c.layer]);
        assert_eq!(row[5].parse::<usize>().unwrap(), c.layer);
        let got = [7, 8, 10, 11, 12, 13, 14, 15, 16].map(|i| num(row, i));
        assert_eq!(got, [c.z0, c.depth, c.u_hydro, c.u, c.sig_tot, c.sig_eff, c.eps, c.eps_vp, c.sig_yield]);
        assert_eq!(num(row, 9), num(row, 1) - c.depth);
        assert!((num(row, 13) - (num(row, 12) - num(row, 10) - num(row, 11))).abs() < 1e-9);
        assert_eq!(row[17], "");
    }
    // x = -10 is on the slope (toe at -14, crest at -5), x = 0 under the crest
    assert!((num(&rows[0], 3) - 90.0 * 4.0 / 9.0).abs() < 1e-9);
    assert_eq!(num(rows.last().unwrap(), 3), 90.0);

    let load = |name: &str| {
        let rows = read(name);
        (num(rows.last().unwrap(), 2), num(rows.last().unwrap(), 3))
    };
    assert_eq!(load("state_step0_before.csv"), (0.0, 0.0));
    assert_eq!(load("state_step90_before.csv"), (90.0, 54.0));
    let (t, q) = load("state_step90_after.csv");
    assert!(t > 90.0 && t <= 90.0 + case.dt0 && q == 90.0);
}
