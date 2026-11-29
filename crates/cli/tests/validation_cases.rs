//! The case files of the published validation cases under `validation/`
//! must stay valid input: the documentation pages are built from them.

use std::path::{Path, PathBuf};
use std::process::Command;

fn case_files() -> Vec<PathBuf> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../validation");
    let mut files = Vec::new();
    for dir in std::fs::read_dir(&root).unwrap() {
        let dir = dir.unwrap().path();
        if !dir.is_dir() {
            continue;
        }
        for file in std::fs::read_dir(&dir).unwrap() {
            let file = file.unwrap().path();
            if file.extension().is_some_and(|e| e == "toml") {
                files.push(file);
            }
        }
    }
    files.sort();
    files
}

#[test]
fn validation_case_files_pass_check() {
    let files = case_files();
    assert!(files.len() >= 5, "expected the validation cases, found {} files", files.len());
    for file in files {
        let out = Command::new(env!("CARGO_BIN_EXE_isotache")).arg("check").arg(&file).output().unwrap();
        assert!(
            out.status.success(),
            "{}: {}",
            file.display(),
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

/// The case files under `examples/` pass `check`, and the Terzaghi example
/// in the case file reference is `examples/terzaghi.toml` without its
/// header comment.
#[test]
fn example_case_files_pass_check() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    for name in ["embankment.toml", "terzaghi.toml", "reclamation/case.toml", "surcharge-boxes/case.toml"] {
        let file = root.join("examples").join(name);
        let out = Command::new(env!("CARGO_BIN_EXE_isotache")).arg("check").arg(&file).output().unwrap();
        assert!(out.status.success(), "{}: {}", file.display(), String::from_utf8_lossy(&out.stderr));
        // two soils with cv and no kv: accepted, with a remark on the
        // equal compressibility that is assumed; Darcy has no remarks
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(err.contains("warning: Terzaghi consolidation with several soils and no kv"), name == "terzaghi.toml");
    }
    let example = std::fs::read_to_string(root.join("examples/terzaghi.toml")).unwrap();
    let body = &example[example.find("surface = ").unwrap()..];
    let page = std::fs::read_to_string(root.join("docs/guide/case-file.md")).unwrap();
    assert!(
        page.contains(&format!("```toml\n{body}```")),
        "docs/guide/case-file.md: the Terzaghi example differs from examples/terzaghi.toml"
    );
}
