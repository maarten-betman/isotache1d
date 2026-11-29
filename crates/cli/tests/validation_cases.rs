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
