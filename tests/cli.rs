//! The command-line tool: user mistakes give errors, never panics.

use std::process::Command;

fn run(args: &[&str]) -> (bool, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_echowell"))
        .args(args)
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .output()
        .unwrap();
    (out.status.success(), String::from_utf8_lossy(&out.stdout).into(), String::from_utf8_lossy(&out.stderr).into())
}

fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("echowell-cli-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

#[test]
fn ir_then_analyse() {
    let wav = scratch("ir.wav");
    let w = wav.to_str().unwrap();
    let (ok, out, err) =
        run(&["ir", "examples/classroom.txt", "--rays", "400", "--order", "2", "--length", "0.6", "-o", w]);
    assert!(ok, "{err}");
    assert!(out.contains("fnv1a64"));
    let (ok, out, err) = run(&["analyse", w]);
    assert!(ok, "{err}");
    assert!(out.contains("broad"));
    let rows = ["125 ", "250 ", "500 ", "1k ", "2k ", "4k ", "broad "];
    assert_eq!(out.lines().filter(|l| rows.iter().any(|r| l.starts_with(r))).count(), 7, "{out}");
    let _ = std::fs::remove_file(&wav);
}

#[test]
fn compare_prints_every_band() {
    let (ok, out, err) = run(&["compare", "examples/l-room.txt", "--rays", "300", "--length", "1.0"]);
    assert!(ok, "{err}");
    for label in ["125", "250", "500", "1k", "2k", "4k", "Schroeder frequency"] {
        assert!(out.contains(label), "missing {label}");
    }
}

#[test]
fn bad_input_is_reported() {
    let bad = scratch("bad.txt");
    std::fs::write(&bad, "material m absorption 0.1\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nvertex 0 0 1\nface m 1 3 2\nface m 1 2 4\n").unwrap();
    let b = bad.to_str().unwrap();
    for (args, needle) in [
        (vec!["check", b], "not closed"),
        (vec!["ir", "examples/classroom.txt", "-o"], "needs a value"),
        (vec!["ir", "examples/classroom.txt", "--src", "1,2", "-o", "x.wav"], "x,y,z"),
        (vec!["compare", "examples/classroom.txt", "--src", "100,1,1"], "not inside"),
        (vec!["compare", "examples/classroom.txt", "--src", "6.6,2.4,1.2"], "1 cm apart"),
        (vec!["compare", "examples/classroom.txt", "--rays", "-5"], "--rays"),
        (vec!["analyse", "examples/classroom.txt"], "RIFF"),
        (vec!["analyse", "missing.wav"], "missing.wav"),
        (vec!["frobnicate"], "unknown command"),
    ] {
        let (ok, _, err) = run(&args);
        assert!(!ok, "{args:?} succeeded");
        assert!(err.contains(needle), "{args:?}: {err}");
        assert!(!err.contains("panicked"), "{args:?} panicked");
    }
    let _ = std::fs::remove_file(&bad);
}
