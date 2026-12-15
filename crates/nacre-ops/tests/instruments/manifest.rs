//! **What the manifests say about tests, features and publishing.** Four rules, each asserted
//! against the manifests themselves: cargo builds with any of them broken, and the pre-commit hook
//! builds only the defaults and publishes nothing.
//!
//! *A published crate ships no tests.* Each crate not marked `publish = false` inherits the root's
//! `exclude`, which leaves every `tests` directory out of its package (the root `Cargo.toml` says
//! why). The value lives in one place and cargo refuses a crate that inherits a key the root lacks;
//! what a new crate can forget is the inheriting line.
//!
//! *A sibling dev-dependency is a path alone.* A dev-dependency with a version stays in the
//! published manifest, and the layers' tests depend on each other in a cycle, which would leave no
//! valid publish order — the root `Cargo.toml` gives the reason above `[workspace.dependencies]`,
//! and inheriting from there (`workspace = true`) brings its version along.
//!
//! *A self dev-dependency takes no default features.* A crate's integration tests link the
//! non-test library, so a crate that wants its own `test-util`
//! there names itself as a dev-dependency (`nacre-ops`, `nacre-topo`). Written with the defaults,
//! that one line also turns the crate's default features back on under `--no-default-features`: in
//! `nacre-ops` that would make `cargo test -p nacre-ops --no-default-features` — the serial build
//! the wasm playground takes — run the parallel build instead, green. The facade's shape
//! (`the_ops_dependency_stays_default_free_so_consumers_can_drop_rayon`) is the same check on its
//! normal dependency. The `cargo tree` gate
//! line in `overview.md` is the other half: it asks cargo's own resolution, which also sees a path
//! that does not go through a manifest line.
//!
//! *A dev-dependency repeats a normal one only to change its features.* A crate's tests see its
//! normal dependencies, so a dev-dependency on the same crate adds something only through
//! `features` or `default-features` (a sibling's `test-util`). Without them the line changes
//! nothing, and its comment gives a reason for a dependency the crate already has for another.

use std::path::{Path, PathBuf};

/// Every workspace crate's manifest, `crates/*/Cargo.toml`.
fn manifests() -> Vec<PathBuf> {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("crates/");
    let mut out: Vec<PathBuf> = std::fs::read_dir(crates)
        .expect("crates/")
        .map(|e| e.expect("entry").path().join("Cargo.toml"))
        .filter(|p| p.is_file())
        .collect();
    out.sort();
    out
}

/// The crate's own dev-dependency line, if it names itself (`<name> = { path = "." … }`).
fn self_dev_dependency(manifest: &str) -> Option<String> {
    let name = manifest
        .lines()
        .find_map(|l| l.strip_prefix("name = "))?
        .trim()
        .trim_matches('"');
    let mut in_dev = false;
    for line in manifest.lines() {
        if line.starts_with('[') {
            in_dev = line.trim() == "[dev-dependencies]";
            continue;
        }
        if in_dev && line.starts_with(&format!("{name} =")) && line.contains("path = \".\"") {
            return Some(line.to_string());
        }
    }
    None
}

#[test]
fn a_self_dev_dependency_takes_no_default_features() {
    let mut found = Vec::new();
    for path in manifests() {
        let text = std::fs::read_to_string(&path).expect("a manifest");
        let Some(line) = self_dev_dependency(&text) else {
            continue;
        };
        assert!(
            line.contains("default-features = false"),
            "{}: a self dev-dependency with its defaults turns them back on under \
             `--no-default-features`: {line}",
            path.display()
        );
        let features = line.split("features = [").nth(1).unwrap_or("");
        assert!(
            !features.contains("\"default\"") && !features.contains("\"parallel\""),
            "{}: the self dev-dependency asks for the defaults by name: {line}",
            path.display()
        );
        found.push(path);
    }
    // Not vacuous: the line this exists for is among those read.
    assert!(
        found.iter().any(|p| p.ends_with("nacre-ops/Cargo.toml")),
        "nacre-ops's self dev-dependency was not found: {found:?}"
    );
}

/// A manifest line without its comment. A `#` inside a quoted value would cut the line short; no
/// dependency line in this workspace quotes one.
fn uncommented(line: &str) -> &str {
    line.split('#').next().unwrap_or("").trim()
}

/// Every line of a manifest's dev-dependency sections that names a workspace crate — by its key,
/// quoted or not, or by `package = "nacre-…"` under another key — and every dev-dependency
/// section header that does (`[dev-dependencies.nacre-x]`). A section is a dev-dependency section
/// when its header names `dev-dependencies`: the plain table, a crate stated as a table of its own,
/// or a target's.
fn sibling_dev_dependencies(manifest: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut in_dev = false;
    for line in manifest.lines().map(uncommented) {
        if line.starts_with('[') {
            in_dev = line.contains("dev-dependencies");
            if in_dev && line.contains("nacre") {
                out.push(line.to_string());
            }
            continue;
        }
        if in_dev && line.contains("nacre") {
            out.push(line.to_string());
        }
    }
    out
}

#[test]
fn a_sibling_dev_dependency_is_a_path_alone() {
    let mut read = Vec::new();
    for path in manifests() {
        let text = std::fs::read_to_string(&path).expect("a manifest");
        for line in sibling_dev_dependencies(&text) {
            let key = line.split(['=', '.']).next().unwrap_or("").trim();
            let spaced = line.replace(' ', "");
            assert!(
                (spaced.contains("path=\"") || spaced.contains("path='"))
                    && !line.contains("workspace")
                    && !line.contains("version")
                    && !line.starts_with('['),
                "{}: a sibling dev-dependency is `{key} = {{ path = \"...\" }}` alone — a version, or \
                 `workspace = true` that brings one, stays in the published manifest: {line}",
                path.display()
            );
            read.push(format!("{}: {key}", path.display()));
        }
    }
    // Not vacuous: the line this exists for is among those read.
    assert!(
        read.iter()
            .any(|r| r.contains("nacre-tess/Cargo.toml") && r.ends_with(": nacre-exact")),
        "nacre-tess's nacre-exact dev-dependency was not read: {read:?}"
    );
}

/// The keys of a manifest's dependency lines in the section headed exactly `header`
/// (`name = …` or `name.workspace = true`), each with its line.
fn dependency_lines<'a>(manifest: &'a str, header: &str) -> Vec<(&'a str, &'a str)> {
    let mut out = Vec::new();
    let mut inside = false;
    for line in manifest.lines().map(uncommented) {
        if line.starts_with('[') {
            inside = line == header;
            continue;
        }
        let key = line
            .split(['=', '.'])
            .next()
            .unwrap_or("")
            .trim()
            .trim_matches('"');
        if inside && !key.is_empty() {
            out.push((key, line));
        }
    }
    out
}

#[test]
fn a_dev_dependency_repeats_a_normal_one_only_to_change_its_features() {
    let mut read = Vec::new();
    for path in manifests() {
        let text = std::fs::read_to_string(&path).expect("a manifest");
        let normal: Vec<&str> = dependency_lines(&text, "[dependencies]")
            .into_iter()
            .map(|(key, _)| key)
            .collect();
        for (key, line) in dependency_lines(&text, "[dev-dependencies]") {
            if !normal.contains(&key) {
                continue;
            }
            assert!(
                line.contains("features"),
                "{}: `{key}` is a normal dependency already, and this dev-dependency changes none \
                 of its features — the tests see the normal one: {line}",
                path.display()
            );
            read.push(format!("{}: {key}", path.display()));
        }
    }
    // Not vacuous: a repeat that changes the features is among those read.
    assert!(
        read.iter()
            .any(|r| r.contains("nacre-tess/Cargo.toml") && r.ends_with(": nacre-geom")),
        "nacre-tess's nacre-geom dev-dependency was not read: {read:?}"
    );
}

#[test]
fn a_published_crate_inherits_the_exclude_that_leaves_its_tests_out() {
    let mut read = Vec::new();
    for path in manifests() {
        let text = std::fs::read_to_string(&path).expect("a manifest");
        if text
            .lines()
            .map(uncommented)
            .any(|l| l == "publish = false")
        {
            continue;
        }
        assert!(
            text.lines()
                .map(uncommented)
                .any(|l| l == "exclude.workspace = true"),
            "{}: a published crate inherits `exclude.workspace = true`, or its package carries its \
             tests",
            path.display()
        );
        read.push(path);
    }
    // Not vacuous: the facade and the largest package are among those read.
    for name in ["nacre/Cargo.toml", "nacre-ops/Cargo.toml"] {
        assert!(
            read.iter().any(|p| p.ends_with(name)),
            "{name} was not read: {read:?}"
        );
    }
}
