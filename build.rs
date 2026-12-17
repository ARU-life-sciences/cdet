//! Records the git commit the binary was built from, for --version, the run
//! log and the provenance record (`#mm`) in output tables. mm-io works it out:
//! from `.cargo_vcs_info.json` in a crates.io build, else from git, with
//! `-dirty` when a tracked file differs; "unknown" from a plain tarball.
fn main() {
    let dir = std::env::var_os("CARGO_MANIFEST_DIR").map_or_else(|| std::path::PathBuf::from("."), std::path::PathBuf::from);
    match mmio::build::git_info(&dir) {
        Some(g) => {
            for p in &g.watch {
                println!("cargo:rerun-if-changed={}", p.display());
            }
            // MMIO_GIT goes into the provenance record (mmio::provenance!)
            println!("cargo:rustc-env=MMIO_GIT={}", g.commit);
            println!("cargo:rustc-env=CDET_GIT={}", g.commit);
        }
        None => println!("cargo:rustc-env=CDET_GIT=unknown"),
    }
}
