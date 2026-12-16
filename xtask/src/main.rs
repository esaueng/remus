// Modified for Remus by Esau Engineering. See NOTICE for attribution.
mod wasm;

use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "xtask", about = "remus build automation")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Build the kernel and translator WASM packages, merge, and validate.
    WasmBuild {
        /// Disable SIMD optimizations (simd128 is enabled by default).
        #[arg(long)]
        no_simd: bool,

        /// Bundle the file-format translators into the kernel module as well
        /// (the pre-split single-module layout). Not what CI ships.
        #[arg(long)]
        kernel_io: bool,

        /// Hand the built packages to CI's two required runtime jobs.
        /// Local and integrity builds run both suites unless explicitly deferred.
        #[arg(long)]
        defer_package_tests: bool,
    },

    /// Build and test both scoped npm tarballs without publishing.
    WasmPublish {
        /// Required. Registry writes are reserved for the release workflow.
        #[arg(long)]
        dry_run: bool,

        /// Disable SIMD optimizations (simd128 is enabled by default).
        #[arg(long)]
        no_simd: bool,
    },
}

/// Build, merge, and validate every package, then run the consumer tests
/// against the pair.
fn build_packages(simd: bool, kernel_io: bool, defer_package_tests: bool) -> anyhow::Result<()> {
    wasm::check_tools()?;
    wasm::check_versions_match()?;
    wasm::test_size_policy()?;
    build_in_parallel(&wasm::packages(kernel_io), simd)?;
    wasm::version_packages()?;
    if defer_package_tests {
        println!(
            "Package runtime tests deferred; both CI runtime jobs must pass before publication."
        );
        if !simd {
            println!(
                "For the scalar build, run REMUS_TEST_SCALAR_PACKAGE=1 node scripts/test-wasm-smoke.mjs"
            );
        }
        Ok(())
    } else {
        wasm::run_package_tests(simd)
    }
}

/// Build, merge, and validate each package on its own thread.
///
/// The translator package builds in its own target directory, so the two
/// Cargo builds overlap instead of queueing on the build-directory lock, and
/// so do the `wasm-opt` passes. The packages write to separate directories,
/// and wasm-pack takes a file lock around its tool cache, so the output does
/// not depend on the timing.
fn build_in_parallel(specs: &[wasm::PackageSpec], simd: bool) -> anyhow::Result<()> {
    // Resolve both inventories before wasm-pack rewrites either Git package.
    let notices = specs
        .iter()
        .map(wasm::dependency_notices)
        .collect::<anyhow::Result<Vec<_>>>()?;
    std::thread::scope(|scope| {
        let builds: Vec<_> = specs
            .iter()
            .zip(notices)
            .map(|(spec, notice)| {
                scope.spawn(move || -> anyhow::Result<()> {
                    wasm::build_both_targets(spec, simd)?;
                    wasm::merge_packages(spec, &notice)?;
                    wasm::validate_output(spec, &notice)
                })
            })
            .collect();
        // Join every build before reporting, so no thread outlives an error.
        let outcomes: Vec<_> = builds.into_iter().map(|build| build.join()).collect();
        for outcome in outcomes {
            outcome.map_err(|_| anyhow::anyhow!("a package build thread panicked"))??;
        }
        Ok(())
    })
}

fn main() -> anyhow::Result<()> {
    let cli = Cli::parse();

    match cli.command {
        Command::WasmBuild {
            no_simd,
            kernel_io,
            defer_package_tests,
        } => {
            build_packages(!no_simd, kernel_io, defer_package_tests)?;
            if defer_package_tests {
                println!("\nWASM build complete; package runtime tests are pending.");
            } else {
                println!("\n✅ WASM build and package runtime tests complete.");
            }
        }
        Command::WasmPublish { dry_run, no_simd } => {
            anyhow::ensure!(
                dry_run,
                "use --dry-run locally, publish via the release workflow"
            );
            let tag = wasm::check_release_tag()?;
            build_packages(!no_simd, false, false)?;
            wasm::pack_release(&tag)?;
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{Cli, Command};
    use clap::Parser;

    #[test]
    fn package_tests_are_required_by_default() {
        let cli = Cli::try_parse_from(["xtask", "wasm-build"]);
        assert!(matches!(
            cli.map(|cli| cli.command),
            Ok(Command::WasmBuild {
                defer_package_tests: false,
                ..
            })
        ));
    }

    #[test]
    fn deferral_is_explicit_and_unavailable_to_publish() {
        let cli = Cli::try_parse_from(["xtask", "wasm-build", "--defer-package-tests"]);
        assert!(matches!(
            cli.map(|cli| cli.command),
            Ok(Command::WasmBuild {
                defer_package_tests: true,
                ..
            })
        ));
        assert!(Cli::try_parse_from(["xtask", "wasm-publish", "--defer-package-tests"]).is_err());
    }
}
