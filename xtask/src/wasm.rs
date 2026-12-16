// Modified for Remus by Esau Engineering. See NOTICE for attribution.
use anyhow::{Context, Result, anyhow, bail};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Pinned wasm-bindgen-cli version. Must match `wasm-bindgen = "=0.2.126"` in
/// the workspace Cargo.toml.
const WASM_BINDGEN_VERSION: &str = "0.2.126";

/// Attribution and license text included in every distributable npm package.
const THIRD_PARTY: &str = "THIRD-PARTY-NOTICES.txt";
const PACKAGE_METADATA_FILES: [&str; 2] = ["LICENSE-APACHE", "NOTICE"];

/// Smallest plausible `.wasm` (bytes): anything smaller is a truncated or
/// failed build.
const MIN_WASM_SIZE: u64 = 500_000;
/// Raw hard limit of a lazily loaded module, which is outside the consumer's
/// kernel policy.
const MAX_LAZY_WASM_SIZE: u64 = 10 * 1024 * 1024;
const _: () = assert!(MIN_WASM_SIZE < MAX_LAZY_WASM_SIZE);

/// The browser kernel's size policy (raw review and hard limits, gzip hard
/// limit, Brotli review limit) and its measurement live only in this script.
/// It mirrors the consumer policy `KERNEL_WASM_POLICY` in esaueng/openzcad
/// `scripts/bundle-size-policy.mjs`; change the limits there and in the
/// script together, never here.
const SIZE_POLICY_SCRIPT: &str = "scripts/wasm-size-policy.mjs";
/// Boundary tests of the size policy and of the per-PR size gate built on it
/// (`scripts/wasm-size-gate.mjs`, run by CI from the base commit).
const SIZE_POLICY_TESTS: [&str; 2] = [
    "scripts/test-wasm-size-policy.mjs",
    "scripts/test-wasm-size-gate.mjs",
];

/// Which limits apply to one distributable `.wasm`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SizeLimits {
    /// The eagerly loaded kernel: [`SIZE_POLICY_SCRIPT`] evaluates its raw,
    /// gzip and Brotli sizes against the consumer's kernel policy.
    KernelPolicy,
    /// A lazily loaded module: a raw hard limit only.
    Raw { max: u64 },
}

/// Size window for one distributable `.wasm`.
#[derive(Clone, Copy, Debug)]
pub struct SizeBudget {
    min: u64,
    limits: SizeLimits,
}

/// One npm package produced by `cargo xtask wasm-build`.
#[derive(Clone, Copy, Debug)]
pub struct PackageSpec {
    /// Crate directory relative to the project root.
    crate_dir: &'static str,
    /// npm package name.
    name: &'static str,
    /// wasm-pack file stem (`<stem>_bg.wasm`, `<stem>.js`, ...).
    stem: &'static str,
    /// The exported class whose method count is sanity-checked.
    class: &'static str,
    /// Deprecated JS names exported as aliases of `class`.
    class_aliases: &'static [&'static str],
    min_methods: usize,
    size: SizeBudget,
    /// Extra cargo arguments passed after `--`.
    cargo_args: &'static [&'static str],
    /// Build in this subdirectory of the target directory instead of the
    /// target directory itself, so this package's Cargo build does not wait
    /// for another package's on the build-directory lock.
    target_subdir: Option<&'static str>,
}

impl PackageSpec {
    fn pkg_dir(&self) -> Result<PathBuf> {
        Ok(project_root()?.join(self.crate_dir).join("pkg"))
    }

    fn pkg_node_dir(&self) -> Result<PathBuf> {
        Ok(project_root()?.join(self.crate_dir).join("pkg-node"))
    }

    fn node_entry(&self) -> String {
        format!("{}_node.cjs", self.stem)
    }
}

/// The kernel module as shipped: no file-format translators. They live in
/// [`TRANSLATORS`] and bodies cross between the two as exact arena documents.
pub const KERNEL: PackageSpec = PackageSpec {
    crate_dir: "crates/wasm",
    name: "remus-wasm",
    stem: "remus_wasm",
    class: "RemusKernel",
    // The predecessor line's class name, kept for one transition period.
    class_aliases: &["BrepKernel"],
    // Based on ~185 methods in the current RemusKernel. Update when the API
    // surface changes significantly.
    min_methods: 170,
    size: SizeBudget {
        min: MIN_WASM_SIZE,
        limits: SizeLimits::KernelPolicy,
    },
    cargo_args: &["--no-default-features"],
    target_subdir: None,
};

/// The pre-split single-module kernel with translators bundled in. An escape
/// hatch for consumers that cannot load a second module; not what CI ships.
pub const KERNEL_WITH_IO: PackageSpec = PackageSpec {
    cargo_args: &[],
    ..KERNEL
};

/// The file-format translator module, loaded only around import and export.
pub const TRANSLATORS: PackageSpec = PackageSpec {
    crate_dir: "crates/wasm-io",
    name: "remus-wasm-io",
    stem: "remus_wasm_io",
    class: "RemusIo",
    class_aliases: &[],
    min_methods: 18,
    size: SizeBudget {
        min: MIN_WASM_SIZE,
        limits: SizeLimits::Raw {
            max: MAX_LAZY_WASM_SIZE,
        },
    },
    cargo_args: &[],
    // Its crates are compiled with other features than the kernel's (the
    // translators, no fused-arithmetic import), so the two builds share no
    // workspace artifacts; apart, they compile at the same time.
    target_subdir: Some("wasm-io"),
};

/// The packages one build produces, kernel first.
#[must_use]
pub fn packages(kernel_io: bool) -> [PackageSpec; 2] {
    [if kernel_io { KERNEL_WITH_IO } else { KERNEL }, TRANSLATORS]
}

fn project_root() -> Result<PathBuf> {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .map(Path::to_path_buf)
        .context("xtask must be located inside the project root")
}

fn run_cmd(cmd: &mut Command) -> Result<()> {
    let status = cmd
        .status()
        .with_context(|| format!("failed to run: {cmd:?}"))?;
    if !status.success() {
        bail!("command failed with {status}: {cmd:?}");
    }
    Ok(())
}

fn run_cmd_output(cmd: &mut Command) -> Result<String> {
    let output = cmd
        .output()
        .with_context(|| format!("failed to run: {cmd:?}"))?;
    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        bail!("command failed with {}: {stderr}", output.status);
    }
    Ok(String::from_utf8_lossy(&output.stdout).trim().to_string())
}

/// The target directory Cargo itself would use here, honouring
/// `CARGO_TARGET_DIR` and any `build.target-dir` in the Cargo configuration.
fn cargo_target_dir(root: &Path) -> Result<PathBuf> {
    let raw = run_cmd_output(
        Command::new("cargo")
            .args(["metadata", "--format-version", "1", "--no-deps"])
            .current_dir(root),
    )?;
    let metadata: serde_json::Value =
        serde_json::from_str(&raw).context("cargo metadata printed invalid JSON")?;
    metadata["target_directory"]
        .as_str()
        .map(PathBuf::from)
        .ok_or_else(|| anyhow!("cargo metadata did not report a target directory"))
}

fn command_exists(name: &str) -> bool {
    // Use `which` — standard on Linux/macOS where WASM builds run.
    Command::new("which")
        .arg(name)
        .output()
        .is_ok_and(|o| o.status.success())
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Verify required tools are installed and versions match.
pub fn check_tools() -> Result<()> {
    println!("Checking tools...");

    if !command_exists("wasm-pack") {
        bail!(
            "wasm-pack not found. Install with:\n  \
             cargo binstall wasm-pack --no-confirm\n  \
             or: cargo install wasm-pack --locked"
        );
    }

    // wasm-bindgen-cli version check
    if command_exists("wasm-bindgen") {
        let version = run_cmd_output(Command::new("wasm-bindgen").arg("--version"))?;
        // Output is like "wasm-bindgen 0.2.126"
        let installed = version.split_whitespace().last().unwrap_or("");
        if installed != WASM_BINDGEN_VERSION {
            bail!(
                "wasm-bindgen-cli version mismatch: installed={installed}, \
                 required={WASM_BINDGEN_VERSION}\n  \
                 Fix: cargo binstall wasm-bindgen-cli@{WASM_BINDGEN_VERSION} --no-confirm"
            );
        }
        println!("  wasm-bindgen-cli {WASM_BINDGEN_VERSION} ok");
    } else {
        println!(
            "  warning: wasm-bindgen-cli not found (wasm-pack bundles its own, \
             but pinned version won't be verified)"
        );
    }

    Ok(())
}

/// Build one package's WASM for both bundler and nodejs targets.
pub fn build_both_targets(spec: &PackageSpec, simd: bool) -> Result<()> {
    let root = project_root()?;
    let wasm_crate = root.join(spec.crate_dir);
    let cargo_home = std::env::var_os("CARGO_HOME")
        .map(PathBuf::from)
        .or_else(|| {
            std::env::var_os("HOME")
                .or_else(|| std::env::var_os("USERPROFILE"))
                .map(|home| PathBuf::from(home).join(".cargo"))
        })
        .context("cannot locate Cargo home for reproducible path mapping")?;
    let sysroot = run_cmd_output(Command::new("rustc").args(["--print", "sysroot"]))?;
    // Panic locations and dependency sources otherwise embed runner/developer
    // paths, preventing byte-identity checks and exposing local user names.
    let mut rustflags = vec![
        "-Dwarnings".to_owned(),
        format!("--remap-path-prefix={}=/remus", root.display()),
        format!("--remap-path-prefix={}=/cargo", cargo_home.display()),
        format!("--remap-path-prefix={}=/rust", sysroot.trim()),
    ];
    if simd {
        rustflags.extend(["-C".to_owned(), "target-feature=+simd128".to_owned()]);
    }
    // Cargo's encoded form also preserves paths containing spaces.
    let rustflags = rustflags.join("\x1f");
    let target_dir = spec
        .target_subdir
        .map(|subdir| cargo_target_dir(&root).map(|dir| dir.join(subdir)))
        .transpose()?;

    println!("\nBuilding {} WASM (bundler target)...", spec.name);
    let mut bundler = Command::new("wasm-pack");
    bundler.args(["build", "--target", "bundler", "--release"]);
    bundler
        .args(["--out-dir", "pkg"])
        .current_dir(&wasm_crate)
        .env_remove("RUSTFLAGS")
        .env("CARGO_ENCODED_RUSTFLAGS", &rustflags);
    if let Some(dir) = &target_dir {
        bundler.env("CARGO_TARGET_DIR", dir);
    }
    if !spec.cargo_args.is_empty() {
        bundler.arg("--").args(spec.cargo_args);
    }
    run_cmd(&mut bundler).context("wasm-pack build (bundler) failed")?;

    println!("\nBuilding {} WASM (nodejs target)...", spec.name);
    let mut node = Command::new("wasm-pack");
    // Only the Node glue is merged into the distributable package; its WASM
    // is discarded in favour of the optimized bundler binary above.
    node.args(["build", "--target", "nodejs", "--release", "--no-opt"]);
    node.args(["--out-dir", "pkg-node"])
        .current_dir(&wasm_crate)
        .env_remove("RUSTFLAGS")
        .env("CARGO_ENCODED_RUSTFLAGS", &rustflags);
    if let Some(dir) = &target_dir {
        node.env("CARGO_TARGET_DIR", dir);
    }
    if !spec.cargo_args.is_empty() {
        node.arg("--").args(spec.cargo_args);
    }
    run_cmd(&mut node).context("wasm-pack build (nodejs) failed")?;

    Ok(())
}

/// Merge nodejs target into bundler package with proper package.json exports.
pub fn merge_packages(spec: &PackageSpec, notices: &[u8]) -> Result<()> {
    let root = project_root()?;
    let pkg = spec.pkg_dir()?;
    merge_at(&pkg, &spec.pkg_node_dir()?, spec)?;
    append_class_aliases(&pkg, spec)?;
    copy_package_metadata(&root, &pkg)?;
    fs::write(pkg.join(THIRD_PARTY), notices).context("writing WASM dependency notices")
}

/// Use the same locked dependency inventory for Git, candidate and registry packages.
pub fn dependency_notices(spec: &PackageSpec) -> Result<Vec<u8>> {
    let mut cmd = Command::new("python3");
    cmd.current_dir(project_root()?)
        .args(["scripts/wasm_notices.py", spec.name]);
    if spec.name == KERNEL.name && spec.cargo_args.is_empty() {
        cmd.arg("--kernel-io");
    }
    let output = cmd.output().context("generating WASM dependency notices")?;
    if !output.status.success() || output.stdout.is_empty() {
        bail!(
            "WASM notice generation failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
    Ok(output.stdout)
}

fn check_dependency_notices(pkg: &Path, expected: &[u8]) -> Result<()> {
    let actual = fs::read(pkg.join(THIRD_PARTY)).context("reading WASM dependency notices")?;
    if actual != expected {
        bail!("{THIRD_PARTY} differs from the locked WASM dependency notices");
    }
    Ok(())
}

/// The text that exports `alias` as a deprecated name of `spec.class`, per
/// entry point: ESM, CommonJS and TypeScript declarations.
fn class_alias_exports(spec: &PackageSpec, alias: &str) -> [(String, String); 3] {
    let PackageSpec { class, stem, .. } = *spec;
    let doc = format!("/** @deprecated Renamed to `{class}`; this alias will be removed. */");
    [
        (
            format!("{stem}.js"),
            format!("{doc}\nexport {{ {class} as {alias} }} from \"./{stem}_bg.js\";\n"),
        ),
        (
            spec.node_entry(),
            format!("{doc}\nexports.{alias} = exports.{class};\n"),
        ),
        (
            format!("{stem}.d.ts"),
            format!(
                "{doc}\nexport declare const {alias}: typeof {class};\n\
                 {doc}\nexport type {alias} = {class};\n"
            ),
        ),
    ]
}

/// Append the deprecated class aliases to the merged entry points. An entry
/// point that already carries an alias is left unchanged.
fn append_class_aliases(pkg: &Path, spec: &PackageSpec) -> Result<()> {
    for alias in spec.class_aliases {
        for (file, export) in class_alias_exports(spec, alias) {
            let path = pkg.join(&file);
            let mut text =
                fs::read_to_string(&path).with_context(|| format!("reading {}", path.display()))?;
            if text.contains(&export) {
                continue;
            }
            if !text.is_empty() && !text.ends_with('\n') {
                text.push('\n');
            }
            text.push_str(&export);
            fs::write(&path, text).with_context(|| format!("writing {}", path.display()))?;
        }
    }
    Ok(())
}

fn copy_package_metadata(root: &Path, pkg: &Path) -> Result<()> {
    // wasm-pack copies Cargo's workspace README. npm implicitly packs it even
    // when unlisted, breaking the Git consumer's explicit file inventory.
    for name in ["LICENSE-MIT", "README.md"] {
        let path = pkg.join(name);
        if path.exists() {
            fs::remove_file(&path).with_context(|| format!("removing {name} from WASM package"))?;
        }
    }
    for name in PACKAGE_METADATA_FILES {
        fs::copy(root.join(name), pkg.join(name))
            .with_context(|| format!("copying {name} into npm package"))?;
    }
    Ok(())
}

/// Core merge logic, parameterised on directories for testability.
fn merge_at(pkg: &Path, pkg_node: &Path, spec: &PackageSpec) -> Result<()> {
    println!("\nMerging {} dual-target packages...", spec.name);

    if !pkg_node.exists() {
        bail!(
            "nodejs build output not found: {}\n  \
             Run `build_both_targets` first.",
            pkg_node.display()
        );
    }

    // Copy nodejs entry point, renamed to .cjs so Node treats it as CommonJS
    // even when package.json has "type": "module" (set by bundler target).
    let node_src = pkg_node.join(format!("{}.js", spec.stem));
    let node_dst = pkg.join(spec.node_entry());
    fs::copy(&node_src, &node_dst).with_context(|| {
        format!(
            "copying nodejs entry: {} -> {}",
            node_src.display(),
            node_dst.display()
        )
    })?;

    // Patch package.json
    let pkg_json_path = pkg.join("package.json");
    let raw = fs::read_to_string(&pkg_json_path).context("reading pkg/package.json")?;
    let mut pkg_json: serde_json::Value =
        serde_json::from_str(&raw).context("parsing pkg/package.json")?;

    patch_package_json(&mut pkg_json, spec)?;

    let output = serde_json::to_string_pretty(&pkg_json).context("serializing package.json")?;
    fs::write(&pkg_json_path, format!("{output}\n")).context("writing pkg/package.json")?;

    println!("  Merged package.json with dual-target exports");

    // Clean up pkg-node (no longer needed)
    if pkg_node.exists() {
        fs::remove_dir_all(pkg_node).context("removing pkg-node")?;
    }

    Ok(())
}

/// Apply dual-target fields to the wasm-pack-generated package.json.
fn patch_package_json(pkg_json: &mut serde_json::Value, spec: &PackageSpec) -> Result<()> {
    let obj = pkg_json
        .as_object_mut()
        .context("package.json is not an object")?;

    let node_entry = spec.node_entry();
    let module_entry = format!("{}.js", spec.stem);
    let wasm_entry = format!("{}_bg.wasm", spec.stem);
    obj.insert("name".into(), serde_json::json!(spec.name));
    obj.insert("main".into(), serde_json::json!(node_entry));
    obj.insert("module".into(), serde_json::json!(module_entry));

    obj.insert(
        "exports".into(),
        serde_json::json!({
            ".": {
                "node": format!("./{node_entry}"),
                "import": format!("./{module_entry}"),
                "default": format!("./{module_entry}")
            },
            format!("./{wasm_entry}"): format!("./{wasm_entry}")
        }),
    );

    // Ensure files includes the node entry and redistribution notices.
    {
        let files = obj
            .entry("files")
            .or_insert_with(|| serde_json::json!([]))
            .as_array_mut()
            .context("package.json files is not an array")?;

        files.retain(|entry| !matches!(entry.as_str(), Some("LICENSE-MIT" | "README.md")));

        // Keep a clean package identical to an incremental build, where
        // wasm-pack may already include the previously copied metadata.
        for entry in ["LICENSE-APACHE", "NOTICE", THIRD_PARTY, node_entry.as_str()] {
            let entry = serde_json::json!(entry);
            if !files.contains(&entry) {
                files.push(entry);
            }
        }
    }

    // Preserve the package's deterministic top-level layout while retaining
    // semantic insertion order inside the conditional exports object.
    let mut keys = obj.keys().cloned().collect::<Vec<_>>();
    keys.sort_unstable();
    let mut sorted = serde_json::Map::new();
    for key in keys {
        if let Some(value) = obj.remove(&key) {
            sorted.insert(key, value);
        }
    }
    *obj = sorted;

    Ok(())
}

/// Validate the output package meets all quality criteria.
pub fn validate_output(spec: &PackageSpec, notices: &[u8]) -> Result<()> {
    validate_at(&spec.pkg_dir()?, spec, notices)
}

/// Core validation logic, parameterised on the package directory for testability.
fn validate_at(pkg: &Path, spec: &PackageSpec, notices: &[u8]) -> Result<()> {
    println!("\nValidating {} output...", spec.name);

    let mut errors = Vec::new();

    // 1. Required files exist
    let stem = spec.stem;
    let required_files = [
        format!("{stem}_bg.wasm"),
        format!("{stem}.js"),
        spec.node_entry(),
        format!("{stem}.d.ts"),
        "package.json".to_string(),
        "LICENSE-APACHE".to_string(),
        "NOTICE".to_string(),
    ];
    for file in &required_files {
        let path = pkg.join(file);
        if path.exists() {
            println!("  ok {file}");
        } else {
            errors.push(format!("missing required file: {file}"));
        }
    }
    if pkg.join("LICENSE-MIT").exists() {
        errors.push("stale LICENSE-MIT present in Apache-only package".into());
    }
    validate_package_metadata(&project_root()?, pkg, &mut errors);

    if let Err(error) = check_dependency_notices(pkg, notices) {
        errors.push(error.to_string());
    }

    // 2. WASM binary size
    let wasm_path = pkg.join(format!("{stem}_bg.wasm"));
    if wasm_path.exists() {
        let size = fs::metadata(&wasm_path)?.len();
        if let Some(error) = wasm_size_error(size, &spec.size) {
            errors.push(error);
        } else {
            println!("  ok .wasm size: {:.1} KB", size as f64 / 1024.0);
        }
        if spec.size.limits == SizeLimits::KernelPolicy {
            let findings = size_policy_findings(&run_size_policy(&wasm_path)?)?;
            println!("  {}", findings.summary);
            for warning in &findings.warnings {
                println!("  WARN {warning}");
            }
            errors.extend(findings.failures);
        }
    }

    // 3. Type completeness
    let dts_path = pkg.join(format!("{stem}.d.ts"));
    if dts_path.exists() {
        let dts = fs::read_to_string(&dts_path)?;
        let class_export = format!("export class {}", spec.class);
        if !dts.contains(&class_export) {
            errors.push(format!("d.ts missing '{class_export}'"));
        }
        for alias in spec.class_aliases {
            for (file, export) in class_alias_exports(spec, alias) {
                let exported =
                    fs::read_to_string(pkg.join(&file)).is_ok_and(|text| text.contains(&export));
                if !exported {
                    errors.push(format!("{file} missing the deprecated '{alias}' alias"));
                }
            }
        }
        let method_count = count_dts_methods(&dts);
        if method_count < spec.min_methods {
            errors.push(format!(
                "d.ts has only {method_count} methods (expected >= {})",
                spec.min_methods
            ));
        } else {
            println!("  ok d.ts methods: {method_count}");
        }
    }

    // 4. package.json checks — collect errors rather than short-circuiting
    //    so all issues are reported together.
    let pkg_json_path = pkg.join("package.json");
    if pkg_json_path.exists() {
        match fs::read_to_string(&pkg_json_path)
            .context("reading package.json")
            .and_then(|s| serde_json::from_str(&s).context("parsing package.json"))
        {
            Ok(pkg_json) => validate_package_json(&pkg_json, spec, &mut errors),
            Err(e) => errors.push(format!("package.json unreadable/invalid: {e}")),
        }
    }

    if errors.is_empty() {
        println!("\n  All validation checks passed");
        Ok(())
    } else {
        let msg = errors
            .iter()
            .map(|e| format!("  FAIL {e}"))
            .collect::<Vec<_>>()
            .join("\n");
        bail!("Validation failed:\n{msg}");
    }
}

/// Refuse stale or truncated attribution even when its filename is present.
fn validate_package_metadata(root: &Path, pkg: &Path, errors: &mut Vec<String>) {
    for name in PACKAGE_METADATA_FILES {
        let source = fs::read(root.join(name));
        let output = fs::read(pkg.join(name));
        match (source, output) {
            (Ok(expected), Ok(actual)) if expected == actual => {
                println!("  ok {name} matches source metadata");
            }
            (Ok(_), Ok(_)) => errors.push(format!("package {name} differs from source metadata")),
            (Err(error), _) => errors.push(format!("source {name} unreadable: {error}")),
            (_, Err(error)) => errors.push(format!("package {name} unreadable: {error}")),
        }
    }
}

/// Count class method declarations in a wasm-bindgen .d.ts file.
/// Matches indented lines like `  methodName(...): ReturnType;` but excludes
/// top-level `export function ...` lines which are module-level bindings, not
/// class methods.
fn count_dts_methods(dts: &str) -> usize {
    dts.lines()
        .filter(|l| {
            let trimmed = l.trim();
            !trimmed.starts_with("export ")
                && trimmed
                    .chars()
                    .next()
                    .is_some_and(|c| c.is_ascii_lowercase())
                && trimmed.contains('(')
        })
        .count()
}

/// The raw window checked in Rust: a truncation floor for every module and the
/// hard limit of a lazily loaded one. The kernel's limits come from
/// [`SIZE_POLICY_SCRIPT`].
fn wasm_size_error(size: u64, budget: &SizeBudget) -> Option<String> {
    if size < budget.min {
        return Some(format!(
            ".wasm too small: {size} bytes (min {})",
            budget.min
        ));
    }
    match budget.limits {
        SizeLimits::Raw { max } if size > max => {
            Some(format!(".wasm too large: {size} bytes (max {max})"))
        }
        _ => None,
    }
}

/// Run the boundary tests of the shared size policy and the per-PR size gate
/// before trusting them.
pub fn test_size_policy() -> Result<()> {
    let root = project_root()?;
    let mut cmd = Command::new("node");
    cmd.arg("--test");
    for tests in SIZE_POLICY_TESTS {
        cmd.arg(root.join(tests));
    }
    run_cmd(&mut cmd).context("testing the WASM size policy")
}

/// Measure one module with [`SIZE_POLICY_SCRIPT`] and return its JSON report.
/// Exit status 1 (a hard limit exceeded) still carries a report; the caller
/// turns its failures into validation errors.
fn run_size_policy(wasm: &Path) -> Result<serde_json::Value> {
    let mut cmd = Command::new("node");
    cmd.arg(project_root()?.join(SIZE_POLICY_SCRIPT))
        .arg("--json")
        .arg(wasm);
    let output = cmd
        .output()
        .with_context(|| format!("failed to run: {cmd:?}"))?;
    if !matches!(output.status.code(), Some(0 | 1)) {
        bail!(
            "size policy failed with {}: {}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
    }
    serde_json::from_slice(&output.stdout).context("parsing the size policy report")
}

/// One size policy report, ready to print.
#[derive(Debug)]
struct SizePolicyFindings {
    summary: String,
    warnings: Vec<String>,
    failures: Vec<String>,
}

fn size_policy_findings(report: &serde_json::Value) -> Result<SizePolicyFindings> {
    let metric = |key: &str| {
        report["metrics"][key]
            .as_u64()
            .with_context(|| format!("size policy report has no metrics.{key}"))
    };
    let describe = |list: &str| -> Result<Vec<String>> {
        report[list]
            .as_array()
            .with_context(|| format!("size policy report has no {list} array"))?
            .iter()
            .map(|finding| {
                let text = |key: &str| {
                    finding[key]
                        .as_str()
                        .with_context(|| format!("size policy finding has no {key}"))
                };
                let bytes = |key: &str| {
                    finding[key]
                        .as_u64()
                        .with_context(|| format!("size policy finding has no {key}"))
                };
                Ok(format!(
                    "{}: {} {} (budget {}). {}",
                    text("code")?,
                    text("metric")?,
                    bytes("bytes")?,
                    bytes("budgetBytes")?,
                    text("reason")?
                ))
            })
            .collect()
    };
    Ok(SizePolicyFindings {
        summary: format!(
            "kernel size: raw {} B, gzip {} B, Brotli {} B",
            metric("rawBytes")?,
            metric("gzipBytes")?,
            metric("brotliBytes")?
        ),
        warnings: describe("warnings")?,
        failures: describe("failures")?,
    })
}

/// The two packages ship in lockstep: refuse to build them at different versions.
pub fn check_versions_match() -> Result<()> {
    let root = project_root()?;
    let versions = [KERNEL, TRANSLATORS]
        .iter()
        .map(|spec| {
            let manifest = fs::read_to_string(root.join(spec.crate_dir).join("Cargo.toml"))
                .with_context(|| format!("reading {} manifest", spec.name))?;
            manifest_version(&manifest)
                .with_context(|| format!("{} manifest has no version", spec.name))
        })
        .collect::<Result<Vec<_>>>()?;
    if versions[0] != versions[1] {
        bail!(
            "package versions differ: {}={} but {}={}; bump both crates together",
            KERNEL.name,
            versions[0],
            TRANSLATORS.name,
            versions[1]
        );
    }
    println!("  ok both packages at version {}", versions[0]);
    Ok(())
}

/// The `[package] version` of a manifest. Good enough for the two manifests
/// this tool owns, where the field is a plain quoted literal.
fn manifest_version(manifest: &str) -> Option<String> {
    manifest
        .lines()
        .map(str::trim)
        .find_map(|line| line.strip_prefix("version = \"")?.strip_suffix('"'))
        .map(str::to_owned)
}

/// Validate package.json fields, pushing errors into the collector.
fn validate_package_json(
    pkg_json: &serde_json::Value,
    spec: &PackageSpec,
    errors: &mut Vec<String>,
) {
    let get_str = |key: &str| pkg_json.get(key).and_then(|v| v.as_str()).unwrap_or("");

    let name = get_str("name");
    if name != spec.name {
        errors.push(format!(
            "package.json name is '{name}', expected '{}'",
            spec.name
        ));
    } else {
        println!("  ok name: {name}");
    }

    let main = get_str("main");
    let node_entry = spec.node_entry();
    if main != node_entry {
        errors.push(format!(
            "package.json main is '{main}', expected '{node_entry}'"
        ));
    } else {
        println!("  ok main: {main}");
    }

    if let Some(exports) = pkg_json.get("exports") {
        if let Some(dot) = exports.get(".") {
            for key in &["node", "import", "default"] {
                if dot.get(key).is_none() {
                    errors.push(format!("exports[\".\"] missing key: {key}"));
                }
            }
            if let Some(conditions) = dot.as_object() {
                let order = conditions.keys().map(String::as_str).collect::<Vec<_>>();
                if order != ["node", "import", "default"] {
                    errors.push(format!(
                        "exports[\".\"] condition order is {order:?}, expected node/import/default"
                    ));
                } else {
                    println!("  ok exports[\".\"] order: node/import/default");
                }
            } else {
                errors.push("exports[\".\"] is not an object".into());
            }
        } else {
            errors.push("exports missing \".\" entry".into());
        }
    } else {
        errors.push("package.json missing exports".into());
    }

    if let Some(files) = pkg_json.get("files").and_then(|v| v.as_array()) {
        for required in [node_entry.as_str(), "LICENSE-APACHE", "NOTICE", THIRD_PARTY] {
            if !files.iter().any(|v| v.as_str() == Some(required)) {
                errors.push(format!("files array missing '{required}'"));
            } else {
                println!("  ok files includes {required}");
            }
        }
    } else {
        errors.push("package.json missing files array".into());
    }
}

/// Assign one increasing npm version to changed distributable output.
pub fn version_packages() -> Result<()> {
    run_cmd(
        Command::new("node")
            .arg("--test")
            .arg(project_root()?.join("scripts/test-version-wasm-packages.mjs")),
    )
    .context("testing package versioning")?;
    run_cmd(Command::new("node").arg(project_root()?.join("scripts/version-wasm-packages.mjs")))
        .context("versioning WASM packages")
}

/// Run the Node.js smoke test and the installed-tarball consumer test, which
/// packs, installs, and tests the npm artifact through normal Node resolution.
///
/// Both suites only read the built packages (the consumer test packs and
/// installs copies under its own temporary directory), so they run at the
/// same time: each takes about seven minutes on a hosted runner, and run one
/// after the other they were a third of the WASM Build & Validate job. The
/// smoke test streams its output; the consumer test writes stdout and stderr
/// to one log, printed whole once it exits, so the two never interleave.
/// Both always run to completion and every failure is reported.
pub fn run_package_tests(simd: bool) -> Result<()> {
    let root = project_root()?;
    let smoke = root.join("scripts/test-wasm-smoke.mjs");
    let consumer = root.join("scripts/test-wasm-tarball-consumer.mjs");
    for script in [&smoke, &consumer] {
        if !script.exists() {
            bail!("Package test script not found: {}", script.display());
        }
    }

    println!("\nRunning smoke and installed-tarball consumer tests in parallel...");
    let log_path =
        std::env::temp_dir().join(format!("remus-tarball-consumer-{}.log", std::process::id()));
    let log =
        fs::File::create(&log_path).with_context(|| format!("creating {}", log_path.display()))?;
    let mut consumer_cmd = Command::new("node");
    consumer_cmd
        .arg(&consumer)
        .stdout(log.try_clone()?)
        .stderr(log);
    let mut consumer_child = consumer_cmd
        .spawn()
        .with_context(|| format!("failed to run: {consumer_cmd:?}"))?;

    let smoke_result = run_cmd(
        Command::new("node")
            .arg(&smoke)
            .env("REMUS_TEST_SCALAR_PACKAGE", if simd { "0" } else { "1" }),
    )
    .context("smoke test failed");
    let consumer_status = consumer_child
        .wait()
        .context("waiting for the installed-tarball consumer test")?;

    println!("\nInstalled-tarball consumer test output:");
    let consumer_log =
        fs::read(&log_path).with_context(|| format!("reading {}", log_path.display()))?;
    // Best effort: the log lives in the system temporary directory.
    let _ = fs::remove_file(&log_path);
    std::io::stdout()
        .write_all(&consumer_log)
        .context("printing the installed-tarball consumer test output")?;
    let consumer_result = if consumer_status.success() {
        Ok(())
    } else {
        Err(anyhow!(
            "installed-tarball consumer test failed with {consumer_status}"
        ))
    };

    match (smoke_result, consumer_result) {
        (Ok(()), Ok(())) => {
            println!("  Smoke and installed-tarball consumer tests passed");
            Ok(())
        }
        (Err(error), Ok(())) | (Ok(()), Err(error)) => Err(error),
        (Err(smoke_error), Err(consumer_error)) => {
            bail!("both package tests failed:\n  {smoke_error:#}\n  {consumer_error:#}")
        }
    }
}

/// The release workflow alone can write to the registries. Keep the local
/// dry run on exactly the same pack and consumer path.
pub fn check_release_tag() -> Result<String> {
    let tag = std::env::var("TAG_NAME").context("TAG_NAME must be set for the release dry run")?;
    let manifest = fs::read_to_string(project_root()?.join(KERNEL.crate_dir).join("Cargo.toml"))?;
    let version = manifest_version(&manifest).context("missing kernel version")?;
    if tag != format!("v{version}") {
        bail!("Expected TAG_NAME=v{version}, got {tag}");
    }
    Ok(tag)
}

pub fn pack_release(tag: &str) -> Result<()> {
    let root = project_root()?;
    run_cmd(
        Command::new("node")
            .current_dir(&root)
            .arg("scripts/pack-wasm-release.mjs")
            .arg(tag),
    )
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use serde_json::json;

    #[test]
    fn translator_target_dir_follows_cargo_configuration() {
        let root = project_root().unwrap();
        // The helper reads Cargo's own answer, so a configured target dir is kept.
        let plain = run_cmd_output(
            Command::new("cargo")
                .args(["metadata", "--format-version", "1", "--no-deps"])
                .current_dir(&root),
        )
        .unwrap();
        let plain: serde_json::Value = serde_json::from_str(&plain).unwrap();
        assert_eq!(
            cargo_target_dir(&root).unwrap(),
            PathBuf::from(plain["target_directory"].as_str().unwrap())
        );
    }

    #[test]
    fn wasm_bindgen_cli_version_matches_workspace_dependency() {
        let cargo_toml = fs::read_to_string(project_root().unwrap().join("Cargo.toml")).unwrap();
        let expected = format!("wasm-bindgen = \"={WASM_BINDGEN_VERSION}\"");

        assert!(
            cargo_toml.contains(&expected),
            "workspace dependency must contain {expected}"
        );
    }

    #[test]
    fn wasm_size_budget_accepts_its_exact_boundaries() {
        for spec in [KERNEL, TRANSLATORS] {
            assert!(wasm_size_error(MIN_WASM_SIZE, &spec.size).is_none());
        }
        assert!(wasm_size_error(MAX_LAZY_WASM_SIZE, &TRANSLATORS.size).is_none());
    }

    #[test]
    fn wasm_size_budget_rejects_binaries_outside_its_bounds() {
        for spec in [KERNEL, TRANSLATORS] {
            assert!(
                wasm_size_error(MIN_WASM_SIZE - 1, &spec.size)
                    .is_some_and(|error| error.contains("too small"))
            );
        }
        assert!(
            wasm_size_error(MAX_LAZY_WASM_SIZE + 1, &TRANSLATORS.size)
                .is_some_and(|error| error.contains("too large"))
        );
    }

    #[test]
    fn kernel_limits_belong_to_the_shared_size_policy() {
        // The raw window never second-guesses the kernel policy, so raising a
        // limit in the script is the whole change.
        assert_eq!(KERNEL.size.limits, SizeLimits::KernelPolicy);
        assert_eq!(KERNEL_WITH_IO.size.limits, SizeLimits::KernelPolicy);
        assert!(wasm_size_error(u64::MAX, &KERNEL.size).is_none());
        // Loaded lazily, so it is outside the consumer's kernel-size policy.
        assert_eq!(
            TRANSLATORS.size.limits,
            SizeLimits::Raw {
                max: MAX_LAZY_WASM_SIZE
            }
        );
    }

    fn policy_report(
        warnings: serde_json::Value,
        failures: serde_json::Value,
    ) -> serde_json::Value {
        json!({
            "metrics": { "rawBytes": 8_000_000, "gzipBytes": 3_000_000, "brotliBytes": 2_000_000 },
            "warnings": warnings,
            "failures": failures,
        })
    }

    #[test]
    fn size_policy_findings_become_warnings_and_errors() {
        let finding = |code: &str, bytes: u64, budget: u64| {
            json!({
                "code": code, "metric": "gzip bytes", "bytes": bytes,
                "budgetBytes": budget, "reason": "over"
            })
        };
        let clean = size_policy_findings(&policy_report(json!([]), json!([]))).unwrap();
        assert_eq!(
            clean.summary,
            "kernel size: raw 8000000 B, gzip 3000000 B, Brotli 2000000 B"
        );
        assert!(clean.warnings.is_empty() && clean.failures.is_empty());

        let report = policy_report(
            json!([finding("kernel-brotli-review", 3, 2)]),
            json!([finding("kernel-gzip-hard", 5, 4)]),
        );
        let findings = size_policy_findings(&report).unwrap();
        assert_eq!(
            findings.warnings,
            ["kernel-brotli-review: gzip bytes 3 (budget 2). over"]
        );
        assert_eq!(
            findings.failures,
            ["kernel-gzip-hard: gzip bytes 5 (budget 4). over"]
        );
    }

    #[test]
    fn malformed_size_policy_report_is_an_error_not_a_pass() {
        assert!(size_policy_findings(&json!({})).is_err());
        let mut report = policy_report(json!([]), json!([]));
        report["failures"] = json!([{ "code": "kernel-gzip-hard" }]);
        assert!(size_policy_findings(&report).is_err());
        report["failures"] = json!(null);
        assert!(size_policy_findings(&report).is_err());
    }

    #[test]
    fn size_policy_script_measures_a_module_end_to_end() {
        // Requires Node, which `cargo xtask wasm-build` needs anyway.
        let dir = tempfile::tempdir().unwrap();
        let wasm = dir.path().join("kernel.wasm");
        let mut bytes = b"\0asm\x01\0\0\0".to_vec();
        bytes.resize(4096, 0);
        fs::write(&wasm, &bytes).unwrap();
        let findings = size_policy_findings(&run_size_policy(&wasm).unwrap()).unwrap();
        assert!(
            findings
                .summary
                .starts_with("kernel size: raw 4096 B, gzip ")
        );
        assert!(findings.warnings.is_empty() && findings.failures.is_empty());

        // Over the raw hard limit (16 MiB): exit status 1 still yields the
        // report.
        let over = 16 * 1024 * 1024 + 1;
        bytes.resize(over, 0);
        fs::write(&wasm, &bytes).unwrap();
        let findings = size_policy_findings(&run_size_policy(&wasm).unwrap()).unwrap();
        assert_eq!(findings.failures.len(), 1);
        assert!(findings.failures[0].starts_with(&format!(
            "kernel-raw-hard: raw bytes {over} (budget 16777216)"
        )));

        fs::write(&wasm, b"not wasm").unwrap();
        assert!(run_size_policy(&wasm).is_err());
    }

    #[test]
    fn shipped_kernel_excludes_translators_but_escape_hatch_keeps_them() {
        assert_eq!(KERNEL.cargo_args, ["--no-default-features"]);
        assert!(KERNEL_WITH_IO.cargo_args.is_empty());
        assert_eq!(packages(false)[0].cargo_args, KERNEL.cargo_args);
        assert!(packages(true)[0].cargo_args.is_empty());
        assert_eq!(packages(false)[1].name, TRANSLATORS.name);
    }

    #[test]
    fn kernel_and_translator_crates_share_one_version() {
        check_versions_match().unwrap();
        assert_eq!(
            manifest_version("[package]\nversion = \"1.2.3\"\n").as_deref(),
            Some("1.2.3")
        );
        assert!(manifest_version("[package]\nname = \"x\"\n").is_none());
    }

    #[test]
    fn publish_workflow_refreshes_both_packages() {
        let root = project_root().unwrap();
        let workflow = fs::read_to_string(root.join(".github/workflows/publish.yml")).unwrap();
        for spec in [KERNEL, TRANSLATORS] {
            let pkg_dir = format!("{}/pkg", spec.crate_dir);
            assert!(
                workflow.contains(&pkg_dir),
                "publish.yml must archive and stage {pkg_dir}"
            );
        }
    }

    #[test]
    fn consumer_workflows_cannot_skip_wasm_optimization() {
        let root = project_root().unwrap();
        for (relative, callee) in [
            (
                ".github/workflows/ci.yml",
                Some(".github/workflows/ci-checks.yml"),
            ),
            (".github/workflows/publish.yml", None),
            (".github/workflows/openzcad-wasm-release.yml", None),
        ] {
            let caller = fs::read_to_string(root.join(relative)).unwrap();
            let workflow = if let Some(target) = callee {
                assert!(
                    caller.contains(&format!("uses: ./{target}")),
                    "{relative} must delegate to {target}"
                );
                assert!(!caller.contains("wasm-build --skip-opt"));
                fs::read_to_string(root.join(target)).unwrap()
            } else {
                caller
            };
            assert!(
                workflow.contains("cargo xtask wasm-build"),
                "{relative} must use the validated package builder"
            );
            assert!(
                !workflow.contains("wasm-build --skip-opt"),
                "{relative} must not bypass distributable WASM optimization"
            );
        }
    }

    // -- patch_package_json tests -----------------------------------------

    #[test]
    fn patch_sets_all_required_fields() {
        let mut pkg = json!({
            "name": "wasm-pack-default",
            "version": "0.5.3",
            "files": ["remus_wasm_bg.wasm", "remus_wasm.js", "remus_wasm.d.ts", "LICENSE-MIT"],
            "module": "remus_wasm.js",
            "types": "remus_wasm.d.ts",
            "sideEffects": ["./snippets/*"]
        });

        patch_package_json(&mut pkg, &KERNEL).unwrap();

        assert_eq!(pkg["name"], "remus-wasm");
        assert_eq!(pkg["main"], "remus_wasm_node.cjs");
        assert_eq!(pkg["module"], "remus_wasm.js");
        assert_eq!(pkg["exports"]["."]["node"], "./remus_wasm_node.cjs");
        assert_eq!(pkg["exports"]["."]["import"], "./remus_wasm.js");
        assert_eq!(pkg["exports"]["."]["default"], "./remus_wasm.js");
        let export_order = pkg["exports"]["."]
            .as_object()
            .unwrap()
            .keys()
            .map(String::as_str)
            .collect::<Vec<_>>();
        assert_eq!(export_order, ["node", "import", "default"]);

        let files = pkg["files"].as_array().unwrap();
        assert!(files.contains(&json!("remus_wasm_node.cjs")));
        assert!(files.contains(&json!("LICENSE-APACHE")));
        assert!(files.contains(&json!("NOTICE")));
        assert!(!files.contains(&json!("LICENSE-MIT")));
        // Original files preserved
        assert!(files.contains(&json!("remus_wasm_bg.wasm")));
    }

    #[test]
    fn patch_names_the_translator_package_by_its_own_stem() {
        let mut pkg = json!({ "name": "wasm-pack-default", "files": ["remus_wasm_io_bg.wasm"] });
        patch_package_json(&mut pkg, &TRANSLATORS).unwrap();
        assert_eq!(pkg["name"], "remus-wasm-io");
        assert_eq!(pkg["main"], "remus_wasm_io_node.cjs");
        assert_eq!(pkg["module"], "remus_wasm_io.js");
        assert_eq!(pkg["exports"]["."]["node"], "./remus_wasm_io_node.cjs");
        assert_eq!(
            pkg["exports"]["./remus_wasm_io_bg.wasm"],
            "./remus_wasm_io_bg.wasm"
        );
        let mut errors = Vec::new();
        validate_package_json(&pkg, &TRANSLATORS, &mut errors);
        assert!(errors.is_empty(), "unexpected errors: {errors:?}");
        validate_package_json(&pkg, &KERNEL, &mut errors);
        assert!(errors.iter().any(|error| error.contains("remus-wasm-io")));
    }

    #[test]
    fn patch_does_not_duplicate_node_entry() {
        let mut pkg = json!({
            "files": ["remus_wasm_node.cjs", "other.js"]
        });

        patch_package_json(&mut pkg, &KERNEL).unwrap();

        assert_eq!(pkg["files"].as_array().unwrap().len(), 5);
    }

    #[test]
    fn patch_creates_files_array_if_missing() {
        let mut pkg = json!({ "name": "test" });

        patch_package_json(&mut pkg, &KERNEL).unwrap();

        let files = pkg["files"].as_array().unwrap();
        assert_eq!(files.len(), 4);
        assert_eq!(files[0], "LICENSE-APACHE");
        assert_eq!(files[1], "NOTICE");
        assert_eq!(files[2], THIRD_PARTY);
        assert_eq!(files[3], "remus_wasm_node.cjs");
    }

    // -- validate_package_json tests --------------------------------------

    #[test]
    fn validate_detects_wrong_name() {
        let pkg = json!({
            "name": "wrong-name",
            "main": "remus_wasm_node.cjs",
            "exports": { ".": { "node": "x", "import": "x", "default": "x" } },
            "files": ["remus_wasm_node.cjs"]
        });
        let mut errors = Vec::new();
        validate_package_json(&pkg, &KERNEL, &mut errors);

        assert!(errors.iter().any(|e| e.contains("wrong-name")));
    }

    #[test]
    fn validate_detects_missing_exports() {
        let pkg = json!({
            "name": "remus-wasm",
            "main": "remus_wasm_node.cjs",
            "files": ["remus_wasm_node.cjs"]
        });
        let mut errors = Vec::new();
        validate_package_json(&pkg, &KERNEL, &mut errors);

        assert!(errors.iter().any(|e| e.contains("missing exports")));
    }

    #[test]
    fn validate_detects_unsafe_export_condition_order() {
        let pkg = json!({
            "name": "remus-wasm",
            "main": "remus_wasm_node.cjs",
            "exports": {
                ".": {
                    "default": "./remus_wasm.js",
                    "import": "./remus_wasm.js",
                    "node": "./remus_wasm_node.cjs"
                }
            },
            "files": ["remus_wasm_node.cjs", "LICENSE-APACHE"]
        });
        let mut errors = Vec::new();
        validate_package_json(&pkg, &KERNEL, &mut errors);

        assert!(
            errors.iter().any(|error| error.contains("condition order")),
            "unexpected errors: {errors:?}"
        );
    }

    #[test]
    fn validate_passes_correct_json() {
        let mut pkg = json!({
            "name": "wasm-pack-default",
            "version": "0.5.3",
            "files": ["remus_wasm_bg.wasm"]
        });
        patch_package_json(&mut pkg, &KERNEL).unwrap();

        let mut errors = Vec::new();
        validate_package_json(&pkg, &KERNEL, &mut errors);

        assert!(errors.is_empty(), "unexpected errors: {errors:?}");
    }

    #[test]
    fn validate_refuses_notice_omitted_from_npm_files() {
        let mut pkg = json!({"files": ["remus_wasm_bg.wasm"]});
        patch_package_json(&mut pkg, &KERNEL).unwrap();
        pkg["files"]
            .as_array_mut()
            .unwrap()
            .retain(|entry| entry.as_str() != Some("NOTICE"));
        let mut errors = Vec::new();
        validate_package_json(&pkg, &KERNEL, &mut errors);
        assert_eq!(errors, ["files array missing 'NOTICE'"]);
    }

    #[test]
    fn dependency_notices_must_be_present_current_and_packed() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(THIRD_PARTY);
        let expected = b"module attribution\n";
        assert!(check_dependency_notices(dir.path(), expected).is_err());
        fs::write(&path, b"stale").unwrap();
        assert!(check_dependency_notices(dir.path(), expected).is_err());
        fs::write(path, expected).unwrap();
        check_dependency_notices(dir.path(), expected).unwrap();
        for spec in [KERNEL, TRANSLATORS] {
            let mut pkg = json!({"files": [THIRD_PARTY]});
            patch_package_json(&mut pkg, &spec).unwrap();
            let files = pkg["files"].as_array_mut().unwrap();
            assert_eq!(files.iter().filter(|f| *f == THIRD_PARTY).count(), 1);
            files.retain(|f| f != THIRD_PARTY);
            let mut errors = Vec::new();
            validate_package_json(&pkg, &spec, &mut errors);
            assert!(errors.contains(&format!("files array missing '{THIRD_PARTY}'")));
        }
    }

    #[test]
    fn validation_refuses_missing_and_stale_notice_bytes() {
        let root = tempfile::tempdir().unwrap();
        let pkg = root.path().join("pkg");
        fs::create_dir(&pkg).unwrap();
        fs::write(root.path().join("LICENSE-APACHE"), "license\n").unwrap();
        fs::write(
            root.path().join("NOTICE"),
            "existing attribution\nTruck contributors\n",
        )
        .unwrap();
        fs::write(pkg.join("LICENSE-APACHE"), "license\n").unwrap();

        let mut errors = Vec::new();
        validate_package_metadata(root.path(), &pkg, &mut errors);
        assert_eq!(errors.len(), 1);
        assert!(errors[0].contains("package NOTICE unreadable"));

        fs::write(pkg.join("NOTICE"), "existing attribution\n").unwrap();
        errors.clear();
        validate_package_metadata(root.path(), &pkg, &mut errors);
        assert_eq!(errors, ["package NOTICE differs from source metadata"]);

        copy_package_metadata(root.path(), &pkg).unwrap();
        errors.clear();
        validate_package_metadata(root.path(), &pkg, &mut errors);
        assert!(errors.is_empty(), "unexpected errors: {errors:?}");
    }

    // -- count_dts_methods tests ------------------------------------------

    #[test]
    fn count_methods_in_synthetic_dts() {
        let mut dts = String::from("export class RemusKernel {\n");
        for i in 0..200 {
            dts.push_str(&format!("  method{i}(): void;\n"));
        }
        dts.push_str("}\n");

        assert_eq!(count_dts_methods(&dts), 200);
    }

    #[test]
    fn count_methods_ignores_non_method_lines() {
        let dts = "\
export class RemusKernel {
  free(): void;
  /**
   * Some documentation
   */
  makeBox(w: number, h: number, d: number): number;
  readonly positions: Float64Array;
}
";
        // free() and makeBox() are methods; readonly and doc comments are not
        assert_eq!(count_dts_methods(dts), 2);
    }

    // -- merge_at integration test ----------------------------------------

    #[test]
    fn clean_and_incremental_merges_have_identical_package_contracts() {
        for spec in [KERNEL, TRANSLATORS] {
            let mut incremental_contract = None;
            for existing_license in [true, false] {
                let dir = tempfile::tempdir().unwrap();
                let pkg = dir.path().join("pkg");
                let pkg_node = dir.path().join("pkg-node");
                fs::create_dir_all(&pkg).unwrap();
                fs::create_dir_all(&pkg_node).unwrap();
                fs::write(dir.path().join("LICENSE-APACHE"), "fixture license\n").unwrap();
                fs::write(
                    dir.path().join("NOTICE"),
                    "fixture attribution\nTruck contributors\n",
                )
                .unwrap();
                let mut files = vec![
                    format!("{}_bg.wasm", spec.stem),
                    format!("{}.js", spec.stem),
                    format!("{}_bg.js", spec.stem),
                    format!("{}.d.ts", spec.stem),
                ];
                fs::write(dir.path().join("README.md"), "workspace guide\n").unwrap();
                fs::copy(dir.path().join("README.md"), pkg.join("README.md")).unwrap();
                if existing_license {
                    files.push("LICENSE-APACHE".to_owned());
                    files.push("NOTICE".to_owned());
                    fs::write(pkg.join("LICENSE-APACHE"), "fixture license\n").unwrap();
                    fs::write(pkg.join("NOTICE"), "stale attribution\n").unwrap();
                }
                let mut initial = json!({
                    "name": spec.name,
                    "version": "2026.1.0",
                    "files": files,
                    "module": format!("{}.js", spec.stem),
                });
                if existing_license {
                    initial["files"]
                        .as_array_mut()
                        .unwrap()
                        .push(json!("README.md"));
                }
                fs::write(
                    pkg.join("package.json"),
                    serde_json::to_vec(&initial).unwrap(),
                )
                .unwrap();
                fs::write(
                    pkg_node.join(format!("{}.js", spec.stem)),
                    "// node entry\n",
                )
                .unwrap();

                merge_at(&pkg, &pkg_node, &spec).unwrap();
                copy_package_metadata(dir.path(), &pkg).unwrap();
                assert!(!pkg.join("README.md").exists());
                assert_eq!(
                    fs::read_to_string(dir.path().join("README.md")).unwrap(),
                    "workspace guide\n"
                );
                let contract = fs::read(pkg.join("package.json")).unwrap();
                let parsed: serde_json::Value = serde_json::from_slice(&contract).unwrap();
                for required in [
                    "LICENSE-APACHE".to_owned(),
                    "NOTICE".to_owned(),
                    THIRD_PARTY.to_owned(),
                    spec.node_entry(),
                ] {
                    if !files.contains(&required) {
                        files.push(required);
                    }
                }
                assert_eq!(parsed["files"], json!(files));
                assert_eq!(
                    fs::read(pkg.join("NOTICE")).unwrap(),
                    fs::read(dir.path().join("NOTICE")).unwrap()
                );
                let mut metadata_errors = Vec::new();
                validate_package_metadata(dir.path(), &pkg, &mut metadata_errors);
                assert!(
                    metadata_errors.is_empty(),
                    "unexpected errors: {metadata_errors:?}"
                );
                let conditions = parsed["exports"]["."]
                    .as_object()
                    .unwrap()
                    .keys()
                    .map(String::as_str)
                    .collect::<Vec<_>>();
                assert_eq!(conditions, ["node", "import", "default"]);
                if let Some(before) = &incremental_contract {
                    assert_eq!(&contract, before, "{} clean versus incremental", spec.name);
                } else {
                    incremental_contract = Some(contract);
                }
            }
        }
    }

    #[test]
    fn merge_at_copies_and_patches_correctly() {
        let dir = tempfile::tempdir().unwrap();
        let pkg = dir.path().join("pkg");
        let pkg_node = dir.path().join("pkg-node");
        fs::create_dir_all(&pkg).unwrap();
        fs::create_dir_all(&pkg_node).unwrap();

        // Create mock package.json (as wasm-pack would generate)
        let initial = json!({
            "name": "remus-wasm",
            "version": "0.5.3",
            "files": ["remus_wasm_bg.wasm", "remus_wasm.js", "remus_wasm.d.ts"],
            "module": "remus_wasm.js"
        });
        fs::write(
            pkg.join("package.json"),
            serde_json::to_string_pretty(&initial).unwrap(),
        )
        .unwrap();

        // Create mock nodejs entry
        fs::write(pkg_node.join("remus_wasm.js"), "// node CJS entry").unwrap();

        merge_at(&pkg, &pkg_node, &KERNEL).unwrap();

        // .cjs file was created
        assert!(pkg.join("remus_wasm_node.cjs").exists());
        let content = fs::read_to_string(pkg.join("remus_wasm_node.cjs")).unwrap();
        assert_eq!(content, "// node CJS entry");

        // pkg-node was cleaned up
        assert!(!pkg_node.exists());

        // package.json was patched
        let result: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(pkg.join("package.json")).unwrap()).unwrap();
        assert_eq!(result["name"], "remus-wasm");
        assert_eq!(result["main"], "remus_wasm_node.cjs");
        assert_eq!(result["exports"]["."]["node"], "./remus_wasm_node.cjs");
    }

    #[test]
    fn kernel_entry_points_export_the_deprecated_class_alias_once() {
        let dir = tempfile::tempdir().unwrap();
        let entries = [
            (
                "remus_wasm.js",
                "export { RemusKernel } from \"./remus_wasm_bg.js\";",
            ),
            (
                "remus_wasm_node.cjs",
                "exports.RemusKernel = RemusKernel;\n",
            ),
            ("remus_wasm.d.ts", "export class RemusKernel {\n}\n"),
        ];
        for (file, text) in entries {
            fs::write(dir.path().join(file), text).unwrap();
        }

        append_class_aliases(dir.path(), &KERNEL).unwrap();
        let first = entries.map(|(file, _)| fs::read_to_string(dir.path().join(file)).unwrap());
        append_class_aliases(dir.path(), &KERNEL).unwrap();
        let second = entries.map(|(file, _)| fs::read_to_string(dir.path().join(file)).unwrap());
        assert_eq!(first, second, "a second merge must not duplicate the alias");

        assert!(first[0].ends_with(
            "export { RemusKernel } from \"./remus_wasm_bg.js\";\n\
             /** @deprecated Renamed to `RemusKernel`; this alias will be removed. */\n\
             export { RemusKernel as BrepKernel } from \"./remus_wasm_bg.js\";\n"
        ));
        assert!(first[1].ends_with("exports.BrepKernel = exports.RemusKernel;\n"));
        assert!(first[2].contains("export declare const BrepKernel: typeof RemusKernel;\n"));
        assert!(first[2].contains("export type BrepKernel = RemusKernel;\n"));
    }

    #[test]
    fn translator_entry_points_get_no_alias() {
        let dir = tempfile::tempdir().unwrap();
        append_class_aliases(dir.path(), &TRANSLATORS).unwrap();
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 0);
    }

    #[test]
    fn validation_refuses_a_missing_class_alias() {
        let dir = tempfile::tempdir().unwrap();
        fs::write(dir.path().join("remus_wasm.js"), "").unwrap();
        fs::write(dir.path().join("remus_wasm_node.cjs"), "").unwrap();
        fs::write(
            dir.path().join("remus_wasm.d.ts"),
            "export class RemusKernel {\n}\n",
        )
        .unwrap();
        append_class_aliases(dir.path(), &KERNEL).unwrap();
        fs::write(dir.path().join("remus_wasm_node.cjs"), "").unwrap();

        let err = validate_at(dir.path(), &KERNEL, b"fixture")
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("remus_wasm_node.cjs missing the deprecated 'BrepKernel' alias"),
            "got: {err}"
        );
        assert!(!err.contains("remus_wasm.js missing"), "got: {err}");
        assert!(!err.contains("remus_wasm.d.ts missing"), "got: {err}");
    }

    #[test]
    fn merge_at_fails_if_pkg_node_missing() {
        let dir = tempfile::tempdir().unwrap();
        let pkg = dir.path().join("pkg");
        let pkg_node = dir.path().join("pkg-node");
        fs::create_dir_all(&pkg).unwrap();
        // pkg_node intentionally not created

        let result = merge_at(&pkg, &pkg_node, &KERNEL);
        assert!(result.is_err());
        let err = result.unwrap_err().to_string();
        assert!(err.contains("nodejs build output not found"), "got: {err}");
    }
}
