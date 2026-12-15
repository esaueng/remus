# remus-kernel

The Rust facade for the Remus exact B-Rep modeling kernel. `Model` owns
the topology, operation policy, and evolution journal for a modeling session.

## Installation

Use `remus` as the dependency key and import name. The crates.io package
named `remus` belongs to an unrelated project.

For the **2026.2.2** Git snapshot, add this to `Cargo.toml`.

```toml
[dependencies]
remus = { package = "remus-kernel", git = "https://github.com/esaueng/remus", rev = "8f5a27161fd0a95d845eceae8b9aefde046bb383" }
```

Once **2026.2.19** is available on crates.io, you can use the registry
dependency instead.

```toml
[dependencies]
remus = { package = "remus-kernel", version = "=2026.2.19" }
```

## Cut a solid and export STEP

Save this as `src/main.rs` in your application and run `cargo run`.
The cylinder cuts a quarter-circle notch through the corner of the block.
The program prints the remaining volume of **5803.65 mm³** and stores the
STEP document in `step` as a string.

```rust
use remus::prelude::*;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut model = Model::new();
    let block = model.make_box(30.0, 20.0, 10.0)?;
    let cutter = model.make_cylinder(5.0, 15.0)?;
    let cut = model.cut(block, cutter)?;
    assert_eq!(cut.quality, BooleanQuality::Exact);

    let volume = model.volume(cut.solid, 0.1)?;
    let step = model.write_step(&[cut.solid])?;
    assert!(step.starts_with("ISO-10303-21;"));
    println!("{volume:.2} mm³");
    Ok(())
}
```

## Examples

The source checkout has three walkthroughs in `examples/`. The registry
archive includes `bracket` and `browser_parity`. Run `import_repair` in the
checkout because its STEP fixture stays there.

- `bracket` solves a constrained sketch, extrudes and fillets it, verifies the
  analytic volume and mesh, then writes STEP.
- `import_repair` handles typed STEP recovery diagnostics, validates or heals,
  then proves an exact boolean containment result.
- `browser_parity` replays the native equivalent of the committed WASM
  cross-drilled-shaft contract fixture.

From the Remus checkout, run `cargo run -p remus-kernel --example bracket`
or test all three with `cargo test -p remus-kernel --examples`.
