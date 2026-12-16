//! WASM contract tests for `sweepExact`, built the way OpenZCAD builds a
//! sweep: a circle profile from `makeCircleEdge` / `makeWire` /
//! `makeFaceFromWire`, a path of `makeLineEdge` and `makeCircleArc3d` edges.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{FRAC_PI_2, PI};

use crate::kernel::RemusKernel;

fn counts(kernel: &RemusKernel) -> [usize; 6] {
    let t = kernel.topo();
    [
        t.num_vertices(),
        t.num_edges(),
        t.num_wires(),
        t.num_faces(),
        t.num_shells(),
        t.num_solids(),
    ]
}

/// A radius-2 circle at the origin, square to +X.
fn profile(kernel: &mut RemusKernel) -> u32 {
    let edge = kernel
        .make_circle_edge(0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0)
        .unwrap();
    let wire = kernel.make_wire_impl(&[edge], true).unwrap();
    kernel.make_face_from_wire(wire).unwrap()
}

/// Line 20 along +X, a quarter arc of radius 10 turning to +Y, line 20.
fn bend(kernel: &mut RemusKernel) -> Vec<u32> {
    vec![
        kernel
            .make_line_edge(0.0, 0.0, 0.0, 20.0, 0.0, 0.0)
            .unwrap(),
        kernel
            .make_circle_arc_3d(
                20.0, 0.0, 0.0, 30.0, 10.0, 0.0, 20.0, 10.0, 0.0, 0.0, 0.0, 1.0,
            )
            .unwrap(),
        kernel
            .make_line_edge(30.0, 10.0, 0.0, 30.0, 30.0, 0.0)
            .unwrap(),
    ]
}

fn volume(kernel: &RemusKernel, solid: u32) -> f64 {
    let id = kernel.resolve_solid(solid).unwrap();
    remus_operations::measure::mass_properties(kernel.topo(), id)
        .unwrap()
        .mass
}

#[test]
fn sweep_exact_builds_the_exact_pipe_bend_directly_and_in_a_batch() {
    let exact = PI * 4.0 * (40.0 + 10.0 * FRAC_PI_2);

    let mut kernel = RemusKernel::new();
    let face = profile(&mut kernel);
    let path = bend(&mut kernel);
    let solid = kernel.sweep_exact_impl(face, &path).unwrap();
    let measured = volume(&kernel, solid);
    assert!(
        (measured - exact).abs() / exact < 1e-9,
        "{measured} vs {exact}"
    );

    let mut kernel = RemusKernel::new();
    let face = profile(&mut kernel);
    let path = bend(&mut kernel);
    let out: Vec<serde_json::Value> = serde_json::from_str(
        &kernel.execute_batch(
            &serde_json::json!([{"op": "sweepExact", "args": {"profile": face, "edges": path}}])
                .to_string(),
        ),
    )
    .unwrap();
    let solid = u32::try_from(out[0]["ok"].as_u64().expect("solid handle")).unwrap();
    let measured = volume(&kernel, solid);
    assert!(
        (measured - exact).abs() / exact < 1e-9,
        "{measured} vs {exact}"
    );
}

/// A line meeting an arc at a square corner: refused (a corner is mitred
/// only between straight runs), directly and in a batch, with the session
/// untouched.
#[test]
fn refused_sweep_exact_leaves_the_session_unchanged() {
    let mut kernel = RemusKernel::new();
    let face = profile(&mut kernel);
    let path = vec![
        kernel
            .make_line_edge(0.0, 0.0, 0.0, 10.0, 0.0, 0.0)
            .unwrap(),
        // From (10, 0) clockwise about +Z to (15, 5): it leaves along +Y.
        kernel
            .make_circle_arc_3d(
                10.0, 0.0, 0.0, 15.0, 5.0, 0.0, 15.0, 0.0, 0.0, 0.0, 0.0, -1.0,
            )
            .unwrap(),
    ];
    let before = counts(&kernel);
    let refused = kernel.sweep_exact_impl(face, &path);
    assert!(
        refused
            .as_ref()
            .is_err_and(|e| e.to_string().contains("next to an arc")),
        "{refused:?}"
    );
    assert_eq!(counts(&kernel), before);

    let out: Vec<serde_json::Value> = serde_json::from_str(
        &kernel.execute_batch(
            &serde_json::json!([{"op": "sweepExact", "args": {"profile": face, "edges": path}}])
                .to_string(),
        ),
    )
    .unwrap();
    assert!(out[0].get("error").is_some(), "{out:?}");
    assert_eq!(counts(&kernel), before);
}

/// A radius-0.1 tube along 10 units of +X, then back 10 units at a 178°
/// hairpin (past the former 175° limit): mitred exactly, directly and in a
/// batch.
#[test]
fn sweep_exact_mitres_a_hairpin_past_the_old_limit_directly_and_in_a_batch() {
    let exact = PI * 0.01 * 20.0;
    let turn = 178.0_f64.to_radians();
    let build = |kernel: &mut RemusKernel| -> (u32, Vec<u32>) {
        let edge = kernel
            .make_circle_edge(0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.1)
            .unwrap();
        let wire = kernel.make_wire_impl(&[edge], true).unwrap();
        let face = kernel.make_face_from_wire(wire).unwrap();
        let path = vec![
            kernel
                .make_line_edge(0.0, 0.0, 0.0, 10.0, 0.0, 0.0)
                .unwrap(),
            kernel
                .make_line_edge(
                    10.0,
                    0.0,
                    0.0,
                    10.0f64.mul_add(turn.cos(), 10.0),
                    10.0 * turn.sin(),
                    0.0,
                )
                .unwrap(),
        ];
        (face, path)
    };

    let mut kernel = RemusKernel::new();
    let (face, path) = build(&mut kernel);
    let solid = kernel.sweep_exact_impl(face, &path).unwrap();
    let measured = volume(&kernel, solid);
    assert!(
        (measured - exact).abs() / exact < 1e-9,
        "{measured} vs {exact}"
    );

    let mut kernel = RemusKernel::new();
    let (face, path) = build(&mut kernel);
    let out: Vec<serde_json::Value> = serde_json::from_str(
        &kernel.execute_batch(
            &serde_json::json!([{"op": "sweepExact", "args": {"profile": face, "edges": path}}])
                .to_string(),
        ),
    )
    .unwrap();
    let solid = u32::try_from(out[0]["ok"].as_u64().expect("solid handle")).unwrap();
    let measured = volume(&kernel, solid);
    assert!(
        (measured - exact).abs() / exact < 1e-9,
        "{measured} vs {exact}"
    );
}

/// `sweepExactWithOptions`: a radius-2 circle along 10 units of +X, scaled
/// to 1.5 and turned a quarter turn, is the exact cone frustum, directly and
/// in a batch; with no options it is `sweepExact`.
#[test]
fn sweep_exact_with_options_scales_and_turns_directly_and_in_a_batch() {
    let frustum = PI * 4.0 * 10.0 * 1.5f64.mul_add(1.5, 2.5) / 3.0;
    let build = |kernel: &mut RemusKernel| -> (u32, Vec<u32>) {
        let face = profile(kernel);
        let path = vec![
            kernel
                .make_line_edge(0.0, 0.0, 0.0, 10.0, 0.0, 0.0)
                .unwrap(),
        ];
        (face, path)
    };
    let options = super::operations::parse_exact_sweep_options(&serde_json::json!({
        "twist": FRAC_PI_2,
        "endScale": 1.5,
    }))
    .unwrap();

    let mut kernel = RemusKernel::new();
    let (face, path) = build(&mut kernel);
    let solid = kernel
        .sweep_exact_with_options_impl(face, &path, &options)
        .unwrap();
    let measured = volume(&kernel, solid);
    assert!(
        (measured - frustum).abs() / frustum < 1e-9,
        "{measured} vs {frustum}"
    );

    let mut kernel = RemusKernel::new();
    let (face, path) = build(&mut kernel);
    let out: Vec<serde_json::Value> = serde_json::from_str(
        &kernel.execute_batch(
            &serde_json::json!([{
                "op": "sweepExactWithOptions",
                "args": {"profile": face, "edges": path, "options": {"endScale": 1.5, "twist": FRAC_PI_2}}
            }, {
                "op": "sweepExactWithOptions",
                "args": {"profile": face, "edges": path}
            }])
            .to_string(),
        ),
    )
    .unwrap();
    let scaled = u32::try_from(out[0]["ok"].as_u64().expect("solid handle")).unwrap();
    let measured = volume(&kernel, scaled);
    assert!(
        (measured - frustum).abs() / frustum < 1e-9,
        "{measured} vs {frustum}"
    );
    let plain = u32::try_from(out[1]["ok"].as_u64().expect("solid handle")).unwrap();
    let cylinder = PI * 4.0 * 10.0;
    let measured = volume(&kernel, plain);
    assert!(
        (measured - cylinder).abs() / cylinder < 1e-9,
        "{measured} vs {cylinder}"
    );
}

/// An unknown option or a non-number is refused before anything is built,
/// so a kernel never silently ignores an option it cannot build; a twist
/// along a bend is refused with the session unchanged.
#[test]
fn sweep_exact_with_options_refuses_unknown_options_and_bends() {
    for (options, phrase) in [
        (
            serde_json::json!({"twist": 1.0, "posture": "parallel"}),
            "unknown option",
        ),
        (
            serde_json::json!({"orientation": "sideways"}),
            "must be \"normal\" or \"parallel\"",
        ),
        (serde_json::json!({"twist": "a lot"}), "must be a number"),
        (serde_json::json!([1.0]), "must be an object"),
    ] {
        let refused = super::operations::parse_exact_sweep_options(&options);
        assert!(
            refused.as_ref().is_err_and(|e| e.contains(phrase)),
            "{options}: {refused:?}"
        );
    }

    let mut kernel = RemusKernel::new();
    let face = profile(&mut kernel);
    let path = bend(&mut kernel);
    let before = counts(&kernel);
    let out: Vec<serde_json::Value> = serde_json::from_str(
        &kernel.execute_batch(
            &serde_json::json!([{
                "op": "sweepExactWithOptions",
                "args": {"profile": face, "edges": path, "options": {"twist": 1.0}}
            }, {
                "op": "sweepExactWithOptions",
                "args": {"profile": face, "edges": path, "options": {"bogus": 1.0}}
            }])
            .to_string(),
        ),
    )
    .unwrap();
    let error = out[0]["error"].to_string();
    assert!(error.contains("only along a straight path"), "{out:?}");
    assert!(
        out[1]["error"].to_string().contains("unknown option"),
        "{out:?}"
    );
    assert_eq!(counts(&kernel), before);
}

/// `"orientation": "parallel"`: the radius-2 disc square to +X, translated
/// unturned through a 45° corner (a mitred sweep would turn it), is the
/// disc's area times the 20-unit rise along +X.
#[test]
fn sweep_exact_with_options_keeps_the_profile_parallel_through_a_corner() {
    let mut kernel = RemusKernel::new();
    let face = profile(&mut kernel);
    let path = vec![
        kernel
            .make_line_edge(0.0, 0.0, 0.0, 10.0, 0.0, 0.0)
            .unwrap(),
        kernel
            .make_line_edge(10.0, 0.0, 0.0, 20.0, 10.0, 0.0)
            .unwrap(),
    ];
    let out: Vec<serde_json::Value> = serde_json::from_str(
        &kernel.execute_batch(
            &serde_json::json!([{
                "op": "sweepExactWithOptions",
                "args": {"profile": face, "edges": path, "options": {"orientation": "parallel"}}
            }])
            .to_string(),
        ),
    )
    .unwrap();
    let solid = u32::try_from(out[0]["ok"].as_u64().expect("solid handle")).unwrap();
    let exact = PI * 4.0 * 20.0;
    let measured = volume(&kernel, solid);
    assert!(
        (measured - exact).abs() / exact < 1e-9,
        "{measured} vs {exact}"
    );
}

/// `"corner": "round"` with `cornerRadius`: the radius-2 tube along an L of
/// two 20-unit runs, its corner replaced by a radius-5 quarter arc, is π r²
/// times the rounded centre line; a radius alone, or a round corner without
/// one, is refused before anything is built.
#[test]
fn sweep_exact_with_options_rounds_a_corner() {
    let mut kernel = RemusKernel::new();
    let face = profile(&mut kernel);
    let path = vec![
        kernel
            .make_line_edge(0.0, 0.0, 0.0, 20.0, 0.0, 0.0)
            .unwrap(),
        kernel
            .make_line_edge(20.0, 0.0, 0.0, 20.0, 20.0, 0.0)
            .unwrap(),
    ];
    let options = super::operations::parse_exact_sweep_options(&serde_json::json!({
        "corner": "round",
        "cornerRadius": 5.0,
    }))
    .unwrap();
    let solid = kernel
        .sweep_exact_with_options_impl(face, &path, &options)
        .unwrap();
    let exact = PI * 4.0 * (30.0 + 5.0 * FRAC_PI_2);
    let measured = volume(&kernel, solid);
    assert!(
        (measured - exact).abs() / exact < 1e-9,
        "{measured} vs {exact}"
    );
    for (options, phrase) in [
        (
            serde_json::json!({"corner": "round"}),
            "needs \"cornerRadius\"",
        ),
        (serde_json::json!({"cornerRadius": 2.0}), "needs \"corner\""),
        (serde_json::json!({"corner": "bevel"}), "\"mitre\" or"),
    ] {
        let refused = super::operations::parse_exact_sweep_options(&options);
        assert!(
            refused.as_ref().is_err_and(|e| e.contains(phrase)),
            "{options}: {refused:?}"
        );
    }
}

/// `"position"`: the radius-2 disc at the origin square to +X, on a path
/// from x = −10 to x = 10, sweeps both ways from where the path crosses it
/// (`"auto"`), the whole path; an unknown position is refused.
#[test]
fn sweep_exact_with_options_sweeps_both_ways_from_the_profile() {
    let mut kernel = RemusKernel::new();
    let face = profile(&mut kernel);
    let path = vec![
        kernel
            .make_line_edge(-10.0, 0.0, 0.0, 10.0, 0.0, 0.0)
            .unwrap(),
    ];
    let options =
        super::operations::parse_exact_sweep_options(&serde_json::json!({"position": "auto"}))
            .unwrap();
    let solid = kernel
        .sweep_exact_with_options_impl(face, &path, &options)
        .unwrap();
    let exact = PI * 4.0 * 20.0;
    let measured = volume(&kernel, solid);
    assert!(
        (measured - exact).abs() / exact < 1e-9,
        "{measured} vs {exact}"
    );
    let refused =
        super::operations::parse_exact_sweep_options(&serde_json::json!({"position": "middle"}));
    assert!(
        refused
            .as_ref()
            .is_err_and(|e| e.contains("\"closestEndpoint\"")),
        "{refused:?}"
    );
}

/// The issue's section (#2033): a radius-3 disc, bored 1.8 when `bore`,
/// at (20, 0, 0) square to +Y.
fn ring_section(kernel: &mut RemusKernel, bore: bool) -> u32 {
    let outer = kernel
        .make_circle_edge(20.0, 0.0, 0.0, 0.0, 1.0, 0.0, 3.0)
        .unwrap();
    let outer = kernel.make_wire_impl(&[outer], true).unwrap();
    if !bore {
        return kernel.make_face_from_wire(outer).unwrap();
    }
    let inner = kernel
        .make_circle_edge(20.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.8)
        .unwrap();
    let inner = kernel.make_wire_impl(&[inner], true).unwrap();
    kernel.make_face_from_wires_impl(outer, &[inner]).unwrap()
}

/// A disc and a tube swept round a whole radius-20 circle (#2033): the public
/// `volume()` reads Pappus (3553.057584 and 2273.956854), directly and in a
/// batch, where it read 0; the tube's bore is the solid's one cavity.
#[test]
fn sweep_exact_rings_read_pappus_through_volume_directly_and_in_a_batch() {
    for (bore, exact) in [(false, 3_553.057_584), (true, 2_273.956_854)] {
        let mut kernel = RemusKernel::new();
        let face = ring_section(&mut kernel, bore);
        let path = kernel
            .make_circle_edge(0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 20.0)
            .unwrap();
        let solid = kernel.sweep_exact_impl(face, &[path]).unwrap();
        let id = kernel.resolve_solid(solid).unwrap();
        assert_eq!(
            kernel.topo().solid(id).unwrap().inner_shells().len(),
            usize::from(bore)
        );
        for deflection in [0.5, 0.1, 0.01] {
            let read = kernel.volume(solid, deflection).unwrap();
            assert!(
                (read - exact).abs() < 1e-6,
                "bore {bore}: {read} vs {exact}"
            );
        }

        let mut kernel = RemusKernel::new();
        let face = ring_section(&mut kernel, bore);
        let path = kernel
            .make_circle_edge(0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 20.0)
            .unwrap();
        let batch = |kernel: &mut RemusKernel, ops: serde_json::Value| -> serde_json::Value {
            let out: Vec<serde_json::Value> =
                serde_json::from_str(&kernel.execute_batch(&ops.to_string())).unwrap();
            out[0]["ok"].clone()
        };
        let swept = batch(
            &mut kernel,
            serde_json::json!([{"op": "sweepExact", "args": {"profile": face, "edges": [path]}}]),
        );
        let solid = swept.as_u64().expect("solid handle");
        let read = batch(
            &mut kernel,
            serde_json::json!([{"op": "volume", "args": {"solid": solid, "deflection": 0.1}}]),
        );
        let read = read.as_f64().expect("volume");
        assert!(
            (read - exact).abs() < 1e-6,
            "bore {bore}: {read} vs {exact}"
        );
    }
}

/// The tube swept round arcs short of a whole turn: 359° read 0.00016 (and
/// 2.1) instead of 2267.64. Built with `makeCircleArc3d`, as OpenZCAD does.
#[test]
fn sweep_exact_hollow_arcs_read_pappus_through_volume() {
    for degrees in [359.0_f64, 270.0, 180.0] {
        let mut kernel = RemusKernel::new();
        let face = ring_section(&mut kernel, true);
        let (s, c) = degrees.to_radians().sin_cos();
        let path = kernel
            .make_circle_arc_3d(
                20.0,
                0.0,
                0.0,
                20.0 * c,
                20.0 * s,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                1.0,
            )
            .unwrap();
        let solid = kernel.sweep_exact_impl(face, &[path]).unwrap();
        let exact = PI * 1.8f64.mul_add(-1.8, 9.0) * 20.0 * degrees.to_radians();
        let read = kernel.volume(solid, 0.1).unwrap();
        assert!(
            (read - exact).abs() / exact < 1e-9,
            "{degrees}°: {read} vs {exact}"
        );
    }
}

/// A disc of radius `outer` at `(x, 0, 0)` square to +Y, bored `inner` when
/// given. (The holed-face binding refuses a bore far from the origin, its
/// boundary-touch tolerance growing with the distance, so the far cases
/// below sweep a disc.)
fn section_at(kernel: &mut RemusKernel, x: f64, outer: f64, inner: Option<f64>) -> u32 {
    let rim = kernel
        .make_circle_edge(x, 0.0, 0.0, 0.0, 1.0, 0.0, outer)
        .unwrap();
    let rim = kernel.make_wire_impl(&[rim], true).unwrap();
    let Some(inner) = inner else {
        return kernel.make_face_from_wire(rim).unwrap();
    };
    let hole = kernel
        .make_circle_edge(x, 0.0, 0.0, 0.0, 1.0, 0.0, inner)
        .unwrap();
    let hole = kernel.make_wire_impl(&[hole], true).unwrap();
    kernel.make_face_from_wires_impl(rim, &[hole]).unwrap()
}

/// An arc about `(cx, 0, 0)` counter-clockwise about +Z between two points.
fn arc_about(kernel: &mut RemusKernel, cx: f64, from: (f64, f64), to: (f64, f64)) -> u32 {
    kernel
        .make_circle_arc_3d(
            from.0, from.1, 0.0, to.0, to.1, 0.0, cx, 0.0, 0.0, 0.0, 0.0, 1.0,
        )
        .unwrap()
}

/// Review of #2423: a ring of two half turns whose second stops 5e-7 short
/// reads Pappus through `volume()`: the tube at the origin (it read
/// 1136.978427, half of 2273.956854), its bore a cavity, and the disc 1e8
/// out (100 km in millimetres).
#[test]
fn sweep_exact_ring_closed_a_hair_short_reads_pappus_through_volume() {
    for (x, bore, exact) in [(0.0, Some(1.8), 2_273.956_854), (1e8, None, 3_553.057_584)] {
        let mut kernel = RemusKernel::new();
        let face = section_at(&mut kernel, x + 20.0, 3.0, bore);
        let shy = 5e-7_f64 / 20.0;
        let first = arc_about(&mut kernel, x, (x + 20.0, 0.0), (x - 20.0, 0.0));
        let second = arc_about(
            &mut kernel,
            x,
            (x - 20.0, 0.0),
            (x + 20.0 * shy.cos(), -20.0 * shy.sin()),
        );
        let solid = kernel.sweep_exact_impl(face, &[first, second]).unwrap();
        let id = kernel.resolve_solid(solid).unwrap();
        assert_eq!(
            kernel.topo().solid(id).unwrap().inner_shells().len(),
            usize::from(bore.is_some())
        );
        let read = kernel.volume(solid, 0.1).unwrap();
        assert!((read - exact).abs() < 1e-6, "at {x}: {read} vs {exact}");
    }
}

/// Review of #2423: a short band of a long torus, the review's 1/0.5 annulus
/// swept 9e-10 of a turn round a radius-1e7 arc (0.009 long), reads Pappus,
/// 0.0212057504, through `volume()` (it read 0.0070685835). The arc's centre
/// stands 1e7 behind the profile, so the bore is built at the origin.
#[test]
fn sweep_exact_short_band_of_a_long_torus_reads_pappus_through_volume() {
    let (radius, turn) = (1e7, 9e-10_f64);
    let mut kernel = RemusKernel::new();
    let face = section_at(&mut kernel, 0.0, 1.0, Some(0.5));
    let path = arc_about(
        &mut kernel,
        -radius,
        (0.0, 0.0),
        (radius.mul_add(turn.cos(), -radius), radius * turn.sin()),
    );
    let solid = kernel.sweep_exact_impl(face, &[path]).unwrap();
    let exact = PI * 0.75 * radius * turn;
    assert!((exact - 0.021_205_750_4).abs() < 1e-10);
    let read = kernel.volume(solid, 0.01).unwrap();
    assert!((read - exact).abs() / exact < 1e-6, "{read} vs {exact}");
}

/// Review of #2423 (scoped recheck): two half turns running 5e-7 past each
/// other (the second ending 2.5e-8 of a turn past the first's start) are
/// refused directly and in a batch, with the path given either way round and
/// the session unchanged: the tube at the origin, the disc 1e8 out (100 km in
/// millimetres). They were built as a capless ring.
#[test]
fn sweep_exact_halves_that_run_past_each_other_are_refused() {
    for (x, bore) in [(0.0, Some(1.8)), (1e8, None)] {
        for reversed in [false, true] {
            let mut kernel = RemusKernel::new();
            let face = section_at(&mut kernel, x + 20.0, 3.0, bore);
            let past = 5e-7_f64 / 20.0;
            let first = arc_about(&mut kernel, x, (x + 20.0, 0.0), (x - 20.0, 0.0));
            let second = arc_about(
                &mut kernel,
                x,
                (x - 20.0, 0.0),
                (x + 20.0 * past.cos(), 20.0 * past.sin()),
            );
            let path = if reversed {
                vec![second, first]
            } else {
                vec![first, second]
            };
            let before = counts(&kernel);
            let refused = kernel.sweep_exact_impl(face, &path);
            assert!(
                refused
                    .as_ref()
                    .is_err_and(|e| e.to_string().contains("runs back over itself")),
                "at {x}, reversed {reversed}: {refused:?}"
            );
            assert_eq!(counts(&kernel), before);
            let out: Vec<serde_json::Value> = serde_json::from_str(
                &kernel.execute_batch(
                    &serde_json::json!([{"op": "sweepExact", "args": {"profile": face, "edges": path}}])
                        .to_string(),
                ),
            )
            .unwrap();
            assert!(
                out[0]["error"]
                    .as_str()
                    .is_some_and(|e| e.contains("runs back over itself")),
                "{out:?}"
            );
            assert_eq!(counts(&kernel), before);
        }
    }
}

/// Review of #2423 (scoped recheck): a radius-1 disc along (0, 0) → (20, 0)
/// → (20, 10.0000002) → (40, 10.0000002) rounded at radius 5 keeps the 2e-7
/// run between its rounds, 1e8 out along x (100 km in millimetres) as at the
/// origin, with its edges either way round, directly and in a batch:
/// `π (30 + 5π + 2e-7)` through `volume()`. It was refused 1e8 out.
#[test]
fn sweep_exact_with_options_keeps_a_2e_7_run_between_rounds_far_out() {
    let exact = PI * (30.0 + 5.0 * PI + 2e-7);
    let rise = 10.000_000_2;
    for x in [0.0, 1e8] {
        for reversed in [false, true] {
            let label = format!("at {x}, reversed {reversed}");
            let build = |kernel: &mut RemusKernel| -> (u32, Vec<u32>) {
                let edge = kernel
                    .make_circle_edge(x, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0)
                    .unwrap();
                let wire = kernel.make_wire_impl(&[edge], true).unwrap();
                let face = kernel.make_face_from_wire(wire).unwrap();
                let mut path = vec![
                    kernel
                        .make_line_edge(x, 0.0, 0.0, x + 20.0, 0.0, 0.0)
                        .unwrap(),
                    kernel
                        .make_line_edge(x + 20.0, 0.0, 0.0, x + 20.0, rise, 0.0)
                        .unwrap(),
                    kernel
                        .make_line_edge(x + 20.0, rise, 0.0, x + 40.0, rise, 0.0)
                        .unwrap(),
                ];
                if reversed {
                    path.reverse();
                }
                (face, path)
            };
            let options = super::operations::parse_exact_sweep_options(&serde_json::json!({
                "corner": "round",
                "cornerRadius": 5.0,
            }))
            .unwrap();
            let mut kernel = RemusKernel::new();
            let (face, path) = build(&mut kernel);
            let solid = kernel
                .sweep_exact_with_options_impl(face, &path, &options)
                .unwrap();
            let read = kernel.volume(solid, 0.05).unwrap();
            assert!(
                (read - exact).abs() / exact < 1e-9,
                "{label}: {read} vs {exact}"
            );

            let mut kernel = RemusKernel::new();
            let (face, path) = build(&mut kernel);
            let out: Vec<serde_json::Value> = serde_json::from_str(
                &kernel.execute_batch(
                    &serde_json::json!([{
                        "op": "sweepExactWithOptions",
                        "args": {
                            "profile": face,
                            "edges": path,
                            "options": {"corner": "round", "cornerRadius": 5.0}
                        }
                    }])
                    .to_string(),
                ),
            )
            .unwrap();
            let solid = u32::try_from(out[0]["ok"].as_u64().expect("solid handle")).unwrap();
            let read = kernel.volume(solid, 0.05).unwrap();
            assert!(
                (read - exact).abs() / exact < 1e-9,
                "{label}: {read} vs {exact}"
            );
        }
    }
}

/// `sweepExact` refused directly and in a batch with the session unchanged,
/// the reason containing `expect`.
fn assert_refused(kernel: &mut RemusKernel, op: serde_json::Value, expect: &str, label: &str) {
    let before = counts(kernel);
    let out: Vec<serde_json::Value> =
        serde_json::from_str(&kernel.execute_batch(&serde_json::json!([op]).to_string())).unwrap();
    assert!(
        out[0]["error"].as_str().is_some_and(|e| e.contains(expect)),
        "{label}: {out:?}"
    );
    assert_eq!(counts(kernel), before, "{label}");
}

/// Second scoped recheck of #2423: a radius-1 disc centred 1e11 out along x,
/// square to x, swept along a 2.5e-6 run at the origin places both sections
/// on one plane (the run is below the rounding of x there). It was built as
/// a zero-volume body; it is refused directly and in a batch with the
/// session unchanged. At the origin the same run reads `π × 2.5e-6` through
/// `volume()`.
#[test]
fn sweep_exact_refuses_a_run_whose_sections_round_onto_one_plane() {
    let run = 2.5e-6;
    for x in [1e11, 0.0] {
        let mut kernel = RemusKernel::new();
        let edge = kernel
            .make_circle_edge(x, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0)
            .unwrap();
        let wire = kernel.make_wire_impl(&[edge], true).unwrap();
        let face = kernel.make_face_from_wire(wire).unwrap();
        let path = kernel.make_line_edge(0.0, 0.0, 0.0, run, 0.0, 0.0).unwrap();
        if x == 0.0 {
            let solid = kernel.sweep_exact_impl(face, &[path]).unwrap();
            let read = kernel.volume(solid, 0.05).unwrap();
            let exact = PI * run;
            assert!((read - exact).abs() / exact < 1e-9, "{read} vs {exact}");
            continue;
        }
        let before = counts(&kernel);
        let refused = kernel.sweep_exact_impl(face, &[path]);
        let expect = "does not cross the sweep profile's plane";
        assert!(
            refused
                .as_ref()
                .is_err_and(|e| e.to_string().contains(expect)),
            "{refused:?}"
        );
        assert_eq!(counts(&kernel), before);
        let op =
            serde_json::json!({"op": "sweepExact", "args": {"profile": face, "edges": [path]}});
        assert_refused(&mut kernel, op, expect, "batch");
    }
}

/// Third recheck of #2423: the radius-1 disc centred 1e11 out, swept along
/// runs whose sections stand apart there. x steps by `2⁻¹⁶` at 1e11, and a
/// 1/8192 run is eight steps: it was refused by an allowance of sixteen
/// roundings of x. Runs of one step and 1/8192 are built directly and in a
/// batch at `π × run` through `volume()`, either way along x; half a step
/// rounds both sections onto one plane and is refused directly and in a
/// batch with the session unchanged.
#[test]
fn sweep_exact_keeps_a_far_run_its_sections_stand_apart() {
    let step = 2.0_f64.powi(-16);
    for x in [1e11, -1e11] {
        for run in [0.5 * step, step, 1.0 / 8192.0, -1.0 / 8192.0] {
            let label = format!("disc at {x}, run {run}");
            let build = |kernel: &mut RemusKernel| -> (u32, u32) {
                let edge = kernel
                    .make_circle_edge(x, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0)
                    .unwrap();
                let wire = kernel.make_wire_impl(&[edge], true).unwrap();
                let face = kernel.make_face_from_wire(wire).unwrap();
                let path = kernel.make_line_edge(0.0, 0.0, 0.0, run, 0.0, 0.0).unwrap();
                (face, path)
            };
            let mut kernel = RemusKernel::new();
            let (face, path) = build(&mut kernel);
            let op =
                serde_json::json!({"op": "sweepExact", "args": {"profile": face, "edges": [path]}});
            if run.abs() < step {
                let before = counts(&kernel);
                let refused = kernel.sweep_exact_impl(face, &[path]);
                let expect = "does not cross the sweep profile's plane";
                assert!(
                    refused
                        .as_ref()
                        .is_err_and(|e| e.to_string().contains(expect)),
                    "{label}: {refused:?}"
                );
                assert_eq!(counts(&kernel), before, "{label}");
                assert_refused(&mut kernel, op, expect, &label);
                continue;
            }
            let exact = PI * run.abs();
            let solid = kernel.sweep_exact_impl(face, &[path]).unwrap();
            let read = kernel.volume(solid, 0.05).unwrap();
            assert!(
                (read - exact).abs() / exact < 1e-9,
                "{label}: {read} vs {exact}"
            );
            for deflection in [0.05, 0.01] {
                assert_eq!(
                    mesh_defects(&kernel, solid, deflection),
                    (0, 0),
                    "{label} at {deflection}"
                );
            }
            let mut batched = RemusKernel::new();
            let (face, path) = build(&mut batched);
            let op =
                serde_json::json!({"op": "sweepExact", "args": {"profile": face, "edges": [path]}});
            let out: Vec<serde_json::Value> =
                serde_json::from_str(&batched.execute_batch(&serde_json::json!([op]).to_string()))
                    .unwrap();
            let solid = u32::try_from(out[0]["ok"].as_u64().expect("solid handle")).unwrap();
            let read = batched.volume(solid, 0.05).unwrap();
            assert!(
                (read - exact).abs() / exact < 1e-9,
                "batch {label}: {read} vs {exact}"
            );
        }
    }
}

/// Fourth recheck of #2423: a radius-1 disc centred 1e11 out along x on the
/// normal `(1, 1, 0) / √2`, swept along `(d, −d, 0)` with `d = 0.9 · 2⁻¹⁶`,
/// moves along its own plane; its placed sections stood `1.1e-6` apart
/// across it and a non-manifold body was built. Refused directly and in a
/// batch with the session unchanged, the run either way.
#[test]
fn sweep_exact_refuses_a_far_run_along_a_tilted_profile() {
    let d = 0.9 * 2.0_f64.powi(-16);
    let s = std::f64::consts::FRAC_1_SQRT_2;
    for sense in [1.0, -1.0] {
        let label = format!("run {}", sense * d);
        let mut kernel = RemusKernel::new();
        let edge = kernel
            .make_circle_edge(1e11, 0.0, 0.0, s, s, 0.0, 1.0)
            .unwrap();
        let wire = kernel.make_wire_impl(&[edge], true).unwrap();
        let face = kernel.make_face_from_wire(wire).unwrap();
        let path = kernel
            .make_line_edge(0.0, 0.0, 0.0, sense * d, -sense * d, 0.0)
            .unwrap();
        let before = counts(&kernel);
        let refused = kernel.sweep_exact_impl(face, &[path]);
        let expect = "does not cross the sweep profile's plane";
        assert!(
            refused
                .as_ref()
                .is_err_and(|e| e.to_string().contains(expect)),
            "{label}: {refused:?}"
        );
        assert_eq!(counts(&kernel), before, "{label}");
        let op =
            serde_json::json!({"op": "sweepExact", "args": {"profile": face, "edges": [path]}});
        assert_refused(&mut kernel, op, expect, &label);
    }
}

/// Fourth recheck of #2423: the R20 halves about `(0, 2e8, 0)`, the disc at
/// `(20, 2e8, 0)`, the second half cut at its middle and running 1.75e-6
/// past the first's start (just past the join, so the path is open): the
/// open path's turn took rounding slack per arc and the tube was built
/// through itself. Refused directly and in a batch, the path either way
/// round, with the session unchanged.
#[test]
fn sweep_exact_refuses_open_halves_running_past_their_start() {
    let y = 2e8;
    let past = 1.75e-6_f64 / 20.0;
    for reversed in [false, true] {
        let label = format!("reversed {reversed}");
        let mut kernel = RemusKernel::new();
        let rim = kernel
            .make_circle_edge(20.0, y, 0.0, 0.0, 1.0, 0.0, 3.0)
            .unwrap();
        let rim = kernel.make_wire_impl(&[rim], true).unwrap();
        let face = kernel.make_face_from_wire(rim).unwrap();
        let arc = |kernel: &mut RemusKernel, from: (f64, f64), to: (f64, f64)| {
            kernel
                .make_circle_arc_3d(
                    from.0, from.1, 0.0, to.0, to.1, 0.0, 0.0, y, 0.0, 0.0, 0.0, 1.0,
                )
                .unwrap()
        };
        let mut path = vec![
            arc(&mut kernel, (20.0, y), (-20.0, y)),
            arc(&mut kernel, (-20.0, y), (0.0, y - 20.0)),
            arc(
                &mut kernel,
                (0.0, y - 20.0),
                (20.0 * past.cos(), y + 20.0 * past.sin()),
            ),
        ];
        if reversed {
            path.reverse();
        }
        let before = counts(&kernel);
        let refused = kernel.sweep_exact_impl(face, &path);
        let expect = "turns more than once";
        assert!(
            refused
                .as_ref()
                .is_err_and(|e| e.to_string().contains(expect)),
            "{label}: {refused:?}"
        );
        assert_eq!(counts(&kernel), before, "{label}");
        let op = serde_json::json!({"op": "sweepExact", "args": {"profile": face, "edges": path}});
        assert_refused(&mut kernel, op, expect, &label);
    }
}

/// Second scoped recheck of #2423: the R20 ring's two half turns about
/// `(0, 2e8, 0)` (200 km in millimetres), the disc at `(20, 2e8, 0)`. Running
/// 5e-7 past each other (the second ending 2.5e-8 of a turn past the first's
/// start) they are refused directly and in a batch, the path either way
/// round, with the session unchanged: sixteen roundings of y there (7.1e-7)
/// hid the overlap and the ring was built. Meeting exactly, they read Pappus,
/// 3553.057584, through `volume()`. Third recheck: 5e-7 short (within the
/// join) they ring at Pappus in either order, and 1.75e-6 short they stay
/// open at their own turn, directly and in a batch. These are controls:
/// arcs from `makeCircleArc3d` read right here before the fix as well; the
/// orders that were refused or read half their volume are the native
/// `ring_tests::halves_2e8_out_along_their_joints_are_ringed_or_left_open`.
#[test]
fn sweep_exact_halves_2e8_out_along_their_joints() {
    let y = 2e8;
    for past in [5e-7_f64 / 20.0, 0.0, -5e-7 / 20.0, -1.75e-6 / 20.0] {
        for reversed in [false, true] {
            let label = format!("{past} past, reversed {reversed}");
            let mut kernel = RemusKernel::new();
            let rim = kernel
                .make_circle_edge(20.0, y, 0.0, 0.0, 1.0, 0.0, 3.0)
                .unwrap();
            let rim = kernel.make_wire_impl(&[rim], true).unwrap();
            let face = kernel.make_face_from_wire(rim).unwrap();
            let arc = |kernel: &mut RemusKernel, from: (f64, f64), to: (f64, f64)| {
                kernel
                    .make_circle_arc_3d(
                        from.0, from.1, 0.0, to.0, to.1, 0.0, 0.0, y, 0.0, 0.0, 0.0, 1.0,
                    )
                    .unwrap()
            };
            let first = arc(&mut kernel, (20.0, y), (-20.0, y));
            let second = arc(
                &mut kernel,
                (-20.0, y),
                (20.0 * past.cos(), y + 20.0 * past.sin()),
            );
            let path = if reversed {
                vec![second, first]
            } else {
                vec![first, second]
            };
            if past <= 0.0 {
                // Within the join the ring closes at a whole turn.
                let turn = if past * 20.0 > -1e-6 {
                    2.0 * PI
                } else {
                    2.0f64.mul_add(PI, past)
                };
                let exact = 9.0 * PI * 20.0 * turn;
                let op = serde_json::json!({
                    "op": "sweepExact", "args": {"profile": face, "edges": path.clone()}
                });
                let solid = kernel.sweep_exact_impl(face, &path).unwrap();
                let read = kernel.volume(solid, 0.1).unwrap();
                assert!(
                    (read - exact).abs() / exact < 1e-9,
                    "{label}: {read} vs {exact}"
                );
                let out: Vec<serde_json::Value> = serde_json::from_str(
                    &kernel.execute_batch(&serde_json::json!([op]).to_string()),
                )
                .unwrap();
                let solid = u32::try_from(out[0]["ok"].as_u64().expect("solid handle")).unwrap();
                let read = kernel.volume(solid, 0.1).unwrap();
                assert!(
                    (read - exact).abs() / exact < 1e-9,
                    "batch {label}: {read} vs {exact}"
                );
                continue;
            }
            let before = counts(&kernel);
            let refused = kernel.sweep_exact_impl(face, &path);
            assert!(
                refused
                    .as_ref()
                    .is_err_and(|e| e.to_string().contains("runs back over itself")),
                "{label}: {refused:?}"
            );
            assert_eq!(counts(&kernel), before, "{label}");
            let op =
                serde_json::json!({"op": "sweepExact", "args": {"profile": face, "edges": path}});
            assert_refused(&mut kernel, op, "runs back over itself", &label);
        }
    }
}

/// `(open, non-manifold)` edges of the solid's display mesh at `deflection`.
fn mesh_defects(kernel: &RemusKernel, solid: u32, deflection: f64) -> (usize, usize) {
    let id = kernel.resolve_solid(solid).unwrap();
    let mesh =
        remus_operations::tessellate::tessellate_solid(kernel.topo(), id, deflection).unwrap();
    let mut uses = std::collections::BTreeMap::<(u32, u32), u32>::new();
    for t in mesh.indices.chunks(3) {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    (
        uses.values().filter(|&&c| c == 1).count(),
        uses.values().filter(|&&c| c > 2).count(),
    )
}

/// Third recheck of #2423: a radius-1 disc tilted off the path keeps the run
/// between its R5 rounds as a square one does. On the normal
/// `normalize(1, 5e-7, 0)` a 2e-7 run (rise 10.0000002) meshed with 18 open
/// edges at deflection 0.05 and 12 at 0.01, and the next round refused it;
/// on `normalize(1, 0.25, 0)` a 1e-3 run (rise 10.001) was refused 1e8 out.
/// Both tilts, along rises of 10, 10.0000002 and 10.001, at the origin and
/// ±1e8 out, the edges either way round, are built directly and in a batch,
/// closed and manifold at both deflections, the batch's mass the direct
/// one's, at `π cos θ (30 + 5π + run)` through `volume()` to 1e-9 at the
/// origin; far out `mass_properties` holds it to 2e-9 and `volume()` to 1e-3
/// (it reads fitted faces 1e8 out about 3.5e-4 low, as it reads the same
/// body built at the origin and moved there).
#[test]
fn sweep_exact_with_options_keeps_a_tilted_run_between_rounds() {
    for tilt in [0.25_f64, 5e-7] {
        let norm = tilt.mul_add(tilt, 1.0).sqrt();
        let (nx, ny) = (1.0 / norm, tilt / norm);
        for x in [0.0, 1e8, -1e8] {
            for rise in [10.0, 10.000_000_2, 10.001] {
                for reversed in [false, true] {
                    let label = format!("tilt {tilt}, rise {rise} at {x}, reversed {reversed}");
                    let build = |kernel: &mut RemusKernel| -> (u32, Vec<u32>) {
                        let edge = kernel
                            .make_circle_edge(x, 0.0, 0.0, nx, ny, 0.0, 1.0)
                            .unwrap();
                        let wire = kernel.make_wire_impl(&[edge], true).unwrap();
                        let face = kernel.make_face_from_wire(wire).unwrap();
                        let mut path = vec![
                            kernel
                                .make_line_edge(x, 0.0, 0.0, x + 20.0, 0.0, 0.0)
                                .unwrap(),
                            kernel
                                .make_line_edge(x + 20.0, 0.0, 0.0, x + 20.0, rise, 0.0)
                                .unwrap(),
                            kernel
                                .make_line_edge(x + 20.0, rise, 0.0, x + 40.0, rise, 0.0)
                                .unwrap(),
                        ];
                        if reversed {
                            path.reverse();
                        }
                        (face, path)
                    };
                    let options =
                        super::operations::parse_exact_sweep_options(&serde_json::json!({
                            "corner": "round",
                            "cornerRadius": 5.0,
                        }))
                        .unwrap();
                    let exact = PI * nx * (5.0f64.mul_add(PI, 30.0) + (rise - 10.0));
                    let mut kernel = RemusKernel::new();
                    let (face, path) = build(&mut kernel);
                    let solid = kernel
                        .sweep_exact_with_options_impl(face, &path, &options)
                        .unwrap();
                    for deflection in [0.05, 0.01] {
                        assert_eq!(
                            mesh_defects(&kernel, solid, deflection),
                            (0, 0),
                            "{label} at {deflection}"
                        );
                    }
                    let mass = volume(&kernel, solid);
                    let read = kernel.volume(solid, 0.05).unwrap();
                    let (mass_bound, read_bound) =
                        if x == 0.0 { (1e-9, 1e-9) } else { (2e-9, 1e-3) };
                    assert!(
                        (mass - exact).abs() / exact < mass_bound,
                        "{label}: mass {mass} vs {exact}"
                    );
                    assert!(
                        (read - exact).abs() / exact < read_bound,
                        "{label}: {read} vs {exact}"
                    );

                    let mut batched = RemusKernel::new();
                    let (face, path) = build(&mut batched);
                    let out: Vec<serde_json::Value> = serde_json::from_str(
                        &batched.execute_batch(
                            &serde_json::json!([{
                                "op": "sweepExactWithOptions",
                                "args": {
                                    "profile": face,
                                    "edges": path,
                                    "options": {"corner": "round", "cornerRadius": 5.0}
                                }
                            }])
                            .to_string(),
                        ),
                    )
                    .unwrap();
                    let solid =
                        u32::try_from(out[0]["ok"].as_u64().expect("solid handle")).unwrap();
                    assert_eq!(volume(&batched, solid).to_bits(), mass.to_bits(), "{label}");
                }
            }
        }
    }
}
