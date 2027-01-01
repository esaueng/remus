//! `loft`, `loftSmooth` and `loftWithOptions` through both batch routes, with
//! sections drawn from different corners and with different numbers of them.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

const RECTANGLE: [(f64, f64); 4] = [(-20.0, -10.0), (20.0, -10.0), (20.0, 10.0), (-20.0, 10.0)];

/// A level polygon drawn from its corner `first`.
fn section(kernel: &mut RemusKernel, points: &[(f64, f64)], z: f64, first: usize) -> u32 {
    let turned = points[first..].iter().chain(&points[..first]);
    let coordinates = turned.flat_map(|&(x, y)| [x, y, z]).collect();
    let wire = kernel.make_polygon_wire(coordinates).unwrap();
    kernel.make_planar_face_from_wire(wire).unwrap()
}

fn regular(sides: u32, radius: f64, turn: f64) -> Vec<(f64, f64)> {
    (0..sides)
        .map(|i| turn + std::f64::consts::TAU * f64::from(i) / f64::from(sides))
        .map(|angle| (radius * angle.cos(), radius * angle.sin()))
        .collect()
}

/// Run one step through a batch route and return the valid solid's volume.
fn volume(kernel: &mut RemusKernel, op: &str, args: &Value, v2: bool) -> f64 {
    let request = json!([{ "op": op, "args": args }]).to_string();
    let response = if v2 {
        kernel.execute_batch_v2(&request)
    } else {
        kernel.execute_batch(&request)
    };
    let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
    let solid = u32::try_from(cells[0]["ok"].as_u64().expect(&response)).unwrap();
    assert_eq!(kernel.validate_solid(solid).unwrap(), 0);
    let id = kernel.resolve_solid(solid).unwrap();
    remus_operations::measure::solid_volume(kernel.topo(), id, 0.01).unwrap()
}

/// A 40 × 20 rectangle to a circle of radius 8 drawn as 32 points, 30 high.
/// Its volume through every corner and without a turn, worked out apart from
/// the kernel, is 14,203.3949; joined as drawn from the circle's point at 0°
/// it was 6,371.93, and the rectangle's end lost three of its corners.
#[test]
fn uneven_sections_are_joined_through_every_corner_from_any_start() {
    for v2 in [false, true] {
        for (op, options) in [
            ("loft", None),
            ("loftSmooth", None),
            ("loftWithOptions", Some(json!({}))),
            ("loftWithOptions", Some(json!({ "ruled": false }))),
        ] {
            for first in 0..4 {
                let mut kernel = RemusKernel::new();
                let lower = section(&mut kernel, &RECTANGLE, 0.0, first);
                let upper = section(&mut kernel, &regular(32, 8.0, 0.0), 30.0, 5 * first);
                let mut args = json!({ "faces": [lower, upper] });
                if let Some(options) = &options {
                    args["options"] = options.clone();
                }
                let volume = volume(&mut kernel, op, &args, v2);
                assert!(
                    (volume - 14_203.394_9).abs() < 1e-3,
                    "{op} {first}: {volume}"
                );
            }
        }
    }
}

/// Named vertices still turn a loft: a rectangle to one half its size, 50 high,
/// is 70,000/3 lined up and 10,000 joined corner to opposite corner.
#[test]
fn connections_still_choose_the_turn() {
    let half = RECTANGLE.map(|(x, y)| (0.5 * x, 0.5 * y));
    for v2 in [false, true] {
        for (corner, exact) in [(half[0], 70_000.0 / 3.0), (half[2], 10_000.0)] {
            let mut kernel = RemusKernel::new();
            let lower = section(&mut kernel, &RECTANGLE, 0.0, 0);
            let upper = section(&mut kernel, &half, 50.0, 1);
            let connections = json!([[-20.0, -10.0, 0.0], [corner.0, corner.1, 50.0]]);
            let args = json!({
                "faces": [lower, upper], "options": { "connections": connections }
            });
            let volume = volume(&mut kernel, "loftWithOptions", &args, v2);
            assert!((volume - exact).abs() < 1e-6, "{corner:?}: {volume}");
        }
    }
}

/// The point an apex loft ends in has as many corners as the first section,
/// fewer than the hexagon has here.
#[test]
fn an_apex_after_uneven_sections_keeps_their_corners() {
    let hexagon = regular(6, 12.0, 0.2);
    // The hexagon's 216√3 over the last 30, and the same reference as above
    // for the rectangle to the hexagon.
    let exact = 17_124.962_8 + 216.0 * 3.0_f64.sqrt() * 10.0;
    for v2 in [false, true] {
        for first in 0..6 {
            let mut kernel = RemusKernel::new();
            let lower = section(&mut kernel, &RECTANGLE, 0.0, first % 4);
            let upper = section(&mut kernel, &hexagon, 30.0, first);
            let args = json!({
                "faces": [lower, upper], "options": { "endPoint": [0.0, 0.0, 60.0] }
            });
            let volume = volume(&mut kernel, "loftWithOptions", &args, v2);
            // The point is an outline 1e-6 wide.
            assert!(
                (volume - exact).abs() < 1e-2,
                "{first}: {volume}, not {exact}"
            );
        }
    }
}
