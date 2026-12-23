//! A drilled block read back from STEP grows as the native block does: the
//! rounded block less the narrowed bore and the two rounded rims, held to the
//! closed-form volume and to exact-distance membership probes.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::PI;

use remus_io::step::{read_step, write_step};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::{measure, offset_v2, primitives, transform};
use remus_topology::Topology;

#[test]
fn a_drilled_block_through_step_grows_exactly() {
    let (w, depth, h) = (5.630_036, 6.173_451, 4.752_35);
    let (x, y, r) = (2.815_018, 3.086_725, 1.6);
    let d = 0.712_641;
    let mut native = Topology::new();
    let block = primitives::make_box(&mut native, w, depth, h).unwrap();
    let tool = primitives::make_cylinder(&mut native, r, h + 2.0).unwrap();
    transform::transform_solid(&mut native, tool, &Mat4::translation(x, y, -1.0)).unwrap();
    let drilled = boolean(&mut native, BooleanOp::Cut, block, tool).unwrap();
    let text = write_step(&native, &[drilled]).unwrap();

    let mut topo = Topology::new();
    let solids = read_step(&text, &mut topo).unwrap();
    assert_eq!(solids.len(), 1);
    let grown = offset_v2::grow_solid(&mut topo, solids[0], d).unwrap();
    let report = remus_operations::validate::validate_solid(&topo, grown).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);

    let rounded = w * depth * h
        + 2.0 * d * (w * depth + w * h + depth * h)
        + PI * d * d * (w + depth + h)
        + 4.0 / 3.0 * PI * d.powi(3);
    let quarter_tube = PI * d * d / 4.0 * 2.0 * PI * (r - 4.0 * d / (3.0 * PI));
    let expected = rounded - PI * (r - d).powi(2) * h - 2.0 * (PI * r * r * d - quarter_tube);
    let volume = measure::mass_properties(&topo, grown).unwrap().mass;
    assert!(
        (volume - expected).abs() < 1e-8 * expected,
        "{volume} vs {expected}"
    );

    // Exact distance to the drilled block decides each probe.
    let distance = |p: Point3| {
        let dz = (-p.z()).max(p.z() - h).max(0.0);
        let rho = (p.x() - x).hypot(p.y() - y);
        if rho < r {
            return (r - rho).hypot(dz);
        }
        let dx = (-p.x()).max(p.x() - w).max(0.0);
        let dy = (-p.y()).max(p.y() - depth).max(0.0);
        (dx * dx + dy * dy + dz * dz).sqrt()
    };
    let mut probes = Vec::new();
    for s in [0.0, 0.4, 0.8, 0.95, 1.05, 1.3] {
        for z in [-0.9 * d, -0.4 * d, 0.0, 0.5 * h, h + 0.4 * d, h + 0.9 * d] {
            for a in [0.3_f64, 2.0, 4.0] {
                probes.push(Point3::new(x + s * r * a.cos(), y + s * r * a.sin(), z));
            }
        }
    }
    probes.retain(|&p| (distance(p) - d).abs() > 1e-3);
    let got = classify_points(&topo, grown, &probes, 1e-4, 1e-7).unwrap();
    for (p, class) in probes.iter().zip(got) {
        let expected = if distance(*p) < d {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(class, expected, "{p:?}");
    }
}
