//! Solids of several separate parts, and files of several solids, of equal
//! and very unequal sizes: each part is decided by itself, and the solid is
//! turned round as a whole or not at all.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod step_shape_support;

use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::ops::Range;

use remus_io::step::{
    StepCheckOptions, StepRepairOptions, StepRepairRefusal, StepSolidCheck, StepSolidOutcome,
    check_step_solids, repair_step_solids, write_step,
};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use step_shape_support::{WAYS, Way, entities, faces, listing, refs, turned};

#[derive(Debug, Clone, Copy)]
enum Part {
    /// Radii of the ring and of its tube.
    Ring(f64, f64),
    Cube(f64),
    Ball(f64),
    /// Radii outside and inside, and the length.
    Tube(f64, f64, f64),
    /// A cube with a ball a fifth of its size out of its middle.
    Hollow(f64),
}

use Part::{Ball, Cube, Hollow, Ring, Tube};

impl Part {
    fn scaled(self, by: f64) -> Self {
        match self {
            Ring(ring, tube) => Ring(ring * by, tube * by),
            Cube(size) => Cube(size * by),
            Ball(radius) => Ball(radius * by),
            Tube(outside, inside, length) => Tube(outside * by, inside * by, length * by),
            Hollow(size) => Hollow(size * by),
        }
    }

    fn volume(self) -> f64 {
        let ball = |radius: f64| 4.0 / 3.0 * PI * radius.powi(3);
        match self {
            Ring(ring, tube) => 2.0 * PI * PI * ring * tube * tube,
            Cube(size) => size.powi(3),
            Ball(radius) => ball(radius),
            Tube(outside, inside, length) => PI * (outside * outside - inside * inside) * length,
            Hollow(size) => size.powi(3) - ball(size / 5.0),
        }
    }

    fn half_width(self) -> f64 {
        match self {
            Ring(ring, tube) => ring + tube,
            Cube(size) | Hollow(size) => size / 2.0,
            Ball(radius) | Tube(radius, ..) => radius,
        }
    }

    /// Made about the origin.
    fn make(self, topo: &mut Topology) -> SolidId {
        let cube = |topo: &mut Topology, size: f64| {
            let cube = make_box(topo, size, size, size).unwrap();
            let middle = -size / 2.0;
            transform_solid(topo, cube, &Mat4::translation(middle, middle, middle)).unwrap();
            cube
        };
        match self {
            Ring(ring, tube) => make_torus(topo, ring, tube, 16).unwrap(),
            Cube(size) => cube(topo, size),
            Ball(radius) => make_sphere(topo, radius, 16).unwrap(),
            Tube(outside, inside, length) => {
                let rod = make_cylinder(topo, outside, length).unwrap();
                let bore = make_cylinder(topo, inside, 3.0 * length).unwrap();
                transform_solid(topo, bore, &Mat4::translation(0.0, 0.0, -length)).unwrap();
                boolean(topo, BooleanOp::Cut, rod, bore).unwrap()
            }
            Hollow(size) => {
                let cube = cube(topo, size);
                let void = make_sphere(topo, size / 5.0, 16).unwrap();
                boolean(topo, BooleanOp::Cut, cube, void).unwrap()
            }
        }
    }
}

/// A file of parts in a row, and the faces of each.
struct Parts {
    text: String,
    faces: Vec<Vec<u64>>,
    volumes: Vec<f64>,
    as_one: bool,
}

impl Parts {
    /// The parts `gap` apart, all of them one solid or each its own.
    fn of(parts: &[Part], gap: f64, as_one: bool) -> Self {
        let mut topo = Topology::new();
        let (mut at, mut counts, mut solids) = (0.0, Vec::new(), Vec::new());
        for part in parts {
            let solid = part.make(&mut topo);
            at += part.half_width();
            transform_solid(&mut topo, solid, &Mat4::translation(at, 0.0, 0.0)).unwrap();
            at += part.half_width() + gap;
            let outer = topo.solid(solid).unwrap().outer_shell();
            let outer = topo.shell(outer).unwrap().faces().len();
            counts.push((outer, solid_faces(&topo, solid).unwrap().len() - outer));
            solids.push(solid);
        }
        if as_one {
            let (mut outer, mut inner) = (Vec::new(), Vec::new());
            for &solid in &solids {
                let solid = topo.solid(solid).unwrap();
                outer.extend_from_slice(topo.shell(solid.outer_shell()).unwrap().faces());
                inner.extend_from_slice(solid.inner_shells());
            }
            let outer = topo.add_shell(Shell::new(outer).unwrap());
            solids = vec![topo.add_solid(Solid::new(outer, inner))];
        }
        let text = write_step(&topo, &solids).unwrap();
        // Written solid by solid, of each the outer shell and then its voids.
        let mut all = faces(&text).into_iter();
        let mut faces: Vec<Vec<u64>> = vec![Vec::new(); parts.len()];
        if as_one {
            for (own, &(outer, _)) in faces.iter_mut().zip(&counts) {
                own.extend(all.by_ref().take(outer));
            }
            for (own, &(_, inner)) in faces.iter_mut().zip(&counts) {
                own.extend(all.by_ref().take(inner));
            }
        } else {
            for (own, &(outer, inner)) in faces.iter_mut().zip(&counts) {
                own.extend(all.by_ref().take(outer + inner));
            }
        }
        assert_eq!(all.next(), None);
        Self {
            text,
            faces,
            volumes: parts.iter().map(|part| part.volume()).collect(),
            as_one,
        }
    }

    fn volume(&self) -> f64 {
        self.volumes.iter().sum()
    }

    /// The file with the parts of these numbers turned.
    fn turned(&self, parts: &[usize], way: Way) -> String {
        let faces: Vec<u64> = parts
            .iter()
            .flat_map(|&part| self.faces[part].iter().copied())
            .collect();
        turned(&self.text, &faces, way)
    }

    /// Every set of parts turned either way: right, or undecided where only
    /// some parts of one solid are turned.
    fn assert_each_subset(&self, what: &str) {
        let count = self.faces.len();
        for set in 0..1_usize << count {
            let some: Vec<usize> = (0..count).filter(|part| set >> part & 1 == 1).collect();
            // Nothing turned is the same either way.
            let ways = if some.is_empty() {
                &WAYS[..1]
            } else {
                &WAYS[..]
            };
            for &way in ways {
                let what = format!("{what}, {some:?} turned {way:?}");
                let text = self.turned(&some, way);
                if self.as_one && !some.is_empty() && some.len() < count {
                    assert_undecided(&text, &what);
                    continue;
                }
                let solids = if self.as_one {
                    some.len() / count
                } else {
                    some.len()
                };
                let faces = some.iter().map(|&part| self.faces[part].len()).sum();
                assert_closed(&text, self.volume(), (solids, faces), &what);
            }
        }
    }
}

fn check(text: &str) -> StepSolidCheck {
    let mut options = StepCheckOptions::default();
    options.keep_triangles = true;
    check_step_solids(text.as_bytes(), &options)
}

/// What a set of triangles encloses, by the way they are wound.
fn enclosed<'a>(triangles: impl Iterator<Item = &'a remus_io::step::StepFaceTriangles>) -> f64 {
    let about = Point3::new(0.0, 0.0, 0.0);
    triangles
        .map(|face| {
            let at = |index: u32| face.mesh.positions[index as usize] - about;
            face.mesh
                .indices
                .chunks_exact(3)
                .map(|corners| at(corners[0]).dot(at(corners[1]).cross(at(corners[2]))) / 6.0)
                .sum::<f64>()
        })
        .sum()
}

/// Closed and of this volume, by what is said, by the triangles given and by
/// the faces themselves, with so many solids and faces turned.
fn assert_closed(text: &str, volume: f64, turned: (usize, usize), what: &str) {
    let found = check(text);
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{what}");
    assert_eq!(
        (found.turned_solids, found.inverted_faces),
        turned,
        "{what}"
    );
    assert!(found.solids.iter().all(|solid| solid.sides_known), "{what}");
    let may = found.volume_error_mm3 + 1e-9 * volume;
    for read in [found.volume_mm3, enclosed(found.triangles.iter())] {
        assert!((read - volume).abs() <= may, "{what}: {read} for {volume}");
    }
    let options = StepCheckOptions::default().with_exact_volumes();
    let exact = check_step_solids(text.as_bytes(), &options);
    assert_eq!(exact.outcome, found.outcome, "{what}");
    assert!(
        (exact.volume_mm3 - volume).abs() <= exact.volume_error_mm3 + 1e-9 * volume,
        "{what}: {} for {volume}, off by {} at most",
        exact.volume_mm3,
        exact.volume_error_mm3
    );
    assert!(exact.volume_error_mm3 <= 1e-7 * volume, "{what}");
}

/// Undecided, with nothing turned in what is said or given.
fn assert_undecided(text: &str, what: &str) {
    let found = check(text);
    assert_eq!(
        found.outcome,
        StepSolidOutcome::FaceSidesUndecided,
        "{what}"
    );
    assert_eq!(
        (found.turned_solids, found.inverted_faces),
        (0, 0),
        "{what}"
    );
}

/// The larger ring says which way it points; the smaller one is too small for
/// the triangles of the whole file to say it, and does not get turned with
/// the other for that.
#[test]
fn a_ring_inside_out_beside_a_smaller_one_is_not_turned() {
    let rings = Parts::of(&[Ring(10.0, 3.0), Ring(10.0, 1.0)], 274.0, true);
    for way in WAYS {
        for part in [0, 1] {
            let text = rings.turned(&[part], way);
            assert_undecided(&text, &format!("{part} {way:?}"));
            let refused = repair_step_solids(text.as_bytes(), &StepRepairOptions::default());
            assert_eq!(
                refused.unwrap_err().refusal,
                StepRepairRefusal::FaceSidesUndecided { solids: 1 }
            );
        }
        assert_closed(
            &rings.turned(&[0, 1], way),
            rings.volume(),
            (1, 2),
            &format!("{way:?}"),
        );
    }
}

/// Parts thinner than the triangles of the whole file are off by.
#[test]
fn sound_parts_that_are_thin_or_far_from_others_are_closed() {
    for (parts, gap) in [
        (&[Ring(10.0, 0.1)][..], 0.0),
        (&[Ring(10.0, 0.01)], 0.0),
        (&[Tube(10.0, 9.99, 30.0)], 0.0),
        (&[Ring(10.0, 3.0), Cube(20.0)], 2e3),
        (&[Ring(10.0, 0.1), Cube(20.0)], 2e3),
        (&[Ring(10.0, 0.01), Ring(10.0, 0.01)], 300.0),
        (&[Tube(10.0, 9.9, 30.0), Ball(400.0), Ball(0.3)], 50.0),
        (&[Hollow(20.0), Ring(0.5, 0.1), Cube(900.0)], 300.0),
    ] {
        for as_one in [true, false] {
            let file = Parts::of(parts, gap, as_one);
            let what = format!("{parts:?} {gap} apart, one solid: {as_one}");
            assert_closed(&file.text, file.volume(), (0, 0), &what);
        }
    }
}

/// Parts thinner than triangles fine enough for their size are off by, by a
/// thousand and by a million times.
#[test]
fn a_hair_thin_part_far_from_a_cube_is_told_by_itself() {
    for scale in [1.0, 100.0] {
        for thin in [
            Ring(10.0, 0.01),
            Ring(10.0, 1e-4),
            Tube(10.0, 9.999, 30.0),
            Tube(10.0, 9.9999, 30.0),
        ] {
            let parts = [thin, Cube(20.0)].map(|part| part.scaled(scale));
            let file = Parts::of(&parts, 2e3 * scale, true);
            file.assert_each_subset(&format!("{thin:?} and a cube, times {scale}"));
        }
    }
}

/// Rings so thin that two long sides of their triangles leave more rounding in
/// the area than there is of it: of a wire of a ten-thousandth of a millimetre
/// around two metres, and of one ten times thinner.
#[test]
fn a_part_thinner_than_its_long_triangles_round_to_is_told() {
    for tube in [5e-5, 5e-6] {
        let file = Parts::of(&[Ring(1000.0, tube), Cube(1.0)], 199.5, true);
        file.assert_each_subset(&format!("a ring of {tube} and a cube"));
    }
}

/// A hundred parts in one shell, in a row.
#[test]
fn many_parts_of_one_shell_are_turned_together_or_not_at_all() {
    let parts: Vec<Part> = [Ring(2.0, 0.5), Cube(3.0), Ring(2.0, 1e-3), Cube(0.5)]
        .into_iter()
        .cycle()
        .take(100)
        .collect();
    let file = Parts::of(&parts, 1.0, true);
    let all: Vec<usize> = (0..parts.len()).collect();
    let faces = file.faces.iter().map(Vec::len).sum();
    assert_closed(&file.text, file.volume(), (0, 0), "as they are");
    for way in WAYS {
        let turned = file.turned(&all, way);
        assert_closed(&turned, file.volume(), (1, faces), &format!("{way:?}"));
        for some in [&all[..1], &all[2..3], &all[1..]] {
            assert_undecided(&file.turned(some, way), &format!("{some:?} {way:?}"));
        }
    }
}

/// Rings nearer to each other than the triangles of so wide a part may be off,
/// each in the boxes of others, beside a cube so far away that the triangles of
/// the file are coarse.
#[test]
fn slender_rings_near_each_other_are_told() {
    const RINGS: u32 = 12;
    let ring = Ring(10.0, 0.05);

    let mut topo = Topology::new();
    let mut solids = vec![Cube(20.0).make(&mut topo)];
    transform_solid(&mut topo, solids[0], &Mat4::translation(2e3, 0.0, 0.0)).unwrap();
    for place in 0..RINGS {
        let solid = ring.make(&mut topo);
        let up = Mat4::translation(0.0, 0.0, 0.2 * f64::from(place));
        let leaning = Mat4::rotation_y(0.6) * Mat4::rotation_x(0.6) * up;
        transform_solid(&mut topo, solid, &leaning).unwrap();
        solids.push(solid);
    }
    let mut outer = Vec::new();
    for &solid in &solids {
        outer.extend(solid_faces(&topo, solid).unwrap());
    }
    let count = outer.len();
    let outer = topo.add_shell(Shell::new(outer).unwrap());
    let one = topo.add_solid(Solid::new(outer, Vec::new()));
    let text = write_step(&topo, &[one]).unwrap();
    let volume = 8e3 + f64::from(RINGS) * ring.volume();
    assert_closed(&text, volume, (0, 0), "as they are");
    let all = entities(&text, "ADVANCED_FACE");
    for way in WAYS {
        let what = format!("{way:?}");
        assert_closed(&turned(&text, &all, way), volume, (1, count), &what);
        assert_undecided(&turned(&text, &all[6..7], way), &what);
    }
}

/// What is not decided is given as the file states it: the cube wound into
/// its material, the ring out of it.
#[test]
fn the_triangles_of_an_undecided_solid_are_as_stated() {
    let file = Parts::of(&[Cube(20.0), Ring(10.0, 3.0)], 50.0, true);
    let sound = check(&file.text);
    for way in WAYS {
        for (part, signs) in [(0, [-1.0, 1.0]), (1, [1.0, -1.0])] {
            let found = check(&file.turned(&[part], way));
            assert_eq!(found.outcome, StepSolidOutcome::FaceSidesUndecided);
            assert_eq!(found.turned_solids, 0);
            assert_eq!(found.triangles.len(), sound.triangles.len());
            for (own, sign) in file.faces.iter().zip(signs) {
                let of = |check: &StepSolidCheck| {
                    let own: BTreeSet<u64> = own.iter().copied().collect();
                    enclosed(
                        check
                            .triangles
                            .iter()
                            .filter(|face| own.contains(&face.face_entity)),
                    )
                };
                let (read, stated) = (of(&found), sign * of(&sound));
                assert!(
                    (read - stated).abs() <= 1e-6 * stated.abs(),
                    "{part} {way:?}: {read} for {stated}"
                );
            }
        }
    }
}

/// One shell that two solids state, written inside out: each is turned, and
/// neither for the other.
#[test]
fn a_shell_of_two_solids_is_turned_for_each() {
    let file = Parts::of(&[Cube(20.0), Ring(10.0, 3.0)], 50.0, true);
    let solid = entities(&file.text, "MANIFOLD_SOLID_BREP")[0];
    let shell = refs(&file.text, solid)[0];
    for way in WAYS {
        let text = file.turned(&[0, 1], way);
        let more = format!("#900001=MANIFOLD_SOLID_BREP('',#{shell});\n");
        let text = listing(&text, "#900001", &more);
        let what = format!("{way:?}");
        assert_closed(&text, 2.0 * file.volume(), (2, 14), &what);
    }
}

const KINDS: [Part; 5] = [
    Ring(10.0, 3.0),
    Ring(10.0, 1.0),
    Cube(20.0),
    Ball(0.3),
    Hollow(300.0),
];

/// Each pair of [`KINDS`] the first of which is at one of `places`.
fn assert_pairs(places: Range<usize>, gap: f64, as_one: bool) {
    for place in places {
        let a = KINDS[place];
        for &b in &KINDS[place..] {
            let what = format!("{a:?} and {b:?} {gap} apart, one solid: {as_one}");
            Parts::of(&[a, b], gap, as_one).assert_each_subset(&what);
        }
    }
}

#[test]
fn rings_near_other_parts_are_turned_with_them_or_not_at_all() {
    assert_pairs(0..2, 1.0, true);
}

#[test]
fn pairs_of_near_parts_are_turned_together_or_not_at_all() {
    assert_pairs(2..KINDS.len(), 1.0, true);
}

#[test]
fn pairs_of_distant_parts_are_turned_together_or_not_at_all() {
    assert_pairs(0..KINDS.len(), 1e3, true);
}

#[test]
fn solids_of_one_file_are_turned_each_by_itself() {
    assert_pairs(0..KINDS.len(), 50.0, false);
}

fn assert_three(parts: [Part; 3], gap: f64) {
    for as_one in [true, false] {
        let what = format!("{parts:?} {gap} apart, one solid: {as_one}");
        Parts::of(&parts, gap, as_one).assert_each_subset(&what);
    }
}

#[test]
fn three_near_parts_are_turned_together_or_not_at_all() {
    assert_three([Ball(8.0), Cube(0.5), Ring(10.0, 1.0)], 20.0);
}

#[test]
fn a_part_with_a_void_among_others_is_turned_with_them_or_not_at_all() {
    assert_three([Hollow(20.0), Ring(300.0, 90.0), Ball(0.3)], 5.0);
}

#[test]
fn a_thin_part_far_from_others_is_turned_with_them_or_not_at_all() {
    assert_three([Tube(10.0, 9.9, 30.0), Hollow(20.0), Ring(0.5, 0.1)], 400.0);
}
