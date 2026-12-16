//! The equal-radius boss corner's generating record through STEP.
//!
//! Cap edits read a smooth boss corner only through its record
//! (`SurfaceGenerator::BossCornerBall`), which STEP export used to drop: a
//! shoulder offset that rebuilds the joined cap through the corner refused
//! on an imported part with "fitted blend corner carries no generating
//! record". The writer now carries a record that verifies as a Remus
//! property of its surface, and the reader attaches it only when it
//! regenerates the imported net. The fixture is OpenZCAD's shoulder-cap
//! part from primitives: a 32 x 20 x 19.1 block fused with an R6 boss
//! 28.5 tall, the cap rounded R1.8, then R5 on the shoulder ring, the two
//! straight shoulder edges at the boss and the two seam rulings.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_io::ImportLimits;
use remus_io::step::reader::{StepValidationOptions, read_step, read_step_with_validation};
use remus_io::step::writer::{StepWriteOptions, write_step, write_step_with_options};
use remus_io::step::{read_step_assembly, read_step_structure, write_step_assembly};
use remus_math::mat::Mat4;
use remus_math::nurbs::generator::SurfaceGenerator;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::assembly::Assembly;
use remus_operations::blend_ops::{BlendError, fillet_cascade, verified_corner_record};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::face_move_quality::{
    FaceMoveApproximation, FaceMoveQuality, move_faces_with_quality,
};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::query::filter_filletable_edges;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// The block's height: the shoulder plane.
const SHOULDER: f64 = 19.1;
/// The record property's item, as the writer names it.
const ITEM: &str = "DESCRIPTIVE_REPRESENTATION_ITEM('remus surface generator record', '";

fn ends(topo: &Topology, edge: EdgeId) -> (Point3, Point3) {
    let data = topo.edge(edge).unwrap();
    (
        topo.vertex(data.start()).unwrap().point(),
        topo.vertex(data.end()).unwrap().point(),
    )
}

fn fillet(topo: &mut Topology, solid: SolidId, edges: &[EdgeId], radius: f64) -> SolidId {
    let edges = filter_filletable_edges(topo, solid, edges).unwrap();
    fillet_cascade(topo, solid, &edges, radius).unwrap().solid
}

/// The shoulder-cap part, its two equal-radius boss corners recorded.
fn shoulder_cap() -> (Topology, SolidId) {
    let (cap_height, boss_radius) = (28.5, 6.0);
    let near = |a: f64, b: f64| (a - b).abs() < 1e-7;
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 32.0, 20.0, SHOULDER).unwrap();
    let boss = make_cylinder(&mut topo, boss_radius, cap_height).unwrap();
    let mut solid = boolean(&mut topo, BooleanOp::Fuse, boss, block).unwrap();
    let cap_edges: Vec<EdgeId> = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let (a, b) = ends(&topo, edge);
            near(a.z(), cap_height) && near(b.z(), cap_height)
        })
        .collect();
    solid = fillet(&mut topo, solid, &cap_edges, 1.8);
    let shoulder: Vec<EdgeId> = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let (a, b) = ends(&topo, edge);
            let top = near(a.z(), SHOULDER) && near(b.z(), SHOULDER);
            let on_boss = |x: f64, y: f64| near(x, boss_radius) && near(y, 0.0);
            match topo.edge(edge).unwrap().curve() {
                EdgeCurve::Circle(_) => top,
                EdgeCurve::Line => {
                    (top && ((near(a.x(), 0.0) && near(b.x(), 0.0))
                        || (near(a.y(), 0.0) && near(b.y(), 0.0))))
                        || ((a.z() - b.z()).abs() > SHOULDER - 0.01
                            && ((on_boss(a.x(), a.y()) && on_boss(b.x(), b.y()))
                                || (on_boss(a.y(), a.x()) && on_boss(b.y(), b.x()))))
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::NurbsCurve(_) => false,
            }
        })
        .collect();
    assert_eq!(
        shoulder.len(),
        5,
        "the shoulder ring, its two lines and the seams"
    );
    solid = fillet(&mut topo, solid, &shoulder, 5.0);
    (topo, solid)
}

/// The solid's NURBS faces, in face order.
fn nurbs_faces(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(_)))
        .collect()
}

fn nurbs(topo: &Topology, face: FaceId) -> &remus_math::nurbs::NurbsSurface {
    let FaceSurface::Nurbs(nurbs) = topo.face(face).unwrap().surface() else {
        panic!("{face:?} is not NURBS");
    };
    nurbs
}

/// The records the solid's faces carry that the cap reader trusts, as bit
/// patterns, sorted.
fn trusted_records(topo: &Topology, solid: SolidId) -> Vec<Vec<u64>> {
    let mut records: Vec<Vec<u64>> = nurbs_faces(topo, solid)
        .into_iter()
        .filter_map(|face| {
            let surface = nurbs(topo, face);
            verified_corner_record(surface)?;
            Some(bits(surface.generator().unwrap()))
        })
        .collect();
    records.sort_unstable();
    records
}

/// Every record the solid's faces carry, trusted or not.
fn any_records(topo: &Topology, solid: SolidId) -> usize {
    nurbs_faces(topo, solid)
        .into_iter()
        .filter(|&face| nurbs(topo, face).generator().is_some())
        .count()
}

fn bits(record: &SurfaceGenerator) -> Vec<u64> {
    record
        .to_values()
        .iter()
        .map(|value| value.to_bits())
        .collect()
}

fn import(text: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solids = read_step(text, &mut topo).unwrap();
    assert_eq!(solids.len(), 1);
    (topo, solids[0])
}

/// The shoulder plane's face.
fn shoulder_face(topo: &Topology, solid: SolidId) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Plane { normal, d }
                    if normal.z().abs() > 0.999 && (d.abs() - SHOULDER).abs() < 1e-7)
        })
        .unwrap()
}

/// The shoulder moved up by `distance`, rebuilding the joined cap: its
/// quality, volume and face count.
fn offset(
    topo: &Topology,
    solid: SolidId,
    distance: f64,
) -> Result<(FaceMoveQuality, f64, usize), OperationsError> {
    let mut topo = topo.clone();
    let face = shoulder_face(&topo, solid);
    let moved = move_faces_with_quality(
        &mut topo,
        solid,
        &[face],
        distance,
        Some(FaceMoveApproximation { stations: 256 }),
    )?;
    let solid = moved.result.solid;
    Ok((
        moved.quality,
        solid_volume(&topo, solid, 1e-3).unwrap(),
        solid_faces(&topo, solid).unwrap().len(),
    ))
}

fn assert_unrecorded_refusal(topo: &Topology, solid: SolidId, label: &str) {
    for distance in [4.0, 5.0] {
        let refused = offset(topo, solid, distance);
        assert!(
            matches!(
                refused,
                Err(OperationsError::Blend(BlendError::UnrecordedCorner { .. }))
            ),
            "{label}: offset {distance} should refuse as unrecorded, got {refused:?}"
        );
    }
}

/// Each record's payload line in `text`, in file order.
fn payload_lines(text: &str) -> Vec<&str> {
    text.lines().filter(|line| line.contains(ITEM)).collect()
}

/// `text` with the record payload of `line` replaced by `payload`.
fn with_payload(text: &str, line: &str, payload: &str) -> String {
    let start = line.find(ITEM).unwrap() + ITEM.len();
    let end = line.rfind("');").unwrap();
    text.replacen(
        line,
        &format!("{}{payload}{}", &line[..start], &line[end..]),
        1,
    )
}

fn payload(line: &str) -> &str {
    let start = line.find(ITEM).unwrap() + ITEM.len();
    &line[start..line.rfind("');").unwrap()]
}

/// The entity number a line `#n = ...` defines.
fn entity(line: &str) -> u64 {
    line.trim_start_matches('#')
        .split(' ')
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

/// The surface a record's `SHAPE_REPRESENTATION` line assigns.
fn surface_of(geometry: &str) -> u64 {
    let start = geometry.find("(#").unwrap() + 2;
    geometry[start..]
        .split(')')
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

/// The line defining `#id`.
fn line_of(text: &str, id: u64) -> &str {
    let prefix = format!("#{id} = ");
    text.lines().find(|line| line.starts_with(&prefix)).unwrap()
}

/// The record entities the writer emits after the product shape: eight per
/// record, from each `SHAPE_ASPECT` to its `PROPERTY_DEFINITION_REPRESENTATION`.
fn record_lines(text: &str) -> Vec<&str> {
    let lines: Vec<&str> = text.lines().collect();
    let mut out = Vec::new();
    for (at, line) in lines.iter().enumerate() {
        if line.contains("SHAPE_ASPECT('remus surface generator'") {
            out.extend(&lines[at..at + 8]);
        }
    }
    out
}

/// After a STEP round trip the corners keep their records bit for bit, and
/// the joined-cap moves through them build what they build in session.
#[test]
fn joined_cap_moves_after_a_step_round_trip_match_the_session() {
    let (topo, solid) = shoulder_cap();
    let records = trusted_records(&topo, solid);
    assert_eq!(records.len(), 2, "both boss corners are recorded");
    let text = write_step(&topo, &[solid]).unwrap();
    assert_eq!(payload_lines(&text).len(), 2, "one property per record");
    let (back, read) = import(&text);
    assert_eq!(
        trusted_records(&back, read),
        records,
        "records survive bit for bit"
    );
    assert_eq!(
        solid_faces(&back, read).unwrap().len(),
        solid_faces(&topo, solid).unwrap().len()
    );
    for distance in [2.6, 4.0, 5.0] {
        let (quality, volume, faces) = offset(&topo, solid, distance).unwrap();
        let (imported_quality, imported_volume, imported_faces) = offset(&back, read, distance)
            .unwrap_or_else(|error| {
                panic!("imported offset {distance} refused: {error}");
            });
        assert_eq!(
            quality,
            FaceMoveQuality::SampledCapJoin { stations: 256 },
            "offset {distance}"
        );
        assert_eq!(imported_quality, quality, "offset {distance}");
        assert_eq!(imported_faces, faces, "offset {distance}");
        assert!(
            (imported_volume - volume).abs() <= 1e-9 * volume,
            "offset {distance}: volume {volume} in session, {imported_volume} imported"
        );
    }
}

/// The property is metadata on top of the unchanged geometry: a file
/// without it is the same file less the record entities, and reads the
/// same nets, unrecorded, so the edit refuses as it did before.
#[test]
fn a_file_without_the_property_reads_as_before() {
    let (mut topo, solid) = shoulder_cap();
    let text = write_step(&topo, &[solid]).unwrap();
    let lines = record_lines(&text);
    assert_eq!(lines.len(), 16);
    // The same body with its records stripped (a new net starts without).
    for face in nurbs_faces(&topo, solid) {
        let surface = nurbs(&topo, face);
        let stripped = surface
            .clone()
            .with_control_points(surface.control_points().to_vec())
            .unwrap();
        assert!(stripped.generator().is_none());
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(stripped));
    }
    let plain = write_step(&topo, &[solid]).unwrap();
    assert!(!plain.contains("remus surface generator"));
    let without: String = text
        .lines()
        .filter(|line| !lines.contains(line))
        .flat_map(|line| [line, "\n"])
        .collect();
    assert_eq!(without, plain, "only the record entities are added");
    let (with_record, read) = import(&text);
    let (without_record, plain_read) = import(&plain);
    let faces = nurbs_faces(&with_record, read);
    let plain_faces = nurbs_faces(&without_record, plain_read);
    assert_eq!(faces.len(), plain_faces.len());
    for (&face, &plain_face) in faces.iter().zip(&plain_faces) {
        let (a, b) = (
            nurbs(&with_record, face),
            nurbs(&without_record, plain_face),
        );
        assert!(b.generator().is_none());
        let net = |surface: &remus_math::nurbs::NurbsSurface| {
            surface
                .control_points()
                .iter()
                .flatten()
                .flat_map(|point| point.0.map(f64::to_bits))
                .chain(surface.weights().iter().flatten().map(|w| w.to_bits()))
                .collect::<Vec<u64>>()
        };
        assert_eq!(net(a), net(b), "the imported nets are the same");
    }
    assert_unrecorded_refusal(&without_record, plain_read, "file without the property");
}

/// A record that no longer regenerates its carrier (its origin moved 5e-7)
/// is not exported as trusted: the writer leaves it out, and the imported
/// corner refuses the edit as unrecorded.
#[test]
fn a_stale_record_is_not_written() {
    let (mut topo, solid) = shoulder_cap();
    let corners = nurbs_faces(&topo, solid);
    for (stale_count, &face) in corners.iter().enumerate() {
        let surface = nurbs(&topo, face);
        let Some(SurfaceGenerator::BossCornerBall(ball)) = surface.generator() else {
            panic!("{face:?} carries no boss-corner record");
        };
        let mut ball = ball.clone();
        ball.origin = ball.origin + Vec3::new(5e-7, 0.0, 0.0);
        let stale = surface
            .clone()
            .with_generator(SurfaceGenerator::BossCornerBall(ball));
        assert!(
            verified_corner_record(&stale).is_none(),
            "the record is stale"
        );
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(stale));
        let text = write_step(&topo, &[solid]).unwrap();
        assert_eq!(
            payload_lines(&text).len(),
            corners.len() - stale_count - 1,
            "only the records that verify are written"
        );
        let (back, read) = import(&text);
        assert_eq!(any_records(&back, read), corners.len() - stale_count - 1);
    }
    let text = write_step(&topo, &[solid]).unwrap();
    assert!(!text.contains("remus surface generator"));
    let (back, read) = import(&text);
    assert_unrecorded_refusal(&back, read, "stale records");
}

/// A record edited in the file, or naming the other corner's surface, does
/// not regenerate the imported net: the reader drops it and the edit
/// refuses as unrecorded.
#[test]
fn a_corrupted_or_mismatched_record_is_dropped_on_read() {
    let (topo, solid) = shoulder_cap();
    let text = write_step(&topo, &[solid]).unwrap();
    let lines = payload_lines(&text);
    assert_eq!(lines.len(), 2);

    // The first record's origin moved 5e-7 along x.
    let shifted = |line: &str| {
        let mut words: Vec<String> = payload(line).split(' ').map(str::to_string).collect();
        let x = f64::from_bits(u64::from_str_radix(&words[2], 16).unwrap());
        words[2] = format!("{:016x}", (x + 5e-7).to_bits());
        words.join(" ")
    };
    let one = with_payload(&text, lines[0], &shifted(lines[0]));
    let (back, read) = import(&one);
    assert_eq!(
        any_records(&back, read),
        1,
        "only the edited record is dropped"
    );
    assert_eq!(trusted_records(&back, read).len(), 1);
    let both = with_payload(&one, lines[1], &shifted(lines[1]));
    let (back, read) = import(&both);
    assert_eq!(any_records(&back, read), 0);
    assert_unrecorded_refusal(&back, read, "edited records");

    // The two corners' records swapped: each names the other's surface.
    let swapped = with_payload(
        &with_payload(&text, lines[0], payload(lines[1])),
        lines[1],
        payload(lines[0]),
    );
    let (back, read) = import(&swapped);
    assert_eq!(
        any_records(&back, read),
        0,
        "mismatched records are dropped"
    );
    assert_unrecorded_refusal(&back, read, "swapped records");

    // Both records assigned to the first corner's surface: neither is kept.
    let geometry: Vec<&str> = text
        .lines()
        .filter(|line| line.contains("SHAPE_REPRESENTATION('', (#"))
        .collect();
    assert_eq!(geometry.len(), 2);
    let (first, second) = (surface_of(geometry[0]), surface_of(geometry[1]));
    let doubled = text.replacen(
        geometry[1],
        &geometry[1].replace(&format!("(#{second})"), &format!("(#{first})")),
        1,
    );
    let (back, read) = import(&doubled);
    assert_eq!(
        any_records(&back, read),
        0,
        "a surface named twice is not trusted"
    );
}

/// Malformed or foreign property text never fails the import and is never
/// trusted: the geometry reads as without the property.
#[test]
fn malformed_properties_are_ignored() {
    let (topo, solid) = shoulder_cap();
    let text = write_step(&topo, &[solid]).unwrap();
    let lines = payload_lines(&text);
    let good = payload(lines[0]);
    let item = lines[0];
    let records = record_lines(&text);
    let first: Vec<&str> = records[..8].to_vec();
    let [
        aspect,
        assignment,
        geometry,
        _,
        _,
        representation,
        property,
        link,
    ] = first[..]
    else {
        unreachable!()
    };
    let faces = solid_faces(&topo, solid).unwrap().len();
    let words: Vec<&str> = good.split(' ').collect();
    let huge = format!("{good}{}", " 3ff0000000000000".repeat(200_000));
    let edit = |from: &str, to: &str| text.replacen(from, to, 1);
    let mutations: Vec<(&str, String)> = vec![
        ("garbage payload", with_payload(&text, item, "not a record")),
        ("empty payload", with_payload(&text, item, "")),
        (
            "unknown version",
            with_payload(&text, item, &good.replacen("v1", "v9", 1)),
        ),
        (
            "truncated payload",
            with_payload(&text, item, &words[..words.len() - 1].join(" ")),
        ),
        (
            "head only",
            with_payload(&text, item, &words[..17].join(" ")),
        ),
        (
            "upper-case hex",
            with_payload(&text, item, &good.to_uppercase().replacen('V', "v", 1)),
        ),
        (
            "NaN word",
            with_payload(&text, item, &good.replacen(words[5], "7ff8000000000000", 1)),
        ),
        (
            "unknown tag",
            with_payload(&text, item, &good.replacen(words[1], "4000000000000000", 1)),
        ),
        ("huge payload", with_payload(&text, item, &huge)),
        (
            "item renamed",
            edit(
                item,
                &item.replace("generator record'", "generator recorded'"),
            ),
        ),
        (
            "payload not a string",
            edit(
                item,
                &format!("{}1.0);", &item[..item.find(", '").unwrap() + 2]),
            ),
        ),
        (
            "item of another type",
            edit(
                item,
                &item.replace("DESCRIPTIVE_REPRESENTATION_ITEM", "REPRESENTATION_ITEM"),
            ),
        ),
        (
            "two items",
            edit(
                representation,
                &representation.replace("(#", &format!("(#{}, #", entity(item))),
            ),
        ),
        (
            "no items",
            edit(
                representation,
                &representation.replace(&format!("(#{})", entity(item)), "()"),
            ),
        ),
        (
            "dangling representation",
            edit(
                link,
                &link.replace(&format!("#{})", entity(representation)), "#999999)"),
            ),
        ),
        (
            "dangling aspect",
            edit(
                property,
                &property.replace(&format!("#{})", entity(aspect)), "#999999)"),
            ),
        ),
        (
            "aspect of another type",
            edit(
                aspect,
                &aspect.replace("SHAPE_ASPECT(", "SHAPE_ASPECT_RELATIONSHIP("),
            ),
        ),
        (
            "no geometry assignment",
            edit(
                assignment,
                &assignment.replace("Shape for Remus", "Shape for Someone"),
            ),
        ),
        (
            "geometry of another representation type",
            edit(
                geometry,
                &geometry.replace("SHAPE_REPRESENTATION(", "REPRESENTATION("),
            ),
        ),
        (
            "dangling surface",
            edit(
                geometry,
                &geometry.replace(&format!("(#{})", surface_of(geometry)), "(#999999)"),
            ),
        ),
        ("a plane's surface", {
            let plane = text.lines().find(|line| line.contains("= PLANE(")).unwrap();
            edit(
                geometry,
                &geometry.replace(
                    &format!("(#{})", surface_of(geometry)),
                    &format!("(#{})", entity(plane)),
                ),
            )
        }),
        (
            "duplicate property link",
            text.replacen(
                link,
                &format!(
                    "{link}\n#999998 = PROPERTY_DEFINITION_REPRESENTATION(#{}, #{});",
                    entity(property),
                    entity(representation)
                ),
                1,
            ),
        ),
    ];
    for (label, mutated) in mutations {
        assert_ne!(mutated, text, "{label}: the mutation applies");
        let mut back = Topology::new();
        let read = read_step(&mutated, &mut back)
            .unwrap_or_else(|error| panic!("{label}: the import failed: {error}"));
        assert_eq!(read.len(), 1, "{label}");
        assert_eq!(solid_faces(&back, read[0]).unwrap().len(), faces, "{label}");
        assert_eq!(
            any_records(&back, read[0]),
            1,
            "{label}: only the intact record is kept"
        );
        assert_eq!(trusted_records(&back, read[0]).len(), 1, "{label}");
    }
    // The untouched file keeps both, so each mutation above dropped one.
    let (back, read) = import(&text);
    assert_eq!(any_records(&back, read), 2);
    // A payload spelled with a Part 21 escape is the same string, and reads.
    let escaped = with_payload(
        &text,
        item,
        &good.replacen(' ', &format!("{0}X{0}20", '\\'), 1),
    );
    assert!(line_of(&escaped, entity(item)).contains("v1\\X\\20"));
    let (back, read) = import(&escaped);
    assert_eq!(any_records(&back, read), 2);
}

/// The records ride through the other STEP entry points: the checked
/// validation-property reader (with declarations written alongside), the
/// product-structure reader and the assembly writer and reader, which write
/// a shared solid's records once.
#[test]
fn the_records_survive_the_other_step_entry_points() {
    let (topo, solid) = shoulder_cap();
    let records = trusted_records(&topo, solid);

    let options = StepWriteOptions {
        validation_properties: true,
        ..StepWriteOptions::default()
    };
    let text = write_step_with_options(&topo, &[solid], &options).unwrap();
    assert_eq!(payload_lines(&text).len(), 2);
    let mut back = Topology::new();
    let read = read_step_with_validation(
        &text,
        &mut back,
        ImportLimits::default(),
        StepValidationOptions::default(),
    )
    .unwrap();
    assert_eq!(read.validation().len(), 1);
    assert!(read.validation()[0].declared.is_some());
    assert!(
        read.validation()[0].diagnostics.is_empty(),
        "{:?}",
        read.validation()[0].diagnostics
    );
    assert_eq!(trusted_records(&back, read.solids()[0]), records);

    let plain = write_step(&topo, &[solid]).unwrap();
    let mut back = Topology::new();
    let structure = read_step_structure(&plain, &mut back).unwrap();
    assert_eq!(structure.solids.len(), 1);
    assert_eq!(trusted_records(&back, structure.solids[0]), records);

    let mut assembly = Assembly::new("pair");
    assembly.add_root_component("left", solid, Mat4::identity());
    assembly.add_root_component("right", solid, Mat4::translation(50.0, 0.0, 0.0));
    let text = write_step_assembly(&topo, &assembly).unwrap();
    assert_eq!(
        payload_lines(&text).len(),
        2,
        "a shared solid's records once"
    );
    let mut back = Topology::new();
    let read = read_step_assembly(&text, &mut back).unwrap();
    assert_eq!(read.solids.len(), 1);
    assert_eq!(trusted_records(&back, read.solids[0]), records);
}
