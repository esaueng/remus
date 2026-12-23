//! Fixtures and checks shared by the direct face move tests: parts built at
//! a scale and placed in a frame, and what an accepted or refused move has
//! to satisfy.

#![allow(dead_code, clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::extrude::extrude;
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::{measure, tessellate, validate};
use remus_topology::Topology;
use remus_topology::builder::{make_planar_face_from_wire, make_polygon_wire};
use remus_topology::explorer::{solid_entity_counts, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// The scales every positive case runs at.
pub const SCALES: [f64; 3] = [1e-2, 1.0, 1e2];

/// Where a part stands: as built, turned off the axes, and turned and moved
/// far out: a thousand times the part's size, and at most 9000.
pub fn placements(scale: f64) -> [(&'static str, Mat4); 3] {
    let turned = rotation_degrees(Vec3::new(0.3, -0.7, 0.5), 37.0, Point3::new(0.0, 0.0, 0.0))
        .expect("a rotation");
    [
        ("as built", Mat4::identity()),
        ("turned", turned),
        ("far out", moved_out(9000.0 * scale.min(1.0)) * turned),
    ]
}

/// About `far` out along each axis.
pub fn moved_out(far: f64) -> Mat4 {
    Mat4::translation(far, -0.8 * far, 0.6 * far)
}

/// One part under test: its arena, its body, and the frame that takes the
/// drawing's coordinates (before scaling) into the world.
pub struct Part {
    pub topo: Topology,
    pub solid: SolidId,
    pub scale: f64,
    pub place: Mat4,
    pub label: String,
}

impl Part {
    /// `build` a body at `scale` and place it.
    pub fn new(
        label: &str,
        scale: f64,
        (at, place): (&str, Mat4),
        build: impl FnOnce(&mut Topology, f64) -> SolidId,
    ) -> Self {
        let _ = env_logger::builder().is_test(true).try_init();
        let mut topo = Topology::new();
        let solid = build(&mut topo, scale);
        if place != Mat4::identity() {
            transform_solid(&mut topo, solid, &place).expect("placed");
        }
        Self {
            topo,
            solid,
            scale,
            place,
            label: format!("{label}, scale {scale}, {at}"),
        }
    }

    /// A point of the drawing in the world.
    pub fn world(&self, [x, y, z]: [f64; 3]) -> Point3 {
        let s = self.scale;
        self.place.mul_point(Point3::new(x * s, y * s, z * s))
    }

    /// The face nearest a point of the drawing, for a part so far out that
    /// its coordinates' rounding passes [`Self::face`]'s.
    pub fn nearest_face(&self, on: [f64; 3]) -> FaceId {
        let point = self.world(on);
        solid_faces(&self.topo, self.solid)
            .unwrap()
            .into_iter()
            .filter_map(|face| {
                remus_check::distance::point_to_face(&self.topo, point, face)
                    .ok()
                    .flatten()
                    .map(|(distance, _)| (distance, face))
            })
            .min_by(|one, two| one.0.total_cmp(&two.0))
            .unwrap()
            .1
    }

    /// The one face through a point of the drawing.
    pub fn face(&self, on: [f64; 3]) -> FaceId {
        let point = self.world(on);
        let found: Vec<FaceId> = solid_faces(&self.topo, self.solid)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                matches!(
                    remus_check::distance::point_to_face(&self.topo, point, face),
                    Ok(Some((distance, _))) if distance < 1e-6 * self.scale
                )
            })
            .collect();
        assert_eq!(found.len(), 1, "{}: one face at {on:?}", self.label);
        found[0]
    }

    /// The part's cylindrical face of `radius` (in the drawing).
    pub fn wall(&self, radius: f64) -> FaceId {
        self.wall_of(self.solid, radius)
    }

    /// The cylindrical face of `body` of `radius` (in the drawing).
    pub fn wall_of(&self, body: SolidId, radius: f64) -> FaceId {
        solid_faces(&self.topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(self.topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c)
                    if (c.radius() - radius * self.scale).abs() < 1e-9 * self.scale)
            })
            .unwrap_or_else(|| panic!("{}: a wall of radius {radius}", self.label))
    }

    /// `body` is sound, with the closed-form volume and area (both of the
    /// drawing) and the probes' material.
    pub fn assert_body(
        &self,
        body: SolidId,
        volume: f64,
        area: f64,
        inside: &[[f64; 3]],
        outside: &[[f64; 3]],
    ) {
        let (topo, label, s) = (&self.topo, &self.label, self.scale);
        let report = validate::validate_solid(topo, body).unwrap();
        assert!(report.is_valid(), "{label}: {:?}", report.issues);
        let options = remus_check::validate::ValidateOptions::default();
        let report = remus_check::validate::validate_solid(topo, body, &options).unwrap();
        let bounds = measure::solid_bounding_box(topo, body).unwrap();
        // The check crate's certificate for a cylinder's rim gives up on
        // rounding for radii and coordinates in the thousands (for a bore's
        // rims too): it says so, which is not a mismatch.
        let reach = [bounds.min, bounds.max]
            .iter()
            .flat_map(|corner| corner.0)
            .fold(0.0_f64, |most, value| most.max(value.abs()));
        let wrong: Vec<_> = report
            .issues
            .iter()
            .filter(|issue| {
                issue.severity == remus_check::validate::Severity::Error
                    && !(reach > 1e3
                        && issue
                            .description
                            .starts_with("same_parameter_proof_unavailable"))
            })
            .collect();
        assert!(wrong.is_empty(), "{label}: {wrong:?}");

        let deflection = 1e-3 * (bounds.max - bounds.min).length();
        let mesh = tessellate::tessellate_solid(topo, body, deflection).unwrap();
        assert!(
            tessellate::welded_mesh_quality(&mesh).is_watertight(),
            "{label}: the mesh is open"
        );

        let near = |got: f64, want: f64, what: &str| {
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{label}: {what} {got}, not {want}"
            );
        };
        near(
            measure::solid_volume(topo, body, deflection).unwrap(),
            volume * s * s * s,
            "volume",
        );
        near(
            measure::solid_surface_area(topo, body, deflection).unwrap(),
            area * s * s,
            "area",
        );
        for (points, want) in [
            (inside, PointClassification::Inside),
            (outside, PointClassification::Outside),
        ] {
            for &point in points {
                let got =
                    classify_point(topo, body, self.world(point), &ClassifyOptions::default())
                        .unwrap();
                assert_eq!(got, want, "{label}: probe {point:?}");
            }
        }
    }

    /// The faces, edges and vertices of `body`.
    pub fn census(&self, body: SolidId) -> (usize, usize, usize) {
        solid_entity_counts(&self.topo, body).unwrap()
    }

    /// Every live entity of the arena, its attributes and its journal. The
    /// arena's mutation counter (the last line) moves on a rollback.
    pub fn state(&self) -> String {
        let state = remus_topology::topology::live_state(&self.topo);
        state.rsplit_once('\n').expect("several lines").0.to_owned()
    }

    /// `edit` refuses and leaves the arena as it was, down to its handle
    /// slots: the next entity gets the handle it would have had. Returns the
    /// refusal.
    pub fn refuses<T>(
        &mut self,
        edit: impl FnOnce(&mut Topology, SolidId) -> Result<T, remus_operations::OperationsError>,
    ) -> remus_operations::OperationsError {
        let slots = self.topo.allocated_slot_count();
        let error = self.refuses_after_a_rebuild(edit);
        assert_eq!(
            self.topo.allocated_slot_count(),
            slots,
            "{}: the refusal retired handle slots: {error}",
            self.label
        );
        error
    }

    /// `edit` refuses and every live entity is as it was. The rebuild that
    /// keeps the source's topology runs in the caller's arena, so where it
    /// is what refuses, the slots it used stay retired. Returns the refusal.
    pub fn refuses_after_a_rebuild<T>(
        &mut self,
        edit: impl FnOnce(&mut Topology, SolidId) -> Result<T, remus_operations::OperationsError>,
    ) -> remus_operations::OperationsError {
        let before = self.state();
        let solid = self.solid;
        let Err(error) = edit(&mut self.topo, solid) else {
            panic!("{}: the edit was accepted", self.label);
        };
        assert!(
            self.state() == before,
            "{}: the refusal changed the arena",
            self.label
        );
        error
    }
}

/// `outline` (counter-clockwise, in the drawing's `xy` plane) extruded along
/// `z` from `z0` to `z1`.
pub fn prism(topo: &mut Topology, s: f64, outline: &[[f64; 2]], [z0, z1]: [f64; 2]) -> SolidId {
    let points: Vec<Point3> = outline
        .iter()
        .map(|&[x, y]| Point3::new(x * s, y * s, z0 * s))
        .collect();
    let wire = make_polygon_wire(topo, &points, 1e-7).unwrap();
    let face = make_planar_face_from_wire(topo, wire).unwrap();
    extrude(topo, face, Vec3::new(0.0, 0.0, 1.0), (z1 - z0) * s).unwrap()
}

/// A box between two corners of the drawing.
pub fn block(topo: &mut Topology, s: f64, min: [f64; 3], max: [f64; 3]) -> SolidId {
    let body = remus_operations::primitives::make_box(
        topo,
        (max[0] - min[0]) * s,
        (max[1] - min[1]) * s,
        (max[2] - min[2]) * s,
    )
    .unwrap();
    let to = Mat4::translation(min[0] * s, min[1] * s, min[2] * s);
    transform_solid(topo, body, &to).unwrap();
    body
}

/// A cylinder along `z` standing on `foot`.
pub fn post(topo: &mut Topology, s: f64, foot: [f64; 3], radius: f64, height: f64) -> SolidId {
    let body = remus_operations::primitives::make_cylinder(topo, radius * s, height * s).unwrap();
    let to = Mat4::translation(foot[0] * s, foot[1] * s, foot[2] * s);
    transform_solid(topo, body, &to).unwrap();
    body
}
