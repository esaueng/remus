// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Ray-cast point-in-solid classification (canonical implementation).
//!
//! Shoots rays from a sample point and counts boundary crossings
//! to determine inside/outside status.
//!
//! NOTE: `remus_check::classify` is a second, independent ray classifier;
//! RFC 0008 (`docs/design/rfc-0008-unified-classification.md`) plans their
//! merge, and `crates/io/tests/classify_engine_oracle.rs` pins where they
//! disagree.

use remus_math::predicates::point_in_polygon;
use remus_math::ray::TangentPolicy;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use crate::builder::FaceClass;
use crate::error::AlgoError;
use crate::perf::RayWork;
use remus_math::compact_sort::CompactSort;

/// A NURBS face that covers its surface's whole parameter domain, with the
/// line-intersection seed grid built once for the many rays cast at it.
struct FullDomainNurbs {
    surface: remus_math::nurbs::surface::NurbsSurface,
    grid: remus_math::nurbs::intersection::LineSurfaceSeedGrid,
}

/// The chart outlines of a [`FaceGeom::ChartTrimmedCylinder`].
struct ChartTrim {
    outer: crate::chart_trim::ChartLoop,
    holes: Vec<crate::chart_trim::ChartLoop>,
}

/// Seed-grid resolution for [`FaceGeom::FullDomainNurbs`], as the check
/// crate's NURBS ray path uses.
const NURBS_RAY_SAMPLES: usize = 20;

/// Per-face geometry used for ray crossing tests.
enum FaceGeom {
    /// A sphere face bounded by circular arcs on its sphere. Crossings are
    /// the exact ray/sphere roots that the face's arc trim contains. The
    /// planar polygon fallback flattens such a face into its boundary plane:
    /// a hemisphere bounded by the equator becomes the equatorial disc.
    TrimmedSphere {
        surface: remus_math::surfaces::SphericalSurface,
        trim: Box<super::sphere_patch::SphereTrim>,
    },
    /// Exact torus crossings restricted by a sampled local trim in UV space.
    TrimmedTorus {
        surface: remus_math::surfaces::ToroidalSurface,
        trim: super::torus_patch::TorusTrim,
    },
    /// Exact torus crossings on a band along the ring between two loops that
    /// each wind the tube (see [`super::torus_patch::TorusBandTrim`]).
    TorusBand {
        surface: remus_math::surfaces::ToroidalSurface,
        trim: Box<super::torus_patch::TorusBandTrim>,
    },
    /// A planar (or planar-approximated) face: the supporting plane, and the
    /// boundary and hole polygons projected into it.
    Planar {
        normal: Vec3,
        d: f64,
        /// Projection plane of the polygons, chosen from `normal`.
        axis: Axis,
        face: PlanarFace,
    },
    /// A full-period cylindrical face (e.g. a bore lateral). Crossings are
    /// computed analytically — a flat polygon approximation counts one
    /// crossing where the real surface has two, flipping the parity.
    ///
    /// `hole_bands` are full-circumference v-ranges carved out of the lateral
    /// (a flush-cap interaction can leave such a holed lateral). A crossing
    /// whose axial parameter falls inside a hole band is excluded.
    Cylinder {
        surface: remus_math::surfaces::CylindricalSurface,
        v_min: f64,
        v_max: f64,
        hole_bands: Vec<(f64, f64)>,
        /// For a partial-arc patch (e.g. a rounded-rect corner quarter), the
        /// angular range NOT covered by the face — a crossing whose `u`
        /// (circumferential parameter) falls in this gap is off the patch and
        /// excluded. `None` for a full-period lateral.
        u_gap: Option<(f64, f64)>,
    },
    /// A partial cylindrical patch whose trim is not a rectangle in its
    /// `(u, v)` chart, such as a helical gear's tip land bounded by two
    /// helices. Crossings are the exact ray/cylinder roots whose chart point
    /// lies inside the trim polygon. The polygon lives in the length-scaled
    /// chart `(r·u, v)` with `u` unwrapped about `centre_u`. The rectangle
    /// the `Cylinder` variant assumes is the union over `v` of every angular
    /// span, which is wider than such a patch near its rims and counts a
    /// neighbouring patch's crossing twice.
    TrimmedCylinder {
        surface: remus_math::surfaces::CylindricalSurface,
        polygon: Vec<Point2>,
        centre_u: f64,
    },
    /// A cylindrical face whose outer wire closes in the `(u, v)` chart and
    /// which carries ordinary holes, or a bay notched into that outer wire:
    /// a bore wall another bore crosses, a tunnel wall a bore has bitten.
    /// Crossings are the exact ray/cylinder roots whose chart point lies
    /// inside the outer outline and outside every hole. Neither older model
    /// describes such a face: the full-period band counts crossings through
    /// the bay, and the planar fallback flattens a holed wall altogether.
    ChartTrimmedCylinder {
        surface: remus_math::surfaces::CylindricalSurface,
        trim: Box<ChartTrim>,
    },
    /// A cylindrical face bounded only by rulings and by arcs of circles
    /// across the axis, which none of the models above reads: a boss wall
    /// unified across a block's top, whose bottom rim steps round the block
    /// while its top rim is a whole circle in an inner wire. Crossings are
    /// the exact ray/cylinder roots that the parity along their ruling puts
    /// on the face ([`crate::ruling_trim`]); the planar fallback would
    /// flatten such a wall.
    RulingCylinder {
        surface: remus_math::surfaces::CylindricalSurface,
        trim: Box<crate::ruling_trim::RulingTrim>,
    },
    /// A NURBS face bounded by its own parameter domain, such as a helical
    /// gear flank or root fillet swept between its end curves. Crossings are
    /// the exact ray/surface roots, every one inside the face. The planar
    /// polygon fallback flattens such a twisted patch and gains or loses
    /// crossings.
    FullDomainNurbs(Box<FullDomainNurbs>),
    /// A conical face without inner wires, full-period or partial-arc.
    /// Crossings come from the ray/double-cone quadratic filtered to the
    /// face's slant range (`v` = distance from apex along the generator,
    /// which also rejects mirror-nappe hits) and angular patch. The flat
    /// polygon fallback mis-counts crossings against a strongly curved
    /// tapered corner patch, flipping the parity for nearby points.
    Cone {
        surface: remus_math::surfaces::ConicalSurface,
        v_min: f64,
        v_max: f64,
        u_gap: Option<(f64, f64)>,
    },
    /// A conical face with holes, or whose outline is not a rectangle in its
    /// `(u, v)` chart: a frustum's lateral under a label wrapped onto it, or
    /// that label's cap. Crossings are the exact ray/cone roots inside the
    /// outer outline and outside every hole. The planar fallback flattened a
    /// holed lateral into the disc of its rim, and points well inside the
    /// frustum read as outside.
    TrimmedCone {
        surface: remus_math::surfaces::ConicalSurface,
        outlines: Box<crate::cone_trim::ConeOutlines>,
    },
    /// A toroidal face covering the full major (u) revolution: either the
    /// whole torus (degenerate fundamental-polygon boundary — previously
    /// dropped from parity counting entirely) or a tube-angle band bounded
    /// by full rim circles. Crossings come from the residual-verified
    /// ray/torus quartic in `remus_math`, filtered to the tube-angle band.
    /// The flat polygon fallback mis-counts against the doubly-curved
    /// surface (up to four real crossings per ray).
    Torus {
        surface: remus_math::surfaces::ToroidalSurface,
        /// Tube-angle band as `(v_start, span)` with `span` in `(0, TAU)`,
        /// membership tested periodically from `v_start`. `None` = the full
        /// tube (whole torus).
        v_band: Option<(f64, f64)>,
        /// Major-angle band; None denotes a full revolution.
        u_band: Option<(f64, f64)>,
    },
}

impl FaceGeom {
    /// A planar face with outer polygon `verts`, hole polygons `holes`, and the
    /// supporting plane `normal · x = d`.
    fn planar(verts: Vec<Point3>, holes: Vec<Vec<Point3>>, normal: Vec3, d: f64) -> Self {
        let outer = (verts, Vec::new());
        let holes = holes.into_iter().map(|h| (h, Vec::new())).collect();
        Self::planar_with_arcs(outer, holes, normal, d)
    }

    /// [`Self::planar`] with the circular arcs each polygon chords, as
    /// [`wire_polygon_arcs`] reports them.
    fn planar_with_arcs(
        outer: (Vec<Point3>, Vec<Option<ChordArc>>),
        holes: Vec<(Vec<Point3>, Vec<Option<ChordArc>>)>,
        normal: Vec3,
        d: f64,
    ) -> Self {
        let axis = Axis::of(normal);
        Self::Planar {
            normal,
            d,
            axis,
            face: PlanarFace::new(outer, holes, normal, axis),
        }
    }
}

/// The circle a boundary polygon segment is a chord of.
///
/// A planar face bounded by circles is tested against inscribed polygons, and
/// a chord falls short of its arc by the sagitta: 0.28 mm on the 17-gon of a
/// 16.5 mm rim, more on a split rim's arcs. A hit in that circular segment
/// lies inside the face but outside the polygon, so the loop's containment is
/// flipped there: the polygon and its circular segments together are the
/// exact region.
#[derive(Debug, Clone, Copy)]
struct ChordArc {
    center: Point3,
    /// The circle's axis.
    axis: Vec3,
    radius: f64,
    /// How far the arc stands off its chord.
    sagitta: f64,
    /// Whether the circle was read in the face's own plane, as a spline arc's
    /// is ([`super::conic_span::circle_of_span`]).
    level: bool,
}

/// The circle an edge runs along, and whether the plane of its face gave it.
type EdgeCircle = (remus_math::curves::Circle3D, bool);

/// Those of `arcs` that lie in the plane `normal . x = d`.
///
/// A native circle states its own plane. One read in the face's plane has that
/// normal, and lies as close to the plane as its edge does.
fn arcs_in_plane(arcs: Vec<Option<ChordArc>>, normal: Vec3, d: f64) -> Vec<Option<ChordArc>> {
    arcs.into_iter()
        .map(|arc| {
            arc.filter(|arc| {
                let off = (dot_normal_point(normal, arc.center) - d).abs();
                if arc.level {
                    return off <= (2e-9 * arc.radius).max(Tolerance::default().linear);
                }
                arc.axis.cross(normal).length() <= 1e-9 && off <= 1e-9 * arc.radius.max(1.0)
            })
        })
        .collect()
}

/// The coordinate plane a planar face's polygons are projected into: the one
/// most nearly parallel to the face, chosen exactly as [`point_in_face_3d`]
/// chooses it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Axis {
    Xy,
    Xz,
    Yz,
}

impl Axis {
    fn of(normal: Vec3) -> Self {
        let ax = normal.x().abs();
        let ay = normal.y().abs();
        let az = normal.z().abs();
        if az >= ax && az >= ay {
            Self::Xy
        } else if ay >= ax {
            Self::Xz
        } else {
            Self::Yz
        }
    }

    fn project(self, p: Point3) -> Point2 {
        match self {
            Self::Xy => Point2::new(p.x(), p.y()),
            Self::Xz => Point2::new(p.x(), p.z()),
            Self::Yz => Point2::new(p.y(), p.z()),
        }
    }
}

/// Smallest nonzero magnitude of a [`gate_coord`].
const GATE_MIN: f64 = 1e-140;
/// Largest magnitude of a [`gate_coord`].
const GATE_MAX: f64 = 1e100;

/// A coordinate the polygon gate reasons about: zero, or a magnitude in
/// `[GATE_MIN, GATE_MAX]`. Such coordinates are multiples of 2^-518 below
/// 2^333, so every product `orient2d` forms from them stays finite and is
/// exact or rounds with a relative error (a product below the normal range
/// is a multiple of 2^-1036, exactly representable), which is what its exact
/// sign rests on.
fn gate_coord(c: f64) -> bool {
    c == 0.0 || (GATE_MIN..=GATE_MAX).contains(&c.abs())
}

/// Whether the polygon gate may settle a hit projecting to `p` with grazing
/// distance `near` (see [`PlanarFace`]).
fn gate_applies(near: f64, p: Point2) -> bool {
    (GATE_MIN..=GATE_MAX).contains(&near) && gate_coord(p.x()) && gate_coord(p.y())
}

/// Whether `p` lies outside the bounds `[min_u, min_v, max_u, max_v]` grown by
/// `margin`. Only definite comparisons report outside, so a NaN coordinate,
/// bound or margin never does.
fn outside(p: Point2, bounds: [f64; 4], margin: f64) -> bool {
    p.x() < bounds[0] - margin
        || p.y() < bounds[1] - margin
        || p.x() > bounds[2] + margin
        || p.y() > bounds[3] + margin
}

/// Bounds `[min_u, min_v, max_u, max_v]` of `pts`.
fn bounds_of(pts: &[Point2]) -> [f64; 4] {
    pts.iter().fold(
        [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ],
        |b, p| {
            [
                b[0].min(p.x()),
                b[1].min(p.y()),
                b[2].max(p.x()),
                b[3].max(p.y()),
            ]
        },
    )
}

/// A planar face's boundary prepared for the polygon test.
///
/// For a plane hit `hit` projecting to `p`, the test reports whether the face
/// counts a crossing (`p` inside the outer loop and outside every hole) and
/// whether the hit grazes the boundary (some segment within `near` of it).
/// Most faces a ray's plane hit lands on are far from it, so a gate settles
/// them from bounding boxes in the projection plane, without distance or
/// winding work. Every answer the gate gives is the one the exact test gives:
///
/// - Containment. A point strictly outside a loop's bounding box has winding
///   number 0: north or south of it no edge passes the half-open crossing
///   test; east of it every upward edge has the point on its right and every
///   downward edge on its left, so none counts; west of it the loop's upward
///   and downward crossings cancel. This rests on exact `orient2d` signs,
///   which every [`gate_coord`] input guarantees.
/// - Graze. Dropping a coordinate never lengthens a vector, so the 3D
///   distance to a segment is at least the projected point's gap to the
///   segment's projected bounds. The computed foot point leaves those bounds
///   by at most about `3u·scale` (`u` = 2^-53, `scale` = the face's largest
///   |coordinate|) and the rest of the distance rounds monotonically, so a
///   gap above `2·near + 16ε·scale` computes to a distance above `near`.
///   `near ≥ GATE_MIN` keeps every square involved a normal number.
///
/// Faces with any other coordinate, and hits or a `near` [`gate_applies`]
/// rejects, take the exact test.
struct PlanarFace {
    /// Bounds of every loop's projection.
    union_box: [f64; 4],
    /// `16ε · scale`, the rounding allowance of the graze margin.
    slack: f64,
    /// Every coordinate of every loop is a [`gate_coord`].
    cullable: bool,
    /// The supporting plane's normal, which orients the arc chords.
    normal: Vec3,
    loops: Box<PlanarLoops>,
}

/// The outer loop and the hole loops of a planar face.
struct PlanarLoops {
    outer: Loop,
    holes: Vec<Loop>,
}

/// A boundary loop: its vertices, their projection, and its projected bounds.
struct Loop {
    pts: Vec<Point3>,
    flat: Vec<Point2>,
    /// Bounds of the projected loop, its circular segments included.
    bounds: [f64; 4],
    /// The arc segment `i` (from `pts[i]` to the next point) chords, if any;
    /// empty when no segment chords an arc.
    arcs: Vec<Option<ChordArc>>,
}

impl Loop {
    fn new(pts: Vec<Point3>, arcs: Vec<Option<ChordArc>>, axis: Axis) -> Self {
        let flat: Vec<Point2> = pts.iter().map(|&p| axis.project(p)).collect();
        let mut bounds = bounds_of(&flat);
        // An arc lies within its sagitta of its chord.
        for (i, arc) in arcs.iter().enumerate() {
            if let Some(arc) = arc {
                let (a, b) = (flat[i], flat[(i + 1) % flat.len()]);
                bounds = [
                    bounds[0].min(a.x().min(b.x()) - arc.sagitta),
                    bounds[1].min(a.y().min(b.y()) - arc.sagitta),
                    bounds[2].max(a.x().max(b.x()) + arc.sagitta),
                    bounds[3].max(a.y().max(b.y()) + arc.sagitta),
                ];
            }
        }
        Self {
            pts,
            flat,
            bounds,
            arcs,
        }
    }

    /// The circular segments of this loop's arc chords that hold `hit`, and
    /// whether `hit` lies within `near` of one of those arcs. `normal` is the
    /// face plane's.
    fn arc_segments(&self, hit: Point3, normal: Vec3, near: f64) -> (usize, bool) {
        let n = self.pts.len();
        let mut held = 0;
        let mut grazes = false;
        for (i, arc) in self.arcs.iter().enumerate() {
            let Some(arc) = arc else { continue };
            let (a, b) = (self.pts[i], self.pts[(i + 1) % n]);
            let chord = b - a;
            // The centre and the arc lie on opposite sides of the chord.
            let centre_side = chord.cross(arc.center - a).dot(normal);
            let hit_side = chord.cross(hit - a).dot(normal);
            if centre_side == 0.0 || hit_side * centre_side > 0.0 {
                continue;
            }
            let distance = (hit - arc.center).length();
            if distance < arc.radius {
                held += 1;
            }
            grazes |= (distance - arc.radius).abs() <= near;
        }
        (held, grazes)
    }

    /// Whether some segment lies within `near` of `hit`, computing the
    /// distance only to segments whose projected bounds `p` comes within
    /// `margin` of. Equals `dist_to_polygon_boundary(hit, pts) <= near` under
    /// the gate's conditions (finite `near`, so `min ≤ near` is `any ≤ near`).
    fn grazes(&self, hit: Point3, p: Point2, near: f64, margin: f64) -> bool {
        let n = self.pts.len();
        !outside(p, self.bounds, margin)
            && (0..n).any(|i| {
                let j = (i + 1) % n;
                let (a, b) = (self.flat[i], self.flat[j]);
                let bounds = [
                    a.x().min(b.x()),
                    a.y().min(b.y()),
                    a.x().max(b.x()),
                    a.y().max(b.y()),
                ];
                !outside(p, bounds, margin)
                    && segment_distance(hit, self.pts[i], self.pts[j]) <= near
            })
    }
}

impl PlanarFace {
    fn new(
        (verts, arcs): (Vec<Point3>, Vec<Option<ChordArc>>),
        holes: Vec<(Vec<Point3>, Vec<Option<ChordArc>>)>,
        normal: Vec3,
        axis: Axis,
    ) -> Self {
        let mut scale = 0.0_f64;
        let mut cullable = true;
        for p in verts.iter().chain(holes.iter().flat_map(|h| h.0.iter())) {
            for c in [p.x(), p.y(), p.z()] {
                cullable &= gate_coord(c);
                scale = scale.max(c.abs());
            }
        }
        let outer = Loop::new(verts, arcs, axis);
        let holes: Vec<Loop> = holes
            .into_iter()
            .map(|(h, arcs)| Loop::new(h, arcs, axis))
            .collect();
        let union_box = holes.iter().fold(outer.bounds, |u, h| {
            [
                u[0].min(h.bounds[0]),
                u[1].min(h.bounds[1]),
                u[2].max(h.bounds[2]),
                u[3].max(h.bounds[3]),
            ]
        });
        Self {
            union_box,
            slack: 16.0 * f64::EPSILON * scale,
            cullable,
            normal,
            loops: Box::new(PlanarLoops { outer, holes }),
        }
    }

    /// The `RAYTRACE` label of the face.
    fn kind(&self) -> String {
        format!("Planar({})", self.loops.outer.pts.len())
    }

    /// Crossing count and graze flag of a ray whose plane hit `hit` (with
    /// projection `p`) lies ahead of its origin: hits inside a hole do not
    /// count, and a hit within `near` of any boundary segment grazes.
    fn polygon_hit(&self, hit: Point3, p: Point2, near: f64) -> (i32, bool) {
        crate::perf::bump_ray_work(RayWork::PolygonTest);
        let PlanarLoops { outer, holes } = &*self.loops;
        // A hit in an odd number of a loop's circular segments flips the
        // polygon's verdict (see [`ChordArc`]).
        let arc_graze = std::cell::Cell::new(false);
        let arcs_flip = |l: &Loop| {
            if l.arcs.is_empty() {
                return false;
            }
            let (held, grazes) = l.arc_segments(hit, self.normal, near);
            arc_graze.set(arc_graze.get() | grazes);
            held % 2 == 1
        };
        let (graze, inside) = if self.cullable && gate_applies(near, p) {
            let margin = 2.0 * near + self.slack;
            if outside(p, self.union_box, margin) {
                crate::perf::bump_ray_work(RayWork::FaceSkip);
                return (0, false);
            }
            let graze = std::iter::once(outer)
                .chain(holes)
                .any(|l| l.grazes(hit, p, near, margin));
            let inside =
                |l: &Loop| !outside(p, l.bounds, 0.0) && (winds(p, &l.flat) != arcs_flip(l));
            (graze, inside(outer) && !holes.iter().any(inside))
        } else {
            let graze = dist_to_polygon_boundary(hit, &outer.pts) <= near
                || holes
                    .iter()
                    .any(|h| dist_to_polygon_boundary(hit, &h.pts) <= near);
            let inside = |l: &Loop| winds(p, &l.flat) != arcs_flip(l);
            (graze, inside(outer) && !holes.iter().any(inside))
        };
        (i32::from(inside), graze || arc_graze.get())
    }
}

/// `p` has a nonzero winding number about the projected loop `flat`.
fn winds(p: Point2, flat: &[Point2]) -> bool {
    crate::perf::bump_ray_work(RayWork::Winding);
    point_in_polygon(p, flat)
}

/// The cardinal ray directions (`RAY_DIRS[..3]`), then the generic ones a
/// vote re-casts with (`RAY_DIRS[3..]`, see `votes_from_geoms`): normalized
/// √-prime component vectors that never run parallel to an axis-aligned
/// plane.
const RAY_DIRS: [Vec3; 6] = [
    Vec3::new(0.0, 0.0, 1.0),
    Vec3::new(1.0, 0.0, 0.0),
    Vec3::new(0.0, 1.0, 0.0),
    Vec3::new(
        0.447_213_595_499_957_9,
        0.547_722_557_505_166_1,
        std::f64::consts::FRAC_1_SQRT_2,
    ),
    Vec3::new(-0.5, 0.763_762_615_825_973_4, 0.408_248_290_463_863),
    Vec3::new(
        0.597_614_304_667_196_8,
        -0.377_964_473_009_227_2,
        std::f64::consts::FRAC_1_SQRT_2,
    ),
];

/// Planar faces that share one supporting plane, bit for bit.
///
/// A ray's plane hit (`plane_hit`) reads only the ray and the plane
/// `(normal, d)`, so every face of a group gets the same one: it is computed
/// once per group and ray, and a ray parallel to the plane or meeting it
/// behind its origin skips the group's faces outright.
struct PlaneGroup {
    normal: Vec3,
    d: f64,
    /// Projection plane of the faces' polygons, chosen from `normal`.
    axis: Axis,
    /// `normal · RAY_DIRS[k]`, the plane-hit denominator of each ray.
    denoms: [f64; 6],
    faces: Vec<PlanarFace>,
}

/// A solid's ray-cast geometry: its planar faces grouped by supporting plane,
/// and every other face.
struct FaceGeoms {
    /// Groups in the order their first face was collected; faces keep their
    /// collection order within a group.
    planes: Vec<PlaneGroup>,
    others: Vec<FaceGeom>,
}

impl FaceGeoms {
    /// Group the planar faces of `geoms` by the exact bits of their plane
    /// `(normal, d)`. Planes equal only up to rounding, or up to the sign of
    /// a zero, stay apart: their hits may differ.
    fn new(geoms: Vec<FaceGeom>) -> Self {
        let mut planes: Vec<PlaneGroup> = Vec::new();
        let mut others = Vec::new();
        let mut index: std::collections::BTreeMap<[u64; 4], usize> =
            std::collections::BTreeMap::new();
        for geom in geoms {
            let FaceGeom::Planar {
                normal,
                d,
                axis,
                face,
            } = geom
            else {
                others.push(geom);
                continue;
            };
            crate::perf::bump_ray_work(RayWork::PlanarFace);
            let key = [
                normal.x().to_bits(),
                normal.y().to_bits(),
                normal.z().to_bits(),
                d.to_bits(),
            ];
            let slot = *index.entry(key).or_insert_with(|| {
                crate::perf::bump_ray_work(RayWork::PlaneGroup);
                planes.push(PlaneGroup {
                    normal,
                    d,
                    axis,
                    denoms: RAY_DIRS.map(|dir| normal.dot(dir)),
                    faces: Vec::new(),
                });
                planes.len() - 1
            });
            planes[slot].faces.push(face);
        }
        Self { planes, others }
    }

    /// Number of faces.
    fn len(&self) -> usize {
        self.planes.iter().map(|g| g.faces.len()).sum::<usize>() + self.others.len()
    }
}

/// Where a ray meets a face's supporting plane.
#[derive(Debug, Clone, Copy, PartialEq)]
enum PlaneHit {
    /// The ray runs parallel to the plane; `true` when its origin lies in it
    /// (within the grazing distance), which makes the ray's parity unreliable.
    Parallel(bool),
    /// The plane lies behind the origin, or within `tol.linear` ahead of it.
    Behind,
    /// The plane is hit ahead of the origin, at this point.
    Ahead(Point3),
}

/// The hit of the ray `origin + t·ray_dir` on the plane `normal · x = d`,
/// given `denom = normal · ray_dir` and `numer = d − normal · origin`.
fn plane_hit(origin: Point3, ray_dir: Vec3, denom: f64, numer: f64, tol: Tolerance) -> PlaneHit {
    crate::perf::bump_ray_work(RayWork::PlaneEval);
    let near = 10.0 * tol.linear;
    let Some(t) = remus_math::ray::plane_parameter(denom, numer, tol.angular) else {
        return PlaneHit::Parallel(numer.abs() <= near);
    };
    if t <= tol.linear {
        return PlaneHit::Behind;
    }
    PlaneHit::Ahead(Point3::new(
        origin.x() + ray_dir.x() * t,
        origin.y() + ray_dir.y() * t,
        origin.z() + ray_dir.z() * t,
    ))
}

/// Classify a point by ray casting against the solid's faces.
///
/// Shoots 3 cardinal rays and uses majority vote; when all three cardinal
/// rays graze degenerate structure the vote is re-cast with 3 fixed
/// generic-direction rays (see `votes_from_geoms`). A point is inside if 2+
/// rays of the deciding triple report an odd crossing count.
///
/// # Errors
///
/// Returns [`AlgoError::ClassificationFailed`] if classification is
/// indeterminate after multiple ray directions.
pub fn classify_ray_cast(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
) -> Result<FaceClass, AlgoError> {
    classify_ray_cast_with_tolerance(topo, solid, point, Tolerance::default())
}

/// Classify a point by ray casting with the caller's tolerance.
///
/// # Errors
///
/// Returns [`AlgoError::ClassificationFailed`] if classification is indeterminate.
pub fn classify_ray_cast_with_tolerance(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    tolerance: Tolerance,
) -> Result<FaceClass, AlgoError> {
    let inside_votes = ray_cast_inside_votes_with_tolerance(topo, solid, point, tolerance)?;
    if inside_votes >= 2 {
        Ok(FaceClass::Inside)
    } else {
        Ok(FaceClass::Outside)
    }
}

/// Number of rays (of three) reporting an odd crossing count.
///
/// A point is classified inside when 2+ of the three rays agree; the raw count
/// distinguishes a confident 3-vote verdict from a grazing 2-vote tie.
///
/// # Errors
///
/// Returns [`AlgoError::ClassificationFailed`] if no face geometry is collected.
pub fn ray_cast_inside_votes(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
) -> Result<u8, AlgoError> {
    ray_cast_inside_votes_with_tolerance(topo, solid, point, Tolerance::default())
}

/// Number of rays reporting an odd crossing count using the caller's tolerance.
///
/// # Errors
///
/// Returns [`AlgoError::ClassificationFailed`] if no face geometry is collected.
pub fn ray_cast_inside_votes_with_tolerance(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    tolerance: Tolerance,
) -> Result<u8, AlgoError> {
    let face_data = FaceGeoms::new(collect_face_geoms(topo, solid)?);
    votes_from_geoms(&face_data, point, tolerance)
}

/// Pre-collected ray-cast geometry for a solid, built once and reused across
/// many point classifications.
///
/// Collecting the geometry samples every face's wire into a polygon (and chains
/// the polylines), which is the dominant cost of a single classification. When
/// classifying many points against the same solid — every sub-face of a boolean
/// against the opposing solid — rebuilding it per point is O(faces) × O(points).
/// Building it once turns that into a single O(faces) pass.
pub struct RayCastGeoms {
    faces: FaceGeoms,
}

impl RayCastGeoms {
    /// Collect the ray-cast geometry for `solid` once.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if a topology lookup fails.
    pub fn new(topo: &Topology, solid: SolidId) -> Result<Self, AlgoError> {
        Ok(Self {
            faces: FaceGeoms::new(collect_face_geoms(topo, solid)?),
        })
    }
}

/// Inside-vote count for `point` using pre-collected geometry.
///
/// Identical to [`ray_cast_inside_votes`] but skips the per-call geometry
/// collection.
///
/// # Errors
///
/// Returns [`AlgoError`] if no face geometry was collected.
pub fn ray_cast_inside_votes_cached(geoms: &RayCastGeoms, point: Point3) -> Result<u8, AlgoError> {
    ray_cast_inside_votes_cached_with_tolerance(geoms, point, Tolerance::default())
}

/// Cached inside-vote count using the caller's tolerance.
///
/// # Errors
///
/// Returns [`AlgoError`] if no face geometry was collected.
pub fn ray_cast_inside_votes_cached_with_tolerance(
    geoms: &RayCastGeoms,
    point: Point3,
    tolerance: Tolerance,
) -> Result<u8, AlgoError> {
    votes_from_geoms(&geoms.faces, point, tolerance)
}

/// Ray-cast classification for `point` using pre-collected geometry.
///
/// # Errors
///
/// Returns [`AlgoError`] if no face geometry was collected.
pub fn classify_ray_cast_cached(
    geoms: &RayCastGeoms,
    point: Point3,
) -> Result<FaceClass, AlgoError> {
    classify_ray_cast_cached_with_tolerance(geoms, point, Tolerance::default())
}

/// Cached ray-cast classification using the caller's tolerance.
///
/// # Errors
///
/// Returns [`AlgoError`] if no face geometry was collected.
pub fn classify_ray_cast_cached_with_tolerance(
    geoms: &RayCastGeoms,
    point: Point3,
    tolerance: Tolerance,
) -> Result<FaceClass, AlgoError> {
    if votes_from_geoms(&geoms.faces, point, tolerance)? >= 2 {
        Ok(FaceClass::Inside)
    } else {
        Ok(FaceClass::Outside)
    }
}

/// Crossing parity and suspicion of the cardinal and then the generic ray
/// triple from `point`, as a vote casts them.
///
/// With `cull` false the torus line cull is skipped: the vote loop before it,
/// kept verbatim as the differential oracle for that skip.
#[doc(hidden)]
#[must_use]
pub fn ray_cast_rays_cached(
    geoms: &RayCastGeoms,
    point: Point3,
    tolerance: Tolerance,
    cull: bool,
) -> [[(bool, bool); 3]; 2] {
    [0, 3].map(|base| {
        if cull {
            cast_rays(&geoms.faces, point, base, tolerance, false)
        } else {
            cast_rays_unculled(&geoms.faces, point, base, tolerance, false)
        }
    })
}

/// `BK_RAY_POINT=x,y,z[,radius]` — the point (and match radius) for `RAYTRACE`.
///
/// Resolved once: the classifier runs this per sub-face, so an env lookup here
/// would land in a hot path.
fn ray_trace_target() -> Option<(Point3, f64)> {
    static TARGET: std::sync::OnceLock<Option<(Point3, f64)>> = std::sync::OnceLock::new();
    *TARGET.get_or_init(|| {
        let spec = std::env::var("BK_RAY_POINT").ok()?;
        let v: Vec<f64> = spec
            .split(',')
            .map(|t| t.trim().parse::<f64>())
            .collect::<Result<_, _>>()
            .ok()?;
        match v.len() {
            3 => Some((Point3::new(v[0], v[1], v[2]), 1e-6)),
            4 => Some((Point3::new(v[0], v[1], v[2]), v[3])),
            _ => None,
        }
    })
}

/// Count the inside votes (of three rays) for a point against pre-collected
/// face geometry: cardinal rays first, re-cast with fixed generic directions
/// only when every cardinal ray grazed degenerate structure.
fn votes_from_geoms(face_data: &FaceGeoms, point: Point3, tol: Tolerance) -> Result<u8, AlgoError> {
    let faces = face_data.len();
    if faces == 0 {
        return Err(AlgoError::ClassificationFailed(
            "no face polygons collected for ray-cast".into(),
        ));
    }

    // Escalation directions (`RAY_DIRS[3..]`). CAD models
    // are dominated by axis-aligned feature planes, and a sample point lying ON
    // such a plane sends a cardinal ray along every edge, seam, and tangency in
    // that plane — the crossing parity of that ray is meaningless (a
    // dovetail-nub interior point on the x/y/z planes of a relief-bore tangency
    // lost 2 of 3 cardinal votes and classified Outside). Each ray reports
    // whether any of its hits grazed a face boundary, band limit, or in-plane
    // face (`suspicious`); only when ALL THREE cardinal rays are degenerate is
    // the cardinal instrument unusable, and the vote is re-cast with these
    // fixed generic directions that never run parallel to axis-aligned planes.
    // Any clean cardinal ray keeps the historical verdict, deterministically
    // (coincident-contact landscapes are calibrated against those results).

    // `BK_RAY_POINT=x,y,z[,radius]`: dump this vote when the classified point is
    // near the given one. The verdict alone cannot say WHY a point classified
    // wrongly — the useful facts are the per-ray crossing parity and which rays
    // reported grazing degenerate structure, since the generic re-cast only
    // fires when ALL THREE cardinal rays are suspicious.
    let traced = ray_trace_target().is_some_and(|(t, r)| (point - t).length() <= r);

    let count_inside = |rays: &[(bool, bool); 3]| rays.iter().filter(|r| r.0).count() as u8;

    let rays = cast_rays(face_data, point, 0, tol, traced);
    let cardinal = count_inside(&rays);
    let suspicious = rays.iter().filter(|r| r.1).count() as u8;
    // Clean/suspicious conflict: a clean ray's parity is trustworthy while a
    // suspicious ray's is unreliable by its own report, so a suspicious pair
    // must not silently outvote a clean minority (the O-shape chamfer strip:
    // an interior sample lying in an opposing rim plane sends both horizontal
    // rays grazing that structure, each losing a crossing and voting Inside
    // against the clean vertical ray's Outside). On that signature, re-cast
    // with the generic directions — but adopt the re-cast ONLY when it is
    // unanimous. In exact arithmetic every ray from one point has the same
    // parity, so a split generic vote proves the neighborhood defeats the
    // crossing counter (suspicion detection has false negatives: a honeycomb
    // landscape produced three CLEAN generic rays voting 2/1) and the
    // calibrated historic verdict stands. Mixed suspicious votes or any
    // suspicious ray agreeing with the clean verdict keep the historic result
    // outright.
    let clean_verdicts: Vec<bool> = rays.iter().filter(|r| !r.1).map(|r| r.0).collect();
    let clean_vs_suspicious_conflict = suspicious > 0
        && !clean_verdicts.is_empty()
        && clean_verdicts.iter().all(|&v| v == clean_verdicts[0])
        && rays
            .iter()
            .filter(|r| r.1)
            .all(|r| r.0 != clean_verdicts[0]);
    if traced {
        log::debug!(
            "RAYTRACE point=({:.3},{:.3},{:.3}) faces={} cardinal_inside={cardinal} suspicious={suspicious} conflict={clean_vs_suspicious_conflict}",
            point.x(),
            point.y(),
            point.z(),
            faces,
        );
    }
    if clean_vs_suspicious_conflict {
        let generic = cast_rays(face_data, point, 3, tol, traced);
        let inside = count_inside(&generic);
        if std::env::var("BK_CONFLICT").is_ok() {
            log::debug!(
                "CONFLICT pt=({:.4},{:.4},{:.4}) cardinal={cardinal} generic={inside} generic_susp={} clean_verdict={}",
                point.x(),
                point.y(),
                point.z(),
                generic.iter().filter(|r| r.1).count(),
                clean_verdicts[0]
            );
        }
        if inside == 0 || inside == 3 {
            return Ok(inside);
        }
        return Ok(cardinal);
    }
    if suspicious < 3 {
        return Ok(cardinal);
    }
    // The generic rays' own suspicion count is deliberately not consulted:
    // when both instruments graze degenerate structure there is no cleaner
    // signal left, and the generic directions are still the less-aligned,
    // better-conditioned of the two.
    let generic = cast_rays(face_data, point, 3, tol, traced);
    Ok(count_inside(&generic))
}

/// Crossing parity and suspicion of the three rays `RAY_DIRS[base..base + 3]`
/// from `point`, one vote. With `traced`, logs every face's contribution.
fn cast_rays(
    face_data: &FaceGeoms,
    point: Point3,
    base: usize,
    tol: Tolerance,
    traced: bool,
) -> [(bool, bool); 3] {
    crate::perf::bump_ray_work(RayWork::Vote);
    let label = if base == 0 { "cardinal" } else { "generic" };
    let near = 10.0 * tol.linear;
    let mut crossings = [0i32; 3];
    let mut suspicious = [false; 3];
    // Bounds-checked once here rather than per plane group and ray.
    let dirs = &RAY_DIRS[base..base + 3];
    for group in &face_data.planes {
        let numer = group.d - dot_normal_point(group.normal, point);
        let denoms = &group.denoms[base..base + 3];
        for i in 0..3 {
            let ray_dir = dirs[i];
            match plane_hit(point, ray_dir, denoms[i], numer, tol) {
                PlaneHit::Ahead(hit) => {
                    let p = group.axis.project(hit);
                    for face in &group.faces {
                        let (c, s) = face.polygon_hit(hit, p, near);
                        crossings[i] += c;
                        suspicious[i] |= s;
                        if traced {
                            trace_face(label, ray_dir, &face.kind(), (c, s));
                        }
                    }
                }
                // Every face of the group misses alike, so the group adds
                // what one face adds (a group is never empty).
                miss => {
                    let s = miss == PlaneHit::Parallel(true);
                    suspicious[i] |= s;
                    if traced {
                        for face in &group.faces {
                            trace_face(label, ray_dir, &face.kind(), (0, s));
                        }
                    }
                }
            }
        }
    }
    for geom in &face_data.others {
        for i in 0..3 {
            let ray_dir = dirs[i];
            let (c, s) = if line_clears_carrier(geom, point, ray_dir) {
                crate::perf::bump_ray_work(RayWork::TorusCull);
                (0, false)
            } else {
                ray_geom_crossings(point, ray_dir, geom, tol)
            };
            crossings[i] += c;
            suspicious[i] |= s;
            if traced {
                trace_face(label, ray_dir, &geom_kind(geom), (c, s));
            }
        }
    }
    let mut rays = [(false, false); 3];
    for (i, ray) in rays.iter_mut().enumerate() {
        *ray = (crossings[i] % 2 != 0, suspicious[i]);
        if traced {
            let ray_dir = RAY_DIRS[base + i];
            log::debug!(
                "RAYTRACE {label} dir=({:.3},{:.3},{:.3}) crossings={} parity={} suspicious={}",
                ray_dir.x(),
                ray_dir.y(),
                ray_dir.z(),
                crossings[i],
                crossings[i] % 2,
                suspicious[i]
            );
        }
    }
    rays
}

/// [`cast_rays`] without the torus line cull, verbatim.
fn cast_rays_unculled(
    face_data: &FaceGeoms,
    point: Point3,
    base: usize,
    tol: Tolerance,
    traced: bool,
) -> [(bool, bool); 3] {
    crate::perf::bump_ray_work(RayWork::Vote);
    let label = if base == 0 { "cardinal" } else { "generic" };
    let near = 10.0 * tol.linear;
    let mut crossings = [0i32; 3];
    let mut suspicious = [false; 3];
    for group in &face_data.planes {
        let numer = group.d - dot_normal_point(group.normal, point);
        for i in 0..3 {
            let ray_dir = RAY_DIRS[base + i];
            match plane_hit(point, ray_dir, group.denoms[base + i], numer, tol) {
                PlaneHit::Ahead(hit) => {
                    let p = group.axis.project(hit);
                    for face in &group.faces {
                        let (c, s) = face.polygon_hit(hit, p, near);
                        crossings[i] += c;
                        suspicious[i] |= s;
                        if traced {
                            trace_face(label, ray_dir, &face.kind(), (c, s));
                        }
                    }
                }
                // Every face of the group misses alike, so the group adds
                // what one face adds (a group is never empty).
                miss => {
                    let s = miss == PlaneHit::Parallel(true);
                    suspicious[i] |= s;
                    if traced {
                        for face in &group.faces {
                            trace_face(label, ray_dir, &face.kind(), (0, s));
                        }
                    }
                }
            }
        }
    }
    for geom in &face_data.others {
        for i in 0..3 {
            let ray_dir = RAY_DIRS[base + i];
            let (c, s) = ray_geom_crossings(point, ray_dir, geom, tol);
            crossings[i] += c;
            suspicious[i] |= s;
            if traced {
                trace_face(label, ray_dir, &geom_kind(geom), (c, s));
            }
        }
    }
    let mut rays = [(false, false); 3];
    for (i, ray) in rays.iter_mut().enumerate() {
        *ray = (crossings[i] % 2 != 0, suspicious[i]);
        if traced {
            let ray_dir = RAY_DIRS[base + i];
            log::debug!(
                "RAYTRACE {label} dir=({:.3},{:.3},{:.3}) crossings={} parity={} suspicious={}",
                ray_dir.x(),
                ray_dir.y(),
                ray_dir.z(),
                crossings[i],
                crossings[i] % 2,
                suspicious[i]
            );
        }
    }
    rays
}

/// Whether the line through `origin` along `ray_dir` stays so far from a
/// torus face's carrier that the face contributes `(0, false)` to the ray, so
/// [`ray_geom_crossings`] need not run. Only torus faces are tested: their
/// quartic solve is the costly crossing test, while the cylinder and cone
/// tests are closed-form quadratics no cheaper to cull than to run.
fn line_clears_carrier(geom: &FaceGeom, origin: Point3, ray_dir: Vec3) -> bool {
    match geom {
        FaceGeom::Torus { surface, .. }
        | FaceGeom::TrimmedTorus { surface, .. }
        | FaceGeom::TorusBand { surface, .. } => torus_line_is_clear(surface, origin, ray_dir),
        FaceGeom::Planar { .. }
        | FaceGeom::TrimmedSphere { .. }
        | FaceGeom::Cylinder { .. }
        | FaceGeom::TrimmedCylinder { .. }
        | FaceGeom::ChartTrimmedCylinder { .. }
        | FaceGeom::RulingCylinder { .. }
        | FaceGeom::FullDomainNurbs(_)
        | FaceGeom::TrimmedCone { .. }
        | FaceGeom::Cone { .. } => false,
    }
}

/// Largest `Λ = 1 + |p0| + R + r` (see [`torus_line_is_clear`]) of a line the
/// torus cull clears.
const TORUS_CULL_MAX_REACH: f64 = 1e10;

/// Whether `intersect_line_torus` provably returns no root for the line
/// through `origin` along `ray_dir`, normalized as both torus crossing tests
/// normalize it. With no root a torus face reports no crossing and no
/// suspicion, whatever its trim or bands.
///
/// In the torus frame, with `p0` and `v` the line's origin and direction, the
/// line–torus quartic along the line is `P(t) = (d² - r²)(d'² - r²)`, where
/// `d` is the distance from the line point to the core circle and `d' >= d`
/// the distance to the core-circle point opposite it across the axis. Let
/// `Λ = 1 + |p0| + R + r`. When the line misses the box
/// `[-(R + r), R + r]² x [-r, r]` grown by `D`, where
/// `2 r D + D² = 0.0125 Λ²`, every line point has `d >= r + D`, so
/// `P >= 1.56e-4 Λ⁴` along the whole line. The box is grown by a further
/// `1e-9 Λ`, far above the rounding of this test.
///
/// The solver certifies the line (see
/// `remus_math::analytic_intersection::intersect_line_torus_contacts`). It
/// reports a contact only where the quartic of the represented line has
/// opposite certified signs at two points, or where the error ball around
/// its double-double value holds zero. The first needs a real root, and
/// `P` has none. The second needs `|P|` under the ball's radius, which is
/// below `1e-25` of the magnitudes summed into `P` (at most a few `Λ⁴`
/// between the line's ends on the torus's bounding sphere, the only stretch
/// evaluated), against `P >= 1.56e-4 Λ⁴`. So a certified solve returns
/// nothing.
///
/// A solve that gives up (it has a work budget) hands the line to the
/// iterative solver about `origin`, as before the certified solve. With
/// `p0` and `v` computed as that solver computes them, a root survives its
/// residual filter only if
/// `|P(x) / e4| <= 1e-6 (1 + |c3| + |c2| + |c1| + |c0| + x⁴)`, the `c_k`
/// being the monic coefficients. With `|v|` within 1e-3 of one that sum is
/// at most `33 Λ⁴`. For `|x| <= 3 Λ` the left side is at least
/// `1.55e-4 Λ⁴` against a bound of at most `1.15e-4 Λ⁴`; for `|x| > 3 Λ`,
/// `d - r > 0.33 |x|` makes it at least `0.012 x⁴` against at most
/// `1.5e-6 x⁴`. The gaps dwarf the rounding of the coefficients and of
/// their evaluation. That covers every iterate whose fourth power is
/// finite. An iterate that overflowed passes the filter's comparisons, so
/// no line with `Λ` above [`TORUS_CULL_MAX_REACH`] is cleared: from about
/// `Λ = 1.4e11` that solver overflows on the lines the box test would
/// clear, and all four roots come back NaN. At the cap the overflowing
/// product is about `1e276`, and on every cleared line up to it the oracles
/// get no root at all, finite or not.
///
/// Out of line: only torus faces call it, and the vote loop stays small.
#[inline(never)]
fn torus_line_is_clear(
    torus: &remus_math::surfaces::ToroidalSurface,
    origin: Point3,
    ray_dir: Vec3,
) -> bool {
    let Ok(dir) = ray_dir.normalize() else {
        return false;
    };
    let c = torus.center();
    let (xa, ya, za) = (torus.x_axis(), torus.y_axis(), torus.z_axis());
    let (big_r, small_r) = (torus.major_radius(), torus.minor_radius());
    let o = Vec3::new(origin.x() - c.x(), origin.y() - c.y(), origin.z() - c.z());
    let p0 = [xa.dot(o), ya.dot(o), za.dot(o)];
    let v = [xa.dot(dir), ya.dot(dir), za.dot(dir)];
    let speed2 = v[0].mul_add(v[0], v[1].mul_add(v[1], v[2] * v[2]));
    if !((0.998..=1.002).contains(&speed2) && big_r > 0.0 && small_r > 0.0) {
        return false;
    }
    let reach = 1.0
        + p0[0]
            .mul_add(p0[0], p0[1].mul_add(p0[1], p0[2] * p0[2]))
            .sqrt()
        + big_r
        + small_r;
    if !reach.is_finite() || reach > TORUS_CULL_MAX_REACH {
        return false;
    }
    let grow = small_r.mul_add(small_r, 0.0125 * reach * reach).sqrt() - small_r + 1e-9 * reach;
    let half = [
        big_r + small_r + grow,
        big_r + small_r + grow,
        small_r + grow,
    ];
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for k in 0..3 {
        if v[k] == 0.0 {
            if p0[k].abs() > half[k] {
                return true;
            }
            continue;
        }
        let a = (-half[k] - p0[k]) / v[k];
        let b = (half[k] - p0[k]) / v[k];
        lo = lo.max(a.min(b));
        hi = hi.min(a.max(b));
        if lo > hi {
            return true;
        }
    }
    false
}

/// Log one face's contribution to a traced ray.
fn trace_face(label: &str, ray_dir: Vec3, kind: &str, (c, s): (i32, bool)) {
    log::debug!(
        "RAYTRACE   {label} dir=({:.1},{:.1},{:.1}) geom={kind} c={c} s={s}",
        ray_dir.x(),
        ray_dir.y(),
        ray_dir.z()
    );
}

/// The `RAYTRACE` label of a face geometry.
fn geom_kind(geom: &FaceGeom) -> String {
    match geom {
        FaceGeom::Planar { face, .. } => face.kind(),
        FaceGeom::Cylinder { v_min, v_max, .. } => format!("Cylinder(v {v_min:.2}..{v_max:.2})"),
        FaceGeom::TrimmedCylinder { polygon, .. } => format!("TrimmedCylinder({})", polygon.len()),
        FaceGeom::ChartTrimmedCylinder { trim, .. } => {
            format!("ChartTrimmedCylinder({} holes)", trim.holes.len())
        }
        FaceGeom::RulingCylinder { .. } => "RulingCylinder".into(),
        FaceGeom::FullDomainNurbs(_) => "FullDomainNurbs".into(),
        FaceGeom::Cone { .. } => "Cone".into(),
        FaceGeom::TrimmedCone { outlines, .. } => {
            format!("TrimmedCone({} holes)", outlines.hole_count())
        }
        FaceGeom::Torus { .. } => "Torus".into(),
        FaceGeom::TrimmedTorus { .. } => "TrimmedTorus".into(),
        FaceGeom::TorusBand { .. } => "TorusBand".into(),
        FaceGeom::TrimmedSphere { .. } => "TrimmedSphere".into(),
    }
}

/// Distance from a point to the closed polyline through `verts`.
fn dist_to_polygon_boundary(p: Point3, verts: &[Point3]) -> f64 {
    let mut best = f64::INFINITY;
    let n = verts.len();
    for i in 0..n {
        best = best.min(segment_distance(p, verts[i], verts[(i + 1) % n]));
    }
    best
}

/// Distance from a point to the segment `a`–`b`.
fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    crate::perf::bump_ray_work(RayWork::SegmentEval);
    let ab = b - a;
    let len2 = ab.dot(ab);
    let t = if len2 > 0.0 {
        ((p - a).dot(ab) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let foot = Point3::new(
        ab.x().mul_add(t, a.x()),
        ab.y().mul_add(t, a.y()),
        ab.z().mul_add(t, a.z()),
    );
    (p - foot).length()
}

/// Sample a wire into a polygon by geometrically chaining its edges.
///
/// Wires are not guaranteed to list edges in traversal order (primitive
/// builders store edge sets), so each edge is sampled into a polyline and
/// the polylines are chained by endpoint matching. Closed curved edges
/// (full circles) get dense sampling; open curved edges get interior
/// samples for better coverage.
pub(super) fn wire_polygon(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
) -> Result<Vec<Point3>, AlgoError> {
    wire_polygon_arcs(topo, wire_id, None).map(|(verts, _)| verts)
}

/// [`wire_polygon`] with, for each segment from `verts[i]` to the next
/// vertex, the circle it is a chord of when its edge is a circular arc. A
/// spline edge's is read in the plane of the face, given by its `normal`.
fn wire_polygon_arcs(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    normal: Option<Vec3>,
) -> Result<(Vec<Point3>, Vec<Option<ChordArc>>), AlgoError> {
    let wire = topo.wire(wire_id)?;

    // Each edge's points, and its circle.
    let mut polylines: Vec<(Vec<Point3>, Option<EdgeCircle>)> =
        Vec::with_capacity(wire.edges().len());
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let raw_start = topo.vertex(edge.start())?.point();
        let raw_end = topo.vertex(edge.end())?.point();
        let is_line = matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line);
        // Endpoints plus at most sixteen interior samples (a closed curve).
        let mut pts = Vec::with_capacity(if is_line { 2 } else { 18 });
        pts.push(raw_start);
        if !is_line {
            let (t0, t1) = edge.strict_domain().map_err(|error| {
                AlgoError::ClassificationFailed(format!(
                    "wire {wire_id:?} edge {:?} lacks authoritative parameter range: {error}",
                    oe.edge()
                ))
            })?;
            let is_closed = (raw_start - raw_end).length() < 1e-9;
            let n_samples = if is_closed { 16_i32 } else { 3_i32 };
            for k in 1..=n_samples {
                let t = t0 + (t1 - t0) * f64::from(k) / f64::from(n_samples + 1);
                pts.push(edge.curve().evaluate_with_endpoints(t, raw_start, raw_end));
            }
        }
        pts.push(raw_end);
        if !oe.is_forward() {
            pts.reverse();
        }
        let circle = if let remus_topology::edge::EdgeCurve::Circle(circle) = edge.curve() {
            Some((circle.clone(), false))
        } else if let (remus_topology::edge::EdgeCurve::NurbsCurve(curve), Some(normal)) =
            (edge.curve(), normal)
        {
            super::conic_span::circle_of_span(curve, normal).map(|circle| (circle, true))
        } else {
            None
        };
        polylines.push((pts, circle));
    }

    // `segs[i]` is the circle of the segment ending at `verts[i + 1]`.
    let mut segs: Vec<Option<EdgeCircle>> = Vec::new();
    let join_tol = 1e-6;
    let mut used = vec![false; polylines.len()];
    let mut verts: Vec<Point3> =
        Vec::with_capacity(polylines.iter().map(|(pts, _)| pts.len()).sum());
    let Some((first, first_circle)) = polylines.first() else {
        return Ok((verts, Vec::new()));
    };
    verts.extend_from_slice(first);
    segs.extend(std::iter::repeat_n(
        first_circle.clone(),
        first.len().saturating_sub(1),
    ));
    used[0] = true;
    for _ in 1..polylines.len() {
        let tail = match verts.last() {
            Some(p) => *p,
            None => break,
        };
        let next = polylines.iter().enumerate().find_map(|(i, (pl, _))| {
            if used[i] {
                return None;
            }
            let s = *pl.first()?;
            let e = *pl.last()?;
            if (s - tail).length() < join_tol {
                Some((i, false))
            } else if (e - tail).length() < join_tol {
                Some((i, true))
            } else {
                None
            }
        });
        let Some((idx, rev)) = next else { break };
        used[idx] = true;
        let (pl, circle) = &polylines[idx];
        if rev {
            // The reversed polyline minus its first point, without a copy.
            verts.extend(pl.iter().rev().skip(1));
        } else {
            verts.extend_from_slice(&pl[1..]);
        }
        segs.extend(std::iter::repeat_n(
            circle.clone(),
            pl.len().saturating_sub(1),
        ));
    }
    // Append any unchained polylines so no geometry is silently lost
    // (matches the previous behavior of emitting all edge samples). Their
    // junctions are not arcs, so no segment of theirs claims one.
    let chained = polylines.iter().zip(&used).all(|(_, &u)| u);
    for (i, (pl, _)) in polylines.iter().enumerate() {
        if !used[i] {
            verts.extend_from_slice(pl);
        }
    }
    // Drop the duplicated closing point.
    let mut closed = false;
    if verts.len() >= 2 {
        let first_pt = verts[0];
        if let Some(last) = verts.last()
            && (*last - first_pt).length() < join_tol
        {
            verts.pop();
            closed = true;
        }
    }
    // Arcs are reported only for a loop chained end to end, whose segments
    // `segs` describes one for one (the closing segment last).
    let arcs = if chained && closed && segs.len() == verts.len() {
        verts
            .iter()
            .enumerate()
            .map(|(i, &a)| {
                let (circle, level) = segs[i].as_ref()?;
                let b = verts[(i + 1) % verts.len()];
                let radius = circle.radius();
                let half = (b - a).length() / 2.0;
                let sagitta = radius - (radius * radius - half * half).max(0.0).sqrt();
                Some(ChordArc {
                    center: circle.center(),
                    axis: circle.normal(),
                    radius,
                    sagitta,
                    level: *level,
                })
            })
            .collect()
    } else {
        Vec::new()
    };
    Ok((verts, arcs))
}

/// Collect per-face ray-cast geometry from a solid.
fn collect_face_geoms(topo: &Topology, solid: SolidId) -> Result<Vec<FaceGeom>, AlgoError> {
    crate::perf::bump_ray_geom_build();
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let mut result = Vec::with_capacity(faces.len());
    // Which side of its loops each shell's faces lie on, read once from the
    // shells holding a sphere face when the first sphere face needs it.
    let mut sphere_windings: Option<
        remus_math::det_hash::DetHashMap<
            remus_topology::face::FaceId,
            super::sphere_patch::ShellWinding,
        >,
    > = None;

    for &fid in &faces {
        let face = topo.face(fid)?;

        // A recognized exact-rational converted cylinder wall classifies
        // against its recovered analytic cylinder: the wall is geometrically
        // the cylinder, so the analytic crossing test (with the face's axial
        // span and hole bands) applies verbatim. The polygon fallback would
        // chord the wall into a coarse prism and flip parity; the wall is
        // NOT planar-approximated. The span comes from the boundary samples
        // projected through the recovered cylinder (exact); hole bands come
        // from the inner wires the same way. A NURBS outer wire is sampled
        // densely (16 interior samples, like a closed analytic circle) so
        // the axial span is not chord-collapsed.
        if let remus_topology::face::FaceSurface::Nurbs(nurbs) = face.surface()
            && let Some(wall) = crate::pave_filler::helpers::rational_cylinder_wall(
                nurbs,
                remus_math::tolerance::Tolerance::new(),
            )
        {
            let verts = wire_polygon(topo, face.outer_wire())?;
            if verts.len() >= 3 {
                let mut v_min = f64::INFINITY;
                let mut v_max = f64::NEG_INFINITY;
                for p in &verts {
                    let (_, v) = wall.project_point(*p);
                    v_min = v_min.min(v);
                    v_max = v_max.max(v);
                }
                if v_min.is_finite() && v_max > v_min {
                    let mut hole_bands: Vec<(f64, f64)> = Vec::new();
                    let mut banded = true;
                    for &iw in face.inner_wires() {
                        let pts = wire_polygon(topo, iw)?;
                        if pts.len() < 3 {
                            banded = false;
                            break;
                        }
                        let mut h_min = f64::INFINITY;
                        let mut h_max = f64::NEG_INFINITY;
                        let mut hu = Vec::with_capacity(pts.len());
                        for p in &pts {
                            let (u, v) = wall.project_point(*p);
                            h_min = h_min.min(v);
                            h_max = h_max.max(v);
                            hu.push(u);
                        }
                        // The v-band is the hole's AXIAL SPAN only when the
                        // ring is transverse (near-constant v around the
                        // loop). Gate the projected span against the loop's
                        // own axial extent: a transverse ring's v-span IS
                        // its axial extent, so the check passes; a tilted
                        // ring's v-span overstates the blocked slab and
                        // must decline to the polygon path instead of
                        // miscounting parity.
                        if !(h_min.is_finite() && h_max > h_min && largest_u_gap(&hu).is_none()) {
                            banded = false;
                            break;
                        }
                        let (mut zlo, mut zhi) = (f64::INFINITY, f64::NEG_INFINITY);
                        for p in &pts {
                            zlo = zlo.min(p.z());
                            zhi = zhi.max(p.z());
                        }
                        if (h_max - h_min) > (zhi - zlo) + 1e-9 {
                            banded = false;
                            break;
                        }
                        hole_bands.push((h_min, h_max));
                    }
                    if banded {
                        // The wall chart spans the full revolution (the seam
                        // rows coincide), so there is no angular trim.
                        result.push(FaceGeom::Cylinder {
                            surface: wall,
                            v_min,
                            v_max,
                            hole_bands,
                            u_gap: None,
                        });
                        continue;
                    }
                }
            }
        }

        // Work on a copy: projection and seed grids fill the surface's lazy
        // caches, and classification must leave its input untouched.
        if let remus_topology::face::FaceSurface::Nurbs(nurbs) = face.surface()
            && face.inner_wires().is_empty()
        {
            let surface = nurbs.clone();
            if wire_spans_nurbs_domain(topo, face.outer_wire(), &surface)? {
                result.push(FaceGeom::FullDomainNurbs(Box::new(FullDomainNurbs {
                    grid: remus_math::nurbs::intersection::LineSurfaceSeedGrid::for_surface(
                        &surface,
                        NURBS_RAY_SAMPLES,
                    ),
                    surface,
                })));
                continue;
            }
        }

        // Full-period cylindrical faces: the outer wire contains a closed
        // circle edge, so the face wraps the entire circumference and the
        // analytic crossing test applies. Inner wires are accepted only when
        // each is a full-circumference v-band (the shape a flush-cap
        // interaction carves out); any non-banded hole forces the polygon
        // fallback. Partial cylinder patches also fall through.
        if let remus_topology::face::FaceSurface::Cylinder(cyl) = face.surface()
            && let Some(trim) = chart_trimmed_cylinder(topo, face)
        {
            result.push(FaceGeom::ChartTrimmedCylinder {
                surface: cyl.clone(),
                trim: Box::new(trim),
            });
            continue;
        }

        if let remus_topology::face::FaceSurface::Cylinder(cyl) = face.surface() {
            let wire = topo.wire(face.outer_wire())?;
            let mut has_closed_circle = false;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                if matches!(edge.curve(), remus_topology::edge::EdgeCurve::Circle(_))
                    && edge.start() == edge.end()
                {
                    has_closed_circle = true;
                    break;
                }
            }
            if has_closed_circle {
                let verts = wire_polygon(topo, face.outer_wire())?;
                let mut v_min = f64::INFINITY;
                let mut v_max = f64::NEG_INFINITY;
                for p in &verts {
                    let (_, v) = cyl.project_point(*p);
                    v_min = v_min.min(v);
                    v_max = v_max.max(v);
                }
                let hole_bands = cylinder_hole_bands(topo, face, cyl)?;
                let holes_banded = hole_bands.len() == face.inner_wires().len();
                if v_min.is_finite() && v_max > v_min && holes_banded {
                    result.push(FaceGeom::Cylinder {
                        surface: cyl.clone(),
                        v_min,
                        v_max,
                        hole_bands,
                        u_gap: None,
                    });
                    continue;
                }
            }

            // Partial-arc cylinder patch (e.g. a rounded-rect corner quarter):
            // no closed-circle edge, so the full-period path skipped it.
            // Collect it analytically with an angular trim rather than the
            // polygon fallback, whose non-planar boundary mis-counts crossings.
            if face.inner_wires().is_empty() {
                let verts = wire_polygon(topo, face.outer_wire())?;
                if verts.len() >= 3 {
                    let mut pv_min = f64::INFINITY;
                    let mut pv_max = f64::NEG_INFINITY;
                    let mut u_samples = Vec::with_capacity(verts.len());
                    for p in &verts {
                        let (u, v) = cyl.project_point(*p);
                        pv_min = pv_min.min(v);
                        pv_max = pv_max.max(v);
                        u_samples.push(u);
                    }
                    if pv_min.is_finite()
                        && pv_max > pv_min
                        && let Some((polygon, centre_u)) = sheared_cylinder_trim(cyl, &verts)
                    {
                        result.push(FaceGeom::TrimmedCylinder {
                            surface: cyl.clone(),
                            polygon,
                            centre_u,
                        });
                        continue;
                    }
                    if pv_min.is_finite() && pv_max > pv_min {
                        // `largest_u_gap` returning `None` means the boundary
                        // samples leave no angular gap above threshold — that
                        // takes 30+ samples spread around the whole period, so
                        // it is positive evidence of a full-period lateral
                        // whose rims are CHAINS of arcs instead of one closed
                        // circle (e.g. a shell-op cavity wall). Falling to the
                        // planar polygon fallback there flips crossing parity
                        // by construction; collect it as a full-period
                        // cylinder instead.
                        result.push(FaceGeom::Cylinder {
                            surface: cyl.clone(),
                            v_min: pv_min,
                            v_max: pv_max,
                            hole_bands: Vec::new(),
                            u_gap: largest_u_gap(&u_samples),
                        });
                        continue;
                    }
                }
            }
        }

        // A cylinder face none of the models above reads, bounded only by
        // rulings and arcs across the axis: exact by parity along a ruling.
        if let remus_topology::face::FaceSurface::Cylinder(cyl) = face.surface()
            && let Some(trim) = crate::ruling_trim::RulingTrim::read(topo, face, Tolerance::new())
        {
            result.push(FaceGeom::RulingCylinder {
                surface: cyl.clone(),
                trim: Box::new(trim),
            });
            continue;
        }

        if let remus_topology::face::FaceSurface::Cone(cone) = face.surface()
            && let Some(outlines) = crate::cone_trim::ConeOutlines::of_trimmed_face(
                topo,
                face,
                cone,
                Tolerance::default(),
            )
        {
            result.push(FaceGeom::TrimmedCone {
                surface: cone.clone(),
                outlines: Box::new(outlines),
            });
            continue;
        }

        // Conical faces without inner wires: collect analytically. `v` is the
        // slant distance from the apex, so projecting the boundary polygon
        // yields the patch's `[v_min, v_max]`; a closed circle edge marks a
        // full-period band (no angular trim), otherwise the largest angular
        // gap trims the patch like the partial-arc cylinder path above.
        if let remus_topology::face::FaceSurface::Cone(cone) = face.surface()
            && face.inner_wires().is_empty()
        {
            let wire = topo.wire(face.outer_wire())?;
            let mut has_closed_circle = false;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                if matches!(edge.curve(), remus_topology::edge::EdgeCurve::Circle(_))
                    && edge.start() == edge.end()
                {
                    has_closed_circle = true;
                    break;
                }
            }
            let verts = wire_polygon(topo, face.outer_wire())?;
            if verts.len() >= 3 {
                let mut pv_min = f64::INFINITY;
                let mut pv_max = f64::NEG_INFINITY;
                let mut u_samples = Vec::with_capacity(verts.len());
                for p in &verts {
                    let (u, v) = cone.project_point(*p);
                    pv_min = pv_min.min(v);
                    pv_max = pv_max.max(v);
                    if !is_cone_apex(face.surface(), *p) {
                        u_samples.push(u);
                    }
                }
                if pv_min.is_finite() && pv_max > pv_min {
                    // As in the cylinder path above: no closed circle edge
                    // plus no angular gap in the samples is a full-period band
                    // with arc-chained rims, not a partial patch — `None` from
                    // `largest_u_gap` means "no trim", never "fall back".
                    //
                    // A wall between two rulings has its gap from them, never
                    // from how far apart the samples lie: an edge has three
                    // between its ends, so a long arc leaves wider gaps on
                    // the wall than a narrow wedge does beside it.
                    let u_gap = if has_closed_circle {
                        None
                    } else {
                        crate::pointed_sector::pointed_sector_gap(topo, face, cone)
                            .or_else(|| {
                                crate::pointed_sector::gap_between_rulings(
                                    topo, face, cone, &u_samples,
                                )
                            })
                            .or_else(|| largest_u_gap(&u_samples))
                    };
                    result.push(FaceGeom::Cone {
                        surface: cone.clone(),
                        v_min: pv_min,
                        v_max: pv_max,
                        u_gap,
                    });
                    continue;
                }
            }
        }

        // A torus band along the ring between two loops that wind the tube
        // (a half-ring handle): its outer and inner wires are its two ends,
        // so no polygon of the outer wire stands for it.
        if let remus_topology::face::FaceSurface::Torus(t) = face.surface()
            && face.inner_wires().len() == 1
            && let Some(trim) =
                super::torus_patch::meridian_band_trim(topo, fid, Tolerance::default())
        {
            result.push(FaceGeom::TorusBand {
                surface: t.clone(),
                trim: Box::new(trim),
            });
            continue;
        }

        // Toroidal faces without inner wires: the whole torus (degenerate
        // fundamental-polygon boundary yields < 3 distinct polygon points and
        // previously fell out of parity counting entirely) or a full-major-
        // revolution tube band bounded by rim circles. Partial-u patches keep
        // the polygon fallback.
        if let remus_topology::face::FaceSurface::Torus(t) = face.surface()
            && face.inner_wires().is_empty()
        {
            use std::f64::consts::TAU;
            // The untrimmed fundamental polygon `a b a⁻¹ b⁻¹` of zero-length
            // seam lines at one vertex. Its polygon lists that one point once
            // per seam end, enough points to pass as a planar face of no area
            // that no ray crosses: a point in the tube of a torus cavity read
            // as material, the section face across the tube was kept, and the
            // opened half of the cavity was dropped from the result (#2304).
            if crate::builder::fill_images_faces::closed_torus_face(topo, fid)? {
                result.push(FaceGeom::Torus {
                    surface: t.clone(),
                    v_band: None,
                    u_band: None,
                });
                continue;
            }
            if let Some((u_band, v_band)) =
                super::rectangular_torus_domain(topo, fid, Tolerance::default())
            {
                result.push(FaceGeom::Torus {
                    surface: t.clone(),
                    u_band: Some(u_band),
                    v_band: Some(v_band),
                });
                continue;
            }
            if let Some(trim) =
                super::torus_patch::trimmed_torus_polygon_memoized(topo, fid, Tolerance::default())
            {
                result.push(FaceGeom::TrimmedTorus {
                    surface: t.clone(),
                    trim,
                });
                continue;
            }
            let verts = wire_polygon(topo, face.outer_wire())?;
            if verts.len() < 3 {
                // Degenerate boundary: the untrimmed whole torus.
                result.push(FaceGeom::Torus {
                    surface: t.clone(),
                    v_band: None,
                    u_band: None,
                });
                continue;
            }
            let wire = topo.wire(face.outer_wire())?;
            let mut has_closed_circle = false;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                if matches!(edge.curve(), remus_topology::edge::EdgeCurve::Circle(_))
                    && edge.start() == edge.end()
                {
                    has_closed_circle = true;
                    break;
                }
            }
            if has_closed_circle {
                // Band gated on full u coverage: the boundary must sweep the
                // whole major revolution, else the patch keeps the fallback.
                let mut us: Vec<f64> = Vec::with_capacity(verts.len());
                let mut vs: Vec<f64> = Vec::with_capacity(verts.len());
                for p in &verts {
                    let (u, v) = t.project_point(*p);
                    us.push(u.rem_euclid(TAU));
                    vs.push(v.rem_euclid(TAU));
                }
                // Full major revolution iff the sampled boundary leaves no
                // large angular gap (a genuine partial patch leaves at least
                // its own missing arc; sampled rim circles leave only the
                // inter-sample spacing).
                us.compact_sort_unstable_by(f64::total_cmp);
                let mut u_gap = -1.0_f64;
                for i in 0..us.len() {
                    let next = us[(i + 1) % us.len()];
                    u_gap = u_gap.max((next - us[i]).rem_euclid(TAU));
                }
                if u_gap <= 1.0 {
                    // Tube coverage from the periodic v samples. Boundary
                    // samples fully covering the tube (a seam-only boundary)
                    // OR collapsing to a single v (a full tube cut along one
                    // rim circle) both mean the face spans the whole tube. A
                    // two-rim band is SIDE-AMBIGUOUS from boundary vertices
                    // alone (the rims bound either half), so it keeps the
                    // polygon fallback rather than guessing.
                    vs.compact_sort_unstable_by(f64::total_cmp);
                    let mut gap = -1.0_f64;
                    for i in 0..vs.len() {
                        let next = vs[(i + 1) % vs.len()];
                        let d = (next - vs[i]).rem_euclid(TAU);
                        gap = gap.max(d);
                    }
                    let span = TAU - gap;
                    if gap <= 1e-3 || span <= 1e-3 {
                        result.push(FaceGeom::Torus {
                            surface: t.clone(),
                            v_band: None,
                            u_band: None,
                        });
                        continue;
                    }
                }
            }
        }

        if let remus_topology::face::FaceSurface::Sphere(sphere) = face.surface() {
            if sphere_windings.is_none() {
                let mut windings = remus_math::det_hash::DetHashMap::default();
                super::sphere_patch::sphere_face_windings(topo, solid, &mut windings)?;
                sphere_windings = Some(windings);
            }
            if let Some(left) = sphere_windings
                .as_ref()
                .and_then(|windings| windings.get(&fid))
                .and_then(|winding| winding.left())
                && let Some(trim) =
                    super::sphere_patch::SphereTrim::build(topo, face, sphere, left)?
            {
                result.push(FaceGeom::TrimmedSphere {
                    surface: sphere.clone(),
                    trim: Box::new(trim),
                });
                continue;
            }
        }

        let plane_normal =
            if let remus_topology::face::FaceSurface::Plane { normal, .. } = face.surface() {
                Some(*normal)
            } else {
                None
            };
        let (verts, outer_arcs) = wire_polygon_arcs(topo, face.outer_wire(), plane_normal)?;
        if verts.len() < 3 {
            continue;
        }

        // A recognized converted wall is NEVER planar-approximated: its
        // control polygon chords the tube into a coarse prism and parity
        // flips by construction (the analytic collection above declined
        // only for a non-banded hole — a tilted ring no v-band can express).
        // Such a face contributes its boundary polygon with its holes: the
        // loop vertices lie ON the tube (not chord-collapsed — `wire_polygon`
        // samples closed NURBS rims densely), so the polygon is a faithful
        // prism whose parity the planar test gets right for interior probes.
        if let remus_topology::face::FaceSurface::Nurbs(nurbs) = face.surface()
            && crate::pave_filler::helpers::rational_cylinder_wall(
                nurbs,
                remus_math::tolerance::Tolerance::new(),
            )
            .is_some()
        {
            let wall_verts = wire_polygon(topo, face.outer_wire())?;
            if wall_verts.len() < 3 {
                continue;
            }
            let mut wall_holes = Vec::with_capacity(face.inner_wires().len());
            for &iw in face.inner_wires() {
                let hole = wire_polygon(topo, iw)?;
                if hole.len() >= 3 {
                    wall_holes.push(hole);
                }
            }
            let raw_normal = newell_normal(&wall_verts);
            let normal = if face.is_reversed() {
                -raw_normal
            } else {
                raw_normal
            };
            let d = dot_normal_point(normal, wall_verts[0]);
            result.push(FaceGeom::planar(wall_verts, wall_holes, normal, d));
            continue;
        }

        let mut holes = Vec::with_capacity(face.inner_wires().len());
        for &iw in face.inner_wires() {
            let hole = wire_polygon_arcs(topo, iw, plane_normal)?;
            if hole.0.len() >= 3 {
                holes.push(hole);
            }
        }

        let raw_normal = plane_normal.unwrap_or_else(|| newell_normal(&verts));
        let normal = if face.is_reversed() {
            -raw_normal
        } else {
            raw_normal
        };

        let d = dot_normal_point(normal, verts[0]);
        // Only a true plane's circular edges lie in the plane the polygon is
        // tested in; a planar-approximated curved face keeps its chords.
        let coplanar = |arcs: Vec<Option<ChordArc>>| -> Vec<Option<ChordArc>> {
            if plane_normal.is_none() {
                return Vec::new();
            }
            arcs_in_plane(arcs, normal, d)
        };
        let outer = (verts, coplanar(outer_arcs));
        let holes = holes
            .into_iter()
            .map(|(hole, arcs)| (hole, coplanar(arcs)))
            .collect();
        result.push(FaceGeom::planar_with_arcs(outer, holes, normal, d));
    }

    Ok(result)
}

/// The chart outlines of a cylindrical face the band and patch models cannot
/// describe: its outer wire closes in the chart (a seam-cut lateral or a
/// partial patch), every inner wire is an ordinary hole there, and it has a
/// hole or — on a lateral with a full rim circle — an outer wire that is not
/// a chart rectangle (a bay).
///
/// `None` keeps the established models: a rectangle without holes is the
/// band or the angular patch exactly, a hole-free partial patch has its own
/// sheared-trim model, and an inner wire that winds the period is a band rim
/// the hole-band model owns.
fn chart_trimmed_cylinder(topo: &Topology, face: &remus_topology::face::Face) -> Option<ChartTrim> {
    use crate::chart_trim::chart_loop;

    let tol = Tolerance::default();
    let outer = chart_loop(topo, face.surface(), face.outer_wire(), tol)?;
    let mut holes = Vec::with_capacity(face.inner_wires().len());
    for &wire in face.inner_wires() {
        holes.push(chart_loop(topo, face.surface(), wire, tol)?);
    }
    if holes.is_empty() {
        if outer.is_chart_rectangle() {
            return None;
        }
        let wire = topo.wire(face.outer_wire()).ok()?;
        let has_closed_circle = wire.edges().iter().any(|oe| {
            topo.edge(oe.edge()).is_ok_and(|edge| {
                matches!(edge.curve(), remus_topology::edge::EdgeCurve::Circle(_))
                    && edge.start() == edge.end()
            })
        });
        if !has_closed_circle {
            return None;
        }
    }
    Some(ChartTrim { outer, holes })
}

/// Crossings with a [`FaceGeom::ChartTrimmedCylinder`]: the ray/cylinder
/// roots (near-tangent rays read as misses, as for a full cylinder) whose
/// chart point lies inside the outer outline and outside every hole. A root
/// within the outlines' chord error of one of them flags the ray as
/// suspicious: the outlines are sampled, so membership there is not decided.
fn ray_chart_trimmed_cylinder_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::CylindricalSurface,
    trim: &ChartTrim,
    tol: Tolerance,
) -> (i32, bool) {
    let near = 10.0 * tol.linear;
    let hits = remus_math::ray::ray_cylinder_with(
        origin,
        ray_dir,
        surface,
        TangentPolicy::DropRelative {
            scale: surface.radius(),
        },
    );
    let mut crossings = 0;
    let mut suspicious = false;
    for t in hits.iter().map(|hit| hit.t) {
        if t <= tol.linear {
            continue;
        }
        let hit = origin + ray_dir * t;
        let uv = surface.project_point(hit);
        suspicious |= std::iter::once(&trim.outer)
            .chain(trim.holes.iter())
            .any(|outline| outline.distance(hit) <= near + 2.0 * outline.sagitta);
        if trim.outer.contains(uv, false) && !trim.holes.iter().any(|hole| hole.contains(uv, false))
        {
            crossings += 1;
        }
    }
    (crossings, suspicious)
}

/// Crossings with a [`FaceGeom::RulingCylinder`]: the ray/cylinder roots
/// (near-tangent rays read as misses, as for a full cylinder) that lie on
/// the face by the parity along their ruling. A root the parity leaves
/// undecided (within ten linear tolerances of a ruling edge, an arc level or
/// an arc end) flags the ray as suspicious and is not counted.
fn ray_ruling_cylinder_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::CylindricalSurface,
    trim: &crate::ruling_trim::RulingTrim,
    tol: Tolerance,
) -> (i32, bool) {
    let near = 10.0 * tol.linear;
    let hits = remus_math::ray::ray_cylinder_with(
        origin,
        ray_dir,
        surface,
        TangentPolicy::DropRelative {
            scale: surface.radius(),
        },
    );
    let mut crossings = 0;
    let mut suspicious = false;
    for t in hits.iter().map(|hit| hit.t) {
        if t <= tol.linear {
            continue;
        }
        match trim.contains(surface.project_point(origin + ray_dir * t), near) {
            Some(true) => crossings += 1,
            Some(false) => {}
            None => suspicious = true,
        }
    }
    (crossings, suspicious)
}

/// Collect full-circumference v-band holes carved out of a cylindrical face.
///
/// Each inner wire is sampled and projected into `(u, v)`. A wire is treated
/// as a band only when its u-samples wrap the full circumference; the band's
/// `[v_lo, v_hi]` is the projected axial span. Returns one entry per qualifying
/// inner wire — a count short of `face.inner_wires().len()` signals a
/// non-banded hole, which the caller uses to force the polygon fallback.
fn cylinder_hole_bands(
    topo: &Topology,
    face: &remus_topology::face::Face,
    cyl: &remus_math::surfaces::CylindricalSurface,
) -> Result<Vec<(f64, f64)>, AlgoError> {
    use std::f64::consts::TAU;

    let mut bands = Vec::with_capacity(face.inner_wires().len());
    for &iw in face.inner_wires() {
        let pts = wire_polygon(topo, iw)?;
        if pts.len() < 3 {
            continue;
        }
        let mut v_lo = f64::INFINITY;
        let mut v_hi = f64::NEG_INFINITY;
        let mut u_min = f64::INFINITY;
        let mut u_max = f64::NEG_INFINITY;
        for p in &pts {
            let (u, v) = cyl.project_point(*p);
            v_lo = v_lo.min(v);
            v_hi = v_hi.max(v);
            u_min = u_min.min(u);
            u_max = u_max.max(u);
        }
        // Only full-circumference bands qualify: a partial-arc hole would be
        // over-excluded by a v-band test.
        let wraps_full = (u_max - u_min) >= TAU - 1e-3;
        if wraps_full && v_hi > v_lo {
            bands.push((v_lo, v_hi));
        }
    }
    Ok(bands)
}

/// Count ray crossings against a face geometry.
///
/// The second component reports a degenerate encounter: a hit (accepted or
/// barely rejected) grazing the face's boundary, patch limit, or an in-plane
/// face — the parity contribution of such a ray is unreliable.
#[inline]
fn ray_geom_crossings(
    origin: Point3,
    ray_dir: Vec3,
    geom: &FaceGeom,
    tol: Tolerance,
) -> (i32, bool) {
    match geom {
        FaceGeom::Planar {
            normal,
            d,
            axis,
            face,
        } => ray_face_crossing(origin, ray_dir, face, *axis, *normal, *d, tol),
        FaceGeom::Cylinder {
            surface,
            v_min,
            v_max,
            hole_bands,
            u_gap,
        } => ray_cylinder_crossings(
            origin,
            ray_dir,
            surface,
            (*v_min, *v_max),
            hole_bands,
            *u_gap,
            tol,
        ),
        FaceGeom::TrimmedCylinder {
            surface,
            polygon,
            centre_u,
        } => ray_trimmed_cylinder_crossings(origin, ray_dir, surface, polygon, *centre_u, tol),
        FaceGeom::ChartTrimmedCylinder { surface, trim } => {
            ray_chart_trimmed_cylinder_crossings(origin, ray_dir, surface, trim, tol)
        }
        FaceGeom::RulingCylinder { surface, trim } => {
            ray_ruling_cylinder_crossings(origin, ray_dir, surface, trim, tol)
        }
        FaceGeom::FullDomainNurbs(nurbs) => {
            ray_full_domain_nurbs_crossings(origin, ray_dir, nurbs, tol)
        }
        FaceGeom::Cone {
            surface,
            v_min,
            v_max,
            u_gap,
        } => ray_cone_crossings(origin, ray_dir, surface, (*v_min, *v_max), *u_gap, tol),
        FaceGeom::TrimmedCone { surface, outlines } => {
            ray_trimmed_cone_crossings(origin, ray_dir, surface, outlines, tol)
        }
        FaceGeom::TrimmedTorus { surface, trim } => {
            ray_trimmed_torus_crossings(origin, ray_dir, surface, trim, tol)
        }
        FaceGeom::TorusBand { surface, trim } => {
            ray_torus_band_crossings(origin, ray_dir, surface, trim, tol)
        }
        FaceGeom::TrimmedSphere { surface, trim } => {
            ray_trimmed_sphere_crossings(origin, ray_dir, surface, trim, tol)
        }
        FaceGeom::Torus {
            surface,
            v_band,
            u_band,
        } => ray_torus_crossings(origin, ray_dir, surface, *v_band, *u_band, tol),
    }
}

/// Test a single face polygon against a ray for crossing parity.
///
/// Returns +1 for a crossing, 0 for no intersection. Hits inside a hole
/// polygon do not count.
#[inline]
fn ray_face_crossing(
    origin: Point3,
    ray_dir: Vec3,
    face: &PlanarFace,
    axis: Axis,
    normal: Vec3,
    d: f64,
    tol: Tolerance,
) -> (i32, bool) {
    let numer = d - dot_normal_point(normal, origin);
    match plane_hit(origin, ray_dir, normal.dot(ray_dir), numer, tol) {
        // A ray parallel to the plane and starting IN it travels inside the
        // face's plane — edges and seams there make its parity unreliable.
        PlaneHit::Parallel(in_plane) => (0, in_plane),
        PlaneHit::Behind => (0, false),
        PlaneHit::Ahead(hit) => face.polygon_hit(hit, axis.project(hit), 10.0 * tol.linear),
    }
}

/// Count ray crossings with a sphere face bounded by circular arcs.
///
/// Solves the ray/sphere quadratic and counts the transversal roots ahead of
/// the origin that the face's trim contains. A tangential or uncertified root
/// counts nothing and, like a root on or near the trim, marks the ray
/// suspicious.
fn ray_trimmed_sphere_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::SphericalSurface,
    trim: &super::sphere_patch::SphereTrim,
    tol: Tolerance,
) -> (i32, bool) {
    let near = 10.0 * tol.linear;
    let mut crossings = 0;
    let mut suspicious = false;
    for hit in remus_math::ray::ray_sphere(origin, ray_dir, surface).iter() {
        if hit.t <= tol.linear {
            continue;
        }
        if hit.kind != remus_math::intersect::ContactKind::Transversal {
            suspicious = true;
            continue;
        }
        let point = Point3::new(
            ray_dir.x().mul_add(hit.t, origin.x()),
            ray_dir.y().mul_add(hit.t, origin.y()),
            ray_dir.z().mul_add(hit.t, origin.z()),
        );
        suspicious |= trim.near_boundary(point, near);
        match trim.contains(point) {
            Some(true) => crossings += 1,
            Some(false) => {}
            None => suspicious = true,
        }
    }
    (crossings, suspicious)
}

/// Count ray crossings with a bounded full-period cylindrical face.
///
/// Solves the ray/infinite-cylinder quadratic and counts roots whose axial
/// parameter falls within the face's v-range but outside any `hole_bands`
/// (full-circumference v-ranges carved out of the lateral). Tangent grazes
/// (discriminant ≈ 0) count as zero crossings, which preserves parity.
fn ray_cylinder_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::CylindricalSurface,
    v_range: (f64, f64),
    hole_bands: &[(f64, f64)],
    u_gap: Option<(f64, f64)>,
    tol: Tolerance,
) -> (i32, bool) {
    let near = 10.0 * tol.linear;
    let (v_min, v_max) = v_range;
    let axis = surface.axis();
    // Near-tangent rays read as misses: counting one graze flips parity.
    let hits = remus_math::ray::ray_cylinder_with(
        origin,
        ray_dir,
        surface,
        TangentPolicy::DropRelative {
            scale: surface.radius(),
        },
    );
    let mut crossings = 0;
    let mut suspicious = false;
    let near_angle = near / surface.radius().max(near);
    for t in hits.iter().map(|hit| hit.t) {
        if t <= tol.linear {
            continue;
        }
        let hit = Point3::new(
            origin.x() + ray_dir.x() * t,
            origin.y() + ray_dir.y() * t,
            origin.z() + ray_dir.z() * t,
        );
        let v = axis.dot(hit - surface.origin());
        suspicious |= (v - v_min).abs() <= near || (v - v_max).abs() <= near;
        if v < v_min - tol.linear || v > v_max + tol.linear {
            continue;
        }
        suspicious |= hole_bands
            .iter()
            .any(|&(lo, hi)| (v - lo).abs() <= near || (v - hi).abs() <= near);
        if hole_bands
            .iter()
            .any(|&(lo, hi)| v > lo + tol.linear && v < hi - tol.linear)
        {
            continue;
        }
        // Angular trim for a partial-arc patch: skip a hit on the off-patch
        // portion of the full cylinder (the rounded-rect corner quarter only
        // covers a 90° arc; the other 3/4 is not a real face).
        if let Some(gap) = u_gap {
            let (u, _) = surface.project_point(hit);
            suspicious |= near_gap_border(u, gap, near_angle);
            if u_in_gap(u, gap) {
                continue;
            }
        }
        crossings += 1;
    }
    (crossings, suspicious)
}

/// Whether `u` lies within `eps` of either border of the excluded gap.
fn near_gap_border(u: f64, gap: (f64, f64), eps: f64) -> bool {
    use std::f64::consts::TAU;
    let u = u.rem_euclid(TAU);
    for border in [gap.0.rem_euclid(TAU), gap.1.rem_euclid(TAU)] {
        let d = (u - border).abs();
        if d.min(TAU - d) <= eps {
            return true;
        }
    }
    false
}

/// A partial cylinder patch's trim polygon in the length-scaled chart
/// `(r·u, v)` with `u` unwrapped along the boundary, and the unwrapped `u`
/// it centres on, when the trim is NOT a rectangle in that chart. `None`
/// for a rectangular trim (the [`FaceGeom::Cylinder`] model is exact there
/// and keeps its calibrated verdicts) and for a boundary that winds around
/// the axis.
fn sheared_cylinder_trim(
    cyl: &remus_math::surfaces::CylindricalSurface,
    verts: &[Point3],
) -> Option<(Vec<Point2>, f64)> {
    use std::f64::consts::{PI, TAU};
    let radius = cyl.radius();
    let mut chart: Vec<(f64, f64)> = Vec::with_capacity(verts.len());
    for &p in verts {
        let (mut u, v) = cyl.project_point(p);
        if let Some(&(previous, _)) = chart.last() {
            u += TAU * ((previous - u) / TAU).round();
        }
        chart.push((u, v));
    }
    let (&(first, _), &(last, _)) = (chart.first()?, chart.last()?);
    // A loop that winds around the axis is a full-period band, not a patch.
    if (last - first).abs() > PI {
        return None;
    }
    let (mut u_lo, mut u_hi, mut v_lo, mut v_hi) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for &(u, v) in &chart {
        u_lo = u_lo.min(u);
        u_hi = u_hi.max(u);
        v_lo = v_lo.min(v);
        v_hi = v_hi.max(v);
    }
    let eps = 1e-7 * radius.max(v_hi.abs()).max(v_lo.abs()).max(1.0);
    let on_box = |&(u, v): &(f64, f64)| {
        (radius * (u - u_lo)).abs() <= eps
            || (radius * (u_hi - u)).abs() <= eps
            || (v - v_lo).abs() <= eps
            || (v_hi - v).abs() <= eps
    };
    if chart.iter().all(on_box) {
        return None;
    }
    let centre_u = 0.5 * (u_lo + u_hi);
    let polygon = chart
        .into_iter()
        .map(|(u, v)| Point2::new(radius * u, v))
        .collect();
    Some((polygon, centre_u))
}

/// Whether `wire` runs along the boundary of `surface`'s parameter domain
/// and reaches all four of its sides, so the face it bounds is the whole
/// surface. Every edge is sampled and projected; a sample off the surface,
/// or inside the domain, says no.
fn wire_spans_nurbs_domain(
    topo: &Topology,
    wire: remus_topology::wire::WireId,
    surface: &remus_math::nurbs::surface::NurbsSurface,
) -> Result<bool, AlgoError> {
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let (du, dv) = (u1 - u0, v1 - v0);
    if du <= 0.0 || dv <= 0.0 {
        return Ok(false);
    }
    // Parameter round-off of a projection onto the boundary, and the
    // distance a boundary curve may sit off the surface.
    let (eu, ev) = (1e-7 * du, 1e-7 * dv);
    let off = Tolerance::default().linear;
    let mut sides = [false; 4];
    for oe in topo.wire(wire)?.edges() {
        let edge = topo.edge(oe.edge())?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let Ok((t0, t1)) = edge.strict_domain() else {
            return Ok(false);
        };
        for k in 0..=4 {
            let t = t0 + (t1 - t0) * f64::from(k) / 4.0;
            let p = edge.curve().evaluate_with_endpoints(t, start, end);
            let Ok(hit) = remus_math::nurbs::projection::project_point_to_surface(surface, p, off)
            else {
                return Ok(false);
            };
            if hit.distance > off {
                return Ok(false);
            }
            let on = [
                (hit.u - u0).abs() <= eu,
                (u1 - hit.u).abs() <= eu,
                (hit.v - v0).abs() <= ev,
                (v1 - hit.v).abs() <= ev,
            ];
            if !on.iter().any(|&b| b) {
                return Ok(false);
            }
            for (side, &b) in sides.iter_mut().zip(&on) {
                *side |= b;
            }
        }
    }
    Ok(sides.iter().all(|&b| b))
}

/// Crossings with a [`FaceGeom::FullDomainNurbs`]: the exact forward
/// ray/surface roots. A root near the domain boundary (the face's edges) or
/// at a near-tangent incidence flags the ray as unreliable, like the
/// analytic faces' grazing conventions.
fn ray_full_domain_nurbs_crossings(
    origin: Point3,
    ray_dir: Vec3,
    nurbs: &FullDomainNurbs,
    tol: Tolerance,
) -> (i32, bool) {
    let surface = &nurbs.surface;
    let Ok(hits) = remus_math::nurbs::intersection::intersect_line_nurbs_with_grid(
        surface,
        &nurbs.grid,
        origin,
        ray_dir,
    ) else {
        // No reliable answer from the surface: abstain from this ray.
        return (0, true);
    };
    let dir_sq = ray_dir.dot(ray_dir);
    let Ok(dir) = ray_dir.normalize() else {
        return (0, false);
    };
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let (eu, ev) = (1e-6 * (u1 - u0), 1e-6 * (v1 - v0));
    let mut crossings = 0;
    let mut suspicious = false;
    for hit in &hits {
        let t = (hit.point - origin).dot(ray_dir) / dir_sq;
        if t <= tol.linear {
            continue;
        }
        let (u, v) = hit.param1;
        crossings += 1;
        let near_edge = (u - u0).abs() <= eu
            || (u1 - u).abs() <= eu
            || (v - v0).abs() <= ev
            || (v1 - v).abs() <= ev;
        let grazing = surface.normal(u, v).is_ok_and(|n| n.dot(dir).abs() < 1e-6);
        suspicious |= near_edge || grazing;
    }
    (crossings, suspicious)
}

/// Crossings with a [`FaceGeom::TrimmedCylinder`]: the ray/cylinder roots
/// (near-tangent rays count as misses, as for a full cylinder) whose chart
/// point lies inside the trim polygon. A root near the polygon boundary
/// flags the ray as suspicious.
fn ray_trimmed_cylinder_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::CylindricalSurface,
    polygon: &[Point2],
    centre_u: f64,
    tol: Tolerance,
) -> (i32, bool) {
    use std::f64::consts::TAU;
    let near = 10.0 * tol.linear;
    let axis = surface.axis();
    let m = origin - surface.origin();
    let d_perp = ray_dir - axis * ray_dir.dot(axis);
    let m_perp = m - axis * m.dot(axis);
    let a = d_perp.dot(d_perp);
    if a < 1e-14 {
        return (0, false);
    }
    let b = 2.0 * m_perp.dot(d_perp);
    let c = surface
        .radius()
        .mul_add(-surface.radius(), m_perp.dot(m_perp));
    let disc = b.mul_add(b, -4.0 * a * c);
    if disc < 1e-12 * a * surface.radius() * surface.radius() {
        return (0, false);
    }
    let sqrt_disc = disc.sqrt();
    let mut crossings = 0;
    let mut suspicious = false;
    for t in [(-b - sqrt_disc) / (2.0 * a), (-b + sqrt_disc) / (2.0 * a)] {
        if t <= tol.linear {
            continue;
        }
        let (mut u, v) = surface.project_point(origin + ray_dir * t);
        u += TAU * ((centre_u - u) / TAU).round();
        let p = Point2::new(surface.radius() * u, v);
        suspicious |= crate::builder::classify_2d::distance_to_polygon_boundary(p, polygon) <= near;
        if crate::builder::classify_2d::point_in_polygon_2d(p, polygon) {
            crossings += 1;
        }
    }
    (crossings, suspicious)
}

/// Where a torus hit lies along a ray, by the whole window its roots may
/// occupy (see [`remus_math::ray::ray_torus`]), not by its representative
/// parameter alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TorusHitPlace {
    /// Wholly behind the ray origin: no crossing of the ray.
    Behind,
    /// The window reaches the ray origin: the origin may lie on the
    /// surface, and how many of the contact's roots are ahead is not known.
    AtOrigin,
    /// Wholly ahead of the origin.
    Ahead,
}

/// Places a torus hit along the ray.
///
/// A transversal root is one point: ahead when past the tolerance, as bare
/// roots always were. Any other hit is a window `[t - spread, t + spread]`.
/// One that ends before the origin is behind it. One that reaches within
/// the tolerance of the origin is [`TorusHitPlace::AtOrigin`], however far
/// behind the origin its representative `t` sits: skipping it by `t` alone
/// would read a contact that may put the origin on the surface as a clean
/// miss. A hit with no finite position (an uncertified line) is at the
/// origin too.
fn torus_hit_place(hit: &remus_math::ray::RayHit, tol: Tolerance) -> TorusHitPlace {
    use remus_math::intersect::ContactKind;
    if !hit.t.is_finite() {
        return TorusHitPlace::AtOrigin;
    }
    if hit.kind == ContactKind::Transversal {
        return if hit.t <= tol.linear {
            TorusHitPlace::Behind
        } else {
            TorusHitPlace::Ahead
        };
    }
    if hit.t + hit.spread < -tol.linear {
        TorusHitPlace::Behind
    } else if hit.t - hit.spread <= tol.linear {
        TorusHitPlace::AtOrigin
    } else {
        TorusHitPlace::Ahead
    }
}

/// The ray parameters at which a torus hit's trim membership is read: the
/// root itself for a transversal hit, the representative and both ends of
/// the window for any other (a contact whose window straddles the trim's
/// border may have roots on either side of it).
fn torus_hit_samples(hit: &remus_math::ray::RayHit) -> ([f64; 3], usize) {
    if hit.kind == remus_math::intersect::ContactKind::Transversal || hit.spread <= 0.0 {
        ([hit.t; 3], 1)
    } else {
        ([hit.t, hit.t - hit.spread, hit.t + hit.spread], 3)
    }
}

/// Count ray crossings with a toroidal face trimmed by a `(u, v)` polygon.
///
/// The hits are the qualified contacts of [`remus_math::ray::ray_torus`],
/// placed along the ray by [`torus_hit_place`] and counted by
/// [`torus_contact_parity`]. A hit near the trim's border, a close pair of
/// hits and any hit that is not a clean transversal crossing flag the ray.
fn ray_trimmed_torus_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::ToroidalSurface,
    trim: &super::torus_patch::TorusTrim,
    tol: Tolerance,
) -> (i32, bool) {
    let Ok(dir) = ray_dir.normalize() else {
        return (0, false);
    };
    let hits = remus_math::ray::ray_torus(origin, dir, surface);
    let mut count = 0;
    let mut suspicious = false;
    let near = 10.0 * tol.linear;
    let tau = std::f64::consts::TAU;
    let metric = surface
        .minor_radius()
        .min(surface.major_radius() - surface.minor_radius());
    // Whether the ray point at `t` is inside the trim, and whether it is
    // within the margin of the trim's border.
    let trim_at = |t: f64| {
        let (mut u, mut v) = surface.project_point(origin + dir * t);
        u += tau * ((trim.centre.x() - u) / tau).round();
        v += tau * ((trim.centre.y() - v) / tau).round();
        let p = Point2::new(u, v);
        let near_border =
            crate::builder::classify_2d::distance_to_polygon_boundary(p, &trim.polygon)
                <= trim.margin + near / metric;
        (
            crate::builder::classify_2d::point_in_polygon_2d(p, &trim.polygon),
            near_border,
        )
    };
    for (index, hit) in hits.iter().enumerate() {
        match torus_hit_place(hit, tol) {
            TorusHitPlace::Behind => continue,
            TorusHitPlace::AtOrigin => {
                suspicious = true;
                continue;
            }
            TorusHitPlace::Ahead => {}
        }
        suspicious |= hits[index + 1..]
            .iter()
            .any(|other| (other.t - hit.t).abs() <= near);
        let (samples, sample_count) = torus_hit_samples(hit);
        let mut inside = false;
        for &t in &samples[..sample_count] {
            let (within, near_border) = trim_at(t);
            inside |= within;
            suspicious |= near_border;
        }
        if inside {
            let (crossing, uncertain) = torus_contact_parity(hit.kind);
            count += crossing;
            suspicious |= uncertain;
        }
    }
    (count, suspicious)
}

/// Count ray crossings with a torus band along the ring, as
/// [`ray_trimmed_torus_crossings`] counts a local patch: a hit counts when its
/// `(u, v)` lies on the band, and a hit near a loop flags the ray.
fn ray_torus_band_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::ToroidalSurface,
    trim: &super::torus_patch::TorusBandTrim,
    tol: Tolerance,
) -> (i32, bool) {
    let Ok(dir) = ray_dir.normalize() else {
        return (0, false);
    };
    let hits = remus_math::ray::ray_torus(origin, dir, surface);
    let mut count = 0;
    let mut suspicious = false;
    let near = 10.0 * tol.linear;
    let metric = surface
        .minor_radius()
        .min(surface.major_radius() - surface.minor_radius());
    for (index, hit) in hits.iter().enumerate() {
        match torus_hit_place(hit, tol) {
            TorusHitPlace::Behind => continue,
            TorusHitPlace::AtOrigin => {
                suspicious = true;
                continue;
            }
            TorusHitPlace::Ahead => {}
        }
        suspicious |= hits[index + 1..]
            .iter()
            .any(|other| (other.t - hit.t).abs() <= near);
        let (samples, sample_count) = torus_hit_samples(hit);
        let mut inside = false;
        for &t in &samples[..sample_count] {
            let (u, v) = surface.project_point(origin + dir * t);
            let (within, distance) = trim.contains(u, v);
            inside |= within;
            suspicious |= distance <= trim.margin + near / metric;
        }
        if inside {
            let (crossing, uncertain) = torus_contact_parity(hit.kind);
            count += crossing;
            suspicious |= uncertain;
        }
    }
    (count, suspicious)
}

/// Count ray crossings with a full-major-revolution toroidal face.
///
/// The hits are the qualified contacts of [`remus_math::ray::ray_torus`],
/// placed along the ray by [`torus_hit_place`]; each one ahead of the
/// origin must have its tube angle inside the face's periodic `v_band`
/// (`None` accepts the whole tube). A tangential contact counts no crossing
/// (see [`torus_contact_parity`]); tangential and unclassified contacts, a
/// contact whose window reaches the ray origin, close pairs of hits and
/// hits near the band borders flag the ray as unreliable, mirroring the
/// cylinder/cone grazing conventions.
fn ray_torus_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::ToroidalSurface,
    v_band: Option<(f64, f64)>,
    u_band: Option<(f64, f64)>,
    tol: Tolerance,
) -> (i32, bool) {
    use std::f64::consts::TAU;
    let near = 10.0 * tol.linear;
    let Ok(dir) = ray_dir.normalize() else {
        return (0, false);
    };
    let hits = remus_math::ray::ray_torus(origin, dir, surface);
    let near_angle = near / surface.minor_radius().max(near);
    let mut crossings = 0;
    let mut suspicious = false;
    // Whether the ray point at `t` is outside the face's bands, and whether
    // it is within the margin of a band border.
    let bands_at = |t: f64| {
        let (u, v) = surface.project_point(origin + dir * t);
        let radial = (surface.major_radius() + surface.minor_radius() * v.cos()).abs();
        let bands = [
            (u_band, u, near / radial.max(near)),
            (v_band, v, near_angle),
        ];
        let (mut outside, mut near_border) = (false, false);
        for (band, parameter, angular_margin) in bands {
            if let Some((start, span)) = band {
                let position = (parameter - start).rem_euclid(TAU);
                near_border |= position <= angular_margin
                    || (span - position).abs() <= angular_margin
                    || TAU - position <= angular_margin;
                outside |= position > span;
            }
        }
        (outside, near_border)
    };
    for (i, hit) in hits.iter().enumerate() {
        match torus_hit_place(hit, tol) {
            TorusHitPlace::Behind => continue,
            TorusHitPlace::AtOrigin => {
                suspicious = true;
                continue;
            }
            TorusHitPlace::Ahead => {}
        }
        // A close root pair is a graze: its two crossings cancel in parity
        // only if BOTH land in the band, so flag the ray instead of trusting
        // the count.
        for other in &hits[i + 1..] {
            if (other.t - hit.t).abs() <= near {
                suspicious = true;
            }
        }
        if v_band.is_some() || u_band.is_some() {
            let (samples, sample_count) = torus_hit_samples(hit);
            let mut outside = true;
            for &t in &samples[..sample_count] {
                let (out, near_border) = bands_at(t);
                outside &= out;
                suspicious |= near_border;
            }
            if outside {
                continue;
            }
        }
        let (crossing, uncertain) = torus_contact_parity(hit.kind);
        crossings += crossing;
        suspicious |= uncertain;
    }
    (crossings, suspicious)
}

/// What one torus contact inside a face's trim adds to a ray's crossing
/// count, and whether it makes the ray's parity unreliable.
///
/// [`remus_math::ray::ray_torus`] certifies each contact of the line by the
/// quartic's sign on both sides of it. A transversal one is one clean
/// crossing. A tangential one is an even contact: a touch to the precision
/// of double-double arithmetic, or two crossings the ray's parameter cannot
/// hold in separate windows (a torus far along the ray relative to its
/// tube). Either way its crossings cancel: it leaves parity unchanged and
/// flags the ray. An unclassified one holds an odd number of crossings (one
/// certified crossing within `1e-6` rad of tangency, an unresolved
/// inflectional contact, or an odd number the parameter cannot separate):
/// it keeps one crossing and flags the ray. A torus holds no line, so no
/// contact is coincident; one would be uncertified like the last.
fn torus_contact_parity(kind: remus_math::intersect::ContactKind) -> (i32, bool) {
    use remus_math::intersect::ContactKind;
    match kind {
        ContactKind::Transversal => (1, false),
        ContactKind::Tangential => (0, true),
        ContactKind::Unclassified | ContactKind::Coincident => (1, true),
    }
}

/// Count ray crossings with a bounded conical face.
///
/// Solves the ray/double-cone quadratic (zero set of `cos²a·h² − sin²a·ρ²`
/// around the apex, `h` axial and `ρ` radial) and counts roots whose slant
/// parameter `v` falls within the face's range — mirror-nappe hits project to
/// `v < 0` and are rejected by the same filter. Near-tangent grazes count as
/// zero crossings, preserving parity. A ray along a generator degenerates the
/// quadratic to a linear equation with a single crossing.
fn ray_cone_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::ConicalSurface,
    v_range: (f64, f64),
    u_gap: Option<(f64, f64)>,
    tol: Tolerance,
) -> (i32, bool) {
    let near = 10.0 * tol.linear;
    let (v_min, v_max) = v_range;
    let r_max = surface.radius_at(v_min.abs().max(v_max.abs()));
    let hits = remus_math::ray::ray_cone_with(
        origin,
        ray_dir,
        surface,
        TangentPolicy::DropRelative { scale: r_max },
    );

    let mut crossings = 0;
    let mut suspicious = false;
    for t in hits.iter().map(|hit| hit.t) {
        if t <= tol.linear {
            continue;
        }
        let hit = Point3::new(
            origin.x() + ray_dir.x() * t,
            origin.y() + ray_dir.y() * t,
            origin.z() + ray_dir.z() * t,
        );
        let (u, v) = surface.project_point(hit);
        suspicious |= (v - v_min).abs() <= near || (v - v_max).abs() <= near;
        if v < v_min - tol.linear || v > v_max + tol.linear {
            continue;
        }
        if let Some(gap) = u_gap {
            let near_angle = near / surface.radius_at(v).max(near);
            suspicious |= near_gap_border(u, gap, near_angle);
            if u_in_gap(u, gap) {
                continue;
            }
        }
        crossings += 1;
    }
    (crossings, suspicious)
}

/// Crossings with a [`FaceGeom::TrimmedCone`]: the ray/double-cone roots its
/// outlines put on the face. A root too near the boundary to decide flags the
/// ray as suspicious and is not counted.
fn ray_trimmed_cone_crossings(
    origin: Point3,
    ray_dir: Vec3,
    surface: &remus_math::surfaces::ConicalSurface,
    outlines: &crate::cone_trim::ConeOutlines,
    tol: Tolerance,
) -> (i32, bool) {
    use crate::cone_trim::Side;
    let hits = remus_math::ray::ray_cone_with(
        origin,
        ray_dir,
        surface,
        TangentPolicy::DropRelative {
            scale: outlines.largest_radius(surface),
        },
    );
    let mut crossings = 0;
    let mut suspicious = false;
    for t in hits.iter().map(|hit| hit.t) {
        if t <= tol.linear {
            continue;
        }
        match outlines.side(surface, origin + ray_dir * t) {
            Side::Inside => crossings += 1,
            Side::Outside => {}
            Side::Unknown => suspicious = true,
        }
    }
    (crossings, suspicious)
}

/// Whether circumferential parameter `u` lies in the excluded angular gap
/// `(lo, hi)` (CCW from `lo` to `hi`, possibly wrapping past 2π).
pub fn u_in_gap(u: f64, gap: (f64, f64)) -> bool {
    use std::f64::consts::TAU;
    let eps = 1e-6;
    let u = u.rem_euclid(TAU);
    let (lo, hi) = (gap.0.rem_euclid(TAU), gap.1.rem_euclid(TAU));
    if lo <= hi {
        u > lo + eps && u < hi - eps
    } else {
        u > lo + eps || u < hi - eps
    }
}

/// Whether `p` lies on the apex of a cone, to the linear tolerance. The apex
/// has no longitude: the one its projection answers is arbitrary, and must not
/// count among the angles a face's boundary covers.
pub fn is_cone_apex(surface: &remus_topology::face::FaceSurface, p: Point3) -> bool {
    matches!(surface, remus_topology::face::FaceSurface::Cone(cone)
        if (p - cone.apex()).length() <= Tolerance::default().linear)
}

/// Samples along a boundary leave gaps of their own up to this angle, so a
/// narrower one is not told from them.
pub const LEAST_U_GAP: f64 = 0.2;

/// The gaps between circumferential samples, each from its lower end to its
/// upper in the sense of growing angles. None for fewer than two samples.
pub fn u_gaps(u_samples: &[f64]) -> Vec<(f64, f64)> {
    use std::f64::consts::TAU;
    let mut us: Vec<f64> = u_samples.iter().map(|&u| u.rem_euclid(TAU)).collect();
    // hot: n up to 260, ~600k n*log2(n) work in one criterion --test + native perf pass.
    remus_math::sort_by_partial_order(&mut us);
    us.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    if us.len() < 2 {
        return Vec::new();
    }
    let next = us.iter().skip(1).copied().chain([us[0] + TAU]);
    us.iter().copied().zip(next).collect()
}

/// Largest angular gap between sorted circumferential samples — the arc the
/// partial-cylinder face does NOT cover. `None` for too-few samples or a gap
/// too small to be a genuine partial arc.
pub fn largest_u_gap(u_samples: &[f64]) -> Option<(f64, f64)> {
    let mut best = 0.0_f64;
    let mut gap = (0.0, 0.0);
    for (lo, hi) in u_gaps(u_samples) {
        if hi - lo > best {
            best = hi - lo;
            gap = (lo, hi.rem_euclid(std::f64::consts::TAU));
        }
    }
    if best > LEAST_U_GAP { Some(gap) } else { None }
}

/// Test if a 3D point lies inside a planar face polygon by projecting to 2D.
#[must_use]
pub fn point_in_face_3d(point: Point3, polygon: &[Point3], normal: &Vec3) -> bool {
    if polygon.len() < 3 {
        return false;
    }

    let ax = normal.x().abs();
    let ay = normal.y().abs();
    let az = normal.z().abs();

    let (project_point, project_polygon): (Point2, Vec<Point2>) = if az >= ax && az >= ay {
        (
            Point2::new(point.x(), point.y()),
            polygon.iter().map(|p| Point2::new(p.x(), p.y())).collect(),
        )
    } else if ay >= ax {
        (
            Point2::new(point.x(), point.z()),
            polygon.iter().map(|p| Point2::new(p.x(), p.z())).collect(),
        )
    } else {
        (
            Point2::new(point.y(), point.z()),
            polygon.iter().map(|p| Point2::new(p.y(), p.z())).collect(),
        )
    };

    point_in_polygon(project_point, &project_polygon)
}

/// Compute `n . p` treating a `Point3` as a direction vector.
fn dot_normal_point(n: Vec3, p: Point3) -> f64 {
    n.dot(Vec3::new(p.x(), p.y(), p.z()))
}

/// A planar face's sampled boundary: `(outer_polygon, hole_polygons, normal)`.
pub type FacePolygons = (Vec<Point3>, Vec<Vec<Point3>>, Vec3);

/// Build a planar face's boundary as `(outer_polygon, hole_polygons, normal)`.
///
/// The outer wire and inner wires are sampled into polylines (arcs densified
/// via `wire_polygon`) so a rounded-corner cap's true region is captured.
/// Returns `None` if the outer polygon is degenerate (< 3 points).
///
/// # Errors
///
/// Returns [`AlgoError`] on a topology lookup failure.
pub fn planar_face_polygons(
    topo: &Topology,
    face_id: remus_topology::face::FaceId,
) -> Result<Option<FacePolygons>, AlgoError> {
    let face = topo.face(face_id)?;
    let verts = wire_polygon(topo, face.outer_wire())?;
    if verts.len() < 3 {
        return Ok(None);
    }
    let raw_normal = if let remus_topology::face::FaceSurface::Plane { normal, .. } = face.surface()
    {
        *normal
    } else {
        newell_normal(&verts)
    };
    let normal = if face.is_reversed() {
        -raw_normal
    } else {
        raw_normal
    };
    let mut holes = Vec::with_capacity(face.inner_wires().len());
    for &iw in face.inner_wires() {
        let hole = wire_polygon(topo, iw)?;
        if hole.len() >= 3 {
            holes.push(hole);
        }
    }
    Ok(Some((verts, holes, normal)))
}

/// Test whether `point` lies inside the planar face's region (inside the outer
/// polygon and outside every hole), projecting along the face normal.
#[must_use]
pub fn point_in_planar_region(
    point: Point3,
    outer: &[Point3],
    holes: &[Vec<Point3>],
    normal: &Vec3,
) -> bool {
    if !point_in_face_3d(point, outer, normal) {
        return false;
    }
    !holes.iter().any(|h| point_in_face_3d(point, h, normal))
}

/// Compute a conservative solid-level AABB from boundaries and closed carriers.
///
/// # Errors
///
/// Returns [`AlgoError::ClassificationFailed`] if the solid has no boundary
/// vertices.
pub fn compute_solid_bbox(
    topo: &Topology,
    solid: SolidId,
) -> Result<remus_math::aabb::Aabb3, AlgoError> {
    use remus_topology::face::FaceSurface;

    let mut points = Vec::new();
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    for fid in faces {
        let face = topo.face(fid)?;
        // Equators and fundamental-polygon seams do not bound the carrier's
        // interior. Whole-carrier bounds are conservative even for trimmed
        // patches here: this is a solid broad phase, not face classification.
        let carrier = match face.surface() {
            FaceSurface::Sphere(sphere) => Some(sphere.aabb()),
            FaceSurface::Torus(torus) => Some(torus.aabb()),
            _ => None,
        };
        if let Some(bounds) = carrier {
            points.extend([bounds.min, bounds.max]);
        }
        let wire = topo.wire(face.outer_wire())?;
        points.reserve(wire.edges().len() * 2);
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let start_pos = topo.vertex(edge.start())?.point();
            let end_pos = topo.vertex(edge.end())?.point();
            points.push(start_pos);
            points.push(end_pos);
            // Curved edges can bulge beyond their endpoints
            if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
                let (t0, t1) = edge.strict_domain().map_err(|error| {
                    AlgoError::ClassificationFailed(format!(
                        "solid {solid:?} edge {:?} lacks authoritative parameter range: {error}",
                        oe.edge()
                    ))
                })?;
                let t_mid = 0.5_f64.mul_add(t1 - t0, t0);
                let mid = edge
                    .curve()
                    .evaluate_with_endpoints(t_mid, start_pos, end_pos);
                points.push(mid);
                // Endpoints and midpoint alone under-bound a conic: a full
                // circle (start == end) contributes a single chord, not its
                // extent. The per-axis extremes make circle and ellipse arcs
                // exact wherever the seam sits.
                points.extend(crate::conic_bounds::conic_arc_axis_extrema(
                    edge.curve(),
                    t0,
                    t1,
                ));
            }
        }
    }
    remus_math::aabb::Aabb3::try_from_points(points)
        .ok_or_else(|| AlgoError::ClassificationFailed("solid has no boundary vertices".into()))
}

/// Compute polygon normal via Newell's method.
fn newell_normal(verts: &[Point3]) -> Vec3 {
    let n = verts.len();
    let mut nx = 0.0;
    let mut ny = 0.0;
    let mut nz = 0.0;
    for i in 0..n {
        let curr = verts[i];
        let next = verts[(i + 1) % n];
        nx += (curr.y() - next.y()) * (curr.z() + next.z());
        ny += (curr.z() - next.z()) * (curr.x() + next.x());
        nz += (curr.x() - next.x()) * (curr.y() + next.y());
    }
    let len = (nx * nx + ny * ny + nz * nz).sqrt();
    if len > 1e-15 {
        Vec3::new(nx / len, ny / len, nz / len)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    /// Build a degenerate solid where all faces have < 3 vertices
    /// (single-edge faces). This tests the empty polygon fallback.
    fn make_degenerate_solid(topo: &mut Topology) -> remus_topology::solid::SolidId {
        // Create a "solid" with a single face that has only 2 vertices
        // (a degenerate line edge). This will produce < 3 polygon vertices.
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let e01 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e10 = topo.add_edge(Edge::new(v1, v0, EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![OrientedEdge::new(e01, true), OrientedEdge::new(e10, true)],
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    /// An arc that bends by a hundred thousandth of its length tells its own
    /// plane to a billionth of a turn at best. It corrects the chords of the
    /// flat face it bounds all the same, as it is read in the face's plane.
    #[test]
    fn a_shallow_spline_arc_corrects_the_face_it_bounds() {
        let poles = [
            Point3::new(
                4.600_195_691_958_739_5,
                0.242_475_044_828_509_32,
                -1.426_153_674_757_420_8,
            ),
            Point3::new(
                0.264_711_450_757_353_5,
                -0.449_795_092_618_123_84,
                0.211_905_249_210_282_92,
            ),
            Point3::new(
                -4.070_933_844_602_567,
                -1.142_648_932_670_757_4,
                1.849_290_975_434_830_1,
            ),
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let weights = vec![1.0, 0.999_999_995_333_085_7, 1.0];
        let curve =
            remus_math::nurbs::curve::NurbsCurve::new(2, knots, poles.to_vec(), weights).unwrap();
        let normal = Vec3::new(
            0.335_183_216_877_445_07,
            -0.750_052_624_807_675_6,
            0.570_151_971_971_336_9,
        );
        let inward = normal.cross(poles[2] - poles[0]).normalize().unwrap() * 3.0;
        // Turned about its chord the plane still holds it, turned across not.
        let across = poles[2] - poles[0];
        for (tilt, held) in [(inward * 0.0, 4), (inward * 1e-6, 4), (across * 1e-6, 0)] {
            let normal = (normal + tilt).normalize().unwrap();
            let mut topo = Topology::new();
            let [a, b, c, d] = [poles[0], poles[2], poles[2] + inward, poles[0] + inward]
                .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let mut arc = Edge::new(a, b, EdgeCurve::NurbsCurve(curve.clone()));
            arc.set_trim(Some((0.0, 1.0)));
            let sides = [
                arc,
                Edge::new(b, c, EdgeCurve::Line),
                Edge::new(c, d, EdgeCurve::Line),
                Edge::new(d, a, EdgeCurve::Line),
            ]
            .map(|edge| OrientedEdge::new(topo.add_edge(edge), true));
            let wire = topo.add_wire(Wire::new(sides.to_vec(), true).unwrap());
            let (verts, arcs) = wire_polygon_arcs(&topo, wire, Some(normal)).unwrap();
            let arcs = arcs_in_plane(arcs, normal, dot_normal_point(normal, verts[0]));
            assert_eq!(arcs.iter().flatten().count(), held, "tilted by {tilt:?}");
        }
    }

    #[test]
    fn torus_ray_crossings_respect_both_patch_angles() {
        use remus_math::surfaces::ToroidalSurface;
        use std::f64::consts::PI;
        for scale in [0.01, 1.0, 100.0] {
            let surface = ToroidalSurface::with_axis(
                Point3::new(2.0, -3.0, 4.0),
                12.0 * scale,
                3.0 * scale,
                Vec3::new(1.0, 2.0, 3.0),
            )
            .unwrap();
            for u in [0.8_f64, 6.1] {
                let radial = surface.x_axis() * u.cos() + surface.y_axis() * u.sin();
                let origin = surface.center() + radial * surface.major_radius()
                    - surface.z_axis() * (10.0 * scale);
                let accepted = Some((u - 0.4, 0.8));
                let rejected = Some((u + 0.4, 0.8));
                // At the major radius this ray crosses the tube at v=pi/2
                // and 3pi/2. Each half-band admits exactly one crossing.
                for band in [Some((0.0, PI)), Some((PI, PI))] {
                    assert_eq!(
                        ray_torus_crossings(
                            origin,
                            surface.z_axis(),
                            &surface,
                            band,
                            accepted,
                            Tolerance::default()
                        ),
                        (1, false)
                    );
                    assert_eq!(
                        ray_torus_crossings(
                            origin,
                            surface.z_axis(),
                            &surface,
                            band,
                            rejected,
                            Tolerance::default()
                        )
                        .0,
                        0
                    );
                }
                assert_eq!(
                    ray_torus_crossings(
                        origin,
                        surface.z_axis(),
                        &surface,
                        None,
                        accepted,
                        Tolerance::default()
                    ),
                    (2, false)
                );
            }
        }
    }

    #[test]
    fn torus_crossings_follow_a_nonrectangular_trim() {
        use super::super::torus_patch::TorusTrim;
        use remus_math::surfaces::ToroidalSurface;
        for scale in [0.01, 1.0, 100.0] {
            let surface = ToroidalSurface::with_axis(
                Point3::new(2.0, -3.0, 4.0),
                12.0 * scale,
                3.0 * scale,
                Vec3::new(1.0, 2.0, 3.0),
            )
            .unwrap();
            for anchor in [0.8, 6.3] {
                for shift in [0.0, std::f64::consts::TAU] {
                    let polygon = vec![
                        Point2::new(anchor - 0.4, 1.0 + shift),
                        Point2::new(anchor + 0.4, 1.0 + shift),
                        Point2::new(anchor - 0.4, 2.0 + shift),
                    ];
                    for winding in [polygon.clone(), polygon.into_iter().rev().collect()] {
                        let geom = FaceGeom::TrimmedTorus {
                            surface: surface.clone(),
                            trim: TorusTrim {
                                polygon: winding,
                                centre: Point2::new(anchor, 1.5 + shift),
                                margin: 1e-8,
                            },
                        };
                        for (u, expected) in [(anchor - 0.2, 1), (anchor + 0.2, 0)] {
                            let radial = surface.x_axis() * u.cos() + surface.y_axis() * u.sin();
                            let origin = surface.center() + radial * surface.major_radius()
                                - surface.z_axis() * (10.0 * scale);
                            assert_eq!(
                                ray_geom_crossings(
                                    origin,
                                    surface.z_axis(),
                                    &geom,
                                    Tolerance::default()
                                ),
                                (expected, false)
                            );
                        }
                    }
                }
            }
        }
    }

    /// Review round 4 of the line–torus solve: crossings the ray's own
    /// parameter can or cannot hold apart, through the whole-torus count.
    ///
    /// A unit torus `1e15` along the ray has its four crossings eight
    /// spacings of `t` apart: four clean crossings (they had come back as
    /// two tangential contacts, flagging a clean ray). A tube `1.5e-7`
    /// across, `1500` along the ray and crossed a hair inside its equator,
    /// has its two crossings in the `f64` cells either side of `1500`: one
    /// even contact that adds nothing and flags the ray (they had come back
    /// as two crossings, each said to be alone in a window that held both).
    /// A band that excludes the contact's whole window drops it cleanly.
    #[test]
    fn torus_crossings_count_by_what_the_ray_parameter_can_separate() {
        use remus_math::intersect::ContactKind;
        use remus_math::surfaces::ToroidalSurface;
        let tol = Tolerance::default();
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let start = Point3::new(0.0, 0.0, 0.0);

        let far = ToroidalSurface::new(Point3::new(1e15, 0.0, 0.0), 1.5, 0.5).unwrap();
        assert_eq!(
            ray_torus_crossings(start, x, &far, None, None, tol),
            (4, false)
        );
        // The same torus a quarter the size: each pair of crossings two
        // spacings apart, one `f64` between them. Two even contacts.
        let quarter = ToroidalSurface::new(Point3::new(1e15, 0.0, 0.0), 0.375, 0.125).unwrap();
        let hits = remus_math::ray::ray_torus(start, x, &quarter);
        assert_eq!(hits.len(), 2, "{hits:?}");
        assert!(hits.iter().all(|h| h.kind == ContactKind::Tangential));
        assert_eq!(
            ray_torus_crossings(start, x, &quarter, None, None, tol),
            (0, true)
        );
        // From inside its tube, the wall ahead is one crossing.
        let inside = Point3::new(1e15 + 0.375, 0.0, 0.0);
        assert_eq!(
            ray_torus_crossings(inside, x, &quarter, None, None, tol),
            (1, false)
        );

        let thin = ToroidalSurface::new(start, 0.0015, 0.000_000_15).unwrap();
        let below = Point3::new(0.001_500_15, 0.0, -1500.0);
        let hits = remus_math::ray::ray_torus(below, z, &thin);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].kind, ContactKind::Tangential, "{hits:?}");
        assert_eq!(
            torus_hit_place(&hits[0], tol),
            TorusHitPlace::Ahead,
            "{hits:?}"
        );
        assert_eq!(
            ray_torus_crossings(below, z, &thin, None, None, tol),
            (0, true)
        );
        // The contact is at the outer equator, tube angle zero: a band
        // about the inner equator excludes its whole window.
        assert_eq!(
            ray_torus_crossings(below, z, &thin, Some((2.0, 2.0)), None, tol),
            (0, false)
        );
        // Such a window reaching the ray origin flags the ray like any
        // other contact there.
        let at_origin = remus_math::ray::RayHit {
            t: 1e-9,
            kind: ContactKind::Tangential,
            spread: 2e-9,
        };
        assert_eq!(torus_hit_place(&at_origin, tol), TorusHitPlace::AtOrigin);
    }

    /// A torus contact whose window reaches the ray origin is never a clean
    /// miss. From a point of exact tangency the ray is flagged and counts
    /// nothing, whatever the face's trim; from just past the contact (the
    /// window wholly behind) the ray is clean; from just before it the touch
    /// adds no parity and flags the ray.
    #[test]
    fn torus_contact_at_the_ray_origin_flags_the_ray() {
        use super::super::torus_patch::TorusTrim;
        use remus_math::surfaces::ToroidalSurface;
        let surface = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.5, 0.5).unwrap();
        // The outer equator along its circle: an exact double contact at
        // `(u, v) = (0, 0)`, every number exact.
        let contact = Point3::new(2.0, 0.0, 0.0);
        let dir = Vec3::new(0.0, 1.0, 0.0);
        let hits = remus_math::ray::ray_torus(contact, dir, &surface);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert!(hits[0].t - hits[0].spread <= 0.0 && hits[0].t + hits[0].spread >= 0.0);
        let geoms = [
            FaceGeom::Torus {
                surface: surface.clone(),
                u_band: None,
                v_band: None,
            },
            FaceGeom::Torus {
                surface: surface.clone(),
                u_band: Some((-0.4, 0.8)),
                v_band: Some((-0.5, 1.0)),
            },
            FaceGeom::TrimmedTorus {
                surface,
                trim: TorusTrim {
                    polygon: vec![
                        Point2::new(-0.4, -0.5),
                        Point2::new(0.4, -0.5),
                        Point2::new(0.4, 0.5),
                        Point2::new(-0.4, 0.5),
                    ],
                    centre: Point2::new(0.0, 0.0),
                    margin: 1e-8,
                },
            },
        ];
        let tol = Tolerance::default();
        for geom in &geoms {
            let kind = geom_kind(geom);
            assert_eq!(
                ray_geom_crossings(contact, dir, geom, tol),
                (0, true),
                "{kind} at the contact"
            );
            assert_eq!(
                ray_geom_crossings(contact + dir * 1e-3, dir, geom, tol),
                (0, false),
                "{kind} past the contact"
            );
            assert_eq!(
                ray_geom_crossings(contact - dir * 1e-3, dir, geom, tol),
                (0, true),
                "{kind} before the contact"
            );
        }
    }

    /// A ray tangent to a torus face inside its trim touches it without
    /// crossing: an even count, and the ray flagged whenever it has a
    /// contact ahead (a ray tangent only to rounding may miss by a hair).
    /// A bare root count once read such a contact as one crossing; checked
    /// on a whole torus, a banded patch and a triangular trim, at three
    /// scales, with the contact inside and outside the trim.
    #[test]
    fn torus_tangent_rays_keep_parity() {
        use super::super::torus_patch::TorusTrim;
        use remus_math::surfaces::ToroidalSurface;
        let mut contacts = 0;
        for scale in [0.01, 1.0, 100.0] {
            let surface = ToroidalSurface::with_axis(
                Point3::new(2.0, -3.0, 4.0),
                12.0 * scale,
                3.0 * scale,
                Vec3::new(1.0, 2.0, 3.0),
            )
            .unwrap();
            for anchor in [0.8, 6.3] {
                // The trim triangle `u + 0.8 v <= anchor + 1.2` over
                // `u >= anchor - 0.4`, `v >= 1`.
                let trimmed = FaceGeom::TrimmedTorus {
                    surface: surface.clone(),
                    trim: TorusTrim {
                        polygon: vec![
                            Point2::new(anchor - 0.4, 1.0),
                            Point2::new(anchor + 0.4, 1.0),
                            Point2::new(anchor - 0.4, 2.0),
                        ],
                        centre: Point2::new(anchor, 1.5),
                        margin: 1e-8,
                    },
                };
                let banded = FaceGeom::Torus {
                    surface: surface.clone(),
                    u_band: Some((anchor - 0.4, 0.8)),
                    v_band: Some((1.0, 1.0)),
                };
                let whole = FaceGeom::Torus {
                    surface: surface.clone(),
                    u_band: None,
                    v_band: None,
                };
                for (u, v, inside_trim) in [
                    (anchor - 0.2, 1.3, true),
                    (anchor + 0.3, 1.3, false),
                    (anchor - 0.1, 1.15, true),
                ] {
                    // Along the circumference: tangent, and with `cos v > 0`
                    // on the tube's convex outer half, so the line's only
                    // contact with the torus is this double one.
                    let p = surface.evaluate(u, v);
                    let dir = surface.y_axis() * u.cos() - surface.x_axis() * u.sin();
                    for back in [10.0, 0.5] {
                        let origin = p - dir * (back * scale);
                        let ahead = remus_math::ray::ray_torus(origin, dir, &surface)
                            .iter()
                            .any(|hit| hit.t > Tolerance::default().linear);
                        contacts += usize::from(ahead);
                        for (geom, holds) in [
                            (&trimmed, inside_trim),
                            (&banded, inside_trim),
                            (&whole, true),
                        ] {
                            let (count, suspicious) =
                                ray_geom_crossings(origin, dir, geom, Tolerance::default());
                            assert_eq!(count % 2, 0, "{} at {u}, {v}", geom_kind(geom));
                            assert!(
                                suspicious || !ahead || !holds,
                                "{} at {u}, {v}: tangency not flagged",
                                geom_kind(geom)
                            );
                        }
                    }
                }
            }
        }
        assert!(contacts > 0);
    }

    /// Lines through the five kinds of line–torus contact, built on the
    /// surface: an exterior touch (convex outer half), an interior touch
    /// (entering the saddle-shaped inner half), a triple contact along an
    /// asymptotic direction of the inner half (the line crosses), a
    /// quadruple contact along an asymptotic direction at the inner equator
    /// (it does not), and two crossings `3e-13` apart, which are told apart
    /// (a hair-thin tube's top grazed from just inside). From origins along
    /// each line, inside and outside the tube, a whole-torus face's count
    /// must have the parity of the origin's side.
    #[test]
    fn torus_contacts_of_every_multiplicity_keep_parity() {
        use remus_math::surfaces::ToroidalSurface;
        use std::f64::consts::{PI, TAU};
        let tol = Tolerance::default();
        let distance = |t: &ToroidalSurface, p: Point3| {
            let q = p - t.center();
            let (a, b, c) = (t.x_axis().dot(q), t.y_axis().dot(q), t.z_axis().dot(q));
            (a.hypot(b) - t.major_radius()).hypot(c) - t.minor_radius()
        };
        let mut checked = [0_usize; 5];
        let mut odd = [0_usize; 5];
        let mut check = |kind: usize, surface: &ToroidalSurface, point: Point3, dir: Vec3| {
            let size = surface.major_radius() + surface.minor_radius();
            let whole = FaceGeom::Torus {
                surface: surface.clone(),
                u_band: None,
                v_band: None,
            };
            for back in [0.05, 0.3, 0.9, 1.7, 3.0, 40.0] {
                let origin = point - dir * (back * size);
                let side = distance(surface, origin);
                if side.abs() <= 1e-6 * surface.minor_radius() {
                    continue;
                }
                let (count, _) = ray_geom_crossings(origin, dir, &whole, tol);
                assert_eq!(
                    count % 2 == 1,
                    side < 0.0,
                    "kind {kind} back {back} at {point:?} along {dir:?}: {:?}",
                    remus_math::ray::ray_torus(origin, dir, surface)
                );
                checked[kind] += 1;
                odd[kind] += usize::from(side < 0.0);
            }
        };
        for scale in [1e-3, 1.0, 1e6] {
            let surface = ToroidalSurface::with_axis(
                Point3::new(2.0 * scale, -3.0 * scale, 4.0 * scale),
                1.5 * scale,
                0.5 * scale,
                Vec3::new(1.0, 2.0, 3.0),
            )
            .unwrap();
            let (big_r, small_r) = (surface.major_radius(), surface.minor_radius());
            let frame = |u: f64, v: f64| {
                let radial = surface.x_axis() * u.cos() + surface.y_axis() * u.sin();
                let e_u = surface.y_axis() * u.cos() - surface.x_axis() * u.sin();
                let e_v = surface.z_axis() * v.cos() - radial * v.sin();
                (surface.evaluate(u, v), e_u, e_v)
            };
            // The tangent direction whose normal curvature is `ratio` times
            // the asymptotic one's, on the inner half (`cos v < 0`).
            let inner = |u: f64, v: f64, ratio: f64, sign: f64| {
                let (_, e_u, e_v) = frame(u, v);
                let slope = ratio * (-small_r * v.cos() / small_r.mul_add(v.cos(), big_r)).sqrt();
                (e_u + e_v * (sign * slope)).normalize().unwrap()
            };
            for iu in 0..12 {
                let u = f64::from(iu).mul_add(TAU / 12.0, 0.3);
                for (v, theta) in [(0.4, 0.0_f64), (-0.7, 1.2), (0.0, 0.5)] {
                    let (p, e_u, e_v) = frame(u, v);
                    check(0, &surface, p, e_u * theta.cos() + e_v * theta.sin());
                }
                for (v, ratio) in [(2.5, 0.0), (3.6, 0.5)] {
                    check(1, &surface, frame(u, v).0, inner(u, v, ratio, 1.0));
                }
                for v in [2.2, 4.0] {
                    for sign in [-1.0, 1.0] {
                        check(2, &surface, frame(u, v).0, inner(u, v, 1.0, sign));
                    }
                }
                for sign in [-1.0, 1.0] {
                    check(3, &surface, frame(u, PI).0, inner(u, PI, 1.0, sign));
                }
            }
        }
        // A hair-thin tube's top, grazed along its meridian from `1e-20`
        // inside: two crossings `3e-13` apart at each of `y = ±R`.
        let thin = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0, 1e-6).unwrap();
        for y0 in [-3.0, -0.5, 0.5, 3.0] {
            let z = 1e-6 - 1e-20;
            let origin = Point3::new(0.0, y0, z);
            for dir in [Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, -1.0, 0.0)] {
                let (count, _) = ray_geom_crossings(
                    origin,
                    dir,
                    &FaceGeom::Torus {
                        surface: thin.clone(),
                        u_band: None,
                        v_band: None,
                    },
                    tol,
                );
                assert_eq!(count % 2, 0, "thin graze from {origin:?} along {dir:?}");
                checked[4] += 1;
            }
        }
        assert!(checked.iter().all(|&n| n >= 8), "{checked:?}");
        // Origins on both sides of the tube for the crossing kinds.
        assert!(odd[1] > 0 && odd[2] > 0, "{odd:?}");
    }

    #[test]
    fn whole_torus_classifies_inside_and_outside() {
        use remus_math::surfaces::ToroidalSurface;
        // Whole torus R=3 r=1 about Z at the origin: a single face with a
        // degenerate point-seam boundary (the untrimmed fundamental polygon).
        let mut topo = Topology::default();
        let t = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 1.0).unwrap();
        let seam_p = t.evaluate(0.0, 0.0);
        let v0 = topo.add_vertex(Vertex::new(seam_p, 1e-7));
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            4.0,
        )
        .unwrap();
        let mut edge = Edge::new(v0, v0, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let e = topo.add_edge(edge);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(t)));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));

        // In the tube: on the spine circle.
        let inside = classify_ray_cast(&topo, solid, Point3::new(3.0, 0.0, 0.0)).unwrap();
        assert_eq!(inside, crate::builder::face_class::FaceClass::Inside);
        // The donut hole is OUTSIDE the solid.
        let hole = classify_ray_cast(&topo, solid, Point3::new(0.0, 0.0, 0.0)).unwrap();
        assert_eq!(hole, crate::builder::face_class::FaceClass::Outside);
        // Beyond the outer equator.
        let out = classify_ray_cast(&topo, solid, Point3::new(6.0, 0.0, 0.0)).unwrap();
        assert_eq!(out, crate::builder::face_class::FaceClass::Outside);
        // Above the tube.
        let above = classify_ray_cast(&topo, solid, Point3::new(3.0, 0.0, 2.0)).unwrap();
        assert_eq!(above, crate::builder::face_class::FaceClass::Outside);
    }

    /// The whole torus as `make_torus` builds it: the fundamental polygon
    /// `a b a⁻¹ b⁻¹` of two zero-length seam lines at one vertex. Its polygon
    /// is that one point listed four times, which passed for a planar face
    /// of no area: no ray crossed it, and a point in the tube of a torus
    /// cavity read as material (#2304). Inside the stock and as a cavity of
    /// it, the tube reads as the tube.
    #[test]
    fn seam_polygon_torus_classifies_its_tube() {
        use crate::builder::face_class::FaceClass;
        use remus_math::surfaces::ToroidalSurface;
        let mut topo = Topology::default();
        let t = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 1.0).unwrap();
        let v0 = topo.add_vertex(Vertex::new(t.evaluate(0.0, 0.0), 1e-7));
        let a = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
        let b = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(a, true),
                OrientedEdge::new(b, true),
                OrientedEdge::new(a, false),
                OrientedEdge::new(b, false),
            ],
            true,
        )
        .unwrap();
        let wire = topo.add_wire(wire);
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(t.clone())));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        let ring = topo.add_solid(Solid::new(shell, vec![]));

        let tube = Point3::new(3.0, 0.0, 0.0);
        let classify = |topo: &Topology, solid, p| classify_ray_cast(topo, solid, p).unwrap();
        assert_eq!(classify(&topo, ring, tube), FaceClass::Inside);
        assert_eq!(
            classify(&topo, ring, Point3::new(0.0, 0.0, 0.0)),
            FaceClass::Outside
        );
        assert_eq!(
            classify(&topo, ring, Point3::new(3.0, 0.0, 1.5)),
            FaceClass::Outside
        );

        // The same torus face reversed, as the cavity of a box about it.
        let stock = make_box(&mut topo, [-6.0, -6.0, -3.0], [6.0, 6.0, 3.0]);
        let cavity_face = topo.add_face(Face::new_reversed(wire, vec![], FaceSurface::Torus(t)));
        let cavity = topo.add_shell(Shell::new(vec![cavity_face]).unwrap());
        let outer = topo.solid(stock).unwrap().outer_shell();
        let ringed = topo.add_solid(Solid::new(outer, vec![cavity]));
        assert_eq!(classify(&topo, ringed, tube), FaceClass::Outside);
        assert_eq!(
            classify(&topo, ringed, Point3::new(-3.0, 0.5, 0.2)),
            FaceClass::Outside
        );
        assert_eq!(
            classify(&topo, ringed, Point3::new(0.0, 0.0, 0.0)),
            FaceClass::Inside
        );
        assert_eq!(
            classify(&topo, ringed, Point3::new(5.0, 5.0, 2.0)),
            FaceClass::Inside
        );
    }

    /// A closed cylinder (r = 2, h = 1 about (0.5, −1.5)) whose two rims are
    /// single full-circle edges starting at `seam` radians. The lateral face's
    /// outer wire is the bottom rim, the seam generator, the top rim, and the
    /// generator back.
    pub(super) fn make_seamed_cylinder(
        topo: &mut Topology,
        seam: f64,
    ) -> remus_topology::solid::SolidId {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;
        let (cx, cy, r) = (0.5, -1.5, 2.0);
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let dir = Vec3::new(seam.cos(), seam.sin(), 0.0);
        let rim = |z: f64| Circle3D::new_with_ref(Point3::new(cx, cy, z), axis, r, dir).unwrap();
        let (bottom, top) = (rim(-0.5), rim(0.5));
        let vb = topo.add_vertex(Vertex::new(bottom.evaluate(0.0), 1e-7));
        let vt = topo.add_vertex(Vertex::new(top.evaluate(0.0), 1e-7));
        let mut circle_edge = |v, c| {
            let mut edge = Edge::new(v, v, EdgeCurve::Circle(c));
            edge.set_trim(Some((0.0, std::f64::consts::TAU)));
            topo.add_edge(edge)
        };
        let eb = circle_edge(vb, bottom);
        let et = circle_edge(vt, top);
        let generator = topo.add_edge(Edge::new(vb, vt, EdgeCurve::Line));
        let loop_of = |topo: &mut Topology, edges: Vec<OrientedEdge>| {
            topo.add_wire(Wire::new(edges, true).unwrap())
        };
        let wb = loop_of(topo, vec![OrientedEdge::new(eb, false)]);
        let wt = loop_of(topo, vec![OrientedEdge::new(et, true)]);
        let wl = loop_of(
            topo,
            vec![
                OrientedEdge::new(eb, true),
                OrientedEdge::new(generator, true),
                OrientedEdge::new(et, false),
                OrientedEdge::new(generator, false),
            ],
        );
        let plane = |sign: f64| FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, sign),
            d: 0.5,
        };
        let fb = topo.add_face(Face::new(wb, vec![], plane(-1.0)));
        let ft = topo.add_face(Face::new(wt, vec![], plane(1.0)));
        let wall = CylindricalSurface::new(Point3::new(cx, cy, -0.5), axis, r).unwrap();
        let fl = topo.add_face(Face::new(wl, vec![], FaceSurface::Cylinder(wall)));
        let shell = topo.add_shell(Shell::new(vec![fb, ft, fl]).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    /// The solid broad-phase box must contain every full-circle rim wherever
    /// its seam sits. Endpoints plus the parameter midpoint gave a closed
    /// circle a single chord, so the VV/VE/EF phases reported the B52 box vs
    /// cylinder (rim r = 2 about (0.5, −1.5), seam rotated 2.5 rad) disjoint.
    #[test]
    fn solid_bbox_contains_full_circle_rims_at_every_seam() {
        for k in 0..32 {
            let seam = f64::from(k).mul_add(std::f64::consts::TAU / 32.0, 0.25);
            let mut topo = Topology::default();
            let solid = make_seamed_cylinder(&mut topo, seam);
            let bbox = compute_solid_bbox(&topo, solid).unwrap();
            for (got, want) in [
                (bbox.min.x(), -1.5),
                (bbox.max.x(), 2.5),
                (bbox.min.y(), -3.5),
                (bbox.max.y(), 0.5),
                (bbox.min.z(), -0.5),
                (bbox.max.z(), 0.5),
            ] {
                assert!(
                    (got - want).abs() <= 1e-12,
                    "seam {seam:.4}: solid box bound {got} vs rim extent {want}"
                );
            }
        }
    }

    /// A cap is tested against the 17-gon inscribed in its rim, whose chords
    /// fall short of the circle by the sagitta (0.034 at r = 2). A point just
    /// inside the wall halfway between two polygon vertices sent its axial ray
    /// through that gap and lost the vote; on a rim of radius 16.5 the gap is
    /// 0.28, and the cap level with a fillet's rim was dropped from a cut.
    #[test]
    fn cap_hits_between_rim_chords_count() {
        use std::f64::consts::{PI, TAU};
        for k in 0..4 {
            let seam = f64::from(k).mul_add(TAU / 7.0, 0.3);
            let mut topo = Topology::default();
            let solid = make_seamed_cylinder(&mut topo, seam);
            for gap in 0..17 {
                let angle = seam + PI / 17.0 * f64::from(2 * gap + 1);
                for (radius, votes) in [(1.99_f64, 3), (2.01, 0)] {
                    let point = Point3::new(
                        radius.mul_add(angle.cos(), 0.5),
                        radius.mul_add(angle.sin(), -1.5),
                        0.1,
                    );
                    assert_eq!(
                        ray_cast_inside_votes(&topo, solid, point).unwrap(),
                        votes,
                        "seam {seam:.3}, gap {gap}, radius {radius}"
                    );
                }
            }
        }
    }

    #[test]
    fn empty_face_polygons_returns_error() {
        let mut topo = Topology::default();
        let solid = make_degenerate_solid(&mut topo);

        let result = classify_ray_cast(&topo, solid, Point3::new(0.5, 0.5, 0.5));
        assert!(
            result.is_err(),
            "ray-cast with no valid face polygons should return Err, got {result:?}"
        );
    }

    /// Build a unit box for classification tests.
    pub(super) fn make_box(
        topo: &mut Topology,
        min: [f64; 3],
        max: [f64; 3],
    ) -> remus_topology::solid::SolidId {
        let [x0, y0, z0] = min;
        let [x1, y1, z1] = max;
        let v = [
            topo.add_vertex(Vertex::new(Point3::new(x0, y0, z0), 1e-7)),
            topo.add_vertex(Vertex::new(Point3::new(x1, y0, z0), 1e-7)),
            topo.add_vertex(Vertex::new(Point3::new(x1, y1, z0), 1e-7)),
            topo.add_vertex(Vertex::new(Point3::new(x0, y1, z0), 1e-7)),
            topo.add_vertex(Vertex::new(Point3::new(x0, y0, z1), 1e-7)),
            topo.add_vertex(Vertex::new(Point3::new(x1, y0, z1), 1e-7)),
            topo.add_vertex(Vertex::new(Point3::new(x1, y1, z1), 1e-7)),
            topo.add_vertex(Vertex::new(Point3::new(x0, y1, z1), 1e-7)),
        ];
        let mut edge = |a: usize, b: usize| -> remus_topology::edge::EdgeId {
            topo.add_edge(Edge::new(v[a], v[b], EdgeCurve::Line))
        };
        let e01 = edge(0, 1);
        let e12 = edge(1, 2);
        let e23 = edge(2, 3);
        let e30 = edge(3, 0);
        let e45 = edge(4, 5);
        let e56 = edge(5, 6);
        let e67 = edge(6, 7);
        let e74 = edge(7, 4);
        let e04 = edge(0, 4);
        let e15 = edge(1, 5);
        let e26 = edge(2, 6);
        let e37 = edge(3, 7);

        let fwd = |eid| OrientedEdge::new(eid, true);
        let rev = |eid| OrientedEdge::new(eid, false);
        let w_bot =
            topo.add_wire(Wire::new(vec![rev(e01), rev(e30), rev(e23), rev(e12)], true).unwrap());
        let w_top =
            topo.add_wire(Wire::new(vec![fwd(e45), fwd(e56), fwd(e67), fwd(e74)], true).unwrap());
        let w_front =
            topo.add_wire(Wire::new(vec![fwd(e01), fwd(e15), rev(e45), rev(e04)], true).unwrap());
        let w_back =
            topo.add_wire(Wire::new(vec![fwd(e23), fwd(e37), rev(e67), rev(e26)], true).unwrap());
        let w_left =
            topo.add_wire(Wire::new(vec![fwd(e30), fwd(e04), rev(e74), rev(e37)], true).unwrap());
        let w_right =
            topo.add_wire(Wire::new(vec![fwd(e12), fwd(e26), rev(e56), rev(e15)], true).unwrap());

        let mk_face =
            |w, n: Vec3, d: f64| Face::new(w, vec![], FaceSurface::Plane { normal: n, d });
        let faces = vec![
            topo.add_face(mk_face(w_bot, Vec3::new(0.0, 0.0, -1.0), -z0)),
            topo.add_face(mk_face(w_top, Vec3::new(0.0, 0.0, 1.0), z1)),
            topo.add_face(mk_face(w_front, Vec3::new(0.0, -1.0, 0.0), -y0)),
            topo.add_face(mk_face(w_back, Vec3::new(0.0, 1.0, 0.0), y1)),
            topo.add_face(mk_face(w_left, Vec3::new(-1.0, 0.0, 0.0), -x0)),
            topo.add_face(mk_face(w_right, Vec3::new(1.0, 0.0, 0.0), x1)),
        ];
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    #[test]
    fn ray_cast_classifies_inside_point() {
        let mut topo = Topology::default();
        let solid = make_box(&mut topo, [0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);

        let result = classify_ray_cast(&topo, solid, Point3::new(1.0, 1.0, 1.0)).unwrap();
        assert_eq!(result, FaceClass::Inside, "center of box should be Inside");
    }

    #[test]
    fn ray_cast_classifies_outside_point() {
        let mut topo = Topology::default();
        let solid = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);

        let result = classify_ray_cast(&topo, solid, Point3::new(5.0, 5.0, 5.0)).unwrap();
        assert_eq!(
            result,
            FaceClass::Outside,
            "point far from box should be Outside"
        );
    }

    /// The cached vote path is the one the boolean classifier actually calls
    /// per sub-face. Mutation testing found that a version returning zero
    /// votes for every point went unnoticed, so pin the vote counts
    /// themselves, not just the classification derived from them.
    #[test]
    fn cached_votes_match_uncached_and_count_the_inside() {
        let mut topo = Topology::default();
        let solid = make_box(&mut topo, [0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
        let geoms = RayCastGeoms::new(&topo, solid).unwrap();

        let inside = Point3::new(1.0, 1.0, 1.0);
        let outside = Point3::new(5.0, 5.0, 5.0);

        let inside_votes = ray_cast_inside_votes_cached(&geoms, inside).unwrap();
        assert!(
            inside_votes >= 2,
            "the box centre must win at least two of three axis rays, got {inside_votes}"
        );
        assert_eq!(
            inside_votes,
            ray_cast_inside_votes(&topo, solid, inside).unwrap(),
            "cached and uncached vote counts must agree"
        );
        assert_eq!(
            ray_cast_inside_votes_cached(&geoms, outside).unwrap(),
            0,
            "a point far outside must win no rays"
        );
        assert_eq!(
            classify_ray_cast_cached(&geoms, inside).unwrap(),
            FaceClass::Inside
        );
        assert_eq!(
            classify_ray_cast_cached(&geoms, outside).unwrap(),
            FaceClass::Outside
        );
    }

    /// A helical-land-like patch: a parallelogram in the cylinder's chart,
    /// sheared by one radian over its height. The rectangle model would span
    /// every `u` the patch reaches at any height and count rays that pass
    /// beside it near its rims.
    #[test]
    fn sheared_cylinder_patches_count_only_crossings_inside_their_trim() {
        let cyl = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
        )
        .unwrap();
        let chart = |u: f64, v: f64| Point3::new(2.0 * u.cos(), 2.0 * u.sin(), v);
        // Boundary samples as `wire_polygon` would give them: corners plus
        // interior points along each side.
        let corners = [(0.0, 0.0), (0.5, 0.0), (1.5, 4.0), (1.0, 4.0)];
        let mut verts = Vec::new();
        for k in 0..4 {
            let (a, b) = (corners[k], corners[(k + 1) % 4]);
            for i in 0..4 {
                let t = f64::from(i) / 4.0;
                verts.push(chart(a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t));
            }
        }
        let (polygon, centre_u) = sheared_cylinder_trim(&cyl, &verts).unwrap();
        let tol = Tolerance::default();
        let ray = |u: f64, v: f64| {
            let (s, c) = u.sin_cos();
            ray_trimmed_cylinder_crossings(
                Point3::new(0.0, 0.0, v),
                Vec3::new(c, s, 0.0),
                &cyl,
                &polygon,
                centre_u,
                tol,
            )
        };
        // Near the bottom rim the patch spans u in [0.025, 0.525]; near the
        // top, [0.975, 1.475].
        assert_eq!(ray(0.3, 0.1), (1, false));
        assert_eq!(ray(1.2, 0.1).0, 0);
        assert_eq!(ray(0.0, 0.1).0, 0);
        assert_eq!(ray(1.2, 3.9), (1, false));
        assert_eq!(ray(0.3, 3.9).0, 0);

        // A rectangular patch keeps the rectangle model.
        let rectangle: Vec<Point3> = [(0.0, 0.0), (0.5, 0.0), (0.5, 4.0), (0.0, 4.0)]
            .iter()
            .map(|&(u, v)| chart(u, v))
            .collect();
        assert!(sheared_cylinder_trim(&cyl, &rectangle).is_none());
    }
}

#[cfg(test)]
mod gate_oracle_tests;

#[cfg(test)]
mod torus_cull_oracle_tests;

#[cfg(test)]
mod quadric_policy_oracle_tests;

#[cfg(test)]
mod chart_trim_tests {
    //! Closed-form crossings of a unit cylinder wall (axis z, `v ∈ [0, 4]`)
    //! trimmed by a chart rectangle. A ray leaving the axis at height `z`
    //! along angle `u` meets the carrier exactly once, at chart point
    //! `(u, z)`, so whether it counts is read straight off the trim.
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::chart_trim::fixtures::{Trim, wall};

    /// Crossings and suspicion of the ray from the axis at height `z` along
    /// angle `u`.
    fn radial(trim: Trim, u: f64, z: f64) -> (i32, bool) {
        let (topo, face, cyl) = wall(trim);
        let trimmed = chart_trimmed_cylinder(&topo, topo.face(face).unwrap()).unwrap();
        ray_chart_trimmed_cylinder_crossings(
            Point3::new(0.0, 0.0, z),
            cyl.evaluate(u, z) - Point3::new(0.0, 0.0, z),
            &cyl,
            &trimmed,
            Tolerance::default(),
        )
    }

    #[test]
    fn only_a_hole_or_a_bay_takes_the_chart_model() {
        for (trim, modelled) in [
            (Trim::None, false),
            (Trim::Ring, false),
            (Trim::Hole, true),
            (Trim::Bay, true),
        ] {
            let (topo, face, _) = wall(trim);
            let got = chart_trimmed_cylinder(&topo, topo.face(face).unwrap());
            assert_eq!(got.is_some(), modelled);
        }
        let (topo, face, _) = wall(Trim::Hole);
        let holed = chart_trimmed_cylinder(&topo, topo.face(face).unwrap()).unwrap();
        assert_eq!(holed.holes.len(), 1);
        // Its outer wire is still the plain rectangle.
        assert!(holed.outer.is_chart_rectangle());
    }

    #[test]
    fn a_ray_through_the_hole_does_not_cross_the_wall() {
        // Hole: u ∈ [1, 2] × v ∈ [1, 3].
        assert_eq!(radial(Trim::Hole, 1.5, 2.0), (0, false));
        // Beside, below and above it the wall is there.
        assert_eq!(radial(Trim::Hole, 3.0, 2.0), (1, false));
        assert_eq!(radial(Trim::Hole, 1.5, 0.5), (1, false));
        assert_eq!(radial(Trim::Hole, 1.5, 3.5), (1, false));
        // Past the rims there is no wall at all.
        assert_eq!(radial(Trim::Hole, 3.0, 4.5).0, 0);
        assert_eq!(radial(Trim::Hole, 3.0, -0.5).0, 0);
    }

    #[test]
    fn a_ray_through_the_bay_does_not_cross_the_wall() {
        // Bay: u ∈ [1, 2] × v ∈ [3, 4], open to the top rim.
        assert_eq!(radial(Trim::Bay, 1.5, 3.5), (0, false));
        assert_eq!(radial(Trim::Bay, 1.5, 2.5), (1, false));
        assert_eq!(radial(Trim::Bay, 0.5, 3.5), (1, false));
        assert_eq!(radial(Trim::Bay, 4.0, 3.5), (1, false));
    }

    #[test]
    fn a_hit_on_a_trimming_edge_is_reported_as_unreliable() {
        // On the hole's ruling at u = 1, and on its lower arc at v = 1.
        assert!(radial(Trim::Hole, 1.0, 2.0).1);
        assert!(radial(Trim::Hole, 1.5, 1.0).1);
        // On the bay's floor.
        assert!(radial(Trim::Bay, 1.5, 3.0).1);
        // A sampled arc is chorded: a hit inside its sagitta is undecided
        // too, one well clear of it is not.
        let sagitta = 1.0 - (0.5_f64 / 24.0).cos();
        assert!(radial(Trim::Hole, 1.5, 1.0 + sagitta).1);
        assert!(!radial(Trim::Hole, 1.5, 1.0 + 0.01).1);
    }

    #[test]
    fn both_roots_of_a_chord_are_read_against_the_trim() {
        let (topo, face, cyl) = wall(Trim::Hole);
        let trimmed = chart_trimmed_cylinder(&topo, topo.face(face).unwrap()).unwrap();
        // From outside, through the wall opposite the hole and out through
        // the hole: one crossing.
        let dir = cyl.evaluate(1.5, 0.0) - Point3::new(0.0, 0.0, 0.0);
        let through_hole = ray_chart_trimmed_cylinder_crossings(
            Point3::new(-3.0 * dir.x(), -3.0 * dir.y(), 2.0),
            dir,
            &cyl,
            &trimmed,
            Tolerance::default(),
        );
        assert_eq!(through_hole, (1, false));
        // The same chord below the hole crosses the wall twice.
        let below = ray_chart_trimmed_cylinder_crossings(
            Point3::new(-3.0 * dir.x(), -3.0 * dir.y(), 0.5),
            dir,
            &cyl,
            &trimmed,
            Tolerance::default(),
        );
        assert_eq!(below, (2, false));
        // A ray starting on the far side of the wall never reaches it.
        let away = ray_chart_trimmed_cylinder_crossings(
            Point3::new(3.0 * dir.x(), 3.0 * dir.y(), 0.5),
            dir,
            &cyl,
            &trimmed,
            Tolerance::default(),
        );
        assert_eq!(away, (0, false));
    }
}

#[cfg(test)]
mod cone_trim_tests {
    //! A frustum's lateral with a rectangular hole across its seam: a ray
    //! from the axis meets it once in every direction but the hole's.
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::cone_trim::ConeOutlines;
    use crate::cone_trim::fixtures::{cone, face, lift_first_arc, turn_wire};

    #[test]
    fn a_ray_through_a_frustums_hole_does_not_cross_its_lateral() {
        let mut topo = Topology::new();
        let surface = cone(Point3::new(0.0, 0.0, 0.0));
        // Slant distances 2 to 10; the hole is `u ∈ [-0.4, 0.3]`, `v ∈ [5, 8]`.
        let outer = turn_wire(&mut topo, &surface, 2.0, 10.0);
        let id = face(&mut topo, &surface, outer, &[((-0.4, 0.3), (5.0, 8.0))]);
        let outlines = ConeOutlines::of_trimmed_face(
            &topo,
            topo.face(id).unwrap(),
            &surface,
            Tolerance::default(),
        )
        .unwrap();
        let radial = |u: f64, v: f64| {
            let hit = surface.evaluate(u, v);
            let from = Point3::new(0.0, 0.0, hit.z());
            let dir = (hit - from).normalize().unwrap();
            ray_trimmed_cone_crossings(from, dir, &surface, &outlines, Tolerance::default())
        };
        for u in [0.1, 6.0] {
            assert_eq!(radial(u, 6.5), (0, false), "through the hole at {u}");
            assert_eq!(radial(u, 3.5), (1, false), "below the hole at {u}");
            assert_eq!(radial(u, 9.0), (1, false), "above the hole at {u}");
        }
        for u in [0.6, 3.0, 5.7] {
            assert_eq!(radial(u, 6.5), (1, false), "beside the hole at {u}");
        }
        // Past the rims there is no lateral, and on the hole's edge no answer.
        assert_eq!(radial(3.0, 11.0), (0, false));
        assert_eq!(radial(3.0, 1.0), (0, false));
        assert!(radial(0.3, 6.5).1);
        assert!(radial(0.1, 5.0).1);
    }

    /// A hole's rim 5e-8 off a nearly flat cone, inside its vertices' 1e-7:
    /// rays through the cone a few microns either side of the hole's edge
    /// (the review of #2910) are counted right or not relied on.
    #[test]
    fn a_shallow_cones_hole_is_not_misplaced_by_its_rims_tolerance() {
        let surface = remus_math::surfaces::ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1e-3,
        )
        .unwrap();
        for off in [5e-8, -5e-8] {
            let mut topo = Topology::new();
            let outer = turn_wire(&mut topo, &surface, 2.0, 10.0);
            let id = face(&mut topo, &surface, outer, &[((1.499, 1.501), (5.0, 8.0))]);
            let hole = topo.face(id).unwrap().inner_wires()[0];
            lift_first_arc(&mut topo, hole, &surface, off);
            let outlines = ConeOutlines::of_trimmed_face(
                &topo,
                topo.face(id).unwrap(),
                &surface,
                Tolerance::default(),
            )
            .unwrap();
            let down = |v: f64| {
                let hit = surface.evaluate(1.5, v);
                let from = hit + Vec3::new(0.0, 0.0, 1.0);
                let dir = Vec3::new(0.0, 0.0, -1.0);
                // The ray meets the lower nappe as well, off the face.
                ray_trimmed_cone_crossings(from, dir, &surface, &outlines, Tolerance::default())
            };
            for step in [1e-5, 2e-5, 3e-5, 1e-4, 6e-4] {
                let (hole, wall) = (down(5.0 + step), down(5.0 - step));
                assert!(hole == (0, false) || hole.1, "{step} in the hole: {hole:?}");
                assert!(wall == (1, false) || wall.1, "{step} on the wall: {wall:?}");
            }
            assert_eq!(down(6.5), (0, false));
            assert_eq!(down(4.0), (1, false));
        }
    }
}
