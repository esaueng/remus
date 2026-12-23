//! Operation-local immutable prepared context for repeated point
//! classification (PERF-Q01 substrate).
//!
//! [`PreparedSolid`] gathers everything `classify_point` rebuilds per ray —
//! the face list, conservative face bounds with their BVH, and the per-face
//! trim polygons backing the boundary and crossing containment tests — once
//! for a borrowed immutable [`Topology`] and one solid, then answers any
//! number of point queries from that frozen preparation.
//!
//! The lifetime does the invalidation: a `PreparedSolid<'a>` borrows the
//! topology it was built from, so it cannot survive a mutation (which needs
//! `&mut Topology`) or a restore (which replaces the arena). There is no
//! global cache, no revision scheme, and no journal hook — the persistent,
//! mutation-invalidated cache of O3.2 remains explicitly pending and must be
//! designed separately.

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::{ClassifyOptions, ClassifySource, PointClassification};
use crate::CheckError;

mod ray_prefilter;
pub(super) use ray_prefilter::SpanBoxes;

/// One face's share of the frozen preparation.
#[derive(Debug, Clone)]
struct PreparedFace {
    /// The face handle (into the borrowed topology).
    fid: FaceId,
    /// Sampled outer/hole polygons backing containment tests. `None` when the
    /// build fails — queries then rebuild on demand with the original error
    /// semantics instead of silently treating the face as untrimmed.
    trim: Option<super::boundary::FaceTrimData>,
    /// Lazily filled ray- and point-independent work (NURBS seed grids, UV
    /// trim images).
    cache: super::boundary::FaceCache,
    /// Conservative box around a NURBS face's whole support surface — its
    /// control-point bounds, certified by positive weights — used to skip the
    /// boundary-distance projection for points that cannot be within
    /// tolerance of the surface. `None` when it cannot be certified.
    support_hull: Option<Aabb3>,
    /// Bounding rectangle of the cached outer trim polygon in the projection
    /// plane the boundary test's polygon containment uses. `None`
    /// when no prune is proven exact for this face.
    trim_window: Option<TrimWindow>,
    /// For a face whose trim is decided in `(u, v)` (cylinder, cone, torus),
    /// the box the ray BVH bounds it by. Every point of the face lies in it,
    /// so a point farther than the tolerance outside it cannot be on this
    /// face's boundary.
    uv_window: Option<Aabb3>,
    /// Whether the ray prefilter takes the face: a NURBS support with a span
    /// count it takes, and a cached trim.
    prefilter: bool,
    /// Refined local hulls of a narrow quadratic strip, shared with boundary
    /// probes; also useful past the ordinary ray prefilter's span cap.
    strip_prefilter: bool,
    /// Knot-span boxes of such a support for the ray prefilter, built on
    /// first use; `None` inside when they cannot be certified.
    span_boxes: std::sync::OnceLock<Option<ray_prefilter::SpanBoxes>>,
    /// Point queries benefit from local hulls beyond the ray prefilter's
    /// payoff cap, including long, narrow walked strips.
    boundary_boxes: std::sync::OnceLock<Option<ray_prefilter::SpanBoxes>>,
}

/// The rectangle, in the boundary test's projection plane, that contains every
/// point the outer-polygon containment test can admit.
///
/// [`super::trim_contains_point`] admits a point only when
/// [`super::boundary::outer_contains_point`] does. With at least three
/// vertices that is `point_in_polygon_3d` over the polygon's own Newell
/// normal: both the point and the vertices are reduced to the same two
/// coordinates (a selection, no arithmetic), and the exact winding-number
/// predicate returns zero for any point strictly outside the vertices'
/// bounding rectangle — no edge straddles its ordinate, or every straddling
/// edge lies on one side of it, so upward and downward crossings cancel on a
/// closed polygon. A point strictly outside the rectangle therefore never
/// reaches `OnBoundary` through this face, whatever its surface distance, and
/// skipping the face cannot change the boundary verdict. Sphere faces may be
/// decided by the qualified great-circle trim, and cylinder, cone and torus
/// faces by their UV trim ([`super::face_trim_contains`]), instead of the
/// polygon, so they carry no window; neither does a face with fewer than three outer vertices
/// (a full-surface face contains every point) or with a non-finite vertex.
#[derive(Debug, Clone, Copy)]
pub(super) struct TrimWindow {
    /// The two coordinates `point_in_polygon_3d` keeps.
    axes: (usize, usize),
    min: [f64; 2],
    max: [f64; 2],
}

impl TrimWindow {
    pub(super) fn of(surface: &FaceSurface, trim: &super::boundary::FaceTrimData) -> Option<Self> {
        match surface {
            // Sphere faces may take the qualified great-circle trim, and
            // cylinder, cone and torus faces their UV trim, so the polygon's
            // rectangle bounds neither.
            FaceSurface::Sphere(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_) => return None,
            FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => {}
        }
        let outer = &trim.outer;
        if outer.len() < 3 {
            return None;
        }
        // The axis choice of `crate::util::point_in_polygon_3d`, over the
        // normal `outer_contains_point` hands it.
        let normal = super::boundary::polygon_normal(outer);
        let (ax, ay, az) = (normal.x().abs(), normal.y().abs(), normal.z().abs());
        let axes = if az >= ax && az >= ay {
            (0, 1)
        } else if ay >= ax {
            (0, 2)
        } else {
            (1, 2)
        };
        let mut min = [f64::INFINITY; 2];
        let mut max = [f64::NEG_INFINITY; 2];
        for vertex in outer {
            for (k, axis) in [axes.0, axes.1].into_iter().enumerate() {
                let c = vertex.0[axis];
                if !c.is_finite() {
                    return None;
                }
                min[k] = min[k].min(c);
                max[k] = max[k].max(c);
            }
        }
        Some(Self { axes, min, max })
    }

    /// Whether `point` lies strictly outside the rectangle. A non-finite
    /// coordinate never compares outside, so it keeps the full test.
    pub(super) fn excludes(&self, point: Point3) -> bool {
        let (a, b) = (point.0[self.axes.0], point.0[self.axes.1]);
        a < self.min[0] || a > self.max[0] || b < self.min[1] || b > self.max[1]
    }
}

/// Whether `point` lies strictly farther than `tolerance` outside `window`
/// on some axis. Twice the tolerance absorbs the box test's rounding; a
/// non-finite coordinate never compares outside, so it keeps the full test.
fn box_excludes(window: Aabb3, point: Point3, tolerance: f64) -> bool {
    let margin = 2.0 * tolerance;
    (0..3).any(|axis| {
        let c = point.0[axis];
        c < window.min.0[axis] - margin || c > window.max.0[axis] + margin
    })
}

/// Control-point bounds of a NURBS surface, when they bound the surface.
///
/// With every weight positive, each surface point is a convex combination of
/// the control points (non-negative basis values on the knot domain), so the
/// control points' box contains the whole untrimmed support surface. Any
/// non-positive or non-finite weight, or a non-finite control point, refuses.
fn nurbs_support_hull(surface: &NurbsSurface) -> Option<Aabb3> {
    if surface
        .weights()
        .iter()
        .flatten()
        .any(|&weight| !(weight.is_finite() && weight > 0.0))
    {
        return None;
    }
    let hull = Aabb3::try_from_points(surface.control_points().iter().flatten().copied())?;
    let corners = [hull.min, hull.max];
    corners
        .iter()
        .all(|c| c.x().is_finite() && c.y().is_finite() && c.z().is_finite())
        .then_some(hull)
}

/// Whether `point` is provably farther than `tolerance` from every point the
/// boundary test's projection could return on a surface inside `hull`.
///
/// The projection reports `|S(u, v) - point|` for an evaluated surface point,
/// which lies in the hull up to evaluation rounding (~1e-14 of the coordinate
/// scale). The `1e-9` relative margin dominates that rounding by five orders
/// of magnitude, so a skipped face is one whose distance would have compared
/// `>= tolerance` anyway — the skip never changes a verdict. A point with a
/// non-finite coordinate never measures `< tolerance` on either path.
fn hull_excludes(hull: Aabb3, point: Point3, tolerance: f64) -> bool {
    let scale = [
        hull.min.x(),
        hull.min.y(),
        hull.min.z(),
        hull.max.x(),
        hull.max.y(),
        hull.max.z(),
        point.x(),
        point.y(),
        point.z(),
    ]
    .iter()
    .fold(1.0_f64, |acc, c| acc.max(c.abs()));
    let margin = 1.0e-9 * scale;
    hull.distance_squared_to_point(point).sqrt() > tolerance + margin
}

/// Operation-local immutable preparation for repeated point classification.
///
/// Built once per borrowed [`Topology`] and solid via [`PreparedSolid::prepare`];
/// every query method takes `&self`. The borrow checker guarantees the context
/// cannot outlive the topology state it was prepared from: any `&mut Topology`
/// mutation or arena restore ends the borrow, so stale reuse cannot compile.
///
/// Preparation is conservative by construction: bounds come from the same
/// `face_ray_bound` the one-shot path filters with, the BVH is the same `Bvh` over
/// the same `(face-index, bound)` pairs, trim polygons come from the same
/// `face_polygon` / `face_hole_polygons` builders, and queries run the shared
/// `classify_point_with_source` vote loop. A prepared query and a
/// one-shot query over the same topology state therefore admit exactly the
/// same candidates and reach exactly the same verdicts.
///
/// Queries also fill a per-face cache of work that depends on neither the
/// point nor the ray (NURBS seed grids, trim polygons projected to UV), the
/// boundary test skips a NURBS face whose certified control box is out of
/// tolerance reach, and the crossing count skips a NURBS face whose knot-span
/// boxes a ray stays clear of; all return what the one-shot path computes
/// (O06).
#[derive(Debug, Clone)]
pub struct PreparedSolid<'a> {
    topo: &'a Topology,
    solid: SolidId,
    faces: Vec<FaceId>,
    /// Tells which side of its loops each sphere face lies on.
    body: super::BodyShells,
    /// `(face-index, bound)` pairs for faces whose bounds computed — the same
    /// filtered set the one-shot path hands to `Bvh::build` per ray.
    face_aabbs: Vec<(usize, Aabb3)>,
    bvh: Bvh,
    /// Per-face preparation, index-aligned with [`PreparedSolid::faces`].
    prepared_faces: Vec<PreparedFace>,
    /// Boundary edges for the grazing-ray test, the same skeleton the
    /// one-shot path builds per query.
    skeleton: super::graze::BoundarySkeleton,
    /// Remembered per-face crossing counts (see [`FaceCrossingMemo`]).
    crossing_memo: Option<std::sync::Arc<dyn FaceCrossingMemo>>,
}

/// A caller's memo of one face's ray crossing count.
///
/// A face's crossing count is a pure function of the face's own content (its
/// surface, reversal and boundary entities, read in wire order and never by
/// handle value) and of the ray's exact origin and direction bits. A memo
/// keyed on all of that returns what counting afresh would, so the crossing
/// loop adds a remembered count in place of counting. Errors are never
/// remembered.
pub trait FaceCrossingMemo: std::fmt::Debug + Send + Sync {
    /// The remembered count for `face` and the ray, if any.
    fn crossings(&self, face: FaceId, origin: Point3, direction: Vec3) -> Option<u32>;

    /// Remember the count just computed for `face` and the ray.
    fn record(&self, face: FaceId, origin: Point3, direction: Vec3, crossings: u32);
}

impl<'a> PreparedSolid<'a> {
    /// Prepare one solid for repeated classification.
    ///
    /// Gathers the face list (outer plus inner shells), computes every
    /// conservative face bound, builds the shared BVH once, and samples every
    /// face's trim polygons once. Faces whose bounds fail are pruned from the
    /// BVH exactly as the one-shot path prunes them; faces whose trim build
    /// fails keep a live on-demand fallback so queries still surface the
    /// original typed error instead of silently mistrimming.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid.
    pub fn prepare(topo: &'a Topology, solid: SolidId) -> Result<Self, CheckError> {
        let faces = remus_topology::explorer::solid_faces(topo, solid)?;

        let mut face_aabbs = Vec::with_capacity(faces.len());
        let mut prepared_faces = Vec::with_capacity(faces.len());
        for (i, &fid) in faces.iter().enumerate() {
            crate::perf::bump_classify_face_aabb_eval();
            let bounds = crate::util::face_ray_bound(topo, fid).ok();
            if let Some(bounds) = bounds {
                face_aabbs.push((i, bounds));
            }
            let uv_window = bounds.filter(|_| {
                topo.face(fid)
                    .is_ok_and(|face| super::trim_is_uv_decided(face.surface()))
            });
            let trim = super::boundary::FaceTrimData::build(topo, fid).ok();
            let (support_hull, prefilter, strip_prefilter) =
                match topo.face(fid).map(remus_topology::face::Face::surface) {
                    Ok(FaceSurface::Nurbs(surface)) => (
                        nurbs_support_hull(surface),
                        ray_prefilter::takes(surface),
                        ray_prefilter::takes_strip(surface),
                    ),
                    // Analytic distances are closed-form; nothing to skip.
                    Ok(
                        FaceSurface::Plane { .. }
                        | FaceSurface::Cylinder(_)
                        | FaceSurface::Cone(_)
                        | FaceSurface::Sphere(_)
                        | FaceSurface::Torus(_),
                    )
                    | Err(_) => (None, false, false),
                };
            // A full sector can bulge beyond its rim's projection.
            let trim_window = if let (Some(trim), Ok(face)) = (&trim, topo.face(fid)) {
                let is_sector = if let FaceSurface::Nurbs(s) = face.surface() {
                    crate::nurbs_cap::polar_sector(topo, fid, s)
                } else {
                    false
                };
                if is_sector {
                    None
                } else {
                    TrimWindow::of(face.surface(), trim)
                }
            } else {
                None
            };
            let prefilter = prefilter && trim.is_some();
            let strip_prefilter = strip_prefilter && trim.is_some();
            prepared_faces.push(PreparedFace {
                fid,
                trim,
                cache: super::boundary::FaceCache::default(),
                support_hull,
                trim_window,
                uv_window,
                prefilter,
                strip_prefilter,
                span_boxes: std::sync::OnceLock::new(),
                boundary_boxes: std::sync::OnceLock::new(),
            });
        }
        let bvh = Bvh::build(&face_aabbs);
        crate::perf::bump_classify_bvh_build();
        let skeleton = super::graze::BoundarySkeleton::build(topo, &faces)?;

        Ok(Self {
            topo,
            solid,
            faces,
            body: super::BodyShells::of_solid(solid),
            face_aabbs,
            bvh,
            prepared_faces,
            skeleton,
            crossing_memo: None,
        })
    }

    /// Consult `memo` for every crossing count the loop would compute.
    #[must_use]
    pub fn with_crossing_memo(mut self, memo: std::sync::Arc<dyn FaceCrossingMemo>) -> Self {
        self.crossing_memo = Some(memo);
        self
    }

    /// The solid this context was prepared for.
    #[must_use]
    pub const fn solid(&self) -> SolidId {
        self.solid
    }

    /// Number of faces covered (outer plus inner shells).
    #[must_use]
    pub fn face_count(&self) -> usize {
        self.faces.len()
    }

    /// Number of faces contributing bounds to the shared BVH.
    ///
    /// Faces whose `face_ray_bound` fails are pruned, exactly as the one-shot
    /// `.ok()` filter prunes them per ray.
    #[must_use]
    pub fn bounded_face_count(&self) -> usize {
        self.face_aabbs.len()
    }

    /// Number of faces whose trim polygons were cached at preparation time.
    ///
    /// The remainder fall back to on-demand builds with the original error
    /// semantics; on a valid solid this is every face.
    #[must_use]
    pub fn cached_trim_count(&self) -> usize {
        self.prepared_faces
            .iter()
            .filter(|face| face.trim.is_some())
            .count()
    }

    /// Classify one point with the shared vote loop over the frozen preparation.
    ///
    /// # Errors
    ///
    /// Returns an error if a topology lookup fails (same typed errors as the
    /// one-shot path).
    pub fn classify_point(
        &self,
        point: Point3,
        options: &ClassifyOptions,
    ) -> Result<PointClassification, CheckError> {
        super::classify_point_with_source(self, point, options)
    }

    /// Classify many points, amortizing the one preparation over all of them.
    ///
    /// # Errors
    ///
    /// Returns an error if any single query fails; earlier results are
    /// discarded, matching the all-or-nothing contract of a loop over the
    /// one-shot path with `collect::<Result<Vec<_>, _>>()`.
    pub fn classify_points(
        &self,
        points: &[Point3],
        options: &ClassifyOptions,
    ) -> Result<Vec<PointClassification>, CheckError> {
        let source = BatchSource {
            solid: self,
            candidates: std::cell::RefCell::default(),
        };
        points
            .iter()
            .map(|&point| super::classify_point_with_source(&source, point, options))
            .collect()
    }

    /// The same boundary test [`super::classify_point`] applies, over the
    /// frozen trims.
    ///
    /// # Errors
    ///
    /// Returns an error if a topology lookup fails.
    pub fn is_point_on_boundary(&self, point: Point3, tolerance: f64) -> Result<bool, CheckError> {
        for prepared in &self.prepared_faces {
            // A face whose whole support surface is provably out of reach
            // would measure `>= tolerance` below; skip the projection.
            if prepared
                .support_hull
                .is_some_and(|hull| hull_excludes(hull, point, tolerance))
            {
                continue;
            }
            if self.boundary_misses_nurbs_face(prepared, point, tolerance) {
                continue;
            }
            // A face whose trim polygon provably rejects the point cannot
            // report it either (see `TrimWindow`). The window exists
            // only for a cached trim, whose face lookup already succeeded, so
            // the skipped distance computation could not have failed.
            if prepared
                .trim_window
                .is_some_and(|window| window.excludes(point))
            {
                continue;
            }
            if prepared
                .uv_window
                .is_some_and(|window| box_excludes(window, point, tolerance))
            {
                continue;
            }
            if super::face_surface_distance_cached(
                self.topo,
                prepared.fid,
                point,
                tolerance,
                Some(&prepared.cache),
            )? < tolerance
            {
                if let Some(inside) = super::boundary::qualified_sphere_trim_contains(
                    self.topo,
                    prepared.fid,
                    Some(&prepared.cache),
                    point,
                    tolerance,
                )? {
                    if inside {
                        return Ok(true);
                    }
                    continue;
                }
                let owned_trim;
                let trim = if let Some(cached) = &prepared.trim {
                    cached
                } else {
                    owned_trim = super::boundary::FaceTrimData::build(self.topo, prepared.fid)?;
                    &owned_trim
                };
                if super::on_face_trim(
                    self.topo,
                    prepared.fid,
                    trim,
                    Some(&prepared.cache),
                    point,
                    tolerance,
                )? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// [`PreparedSolid::is_point_on_boundary`] without the trim-window
    /// skip, kept verbatim as the differential oracle for that prune.
    ///
    /// # Errors
    ///
    /// Returns an error if a topology lookup fails.
    #[doc(hidden)]
    pub fn is_point_on_boundary_unpruned(
        &self,
        point: Point3,
        tolerance: f64,
    ) -> Result<bool, CheckError> {
        for prepared in &self.prepared_faces {
            if prepared
                .support_hull
                .is_some_and(|hull| hull_excludes(hull, point, tolerance))
            {
                continue;
            }
            if super::face_surface_distance_cached(
                self.topo,
                prepared.fid,
                point,
                tolerance,
                Some(&prepared.cache),
            )? < tolerance
            {
                if let Some(inside) = super::boundary::qualified_sphere_trim_contains(
                    self.topo,
                    prepared.fid,
                    Some(&prepared.cache),
                    point,
                    tolerance,
                )? {
                    if inside {
                        return Ok(true);
                    }
                    continue;
                }
                let owned_trim;
                let trim = if let Some(cached) = &prepared.trim {
                    cached
                } else {
                    owned_trim = super::boundary::FaceTrimData::build(self.topo, prepared.fid)?;
                    &owned_trim
                };
                if super::on_face_trim(
                    self.topo,
                    prepared.fid,
                    trim,
                    Some(&prepared.cache),
                    point,
                    tolerance,
                )? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// One ray's crossing count over the frozen BVH and trims.
    ///
    /// Candidates come from the same BVH query the one-shot path runs, over a
    /// BVH built from the same pairs, so faces are visited in the same order
    /// and the parity sum admits exactly the same crossings.
    ///
    /// # Errors
    ///
    /// Returns an error if a topology lookup fails.
    pub fn count_ray_crossings(&self, origin: Point3, direction: Vec3) -> Result<u32, CheckError> {
        self.count_ray_crossings_noting_skips(origin, direction, &mut Vec::new(), || {})
    }
}

impl PreparedSolid<'_> {
    /// [`PreparedSolid::count_ray_crossings`], with how many of the faces
    /// offered to the ray the NURBS knot-span prefilter skipped: evidence for
    /// its differential oracle that the skip fires.
    ///
    /// # Errors
    ///
    /// Returns an error if a topology lookup fails.
    #[doc(hidden)]
    pub fn count_ray_crossings_and_skips(
        &self,
        origin: Point3,
        direction: Vec3,
    ) -> Result<(u32, usize), CheckError> {
        let mut skips = 0usize;
        let crossings =
            self.count_ray_crossings_noting_skips(origin, direction, &mut Vec::new(), || {
                skips += 1;
            })?;
        Ok((crossings, skips))
    }

    /// The crossing loop of [`PreparedSolid::count_ray_crossings`], calling
    /// `skipped` for each face the prefilter skips. Generic so the count
    /// without a tally compiles to the bare loop.
    #[inline]
    fn count_ray_crossings_noting_skips(
        &self,
        origin: Point3,
        direction: Vec3,
        candidates: &mut Vec<usize>,
        mut skipped: impl FnMut(),
    ) -> Result<u32, CheckError> {
        self.bvh.query_ray_into(origin, direction, candidates);

        let mut crossings = 0u32;
        for &face_idx in candidates.iter() {
            let prepared = &self.prepared_faces[face_idx];
            // A NURBS support the ray provably misses contributes no crossing
            // (see `ray_misses_nurbs_face`).
            if (prepared.prefilter || prepared.strip_prefilter)
                && self.ray_misses_nurbs_face(prepared, origin, direction)
            {
                skipped();
                continue;
            }
            let elliptic_trim = self.skeleton.elliptic_trim(prepared.fid);
            // The memo keys on face and ray. Another solid can qualify
            // this same face against different incident walls and caps.
            let memo = self
                .crossing_memo
                .as_ref()
                .filter(|_| elliptic_trim == super::boundary::EllipticTrim::Independent);
            if let Some(count) =
                memo.and_then(|memo| memo.crossings(prepared.fid, origin, direction))
            {
                crossings += count;
                continue;
            }
            let owned_trim;
            let trim = if let Some(cached) = &prepared.trim {
                Some(cached)
            } else {
                owned_trim = super::boundary::FaceTrimData::build(self.topo, prepared.fid)?;
                Some(&owned_trim)
            };
            let count = super::boundary::count_face_ray_crossings_cached(
                self.topo,
                prepared.fid,
                trim,
                Some(&prepared.cache),
                origin,
                direction,
                elliptic_trim,
                Some(&self.body),
            )?;
            if let Some(memo) = memo {
                memo.record(prepared.fid, origin, direction, count);
            }
            crossings += count;
        }
        Ok(crossings)
    }

    /// [`PreparedSolid::count_ray_crossings`] without the NURBS span
    /// prefilter, kept verbatim as the differential oracle for that skip.
    ///
    /// # Errors
    ///
    /// Returns an error if a topology lookup fails.
    #[doc(hidden)]
    pub fn count_ray_crossings_unfiltered(
        &self,
        origin: Point3,
        direction: Vec3,
    ) -> Result<u32, CheckError> {
        let candidates = self.bvh.query_ray(origin, direction);

        let mut crossings = 0u32;
        for face_idx in candidates {
            let prepared = &self.prepared_faces[face_idx];
            let owned_trim;
            let trim = if let Some(cached) = &prepared.trim {
                Some(cached)
            } else {
                owned_trim = super::boundary::FaceTrimData::build(self.topo, prepared.fid)?;
                Some(&owned_trim)
            };
            crossings += super::boundary::count_face_ray_crossings_cached(
                self.topo,
                prepared.fid,
                trim,
                Some(&prepared.cache),
                origin,
                direction,
                self.skeleton.elliptic_trim(prepared.fid),
                Some(&self.body),
            )?;
        }
        Ok(crossings)
    }
}

/// The skeleton and face queries run sequentially, so one candidate buffer
/// serves every ray in this batch. Keep it local to the call, including when
/// a crossing memo invokes another classification on the same solid.
struct BatchSource<'s, 't> {
    solid: &'s PreparedSolid<'t>,
    candidates: std::cell::RefCell<Vec<usize>>,
}

impl ClassifySource for BatchSource<'_, '_> {
    fn check_boundary(&self, point: Point3, tolerance: f64) -> Result<bool, CheckError> {
        self.solid.is_point_on_boundary(point, tolerance)
    }

    fn count_crossings(&self, point: Point3, direction: Vec3) -> Result<u32, CheckError> {
        self.solid.count_ray_crossings_noting_skips(
            point,
            direction,
            &mut self.candidates.borrow_mut(),
            || {},
        )
    }

    fn ray_grazes_boundary(&self, point: Point3, direction: Vec3) -> Result<bool, CheckError> {
        self.solid.skeleton.grazed_by_into(
            self.solid.topo,
            point,
            direction,
            &mut self.candidates.borrow_mut(),
        )
    }
}

impl ClassifySource for PreparedSolid<'_> {
    fn check_boundary(&self, point: Point3, tolerance: f64) -> Result<bool, CheckError> {
        self.is_point_on_boundary(point, tolerance)
    }

    fn count_crossings(&self, point: Point3, direction: Vec3) -> Result<u32, CheckError> {
        self.count_ray_crossings(point, direction)
    }

    fn ray_grazes_boundary(&self, point: Point3, direction: Vec3) -> Result<bool, CheckError> {
        self.skeleton.grazed_by(self.topo, point, direction)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use remus_topology::test_utils::make_unit_cube_manifold;

    /// Deterministic low-discrepancy sample in [0, 1).
    fn halton(mut i: u32, base: u32) -> f64 {
        let (mut f, mut r) = (1.0_f64, 0.0_f64);
        while i > 0 {
            f /= f64::from(base);
            r += f * f64::from(i % base);
            i /= base;
        }
        r
    }

    /// Fixed corpus over the unit cube's neighborhood: interior, exterior,
    /// face centres (OnBoundary), near-face offsets on both sides, and edges.
    fn cube_corpus(count: u32) -> Vec<Point3> {
        let mut points = Vec::with_capacity(count as usize + 8);
        for i in 1..=count {
            points.push(Point3::new(
                2.0f64.mul_add(halton(i, 2), -0.5),
                2.0f64.mul_add(halton(i, 3), -0.5),
                2.0f64.mul_add(halton(i, 5), -0.5),
            ));
        }
        // Exact boundary probes the Halton sweep may never land on.
        points.extend([
            Point3::new(0.5, 0.5, 0.0),
            Point3::new(0.5, 0.5, 1.0),
            Point3::new(0.0, 0.5, 0.5),
            Point3::new(0.5, 0.5, 1e-9),
            Point3::new(0.5, 0.5, 1.0 + 1e-9),
            Point3::new(0.5, 0.5, -1e-9),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.5, 0.5, 0.5),
        ]);
        points
    }

    fn classify_one_shot(
        topo: &Topology,
        solid: SolidId,
        points: &[Point3],
        options: &ClassifyOptions,
    ) -> Vec<PointClassification> {
        points
            .iter()
            .map(|&point| super::super::classify_point(topo, solid, point, options).unwrap())
            .collect()
    }

    #[test]
    fn prepared_matches_one_shot_on_cube_corpus() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let options = ClassifyOptions::default();
        let corpus = cube_corpus(200);

        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
        let prepared_results = prepared.classify_points(&corpus, &options).unwrap();
        let oneshot_results = classify_one_shot(&topo, solid, &corpus, &options);

        assert_eq!(prepared_results, oneshot_results);
        // The corpus must exercise every verdict, or the equality is vacuous.
        assert!(prepared_results.contains(&PointClassification::Inside));
        assert!(prepared_results.contains(&PointClassification::Outside));
        assert!(prepared_results.contains(&PointClassification::OnBoundary));
    }

    #[test]
    fn boundary_api_matches_one_shot() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();

        for point in cube_corpus(100) {
            for tolerance in [1e-9, 1e-6, 1e-3] {
                let expected =
                    super::super::is_point_on_boundary(&topo, solid, point, tolerance).unwrap();
                assert_eq!(
                    prepared.is_point_on_boundary(point, tolerance).unwrap(),
                    expected,
                    "point {point:?} tolerance {tolerance}"
                );
            }
        }
    }

    #[test]
    fn tolerance_options_match_across_the_boundary_band() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
        // 5e-7 above the z=0 cap: boundary at 1e-6, interior at 1e-9.
        let point = Point3::new(0.5, 0.5, 5e-7);

        for tolerance in [1e-9, 1e-6] {
            let options = ClassifyOptions {
                tolerance,
                ..ClassifyOptions::default()
            };
            assert_eq!(
                prepared.classify_point(point, &options).unwrap(),
                super::super::classify_point(&topo, solid, point, &options).unwrap(),
                "tolerance {tolerance}"
            );
        }
        assert_eq!(
            prepared
                .classify_point(
                    point,
                    &ClassifyOptions {
                        tolerance: 1e-6,
                        ..Default::default()
                    }
                )
                .unwrap(),
            PointClassification::OnBoundary
        );
        assert_eq!(
            prepared
                .classify_point(
                    point,
                    &ClassifyOptions {
                        tolerance: 1e-9,
                        ..Default::default()
                    }
                )
                .unwrap(),
            PointClassification::Inside
        );
    }

    #[test]
    fn invalid_solid_errors_match_one_shot() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        // The same handle against an empty arena: deterministically invalid.
        let empty = Topology::new();

        let prepared_err = PreparedSolid::prepare(&empty, solid).unwrap_err();
        let oneshot_err = super::super::classify_point(
            &empty,
            solid,
            Point3::new(0.5, 0.5, 0.5),
            &ClassifyOptions::default(),
        )
        .unwrap_err();
        assert_eq!(format!("{prepared_err:?}"), format!("{oneshot_err:?}"));
    }

    #[test]
    fn trim_fallback_surfaces_the_original_error() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let fid = remus_topology::explorer::solid_faces(&topo, solid).unwrap()[0];
        // The same face handle against an empty arena: deterministically invalid.
        let empty = Topology::new();
        let origin = Point3::new(0.5, 0.5, 0.5);
        let direction = Vec3::new(0.0, 0.0, 1.0);

        // The prepared on-demand fallback (None trim) reports exactly what the
        // one-shot path reports for the same broken reference.
        let fallback_err = super::super::boundary::count_face_ray_crossings_cached(
            &empty,
            fid,
            None,
            Some(&super::super::boundary::FaceCache::default()),
            origin,
            direction,
            super::super::boundary::EllipticTrim::Independent,
            None,
        )
        .unwrap_err();
        let oneshot_err =
            super::super::boundary::count_face_ray_crossings(&empty, fid, origin, direction)
                .unwrap_err();
        assert_eq!(format!("{fallback_err:?}"), format!("{oneshot_err:?}"));

        assert!(
            super::super::boundary::FaceTrimData::build(&empty, fid).is_err(),
            "trim build over a missing face must fail, not silently untrim"
        );
    }

    #[test]
    fn queries_are_deterministic() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let options = ClassifyOptions::default();
        let corpus = cube_corpus(100);

        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
        let first = prepared.classify_points(&corpus, &options).unwrap();
        let second = prepared.classify_points(&corpus, &options).unwrap();
        assert_eq!(first, second);

        let prepared_again = PreparedSolid::prepare(&topo, solid).unwrap();
        assert_eq!(
            prepared_again.classify_points(&corpus, &options).unwrap(),
            first
        );
    }

    #[test]
    fn accessors_report_the_frozen_preparation() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();

        assert_eq!(prepared.solid(), solid);
        assert_eq!(prepared.face_count(), 6);
        assert_eq!(prepared.bounded_face_count(), 6);
        assert_eq!(prepared.cached_trim_count(), 6);
    }

    /// Preparation happens once per solid, not once per ray: the one-shot
    /// path rebuilds bounds/BVH per ray (two minimum per point) and trim
    /// polygons per candidate face per ray, while the prepared path builds
    /// each exactly once however many points follow.
    #[cfg(feature = "perf-counters")]
    #[test]
    fn preparation_is_built_once_per_solid() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let options = ClassifyOptions::default();
        let corpus = cube_corpus(50);
        let n = corpus.len() as u64;

        crate::perf::reset();
        let oneshot_results = classify_one_shot(&topo, solid, &corpus, &options);
        let oneshot = crate::perf::snapshot();

        crate::perf::reset();
        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
        let prepared_results = prepared.classify_points(&corpus, &options).unwrap();
        let prepared_counts = crate::perf::snapshot();

        assert_eq!(prepared_results, oneshot_results);

        // Boundary verdicts return before any ray, so only non-boundary
        // points build BVHs — at least two rays each (early exit needs two
        // agreeing rays; splits and recovery only add more).
        let queried = oneshot_results
            .iter()
            .filter(|result| **result != PointClassification::OnBoundary)
            .count() as u64;
        assert_eq!(prepared_counts.bvh_builds, 1);
        assert!(
            oneshot.bvh_builds >= 2 * queried,
            "one-shot built {} BVHs for {queried} queried points",
            oneshot.bvh_builds
        );
        // Six face bounds evaluated once vs per ray.
        assert_eq!(prepared_counts.face_aabb_evals, 6);
        assert!(
            oneshot.face_aabb_evals >= 2 * queried * 6,
            "one-shot evaluated {} bounds for {queried} queried points",
            oneshot.face_aabb_evals
        );
        // Six trim builds once vs per near/candidate face per query.
        assert_eq!(prepared_counts.trim_builds, 6);
        assert!(
            oneshot.trim_builds > prepared_counts.trim_builds,
            "one-shot built {} trims for {n} points",
            oneshot.trim_builds
        );
    }
}
