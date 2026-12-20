//! Straight edges of no length in planar face loops ("null steps").
//!
//! A writer can close a loop with an `EDGE_CURVE` on a `LINE` between two
//! distinct `VERTEX_POINT`s at one point: a step that goes nowhere. It
//! carries no geometry. Imported as written it is an edge shorter than the
//! linear tolerance, which strict validation rightly reports as a defect.
//!
//! The reader removes such an edge from every loop that uses it, and imports
//! its two vertices as one, subject to the following checks. Incident
//! edges keep their carriers and can have a vertex displaced within the
//! linear tolerance, including on neighbouring nonplanar faces.
//!
//! - the edge's curve is a `LINE` (bare, or the 3-D curve of a
//!   `SURFACE_CURVE` or `INTERSECTION_CURVE`; never a `SEAM_CURVE`), its two
//!   vertices distinct `VERTEX_POINT`s closer than the linear tolerance (the
//!   length below which validation calls an edge null);
//! - the edge is used only by `ORIENTED_EDGE`s, those only by `EDGE_LOOP`s,
//!   those only by face bounds of `ADVANCED_FACE`s on a `PLANE`. A plane's
//!   chart is an isometry, so the step is null in every face's parameter
//!   space too. A curved face can carry a short 3-D edge that is a real side
//!   of its parameter domain (a pole, an apex), so no edge a curved face uses
//!   is ever removed;
//! - every vertex merged is referred to by `EDGE_CURVE`s alone (no
//!   `VERTEX_LOOP` or other use) and lies within the tolerance of the vertex
//!   kept, so no point moves by more than the tolerance it already carries;
//! - contracting the null edges is a proven edge contraction: no remaining
//!   edge ends twice in one merged vertex (it would close on itself), no two
//!   remaining edges come to join the same pair of vertices that did not
//!   already (they would coincide), and every loop through a merged vertex
//!   chains exactly as written and passes through it once afterwards, with
//!   at least one real edge left.
//!
//! Anything else is imported as written. Every edge removed is reported as
//! [`StepImportDiagnostic::NullStraightEdgeRemoved`], never silently.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;

use super::{
    AttrSlot, EntityKind, StepBuilder, StepImportDiagnostic, exact_reference_list,
    required_logical_attribute, required_reference_attribute, split_attr_slots,
};

/// Loop uses and referrers the plan may read in one file. Past it, every
/// null step not yet proven stays as the file wrote it.
const MAX_NULL_STEP_WORK: usize = 1 << 20;

/// Referrers followed from one entity before the plan declines it.
const MAX_NULL_STEP_REFERRERS: usize = 64;

/// One null straight edge the plan removes.
#[derive(Debug, Clone, Copy)]
pub(super) struct NullStep {
    start: u64,
    end: u64,
    gap_mm: f64,
}

/// The null steps a file holds that are proven redundant, and the vertex
/// each merged `VERTEX_POINT` is imported as. Read from the file's entities
/// alone, once, so every solid and every rebuild of one sees the same plan.
#[derive(Debug, Default)]
pub(super) struct NullStepPlan {
    edges: BTreeMap<u64, NullStep>,
    /// Merged `VERTEX_POINT` → the `VERTEX_POINT` kept for its class, with
    /// the distance between their points in millimetres.
    vertex_alias: BTreeMap<u64, (u64, f64)>,
}

/// One edge use of a loop, in the loop's direction.
#[derive(Debug, Clone, Copy)]
struct LoopUse {
    edge: u64,
    from: u64,
    to: u64,
}

/// Union–find over `VERTEX_POINT` entity numbers; the representative of a
/// class is its lowest entity number, so the plan never depends on order.
#[derive(Default)]
struct Classes {
    parent: BTreeMap<u64, u64>,
}

impl Classes {
    fn find(&self, mut id: u64) -> u64 {
        while let Some(&parent) = self.parent.get(&id) {
            if parent == id {
                break;
            }
            id = parent;
        }
        id
    }

    fn union(&mut self, a: u64, b: u64) {
        let (ra, rb) = (self.find(a), self.find(b));
        let (keep, merge) = if ra <= rb { (ra, rb) } else { (rb, ra) };
        self.parent.insert(keep, keep);
        self.parent.insert(merge, keep);
    }
}

impl StepBuilder<'_> {
    /// The `VERTEX_POINT` that `vertex_point` is imported as: itself, or
    /// the vertex kept for it when a null step merges it away.
    pub(super) fn null_step_vertex(&mut self, vertex_point: u64) -> u64 {
        self.null_step_plan()
            .vertex_alias
            .get(&vertex_point)
            .map_or(vertex_point, |&(kept, _)| kept)
    }

    /// Apply the same contraction to the placement retry as to the loops.
    pub(super) fn remap_corner_uses(&mut self, uses: &mut Vec<(u64, u64, u64)>) {
        let plan = self.null_step_plan();
        uses.retain_mut(|(vertex, _, edge)| {
            if let Some(&(kept, _)) = plan.vertex_alias.get(vertex) {
                *vertex = kept;
            }
            !plan.edges.contains_key(edge)
        });
    }

    /// The `EDGE_CURVE` an `ORIENTED_EDGE` uses when it is a null step the
    /// plan removes, reported on its first use in each body.
    pub(super) fn take_null_step(&mut self, oriented_edge: u64) -> Option<u64> {
        let entity = self.entities.get(&oriented_edge)?;
        if entity.kind != EntityKind::OrientedEdge {
            return None;
        }
        let slots = split_attr_slots(entity.attrs_str());
        let edge_curve = slots.get(3).and_then(AttrSlot::as_ref_id)?;
        let plan = self.null_step_plan();
        let step = *plan.edges.get(&edge_curve)?;
        let kept = plan
            .vertex_alias
            .get(&step.start)
            .or_else(|| plan.vertex_alias.get(&step.end))
            .map_or(step.start, |&(kept, _)| kept);
        let moved_mm = [step.start, step.end]
            .iter()
            .filter_map(|vertex| plan.vertex_alias.get(vertex))
            .map(|&(_, distance)| distance)
            .fold(0.0, f64::max);
        if self.null_steps_reported.insert(edge_curve) {
            self.diagnostics
                .push(StepImportDiagnostic::NullStraightEdgeRemoved {
                    edge_curve_entity: edge_curve,
                    start_vertex_point_entity: step.start,
                    end_vertex_point_entity: step.end,
                    kept_vertex_point_entity: kept,
                    length_mm: step.gap_mm,
                    moved_mm,
                });
        }
        Some(edge_curve)
    }

    fn null_step_plan(&mut self) -> &NullStepPlan {
        if self.null_steps.is_none() {
            self.null_steps = Some(self.plan_null_steps());
        }
        self.null_steps.get_or_insert_with(NullStepPlan::default)
    }

    fn plan_null_steps(&mut self) -> NullStepPlan {
        let entities = self.entities;
        let mut candidates: Vec<u64> = entities
            .iter()
            .filter(|(_, entity)| entity.kind == EntityKind::EdgeCurve)
            .map(|(&id, _)| id)
            .collect();
        candidates.sort_unstable();
        let mut points = BTreeMap::new();
        let mut steps = BTreeMap::new();
        for edge in candidates {
            if let Some((step, start, end)) = self.null_step_candidate(edge) {
                points.insert(step.start, start);
                points.insert(step.end, end);
                steps.insert(edge, step);
            }
        }
        if steps.is_empty() {
            return NullStepPlan::default();
        }

        let mut work = 0usize;
        steps.retain(|&edge, _| self.null_step_on_planes_only(edge, &mut work));

        // Declining a class only splits merges apart, which can make another
        // class's checks pass but never fail; re-check until nothing changes.
        loop {
            let mut classes = Classes::default();
            for step in steps.values() {
                classes.union(step.start, step.end);
            }
            let mut members: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
            for &vertex in classes.parent.keys() {
                members
                    .entry(classes.find(vertex))
                    .or_default()
                    .push(vertex);
            }
            let mut declined = BTreeSet::new();
            for (&kept, class) in &members {
                if !self.contraction_proven(kept, class, &classes, &steps, &points, &mut work) {
                    declined.insert(kept);
                }
            }
            if declined.is_empty() {
                let mut plan = NullStepPlan::default();
                for (&kept, class) in &members {
                    for &vertex in class {
                        if vertex != kept
                            && let (Some(&point), Some(&kept_point)) =
                                (points.get(&vertex), points.get(&kept))
                        {
                            plan.vertex_alias
                                .insert(vertex, (kept, (point - kept_point).length()));
                        }
                    }
                }
                plan.edges = steps;
                return plan;
            }
            steps.retain(|_, step| !declined.contains(&classes.find(step.start)));
        }
    }

    /// `edge` as a null straight step: a `LINE` between two distinct
    /// `VERTEX_POINT`s closer than the linear tolerance.
    fn null_step_candidate(&self, edge: u64) -> Option<(NullStep, Point3, Point3)> {
        let entity = self.entities.get(&edge)?;
        let slots = split_attr_slots(entity.attrs_str());
        let start = slots.get(1).and_then(AttrSlot::as_ref_id)?;
        let end = slots.get(2).and_then(AttrSlot::as_ref_id)?;
        let mut curve = slots.get(3).and_then(AttrSlot::as_ref_id)?;
        if start == end {
            return None;
        }
        let curve_entity = self.entities.get(&curve)?;
        if matches!(
            curve_entity.kind,
            EntityKind::SurfaceCurve | EntityKind::IntersectionCurve
        ) {
            curve = split_attr_slots(curve_entity.attrs_str())
                .get(1)
                .and_then(AttrSlot::as_ref_id)?;
        }
        if self.entities.get(&curve)?.kind != EntityKind::Line {
            return None;
        }
        let start_point = self.vertex_point_position(start)?;
        let end_point = self.vertex_point_position(end)?;
        let gap_mm = (end_point - start_point).length();
        (gap_mm.is_finite() && gap_mm < Tolerance::new().linear).then_some((
            NullStep { start, end, gap_mm },
            start_point,
            end_point,
        ))
    }

    fn vertex_point_position(&self, vertex: u64) -> Option<Point3> {
        let entity = self.entities.get(&vertex)?;
        if entity.kind != EntityKind::VertexPoint {
            return None;
        }
        let point = split_attr_slots(entity.attrs_str())
            .get(1)
            .and_then(AttrSlot::as_ref_id)?;
        self.build_cartesian_point(point).ok()
    }

    /// Whether `edge` is used by at least one loop, and every loop using it
    /// bounds only `ADVANCED_FACE`s on a `PLANE`.
    fn null_step_on_planes_only(&mut self, edge: u64, work: &mut usize) -> bool {
        let Some(loops) = self.edge_loops(edge, work) else {
            return false;
        };
        if loops.is_empty() {
            return false;
        }
        for edge_loop in loops {
            let Some(bounds) = self.referrers_of_kind(
                edge_loop,
                &[EntityKind::FaceBound, EntityKind::FaceOuterBound],
                work,
            ) else {
                return false;
            };
            if bounds.is_empty() {
                return false;
            }
            for bound in bounds {
                let Some(faces) = self.referrers_of_kind(bound, &[EntityKind::AdvancedFace], work)
                else {
                    return false;
                };
                if faces.is_empty() || !faces.into_iter().all(|face| self.face_on_plane(face)) {
                    return false;
                }
            }
        }
        true
    }

    /// The `EDGE_LOOP`s that use `edge` through its `ORIENTED_EDGE`s, or
    /// `None` when anything else refers to either.
    fn edge_loops(&mut self, edge: u64, work: &mut usize) -> Option<BTreeSet<u64>> {
        let mut loops = BTreeSet::new();
        for oriented in self.referrers_of_kind(edge, &[EntityKind::OrientedEdge], work)? {
            loops.extend(self.referrers_of_kind(oriented, &[EntityKind::EdgeLoop], work)?);
        }
        Some(loops)
    }

    /// Every referrer of `id`, when each is of one of `kinds` and there are
    /// few enough to read within the work budget; `None` otherwise.
    fn referrers_of_kind(
        &mut self,
        id: u64,
        kinds: &[EntityKind],
        work: &mut usize,
    ) -> Option<Vec<u64>> {
        let entities = self.entities;
        let referrers = self.boundary_referrers(id);
        *work = work.checked_add(referrers.len())?;
        if referrers.len() > MAX_NULL_STEP_REFERRERS || *work > MAX_NULL_STEP_WORK {
            return None;
        }
        referrers
            .iter()
            .all(|referrer| {
                entities
                    .get(referrer)
                    .is_some_and(|entity| kinds.contains(&entity.kind))
            })
            .then(|| referrers.to_vec())
    }

    /// The edge uses of `edge_loop` in its own direction, or `None` when it
    /// is not an `EDGE_LOOP` of `ORIENTED_EDGE`s on `EDGE_CURVE`s.
    fn loop_uses(&self, edge_loop: u64, work: &mut usize) -> Option<Vec<LoopUse>> {
        let entity = self.entities.get(&edge_loop)?;
        if entity.kind != EntityKind::EdgeLoop {
            return None;
        }
        let slots = split_attr_slots(entity.attrs_str());
        let Some(AttrSlot::List(list)) = slots.get(1) else {
            return None;
        };
        let oriented_edges = exact_reference_list(list).ok()?;
        *work = work.checked_add(oriented_edges.len())?;
        if *work > MAX_NULL_STEP_WORK {
            return None;
        }
        oriented_edges
            .into_iter()
            .map(|oriented| {
                let entity = self.entities.get(&oriented)?;
                if entity.kind != EntityKind::OrientedEdge {
                    return None;
                }
                let slots = split_attr_slots(entity.attrs_str());
                let edge =
                    required_reference_attribute("ORIENTED_EDGE", oriented, &slots, 3, "edge")
                        .ok()?;
                let forward =
                    required_logical_attribute("ORIENTED_EDGE", oriented, &slots, 4, "orientation")
                        .ok()?;
                let (start, end) = self.edge_ends(edge)?;
                Some(if forward {
                    LoopUse {
                        edge,
                        from: start,
                        to: end,
                    }
                } else {
                    LoopUse {
                        edge,
                        from: end,
                        to: start,
                    }
                })
            })
            .collect()
    }

    fn edge_ends(&self, edge: u64) -> Option<(u64, u64)> {
        let entity = self.entities.get(&edge)?;
        if entity.kind != EntityKind::EdgeCurve {
            return None;
        }
        let slots = split_attr_slots(entity.attrs_str());
        Some((
            slots.get(1).and_then(AttrSlot::as_ref_id)?,
            slots.get(2).and_then(AttrSlot::as_ref_id)?,
        ))
    }

    /// Whether merging `class` (kept as `kept`) and leaving its null steps
    /// out is a proven edge contraction; see the module documentation.
    fn contraction_proven(
        &mut self,
        kept: u64,
        class: &[u64],
        classes: &Classes,
        steps: &BTreeMap<u64, NullStep>,
        points: &BTreeMap<u64, Point3>,
        work: &mut usize,
    ) -> bool {
        let linear = Tolerance::new().linear;
        let Some(&kept_point) = points.get(&kept) else {
            return false;
        };
        let mut incident = BTreeSet::new();
        for &vertex in class {
            let Some(&point) = points.get(&vertex) else {
                return false;
            };
            let distance = (point - kept_point).length();
            if !(distance.is_finite() && distance < linear) {
                return false;
            }
            let Some(edges) = self.referrers_of_kind(vertex, &[EntityKind::EdgeCurve], work) else {
                return false;
            };
            incident.extend(edges);
        }

        // Remaining edges: none closes on the merged vertex, and none comes
        // to join the same two vertices as another unless both already did.
        let mut joined: BTreeMap<(u64, u64), (u64, u64)> = BTreeMap::new();
        let mut loops = BTreeSet::new();
        for &edge in &incident {
            if !steps.contains_key(&edge) {
                let Some((start, end)) = self.edge_ends(edge) else {
                    return false;
                };
                let (from, to) = (classes.find(start), classes.find(end));
                if from == to {
                    return false;
                }
                let key = (from.min(to), from.max(to));
                let written = (start.min(end), start.max(end));
                if joined
                    .insert(key, written)
                    .is_some_and(|other| other != written)
                {
                    return false;
                }
            }
            let Some(edge_loops) = self.edge_loops(edge, work) else {
                return false;
            };
            loops.extend(edge_loops);
        }

        // Every loop through the class chains as written, keeps a real edge,
        // and passes through the merged vertex once.
        for edge_loop in loops {
            let Some(uses) = self.loop_uses(edge_loop, work) else {
                return false;
            };
            let Some(last) = uses.last() else {
                return false;
            };
            let mut previous = last.to;
            let mut nulls_seen = BTreeSet::new();
            let mut real = 0usize;
            let mut through_class = 0usize;
            for use_ in &uses {
                if use_.from != previous {
                    return false;
                }
                previous = use_.to;
                if steps.contains_key(&use_.edge) {
                    if !nulls_seen.insert(use_.edge) {
                        return false;
                    }
                    continue;
                }
                real += 1;
                if classes.find(use_.from) == kept {
                    through_class += 1;
                }
            }
            if real == 0 || through_class != 1 {
                return false;
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use std::collections::{BTreeMap, BTreeSet};
    use std::fmt::Write as _;

    use remus_topology::Topology;

    use super::super::{ImportLimits, StepBuilder, parse_step_entities, resolve_unit_scale};

    /// How a test edge's `LINE` is written.
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Wrap {
        Bare,
        SurfaceCurve,
        SeamCurve,
    }

    /// A hand-assembled `DATA` section. Only the entity graph matters to
    /// the plan, so surfaces carry a placeholder frame.
    #[derive(Default)]
    struct Doc {
        body: String,
        next: u64,
    }

    impl Doc {
        fn add(&mut self, entity: &str) -> u64 {
            self.next += 1;
            writeln!(self.body, "#{}={entity};", self.next).unwrap();
            self.next
        }

        fn vertex(&mut self, [x, y, z]: [f64; 3]) -> u64 {
            let point = self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"));
            self.add(&format!("VERTEX_POINT('',#{point})"))
        }

        fn line(&mut self, start: u64, end: u64, wrap: Wrap) -> u64 {
            let origin = self.add("CARTESIAN_POINT('',(0.,0.,0.))");
            let direction = self.add("DIRECTION('',(1.,0.,0.))");
            let vector = self.add(&format!("VECTOR('',#{direction},1.)"));
            let mut curve = self.add(&format!("LINE('',#{origin},#{vector})"));
            let surface = self.surface("PLANE");
            curve = match wrap {
                Wrap::Bare => curve,
                Wrap::SurfaceCurve => self.add(&format!(
                    "SURFACE_CURVE('',#{curve},(#{surface}),.CURVE_3D.)"
                )),
                Wrap::SeamCurve => self.add(&format!(
                    "SEAM_CURVE('',#{curve},(#{surface},#{surface}),.CURVE_3D.)"
                )),
            };
            self.add(&format!("EDGE_CURVE('',#{start},#{end},#{curve},.T.)"))
        }

        fn circle(&mut self, start: u64, end: u64) -> u64 {
            let placement = self.placement();
            let circle = self.add(&format!("CIRCLE('',#{placement},1.)"));
            self.add(&format!("EDGE_CURVE('',#{start},#{end},#{circle},.T.)"))
        }

        fn placement(&mut self) -> u64 {
            let origin = self.add("CARTESIAN_POINT('',(0.,0.,0.))");
            let axis = self.add("DIRECTION('',(0.,0.,1.))");
            let reference = self.add("DIRECTION('',(1.,0.,0.))");
            self.add(&format!(
                "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
            ))
        }

        fn surface(&mut self, kind: &str) -> u64 {
            let placement = self.placement();
            match kind {
                "PLANE" => self.add(&format!("PLANE('',#{placement})")),
                _ => self.add(&format!("CYLINDRICAL_SURFACE('',#{placement},1.)")),
            }
        }

        /// A face on `surface_kind` bounded by one loop of `(edge, forward)`.
        fn face(&mut self, uses: &[(u64, bool)], surface_kind: &str) -> u64 {
            let oriented: Vec<String> = uses
                .iter()
                .map(|&(edge, forward)| {
                    let sense = if forward { ".T." } else { ".F." };
                    format!(
                        "#{}",
                        self.add(&format!("ORIENTED_EDGE('',*,*,#{edge},{sense})"))
                    )
                })
                .collect();
            let edge_loop = self.add(&format!("EDGE_LOOP('',({}))", oriented.join(",")));
            let bound = self.add(&format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));
            let surface = self.surface(surface_kind);
            self.add(&format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"))
        }

        fn with_reader<T>(&self, inspect: impl FnOnce(&mut StepBuilder<'_>) -> T) -> T {
            let text = format!(
                "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
                 FILE_NAME('t','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n\
                 ENDSEC;\nDATA;\n{}\
                 #9001=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
                 #9002=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
                 #9003=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());\n\
                 #9004=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#9001,'d','');\n\
                 #9005=(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
                 GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#9004))\
                 GLOBAL_UNIT_ASSIGNED_CONTEXT((#9001,#9002,#9003))REPRESENTATION_CONTEXT('',''));\n\
                 ENDSEC;\nEND-ISO-10303-21;\n",
                self.body
            );
            let entities = parse_step_entities(&text, ImportLimits::default()).unwrap();
            let units = resolve_unit_scale(&entities, true).unwrap().unwrap();
            let mut topo = Topology::new();
            let mut builder =
                StepBuilder::new(&mut topo, &entities, units, ImportLimits::default()).unwrap();
            inspect(&mut builder)
        }

        /// The plan the reader makes for this document: the null steps it
        /// removes and the vertex each merged one is imported as.
        fn plan(&self) -> (BTreeSet<u64>, BTreeMap<u64, u64>) {
            self.with_reader(|builder| {
                let plan = builder.null_step_plan();
                (
                    plan.edges.keys().copied().collect(),
                    plan.vertex_alias
                        .iter()
                        .map(|(&vertex, &(kept, _))| (vertex, kept))
                        .collect(),
                )
            })
        }
    }

    /// A unit square `a b c d` in `z = 0` whose corner `c` is written twice,
    /// `c` and `c2`, joined by a straight step, and a second face on the
    /// other side of the step (the square's mirror below `y = 0` would do;
    /// a flap `c c2 e` keeps the graph small). Returns the document, the
    /// step and the two vertices it joins.
    struct Square {
        doc: Doc,
        a: u64,
        b: u64,
        c: u64,
        c2: u64,
        d: u64,
        step: u64,
        ab: u64,
        bc: u64,
        cd: u64,
        da: u64,
    }

    fn square(gap: f64, wrap: Wrap) -> Square {
        let mut doc = Doc::default();
        let a = doc.vertex([0.0, 0.0, 0.0]);
        let b = doc.vertex([1.0, 0.0, 0.0]);
        let c = doc.vertex([1.0, 1.0, 0.0]);
        let c2 = doc.vertex([1.0, 1.0, gap]);
        let d = doc.vertex([0.0, 1.0, 0.0]);
        let ab = doc.line(a, b, Wrap::Bare);
        let bc = doc.line(b, c, Wrap::Bare);
        let step = doc.line(c, c2, wrap);
        let cd = doc.line(c2, d, Wrap::Bare);
        let da = doc.line(d, a, Wrap::Bare);
        doc.face(
            &[(ab, true), (bc, true), (step, true), (cd, true), (da, true)],
            "PLANE",
        );
        Square {
            doc,
            a,
            b,
            c,
            c2,
            d,
            step,
            ab,
            bc,
            cd,
            da,
        }
    }

    /// Closes the square into a pillow: a second planar face on the same
    /// four corners, walked the other way, so every edge has two uses.
    fn pillow(square: &mut Square, back_surface: &str) {
        let uses = [
            (square.da, false),
            (square.cd, false),
            (square.step, false),
            (square.bc, false),
            (square.ab, false),
        ];
        square.doc.face(&uses, back_surface);
    }

    #[test]
    fn placement_retry_uses_the_surviving_carriers_at_the_merged_corner() {
        for wrap in [Wrap::Bare, Wrap::SurfaceCurve] {
            let mut s = square(5e-8, wrap);
            let front = s.doc.next;
            pillow(&mut s, "PLANE");
            let back = s.doc.next;
            let shell = s.doc.add(&format!("CLOSED_SHELL('',(#{front},#{back}))"));
            let root = s.doc.add(&format!("MANIFOLD_SOLID_BREP('',#{shell})"));
            s.doc.add(&format!(
                "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{root}),#9005)"
            ));
            s.doc.with_reader(|builder| {
                assert_eq!(builder.null_step_vertex(s.c2), s.c);
                let uses = builder.solid_vertex_incidence(root).unwrap();
                assert!(!uses.contains_key(&s.c2));
                let carriers: BTreeSet<_> = uses[&s.c].iter().map(|&(edge, _)| edge).collect();
                assert_eq!(carriers, BTreeSet::from([s.bc, s.cd]));
                assert_eq!(uses[&s.c].len(), 2);
            });
        }
    }

    #[test]
    fn a_null_step_between_planar_faces_is_removed_and_its_vertices_merged() {
        for wrap in [Wrap::Bare, Wrap::SurfaceCurve] {
            for gap in [0.0, 5e-8, -9.9e-8] {
                let mut square = square(gap, wrap);
                pillow(&mut square, "PLANE");
                let (edges, alias) = square.doc.plan();
                assert_eq!(edges, BTreeSet::from([square.step]));
                assert_eq!(alias, BTreeMap::from([(square.c2, square.c)]));
            }
        }
    }

    #[test]
    fn a_step_as_long_as_the_tolerance_is_a_real_edge() {
        for gap in [1e-7, 2e-7, 1e-3] {
            let mut square = square(gap, Wrap::Bare);
            pillow(&mut square, "PLANE");
            assert_eq!(square.doc.plan(), Default::default(), "gap {gap}");
        }
    }

    #[test]
    fn a_null_step_any_curved_face_uses_is_kept() {
        let mut square = square(0.0, Wrap::Bare);
        pillow(&mut square, "CYLINDER");
        assert_eq!(square.doc.plan(), Default::default());
    }

    #[test]
    fn a_seam_curve_is_never_a_null_step() {
        let mut square = square(0.0, Wrap::SeamCurve);
        pillow(&mut square, "PLANE");
        assert_eq!(square.doc.plan(), Default::default());
    }

    #[test]
    fn an_unused_null_step_merges_nothing() {
        let square = square(0.0, Wrap::Bare);
        let mut doc = Doc::default();
        let a = doc.vertex([0.0, 0.0, 0.0]);
        let b = doc.vertex([0.0, 0.0, 0.0]);
        doc.line(a, b, Wrap::Bare);
        assert_eq!(doc.plan(), Default::default());
        // The square's step, used by one planar face only, still is one.
        assert_eq!(square.doc.plan().0, BTreeSet::from([square.step]));
    }

    #[test]
    fn a_vertex_something_else_uses_is_not_merged() {
        let mut square = square(0.0, Wrap::Bare);
        pillow(&mut square, "PLANE");
        square.doc.add(&format!("VERTEX_LOOP('',#{})", square.c2));
        assert_eq!(square.doc.plan(), Default::default());
    }

    #[test]
    fn an_edge_other_than_a_loop_use_keeps_the_step() {
        let mut square = square(0.0, Wrap::Bare);
        pillow(&mut square, "PLANE");
        square.doc.add(&format!("SUBEDGE('',*,*,#{})", square.step));
        assert_eq!(square.doc.plan(), Default::default());
    }

    #[test]
    fn a_merge_that_would_join_two_edges_is_refused() {
        // A second face `b c2` straight to `b`: after merging, `b c` and
        // `b c2` would be two edges between the same two vertices.
        let mut square = square(0.0, Wrap::Bare);
        pillow(&mut square, "PLANE");
        let b_c2 = square.doc.line(square.b, square.c2, Wrap::Bare);
        square.doc.face(
            &[(square.bc, true), (square.step, true), (b_c2, false)],
            "PLANE",
        );
        assert_eq!(square.doc.plan(), Default::default());
    }

    #[test]
    fn a_merge_that_would_close_an_edge_on_itself_is_refused() {
        // A circle from `c` to `c2`: merged, it would start and end at one
        // vertex and become a whole turn.
        let mut square = square(0.0, Wrap::Bare);
        pillow(&mut square, "PLANE");
        let arc = square.doc.circle(square.c, square.c2);
        square
            .doc
            .face(&[(arc, true), (square.step, false)], "PLANE");
        assert_eq!(square.doc.plan(), Default::default());
    }

    #[test]
    fn a_merge_that_would_pinch_a_loop_is_refused() {
        // A loop through `c` and through `c2` by other edges, with no
        // neighbour in common (so no two edges come to coincide): merged,
        // it would pass one vertex twice.
        let mut square = square(0.0, Wrap::Bare);
        pillow(&mut square, "PLANE");
        let mut doc = std::mem::take(&mut square.doc);
        let corners = [
            [2.0, 2.0, 0.0],
            [3.0, 2.0, 0.0],
            [3.0, 1.0, 0.0],
            [2.0, 0.5, 0.0],
        ];
        let [e, f, g, h] = corners.map(|point| doc.vertex(point));
        let ring = [square.c, e, f, square.c2, g, h];
        let uses: Vec<_> = (0..ring.len())
            .map(|i| {
                (
                    doc.line(ring[i], ring[(i + 1) % ring.len()], Wrap::Bare),
                    true,
                )
            })
            .collect();
        doc.face(&uses, "PLANE");
        assert_eq!(doc.plan(), Default::default());
        // The same ring through `c` alone pinches nothing: the step stays
        // removable.
        let mut square = square_with_pillow();
        let mut doc = std::mem::take(&mut square.doc);
        let [e, f, g, h] = corners.map(|point| doc.vertex(point));
        let ring = [square.c, e, f, g, h];
        let uses: Vec<_> = (0..ring.len())
            .map(|i| {
                (
                    doc.line(ring[i], ring[(i + 1) % ring.len()], Wrap::Bare),
                    true,
                )
            })
            .collect();
        doc.face(&uses, "PLANE");
        assert_eq!(doc.plan().0, BTreeSet::from([square.step]));
    }

    fn square_with_pillow() -> Square {
        let mut square = square(0.0, Wrap::Bare);
        pillow(&mut square, "PLANE");
        square
    }

    #[test]
    fn a_loop_that_does_not_chain_as_written_is_left_alone() {
        let mut square = square(0.0, Wrap::Bare);
        // The back face skips `ab`, so it does not chain from `b` to `a`;
        // it still passes the merged corner once.
        let uses = [
            (square.da, false),
            (square.cd, false),
            (square.step, false),
            (square.bc, false),
        ];
        square.doc.face(&uses, "PLANE");
        assert_eq!(square.doc.plan(), Default::default());
    }

    #[test]
    fn a_chain_of_null_steps_merges_into_its_lowest_vertex() {
        let mut doc = Doc::default();
        let a = doc.vertex([0.0, 0.0, 0.0]);
        let b = doc.vertex([1.0, 0.0, 0.0]);
        let c = doc.vertex([1.0, 1.0, 0.0]);
        let c2 = doc.vertex([1.0, 1.0, 4e-8]);
        let c3 = doc.vertex([1.0, 1.0, -4e-8]);
        let ab = doc.line(a, b, Wrap::Bare);
        let bc = doc.line(b, c, Wrap::Bare);
        let s1 = doc.line(c, c2, Wrap::Bare);
        let s2 = doc.line(c2, c3, Wrap::Bare);
        let ca = doc.line(c3, a, Wrap::Bare);
        let front = [(ab, true), (bc, true), (s1, true), (s2, true), (ca, true)];
        doc.face(&front, "PLANE");
        let back: Vec<_> = front.iter().rev().map(|&(e, f)| (e, !f)).collect();
        doc.face(&back, "PLANE");
        let (edges, alias) = doc.plan();
        assert_eq!(edges, BTreeSet::from([s1, s2]));
        assert_eq!(alias, BTreeMap::from([(c2, c), (c3, c)]));
    }

    #[test]
    fn a_chain_spanning_the_tolerance_is_refused() {
        // Each step is null, but the chain's ends lie 1.6e-7 apart: merging
        // them would move a vertex further than its tolerance.
        let mut doc = Doc::default();
        let a = doc.vertex([0.0, 0.0, 0.0]);
        let b = doc.vertex([1.0, 0.0, 0.0]);
        let c = doc.vertex([1.0, 1.0, 0.0]);
        let c2 = doc.vertex([1.0, 1.0, 8e-8]);
        let c3 = doc.vertex([1.0, 1.0, 1.6e-7]);
        let ab = doc.line(a, b, Wrap::Bare);
        let bc = doc.line(b, c, Wrap::Bare);
        let s1 = doc.line(c, c2, Wrap::Bare);
        let s2 = doc.line(c2, c3, Wrap::Bare);
        let ca = doc.line(c3, a, Wrap::Bare);
        let front = [(ab, true), (bc, true), (s1, true), (s2, true), (ca, true)];
        doc.face(&front, "PLANE");
        let back: Vec<_> = front.iter().rev().map(|&(e, f)| (e, !f)).collect();
        doc.face(&back, "PLANE");
        assert_eq!(doc.plan(), Default::default());
    }

    #[test]
    fn a_loop_of_null_steps_alone_is_kept() {
        let mut doc = Doc::default();
        let a = doc.vertex([0.0, 0.0, 0.0]);
        let b = doc.vertex([0.0, 0.0, 0.0]);
        let ab = doc.line(a, b, Wrap::Bare);
        let ba = doc.line(b, a, Wrap::Bare);
        doc.face(&[(ab, true), (ba, true)], "PLANE");
        doc.face(&[(ba, false), (ab, false)], "PLANE");
        assert_eq!(doc.plan(), Default::default());
    }

    #[test]
    fn the_square_corners_are_distinct() {
        // Guards the fixture itself: `a b d` are real corners, never merged.
        let mut square = square(0.0, Wrap::Bare);
        pillow(&mut square, "PLANE");
        let (_, alias) = square.doc.plan();
        for vertex in [square.a, square.b, square.c, square.d] {
            assert!(!alias.contains_key(&vertex));
        }
    }
}
