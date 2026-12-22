//! What classifying a face's bounds may cost, and the index that keeps the
//! number of loop pairs it reads small.
//!
//! Assigning an `ADVANCED_FACE`'s bounds their outer and inner roles samples
//! every bound edge and tests loops for containment. Both costs are driven by
//! the file. What an ordinary file costs is proportional to what it states,
//! however large it is; a hostile one makes the reader do the same work many
//! times from few entities, or compare more loops than it can separate. Only
//! that is charged, to one [`FaceBoundBudget`] per import:
//!
//! - **Sampling** an edge is free for its first [`FREE_EDGE_USES`] uses by
//!   face bounds: a manifold body uses each edge twice. An edge takes at most
//!   `MAX_FACE_BOUND_EDGE_SAMPLES` points a pass, so this is linear in the
//!   edges the file states. Any further use is charged. On a face past the
//!   limits every face used to have, so is a spline of such a degree that
//!   evaluating it costs more than reading its poles.
//! - **Containment** is free for a face within those limits
//!   ([`MIN_FACE_BOUND_ALLOWANCE`] bounds, [`FIXED_FACE_BOUND_SAMPLES`],
//!   [`FIXED_FACE_BOUND_CONTAINMENT_WORK`]), unless it repeats edges. A face
//!   past them is charged for all it does, as it does it.
//!
//! So a face within the former limits that uses no edge a third time is
//! charged nothing at all, whatever its curves. No number of them spends the
//! budget, and a file that imported when every face had its own fixed limits
//! is not refused for its size. The
//! allowances grow with the entities the file *states*. Entities built from
//! it do not add to them: listing the same bounds in many faces earns nothing.
//!
//! **Memory** is what the loops of the face being read hold, bounded by
//! [`MAX_FACE_BOUND_SAMPLES`] whatever the file states.

use std::cell::{Cell, RefCell};
use std::collections::{HashMap, HashSet};

use remus_math::aabb::Aabb2;
use remus_topology::edge::EdgeId;

use crate::IoError;

/// Bounds any `ADVANCED_FACE` may list, however short its file.
pub(super) const MIN_FACE_BOUND_ALLOWANCE: usize = 128;

/// Entities a bound takes: the bound, its loop and one oriented edge. A face
/// listing more bounds than a third of its file's entities repeats some.
const ENTITIES_PER_BOUND: usize = 3;

/// Points all bounds of one face may be sampled at: the loops are held
/// together while they are compared, at up to about 60 bytes a point with
/// their indexes.
pub(super) const MAX_FACE_BOUND_SAMPLES: usize = 1 << 23;

/// Sampling and containment allowances of every face before they grew with
/// the file. A face within them is still classified exactly as it was then:
/// see `StepBuilder::sample_generic_planar_bounds`.
pub(super) const FIXED_FACE_BOUND_SAMPLES: usize = 32_768;
pub(super) const FIXED_FACE_BOUND_CONTAINMENT_WORK: usize = 8_000_000;

/// Uses of one `EDGE_CURVE` by face bounds that are sampled free of charge.
const FREE_EDGE_USES: u32 = 2;

/// Charged sampling work an import may spend: a base plus an amount per
/// entity, up to a ceiling. One unit is one point sampled on a line, a conic
/// or a low-degree spline, about 0.2 microseconds with what is then done with
/// it. Files repeat few edges more than twice; the ceiling holds one that
/// repeats millions to seconds.
const SAMPLING_BASE_WORK: u64 = 1 << 23;
const SAMPLING_WORK_PER_ENTITY: u64 = 1 << 11;
const MAX_SAMPLING_WORK: u64 = 1 << 26;

/// Charged containment work an import may spend: a base plus an amount per
/// entity. One unit is one polygon edge or one box visited, a few
/// nanoseconds, so an entity buys some microseconds and no ceiling is needed.
///
/// Ten thousand holes in one plate take 40 an entity. Loops nested in one
/// another, or tall combs the winding index cannot separate, take work that
/// grows with the square of the file, and meet this allowance.
const CONTAINMENT_BASE_WORK: u64 = 1 << 26;
const CONTAINMENT_WORK_PER_ENTITY: u64 = 1 << 11;

/// Work one import has spent classifying face bounds, and the face it is
/// spending it on. Counted in 64 bits: `usize` has 32 in the browser module.
#[derive(Debug)]
pub(super) struct FaceBoundBudget {
    file_entities: usize,
    sampling: Cell<u64>,
    containment: Cell<u64>,
    /// Uses of each `EDGE_CURVE` by the bounds of the faces built so far.
    edge_uses: HashMap<u64, u32>,
    /// The uses counted since [`Self::begin_root`].
    root_uses: Vec<u64>,
    /// Edges of the current face past their free uses.
    repeated: RefCell<HashSet<EdgeId>>,
    /// Whether the current face is known to exceed the former limits.
    past_fixed: Cell<bool>,
    /// Containment work of a face still within the former limits, which is
    /// charged only if it turns out to exceed them.
    uncharged: Cell<Option<u64>>,
}

impl FaceBoundBudget {
    /// The budget of a file that states `file_entities` entities.
    pub(super) fn new(file_entities: usize) -> Self {
        Self {
            file_entities,
            sampling: Cell::new(0),
            containment: Cell::new(0),
            edge_uses: HashMap::new(),
            root_uses: Vec::new(),
            repeated: RefCell::new(HashSet::new()),
            past_fixed: Cell::new(false),
            uncharged: Cell::new(None),
        }
    }

    /// The bounds one `ADVANCED_FACE` of this file may list.
    pub(super) fn max_bounds_per_face(&self) -> usize {
        (self.file_entities / ENTITIES_PER_BOUND).max(MIN_FACE_BOUND_ALLOWANCE)
    }

    /// The oriented edges the bounds of one `ADVANCED_FACE` may use, the
    /// bounds themselves counted too. Each is an entity of the file, unless
    /// bounds share loops.
    pub(super) fn max_bound_edges_per_face(&self) -> usize {
        self.file_entities.max(FIXED_FACE_BOUND_SAMPLES)
    }

    /// Starts a solid or sheet: [`Self::rewind_root`] goes back to here.
    pub(super) fn begin_root(&mut self) {
        self.root_uses.clear();
    }

    /// Forgets the edge uses since [`Self::begin_root`]: the root is built
    /// again from the start, which is the reader's doing, not the file's.
    /// Work already charged stays charged.
    pub(super) fn rewind_root(&mut self) {
        for edge_curve in self.root_uses.drain(..) {
            if let Some(uses) = self.edge_uses.get_mut(&edge_curve) {
                *uses = uses.saturating_sub(1);
            }
        }
    }

    /// Starts a face that lists `bounds` bounds, using `edges`: each use's
    /// `EDGE_CURVE` and the edge built from it.
    pub(super) fn begin_face(
        &mut self,
        bounds: usize,
        edges: impl IntoIterator<Item = (u64, EdgeId)>,
    ) {
        let repeated = self.repeated.get_mut();
        repeated.clear();
        for (edge_curve, edge) in edges {
            let uses = self.edge_uses.entry(edge_curve).or_default();
            *uses = uses.saturating_add(1);
            self.root_uses.push(edge_curve);
            if *uses > FREE_EDGE_USES {
                repeated.insert(edge);
            }
        }
        let past_fixed = bounds > MIN_FACE_BOUND_ALLOWANCE;
        let charged = past_fixed || !repeated.is_empty();
        self.past_fixed.set(past_fixed);
        self.uncharged.set((!charged).then_some(0));
    }

    /// Whether the current face exceeds the limits every face used to have:
    /// it was refused then, and is held to stricter checks now.
    pub(super) fn is_past_fixed_limits(&self) -> bool {
        self.past_fixed.get()
    }

    /// Records that the current face exceeds the former limits, and charges
    /// the containment work it has done so far.
    pub(super) fn exceed_fixed_limits(&self) -> Result<(), IoError> {
        self.past_fixed.set(true);
        match self.uncharged.take() {
            Some(spent) => self.charge_containment(spent),
            None => Ok(()),
        }
    }

    /// Whether sampling `edge` for the current face is charged.
    pub(super) fn repeats(&self, edge: EdgeId) -> bool {
        self.repeated.borrow().contains(&edge)
    }

    fn allowance(&self, base: u64, per_entity: u64) -> u64 {
        let entities = u64::try_from(self.file_entities).unwrap_or(u64::MAX);
        base.saturating_add(per_entity.saturating_mul(entities))
    }

    fn sampling_allowance(&self) -> u64 {
        shrunk(
            self.allowance(SAMPLING_BASE_WORK, SAMPLING_WORK_PER_ENTITY)
                .min(MAX_SAMPLING_WORK),
        )
    }

    fn containment_allowance(&self) -> u64 {
        shrunk(self.allowance(CONTAINMENT_BASE_WORK, CONTAINMENT_WORK_PER_ENTITY))
    }

    pub(super) fn remaining_sampling(&self) -> usize {
        clamped(
            self.sampling_allowance()
                .saturating_sub(self.sampling.get()),
        )
    }

    pub(super) fn charge_sampling(&self, amount: usize) -> Result<(), IoError> {
        charge(
            "STEP face-bound sampling work",
            &self.sampling,
            u64::try_from(amount).unwrap_or(u64::MAX),
            self.sampling_allowance(),
        )
    }

    fn charge_containment(&self, amount: u64) -> Result<(), IoError> {
        charge(
            "STEP face-bound containment work",
            &self.containment,
            amount,
            self.containment_allowance(),
        )
    }

    pub(super) const fn containment(&self) -> ContainmentWork<'_> {
        ContainmentWork { budget: self }
    }
}

/// Unit tests spend an allowance with a small file.
fn shrunk(allowance: u64) -> u64 {
    #[cfg(test)]
    let allowance = allowance / tests::ALLOWANCE_DIVISOR.with(Cell::get);
    allowance
}

/// `count` as the error reports it, in the width of the platform.
fn clamped(count: u64) -> usize {
    usize::try_from(count).unwrap_or(usize::MAX)
}

fn charge(
    resource: &'static str,
    spent: &Cell<u64>,
    amount: u64,
    limit: u64,
) -> Result<(), IoError> {
    spent.set(spent.get().saturating_add(amount));
    if spent.get() > limit {
        return Err(IoError::LimitExceeded {
            resource,
            limit: clamped(limit),
            actual: clamped(spent.get()),
        });
    }
    Ok(())
}

/// Charges the containment work of the current face, which the import's
/// budget pays for only past the former limits.
#[derive(Debug, Clone, Copy)]
pub(super) struct ContainmentWork<'a> {
    budget: &'a FaceBoundBudget,
}

impl ContainmentWork<'_> {
    pub(super) fn charge(self, amount: usize) -> Result<(), IoError> {
        let amount = u64::try_from(amount).unwrap_or(u64::MAX);
        if let Some(spent) = self.budget.uncharged.get() {
            self.budget
                .uncharged
                .set(Some(spent.saturating_add(amount)));
            return Ok(());
        }
        self.budget.charge_containment(amount)
    }
}

/// Boxes sorted by their least `x` under a tree of their greatest, answering
/// which of them reach across a given box in `x`.
///
/// The holes of a plate are mostly apart, so a loop's possible parents are
/// few; naming them this way keeps a face of `n` bounds from comparing all
/// `n²` pairs. Building it sorts once and a query costs `O(k log n)` for `k`
/// answers, whatever the boxes: identical ones do not degrade it.
#[derive(Debug)]
pub(super) struct BoxSweep {
    /// Box indexes by ascending `min.x`.
    order: Vec<usize>,
    /// `min.x` in that order.
    min_x: Vec<f64>,
    /// `max.x` in that order, from `leaves` on, under the greater of each
    /// node's two children.
    max_x: Vec<f64>,
    leaves: usize,
}

impl BoxSweep {
    pub(super) fn new(boxes: &[Aabb2]) -> Self {
        let mut order: Vec<usize> = (0..boxes.len()).collect();
        order.sort_by(|&left, &right| {
            boxes[left]
                .min
                .x()
                .total_cmp(&boxes[right].min.x())
                .then_with(|| left.cmp(&right))
        });
        let leaves = boxes.len().next_power_of_two();
        let mut max_x = vec![f64::NEG_INFINITY; 2 * leaves];
        for (position, &index) in order.iter().enumerate() {
            max_x[leaves + position] = boxes[index].max.x();
        }
        for node in (1..leaves).rev() {
            max_x[node] = max_x[2 * node].max(max_x[2 * node + 1]);
        }
        Self {
            min_x: order.iter().map(|&index| boxes[index].min.x()).collect(),
            order,
            max_x,
            leaves,
        }
    }

    /// Fills `found` with the boxes that span `inner` in `x` within `margin`,
    /// in ascending index order, and returns the nodes visited. Every box
    /// that contains `inner` within `margin` is among them: these are its
    /// two `x` comparisons, on the same expressions.
    pub(super) fn spanning(&self, inner: Aabb2, margin: f64, found: &mut Vec<usize>) -> usize {
        found.clear();
        let candidates = self
            .min_x
            .partition_point(|&min_x| min_x - margin <= inner.min.x());
        let mut visited = 0;
        // A node and the first leaf position and leaf count under it.
        let mut stack = vec![(1usize, 0usize, self.leaves)];
        while let Some((node, first, count)) = stack.pop() {
            visited += 1;
            let reaches = self.max_x[node] + margin >= inner.max.x();
            if first >= candidates || !reaches {
                continue;
            }
            if count == 1 {
                found.push(self.order[first]);
            } else {
                let half = count / 2;
                stack.push((2 * node, first, half));
                stack.push((2 * node + 1, first + half, half));
            }
        }
        found.sort_unstable();
        visited
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]

    use std::fmt::Write as _;

    use remus_math::vec::Point2;

    use super::*;

    thread_local! {
        /// Shrinks both allowances, so a test can spend one with a small file.
        pub(super) static ALLOWANCE_DIVISOR: Cell<u64> = const { Cell::new(1) };
    }

    /// A file with a plane `z = 0` as `#5`, what `data` states up to
    /// `#{last}`, and one sheet of `faces`.
    fn with_shell(data: &str, last: usize, faces: &str) -> String {
        let [shell, model, length, angle, solid, context, shape] =
            [1, 2, 3, 4, 5, 6, 7].map(|k| last + k);
        format!(
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n\
             #1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n\
             #3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5=PLANE('',#4);\n{data}\
             #{shell}=OPEN_SHELL('',({faces}));\n\
             #{model}=SHELL_BASED_SURFACE_MODEL('',(#{shell}));\n\
             #{length}=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
             #{angle}=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
             #{solid}=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n\
             #{context}=(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid})) \
             REPRESENTATION_CONTEXT('',''));\n\
             #{shape}=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{model}),#{context});\n\
             ENDSEC;\nEND-ISO-10303-21;\n"
        )
    }

    /// A sheet whose `faces` faces all list the same `bounds`, over the
    /// entities `data` states up to `#{last}`.
    fn sheet(data: &str, last: usize, bounds: &str, faces: usize) -> String {
        let mut text = data.to_string();
        let mut list = Vec::new();
        for id in last + 1..=last + faces {
            writeln!(text, "#{id}=ADVANCED_FACE('',({bounds}),#5,.T.);").unwrap();
            list.push(format!("#{id}"));
        }
        with_shell(&text, last + faces, &list.join(","))
    }

    /// `count` circles about the origin, each twice as large as the last,
    /// their bounds, and the last entity.
    fn circles(count: usize) -> (String, String, usize) {
        let (mut data, mut bounds, mut id) = (String::new(), String::new(), 5);
        for index in 0..count {
            let radius = 25.0 * f64::from(1u32 << index);
            let [point, vertex, circle, edge, oriented, edge_loop, bound] =
                [1, 2, 3, 4, 5, 6, 7].map(|k| id + k);
            write!(
                data,
                "#{point}=CARTESIAN_POINT('',({radius:?},0.,0.));\n\
                 #{vertex}=VERTEX_POINT('',#{point});\n\
                 #{circle}=CIRCLE('',#4,{radius:?});\n\
                 #{edge}=EDGE_CURVE('',#{vertex},#{vertex},#{circle},.T.);\n\
                 #{oriented}=ORIENTED_EDGE('',*,*,#{edge},.T.);\n\
                 #{edge_loop}=EDGE_LOOP('',(#{oriented}));\n\
                 #{bound}=FACE_BOUND('',#{edge_loop},.T.);\n"
            )
            .unwrap();
            write!(bounds, "{}#{bound}", if index == 0 { "" } else { "," }).unwrap();
            id = bound;
        }
        (data, bounds, id)
    }

    /// What reading `text` is refused for with allowances `divisor` times
    /// smaller.
    fn refusal(text: &str, divisor: u64) -> Option<&'static str> {
        let mut topo = remus_topology::Topology::new();
        ALLOWANCE_DIVISOR.with(|cell| cell.set(divisor));
        let read = super::super::read_step_bodies(text, &mut topo);
        ALLOWANCE_DIVISOR.with(|cell| cell.set(1));
        match read {
            Ok(_) => None,
            Err(IoError::LimitExceeded { resource, .. }) => {
                assert_eq!(topo.num_faces(), 0);
                Some(resource)
            }
            Err(other) => panic!("{other}"),
        }
    }

    /// Every face that lists the same bounds samples them again. The
    /// allowance is the import's, not each face's, and the faces add one
    /// entity each to it.
    #[test]
    fn faces_repeating_the_same_bounds_spend_one_allowance() {
        let (data, bounds, last) = circles(3);
        assert_eq!(refusal(&sheet(&data, last, &bounds, 4), 64), None);
        assert_eq!(
            refusal(&sheet(&data, last, &bounds, 200), 64),
            Some("STEP face-bound sampling work")
        );
    }

    /// `count` separate rings on `z = 0`, each a face with its own two circles
    /// of radii `radius` and `inner`, over the entities up to `#{last}`.
    fn rings(count: usize, radius: f64, inner: f64) -> (String, String, usize) {
        let (mut data, mut faces, mut id) = (String::new(), String::new(), 5);
        for index in 0..count {
            let x = 3.0 * radius * index as f64;
            let mut bounds = Vec::new();
            for r in [radius, inner] {
                let [
                    centre,
                    placement,
                    point,
                    vertex,
                    circle,
                    edge,
                    oriented,
                    edge_loop,
                    bound,
                ] = [1, 2, 3, 4, 5, 6, 7, 8, 9].map(|k| id + k);
                write!(
                    data,
                    "#{centre}=CARTESIAN_POINT('',({x:?},0.,0.));\n\
                     #{placement}=AXIS2_PLACEMENT_3D('',#{centre},#2,#3);\n\
                     #{point}=CARTESIAN_POINT('',({:?},0.,0.));\n\
                     #{vertex}=VERTEX_POINT('',#{point});\n\
                     #{circle}=CIRCLE('',#{placement},{r:?});\n\
                     #{edge}=EDGE_CURVE('',#{vertex},#{vertex},#{circle},.T.);\n\
                     #{oriented}=ORIENTED_EDGE('',*,*,#{edge},.T.);\n\
                     #{edge_loop}=EDGE_LOOP('',(#{oriented}));\n\
                     #{bound}=FACE_BOUND('',#{edge_loop},.T.);\n",
                    x + r
                )
                .unwrap();
                bounds.push(format!("#{bound}"));
                id = bound;
            }
            id += 1;
            writeln!(
                data,
                "#{id}=ADVANCED_FACE('',({}),#5,.T.);",
                bounds.join(",")
            )
            .unwrap();
            write!(faces, "{}#{id}", if index == 0 { "" } else { "," }).unwrap();
        }
        (data, faces, id)
    }

    /// A large file of ordinary faces, each with bounds of its own, spends
    /// neither allowance, however small: only its size makes it costly.
    #[test]
    fn separate_faces_within_the_former_limits_spend_no_allowance() {
        // Wide rings, and rings so thin that every point of the hole is
        // compared with the rim.
        for inner in [20.0, 49.9999] {
            let (data, list, last) = rings(60, 50.0, inner);
            let text = with_shell(&data, last, &list);
            let mut topo = remus_topology::Topology::new();
            ALLOWANCE_DIVISOR.with(|cell| cell.set(1 << 20));
            let read = super::super::read_step_bodies(&text, &mut topo);
            ALLOWANCE_DIVISOR.with(|cell| cell.set(1));
            let sheets = read.unwrap().sheets().to_vec();
            let faces = topo.shell(sheets[0]).unwrap().faces().to_vec();
            assert_eq!(faces.len(), 60);
            let expected = std::f64::consts::PI * inner.mul_add(-inner, 2_500.0);
            for face in faces {
                assert_eq!(topo.face(face).unwrap().inner_wires().len(), 1);
                let area = remus_operations::measure::face_area(&topo, face, 0.05).unwrap();
                assert!(
                    (area - expected).abs() <= 1e-7 * expected,
                    "{inner}: {area}, {expected}"
                );
            }
            // Listed five times over, the same faces repeat their edges.
            let repeated = [list.as_str(); 5].join(",");
            assert_eq!(
                refusal(&with_shell(&data, last, &repeated), 1 << 20),
                Some("STEP face-bound sampling work"),
                "{inner}"
            );
        }
    }

    /// A closed Bezier curve of `degree` about `(x, y)` as one bound, over the
    /// entities up to `#{last}`, and the bound. Its poles are evenly spread on
    /// a circle of `radius`, one turn from the first back to it, so with `w`
    /// the turn from a pole to the next it is `radius (1 - t + t w)^degree`,
    /// close to that circle for a high degree.
    fn bezier_ring([x, y]: [f64; 2], radius: f64, degree: u32, last: usize) -> (String, usize) {
        let step = std::f64::consts::TAU / f64::from(degree);
        let (mut data, mut poles, mut id) = (String::new(), Vec::new(), last);
        for index in 0..=degree {
            id += 1;
            let (sin, cos) = (step * f64::from(index % degree)).sin_cos();
            let (px, py) = (radius.mul_add(cos, x), radius.mul_add(sin, y));
            writeln!(data, "#{id}=CARTESIAN_POINT('',({px:?},{py:?},0.));").unwrap();
            poles.push(format!("#{id}"));
        }
        let start = last + 1;
        let [vertex, curve, edge, oriented, edge_loop, bound] = [1, 2, 3, 4, 5, 6].map(|k| id + k);
        write!(
            data,
            "#{vertex}=VERTEX_POINT('',#{start});\n\
             #{curve}=B_SPLINE_CURVE_WITH_KNOTS('',{degree},({}),.UNSPECIFIED.,.T.,.F.,\
             ({order},{order}),(0.,1.),.UNSPECIFIED.);\n\
             #{edge}=EDGE_CURVE('',#{vertex},#{vertex},#{curve},.T.);\n\
             #{oriented}=ORIENTED_EDGE('',*,*,#{edge},.T.);\n\
             #{edge_loop}=EDGE_LOOP('',(#{oriented}));\n\
             #{bound}=FACE_BOUND('',#{edge_loop},.T.);\n",
            poles.join(","),
            order = degree + 1,
        )
        .unwrap();
        (data, bound)
    }

    /// The area inside a [`bezier_ring`] by Green's theorem: with `c` the
    /// cosine of the turn between poles, the curve sweeps area at the rate
    /// `radius^2 degree sin / 2 (1 - 2 t (1 - t) (1 - c))^(degree - 1)`.
    fn bezier_ring_area(radius: f64, degree: u32) -> f64 {
        let (sin, cos) = (std::f64::consts::TAU / f64::from(degree)).sin_cos();
        let rate = |t: f64| {
            (2.0 * t * (1.0 - t))
                .mul_add(cos - 1.0, 1.0)
                .powf(f64::from(degree - 1))
        };
        let intervals = 1_000;
        let simpson: f64 = (0..=intervals)
            .map(|index| {
                let weight = match index {
                    0 => 1.0,
                    _ if index == intervals => 1.0,
                    _ if index % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                weight * rate(f64::from(index) / f64::from(intervals))
            })
            .sum();
        0.5 * radius * radius * f64::from(degree) * sin * simpson / f64::from(3 * intervals)
    }

    /// `count` separate washers whose rim and hole are [`bezier_ring`]s of
    /// `degree`, their faces, and the last entity.
    fn bezier_washers(count: usize, radii: [f64; 2], degree: u32) -> (String, String, usize) {
        let (mut data, mut faces, mut last) = (String::new(), Vec::new(), 5);
        for index in 0..count {
            let x = 3.0 * radii[0] * index as f64;
            let bounds = radii.map(|radius| {
                let (text, bound) = bezier_ring([x, 0.0], radius, degree, last);
                data.push_str(&text);
                last = bound;
                bound
            });
            last += 1;
            let [rim, hole] = bounds;
            writeln!(data, "#{last}=ADVANCED_FACE('',(#{rim},#{hole}),#5,.T.);").unwrap();
            faces.push(format!("#{last}"));
        }
        (data, faces.join(","), last)
    }

    /// A curve of high degree costs what it did before there was an import
    /// allowance: a face within the former limits is not charged for it.
    #[test]
    fn high_degree_edges_within_the_former_limits_spend_no_allowance() {
        let radii = [5.0, 2.0];
        for degree in [3, 31, 127] {
            let (data, list, last) = bezier_washers(12, radii, degree);
            let text = with_shell(&data, last, &list);
            let mut topo = remus_topology::Topology::new();
            ALLOWANCE_DIVISOR.with(|cell| cell.set(1 << 20));
            let read = super::super::read_step_bodies(&text, &mut topo);
            ALLOWANCE_DIVISOR.with(|cell| cell.set(1));
            let sheets = read.unwrap().sheets().to_vec();
            let faces = topo.shell(sheets[0]).unwrap().faces().to_vec();
            assert_eq!(faces.len(), 12);
            let [rim, hole] = radii.map(|radius| bezier_ring_area(radius, degree));
            for face in faces {
                assert_eq!(topo.face(face).unwrap().inner_wires().len(), 1);
                let area = remus_operations::measure::face_area(&topo, face, 1e-4).unwrap();
                // The kernel reads a high-degree boundary as chords.
                assert!(
                    (area - (rim - hole)).abs() <= 1e-3 * rim,
                    "{degree}: {area}, {}",
                    rim - hole
                );
            }
            let repeated = [list.as_str(); 3].join(",");
            assert_eq!(
                refusal(&with_shell(&data, last, &repeated), 1 << 20),
                Some("STEP face-bound sampling work"),
                "{degree}"
            );
        }
    }

    /// Past the former limits a face pays for the degree of its curves too,
    /// whether its bounds or its samples take it there. Up to degree 15 it
    /// pays for containment alone, which here takes less of its allowance.
    #[test]
    fn high_degree_edges_past_the_former_limits_are_charged() {
        let sampling = Some("STEP face-bound sampling work");
        let containment = Some("STEP face-bound containment work");
        let plate = |holes: usize, radius: f64, degree: u32, keyword: &str| {
            let (mut data, mut last) = (String::new(), 5);
            let mut bounds = Vec::new();
            for index in 0..holes {
                let place = |k: usize| 2.2 * radius * (k as f64 - 5.5);
                let centre = [place(index % 12), place(index / 12)];
                let (text, bound) = bezier_ring(centre, radius, degree, last);
                data.push_str(&text);
                bounds.push(format!("#{bound}"));
                last = bound;
            }
            let (text, bound) = bezier_ring([0.0; 2], 45.0 * radius, 7, last);
            data.push_str(&text.replace("FACE_BOUND", keyword));
            bounds.push(format!("#{bound}"));
            sheet(&data, bound, &bounds.join(","), 1)
        };
        for (degree, refused) in [(15, containment), (63, sampling)] {
            let many_bounds = plate(128, 1.0, degree, "FACE_BOUND");
            assert_eq!(refusal(&many_bounds, 1 << 20), refused, "{degree}");
        }
        for keyword in ["FACE_BOUND", "FACE_OUTER_BOUND"] {
            for (degree, refused) in [(15, None), (31, sampling)] {
                let many_samples = plate(80, 5.0, degree, keyword);
                let label = format!("{keyword}, {degree}");
                assert_eq!(refusal(&many_samples, 1), None, "{label}");
                assert_eq!(refusal(&many_samples, 64), refused, "{label}");
            }
        }
    }

    /// `count` squares about the origin, each around the last.
    fn squares(count: usize) -> (String, String, usize) {
        let (mut data, mut bounds, mut id) = (String::new(), String::new(), 5);
        for index in 0..count {
            let half = 1.0 + index as f64;
            let corners = [[-half, -half], [half, -half], [half, half], [-half, half]];
            let along = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
            let vertex = |corner: usize| id + 8 * (corner % 4) + 2;
            let mut uses = Vec::new();
            for corner in 0..4 {
                let first = id + 8 * corner;
                let [point, own, direction, vector, line, edge, oriented] =
                    [1, 2, 3, 4, 5, 6, 7].map(|k| first + k);
                let ([x, y], [dx, dy]) = (corners[corner], along[corner]);
                let next = vertex(corner + 1);
                write!(
                    data,
                    "#{point}=CARTESIAN_POINT('',({x:?},{y:?},0.));\n\
                     #{own}=VERTEX_POINT('',#{point});\n\
                     #{direction}=DIRECTION('',({dx:?},{dy:?},0.));\n\
                     #{vector}=VECTOR('',#{direction},1.);\n\
                     #{line}=LINE('',#{point},#{vector});\n\
                     #{edge}=EDGE_CURVE('',#{own},#{next},#{line},.T.);\n\
                     #{oriented}=ORIENTED_EDGE('',*,*,#{edge},.T.);\n"
                )
                .unwrap();
                uses.push(format!("#{oriented}"));
            }
            let (edge_loop, bound) = (id + 33, id + 34);
            write!(
                data,
                "#{edge_loop}=EDGE_LOOP('',({}));\n#{bound}=FACE_BOUND('',#{edge_loop},.T.);\n",
                uses.join(",")
            )
            .unwrap();
            write!(bounds, "{}#{bound}", if index == 0 { "" } else { "," }).unwrap();
            id = bound;
        }
        (data, bounds, id)
    }

    /// Loops nested in one another are each compared with every other, which
    /// grows with the square of the file where the allowance does not.
    #[test]
    fn loops_nested_in_one_another_meet_the_containment_allowance() {
        let read = |count: usize| {
            let (data, bounds, last) = squares(count);
            refusal(&sheet(&data, last, &bounds, 1), 256)
        };
        assert_eq!(read(100), None);
        assert_eq!(read(500), Some("STEP face-bound containment work"));
    }

    fn aabb(x0: f64, y0: f64, x1: f64, y1: f64) -> Aabb2 {
        Aabb2 {
            min: Point2::new(x0, y0),
            max: Point2::new(x1, y1),
        }
    }

    fn scanned(boxes: &[Aabb2], inner: Aabb2, margin: f64) -> Vec<usize> {
        (0..boxes.len())
            .filter(|&index| {
                boxes[index].min.x() - margin <= inner.min.x()
                    && boxes[index].max.x() + margin >= inner.max.x()
            })
            .collect()
    }

    #[test]
    fn sweep_names_exactly_the_boxes_a_scan_finds() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut found = Vec::new();
        let mut answers = 0;
        for count in [1, 2, 3, 7, 8, 9, 65, 300] {
            for grid in [false, true] {
                let mut boxes = vec![aabb(-1.0, -1.0, 101.0, 101.0)];
                while boxes.len() < count {
                    let (mut x, y) = (100.0 * next(), 100.0 * next());
                    if grid {
                        // Columns of equal boxes tie on both sides.
                        x = (x / 10.0).floor() * 10.0;
                    }
                    let size = if grid { 4.0 } else { 20.0 * next() };
                    boxes.push(aabb(x, y, x + size, y + size));
                }
                let sweep = BoxSweep::new(&boxes);
                for margin in [0.0, 1e-4, 3.0] {
                    for &inner in &boxes {
                        sweep.spanning(inner, margin, &mut found);
                        assert_eq!(found, scanned(&boxes, inner, margin));
                        answers += found.len();
                    }
                }
            }
        }
        assert!(answers > 1_000);
    }

    #[test]
    fn sweep_work_follows_the_answers_not_the_boxes() {
        let side = 100;
        let mut boxes = vec![aabb(-1.0, -1.0, 1_001.0, 1_001.0)];
        for column in 0..side {
            for row in 0..side {
                let (x, y) = (f64::from(column) * 10.0, f64::from(row) * 10.0);
                boxes.push(aabb(x, y, x + 5.0, y + 5.0));
            }
        }
        let sweep = BoxSweep::new(&boxes);
        let mut found = Vec::new();
        let visited: usize = boxes
            .iter()
            .map(|&inner| sweep.spanning(inner, 1e-4, &mut found))
            .sum();
        // A hole's column and the outline: 101 answers of 10,001 boxes.
        assert!(visited < boxes.len() * 101 * 4, "{visited}");
        // Equal boxes all answer, and nothing more than the tree is walked.
        let equal = vec![aabb(0.0, 0.0, 1.0, 1.0); 5_000];
        let sweep = BoxSweep::new(&equal);
        assert!(sweep.spanning(equal[0], 0.0, &mut found) < 4 * equal.len());
        assert_eq!(found.len(), equal.len());
        assert!(BoxSweep::new(&[]).spanning(equal[0], 0.0, &mut found) <= 1);
        assert!(found.is_empty());
    }

    #[test]
    fn only_repeated_edges_and_faces_past_the_former_limits_are_charged() {
        let mut topo = remus_topology::Topology::new();
        let vertex = topo.add_vertex(remus_topology::vertex::Vertex::new(
            remus_math::vec::Point3::new(0.0, 0.0, 0.0),
            1e-7,
        ));
        let mut edge = || {
            topo.add_edge(remus_topology::edge::Edge::new(
                vertex,
                vertex,
                remus_topology::edge::EdgeCurve::Line,
            ))
        };
        let (first, second) = (edge(), edge());
        let mut budget = FaceBoundBudget::new(10);
        let limit = budget.containment_allowance();

        // Two uses are free, and the containment work of a small face is too.
        budget.begin_root();
        for _ in 0..2 {
            budget.begin_face(128, [(7, first), (8, second)]);
            assert!(!budget.repeats(first) && !budget.is_past_fixed_limits());
            budget.containment().charge(usize::MAX).unwrap();
        }
        assert_eq!(budget.containment.get(), 0);

        // Building the root again does not count as the file's repetition.
        budget.rewind_root();
        for _ in 0..2 {
            budget.begin_face(1, [(7, first)]);
            assert!(!budget.repeats(first));
        }
        budget.begin_root();
        budget.begin_face(1, [(7, first), (8, second)]);
        assert!(budget.repeats(first) && !budget.repeats(second));
        budget.containment().charge(5).unwrap();
        assert_eq!(budget.containment.get(), 5);

        // A face found to exceed the limits pays for what it did before.
        budget.begin_face(1, [(8, second)]);
        budget.containment().charge(3).unwrap();
        assert_eq!(budget.containment.get(), 5);
        budget.exceed_fixed_limits().unwrap();
        assert!(budget.is_past_fixed_limits());
        assert_eq!(budget.containment.get(), 8);
        budget.begin_face(129, []);
        assert!(budget.is_past_fixed_limits());
        assert!(budget.containment().charge(clamped(limit)).is_err());
    }

    #[test]
    fn allowances_grow_with_the_file() {
        let small = FaceBoundBudget::new(10);
        assert_eq!(small.max_bounds_per_face(), MIN_FACE_BOUND_ALLOWANCE);
        assert_eq!(FaceBoundBudget::new(9_000).max_bounds_per_face(), 3_000);
        assert_eq!(small.max_bound_edges_per_face(), FIXED_FACE_BOUND_SAMPLES);
        assert_eq!(
            FaceBoundBudget::new(90_000).max_bound_edges_per_face(),
            90_000
        );

        let allowance = small.remaining_sampling();
        assert_eq!(
            allowance as u64,
            SAMPLING_BASE_WORK + 10 * SAMPLING_WORK_PER_ENTITY
        );
        small.charge_sampling(allowance).unwrap();
        assert_eq!(small.remaining_sampling(), 0);
        let error = small.charge_sampling(1).unwrap_err();
        assert!(matches!(
            error,
            IoError::LimitExceeded { actual, limit, .. } if actual == limit + 1
        ));

        let limit = small.containment_allowance();
        assert_eq!(
            limit,
            CONTAINMENT_BASE_WORK + 10 * CONTAINMENT_WORK_PER_ENTITY
        );
        let work = small.containment();
        work.charge(clamped(limit)).unwrap();
        assert!(work.charge(1).is_err());
        // Every meter of an import draws on the one allowance.
        assert!(small.containment().charge(0).is_err());
        assert!(small.containment().charge(usize::MAX).is_err());

        // Counts pass 32 bits, the width of `usize` in the browser module.
        let huge = FaceBoundBudget::new(3_000_000);
        assert_eq!(huge.remaining_sampling() as u64, MAX_SAMPLING_WORK);
        assert!(huge.containment_allowance() > u64::from(u32::MAX));
        // The most entities `usize` can count: 2^64 - 1 of them saturate the
        // allowance, 2^32 - 1 leave it far from overflowing.
        let most = u128::try_from(usize::MAX).unwrap();
        let expected =
            u128::from(CONTAINMENT_BASE_WORK) + u128::from(CONTAINMENT_WORK_PER_ENTITY) * most;
        assert_eq!(
            u128::from(FaceBoundBudget::new(usize::MAX).containment_allowance()),
            expected.min(u128::from(u64::MAX))
        );
    }
}
