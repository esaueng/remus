//! What classifying a face's bounds may cost, and the index that keeps the
//! number of loop pairs it reads small.
//!
//! Assigning an `ADVANCED_FACE`'s bounds their outer and inner roles samples
//! every bound edge and tests loops for containment. Both costs are driven by
//! the file, so both are charged, but against allowances that grow with it:
//! a board with hundreds of holes is an ordinary part, and what it costs to
//! read is proportional to what its file states.
//!
//! - **Work** is charged to one [`FaceBoundBudget`] per import, as it is
//!   done: a point sampled, or an edge or box a containment query visits. The
//!   allowance is a base plus a fixed amount per entity the file states, up to
//!   a ceiling. Entities *built* from the file do not add to it: a hostile
//!   file builds many faces from few entities by listing the same bounds in
//!   each, where an ordinary one states a face's bounds once.
//! - **Memory** is what the loops of the face being read hold, bounded by
//!   [`MAX_FACE_BOUND_SAMPLES`] whatever the file states.

use std::cell::Cell;

use remus_math::aabb::Aabb2;

use crate::IoError;
use crate::limits::ensure_limit;

/// Bounds any `ADVANCED_FACE` may list, however short its file.
pub(super) const MIN_FACE_BOUND_ALLOWANCE: usize = 128;

/// Entities a bound takes: the bound, its loop and one oriented edge. A face
/// listing more bounds than a third of its file's entities repeats some.
const ENTITIES_PER_BOUND: usize = 3;

/// Points all bounds of one face may be sampled at: the loops are held
/// together while they are compared, at up to about 60 bytes a point with
/// their indexes.
pub(super) const MAX_FACE_BOUND_SAMPLES: usize = 1 << 23;

/// Sampling and containment allowances of the reader before they grew with
/// the file. A face within them is still classified exactly as it was then:
/// see `StepBuilder::sample_generic_planar_bounds`.
pub(super) const FIXED_FACE_BOUND_SAMPLES: usize = 32_768;
pub(super) const FIXED_FACE_BOUND_CONTAINMENT_WORK: usize = 8_000_000;

/// Sampling work an import may spend: a base plus an amount per entity, up to
/// a ceiling. One unit is one point sampled on a line, a conic or a low-degree
/// spline, about 0.2 microseconds with what is then done with it.
///
/// A hole states at least nine entities (circle, placement, vertex, edge, and
/// a loop and bound on each of two faces) and takes 512 points at a radius of
/// 5 mm, and 8,192 at most, on each face: under 2,048 an entity at any size.
/// Real parts take under 100.
const SAMPLING_BASE_WORK: usize = 1 << 23;
const SAMPLING_WORK_PER_ENTITY: usize = 1 << 11;
const MAX_SAMPLING_WORK: usize = 1 << 26;

/// Containment work an import may spend: a base plus an amount per entity, up
/// to a ceiling. One unit is one polygon edge or one box visited, a few
/// nanoseconds.
///
/// Ten thousand holes in one plate take 40 an entity. Loops nested in one
/// another, or tall combs the winding index cannot separate, take work that
/// grows with the square of the file, and meet this allowance.
const CONTAINMENT_BASE_WORK: usize = 1 << 26;
const CONTAINMENT_WORK_PER_ENTITY: usize = 1 << 11;
const MAX_CONTAINMENT_WORK: usize = 1 << 29;

/// Work one import has spent classifying face bounds.
#[derive(Debug)]
pub(super) struct FaceBoundBudget {
    file_entities: usize,
    sampling: Cell<usize>,
    containment: Cell<usize>,
}

impl FaceBoundBudget {
    /// The budget of a file that states `file_entities` entities.
    pub(super) const fn new(file_entities: usize) -> Self {
        Self {
            file_entities,
            sampling: Cell::new(0),
            containment: Cell::new(0),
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

    fn allowance(&self, base: usize, per_entity: usize, ceiling: usize) -> usize {
        let allowance = base
            .saturating_add(per_entity.saturating_mul(self.file_entities))
            .min(ceiling);
        #[cfg(test)]
        let allowance = allowance / tests::ALLOWANCE_DIVISOR.with(Cell::get);
        allowance
    }

    fn sampling_allowance(&self) -> usize {
        self.allowance(
            SAMPLING_BASE_WORK,
            SAMPLING_WORK_PER_ENTITY,
            MAX_SAMPLING_WORK,
        )
    }

    pub(super) fn remaining_sampling(&self) -> usize {
        self.sampling_allowance()
            .saturating_sub(self.sampling.get())
    }

    pub(super) fn charge_sampling(&self, amount: usize) -> Result<(), IoError> {
        self.sampling
            .set(self.sampling.get().saturating_add(amount));
        ensure_limit(
            "STEP face-bound sampling work",
            self.sampling.get(),
            self.sampling_allowance(),
        )
    }

    pub(super) fn containment(&self) -> ContainmentWork<'_> {
        ContainmentWork {
            spent: &self.containment,
            limit: self.allowance(
                CONTAINMENT_BASE_WORK,
                CONTAINMENT_WORK_PER_ENTITY,
                MAX_CONTAINMENT_WORK,
            ),
        }
    }
}

/// Charges containment work to the import's budget.
#[derive(Debug, Clone, Copy)]
pub(super) struct ContainmentWork<'a> {
    spent: &'a Cell<usize>,
    limit: usize,
}

impl ContainmentWork<'_> {
    pub(super) fn charge(&self, amount: usize) -> Result<(), IoError> {
        self.spent.set(self.spent.get().saturating_add(amount));
        ensure_limit(
            "STEP face-bound containment work",
            self.spent.get(),
            self.limit,
        )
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
        pub(super) static ALLOWANCE_DIVISOR: Cell<usize> = const { Cell::new(1) };
    }

    /// A sheet whose `faces` faces all list the same `bounds`, over the
    /// entities `data` states up to `#{last}`, with a plane `z = 0` as `#5`.
    fn sheet(data: &str, last: usize, bounds: &str, faces: usize) -> String {
        let mut text = format!(
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n\
             #1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n\
             #3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5=PLANE('',#4);\n{data}"
        );
        let mut list = String::new();
        for face in 1..=faces {
            let id = last + face;
            writeln!(text, "#{id}=ADVANCED_FACE('',({bounds}),#5,.T.);").unwrap();
            write!(list, "{}#{id}", if face == 1 { "" } else { "," }).unwrap();
        }
        let id = last + faces;
        let [shell, model, length, angle, solid, context, shape] =
            [1, 2, 3, 4, 5, 6, 7].map(|k| id + k);
        write!(
            text,
            "#{shell}=OPEN_SHELL('',({list}));\n\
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
        .unwrap();
        text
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
    fn refusal(text: &str, divisor: usize) -> Option<&'static str> {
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
    fn allowances_grow_with_the_file_up_to_a_ceiling() {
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
            allowance,
            SAMPLING_BASE_WORK + 10 * SAMPLING_WORK_PER_ENTITY
        );
        small.charge_sampling(allowance).unwrap();
        assert_eq!(small.remaining_sampling(), 0);
        let error = small.charge_sampling(1).unwrap_err();
        assert!(matches!(
            error,
            IoError::LimitExceeded { actual, limit, .. } if actual == limit + 1
        ));

        let work = small.containment();
        assert_eq!(
            work.limit,
            CONTAINMENT_BASE_WORK + 10 * CONTAINMENT_WORK_PER_ENTITY
        );
        work.charge(work.limit).unwrap();
        assert!(work.charge(1).is_err());
        // Every meter of an import draws on the one allowance.
        assert!(small.containment().charge(0).is_err());
        assert!(small.containment().charge(usize::MAX).is_err());

        let huge = FaceBoundBudget::new(usize::MAX);
        assert_eq!(huge.remaining_sampling(), MAX_SAMPLING_WORK);
        assert_eq!(huge.containment().limit, MAX_CONTAINMENT_WORK);
    }
}
