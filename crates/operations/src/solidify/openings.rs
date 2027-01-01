//! The openings left in joined faces, and flat covers for them.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::TopologyError;
use remus_topology::builder::wire_plane;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::FaceSurface;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use super::CloseRefusal;
use super::fill::{MAX_CORNERS, corners, fill};
use super::soup::{LINEAR, Patch, Soup, Strand, Use, foot};
use crate::validate::{InnerLoopNesting, wire_loop_nesting_report};

/// A closed loop of edges that bound one face each, head to tail.
pub(super) type Opening = Vec<(usize, bool)>;

/// Every opening, or `None` where the open edges do not form loops. Sheets
/// that lie in one plane have none: their outline is no opening.
///
/// Where several meet at a corner, each edge is followed by one that runs on
/// against its face, and a loop ends as soon as it comes back to a corner.
pub(super) fn openings(soup: &Soup, components: &[Vec<usize>]) -> Option<Vec<Opening>> {
    let counts = soup.counts();
    // An opening runs against the faces round it.
    let mut runs = vec![None; soup.strands.len()];
    for &patch in components
        .iter()
        .filter(|members| !is_flat(soup, members))
        .flatten()
    {
        let patch = &soup.patches[patch];
        for used in patch.loops.iter().flatten() {
            if counts[used.strand] == 1 {
                runs[used.strand] = Some(used.forward == patch.reversed);
            }
        }
    }
    let ends = |strand: usize, forward: bool| {
        let [start, end] = soup.strands[strand].ends;
        if forward { (start, end) } else { (end, start) }
    };
    let mut at: DetHashMap<usize, Meeting> = DetHashMap::default();
    for (strand, run) in runs.iter().enumerate() {
        if let &Some(run) = run {
            let (start, end) = ends(strand, run);
            at.entry(start).or_default().leaving.push(strand);
            at.entry(start).or_default().add(strand);
            if end != start {
                at.entry(end).or_default().add(strand);
            }
        }
    }
    let mut used = vec![false; soup.strands.len()];
    let mut openings = Vec::new();
    for first in 0..runs.len() {
        let Some(mut run) = runs[first].filter(|_| !used[first]) else {
            continue;
        };
        let mut strand = first;
        let mut path: Opening = Vec::new();
        // Where in the path each corner is left.
        let mut left: DetHashMap<usize, usize> = DetHashMap::default();
        loop {
            used[strand] = true;
            let (tail, head) = ends(strand, run);
            left.insert(tail, path.len());
            path.push((strand, run));
            for corner in [Some(tail), Some(head).filter(|&head| head != tail)] {
                if let Some(meeting) = corner.and_then(|corner| at.get_mut(&corner)) {
                    meeting.unused -= 1;
                }
            }
            if let Some(&start) = left.get(&head) {
                let opening = path.split_off(start);
                for &(strand, run) in &opening {
                    left.remove(&ends(strand, run).0);
                }
                openings.push(opening);
                if path.is_empty() {
                    break;
                }
            }
            strand = at.get_mut(&head)?.onward(&used)?;
            run = ends(strand, true).0 == head;
        }
    }
    Some(openings)
}

/// The open edges at a corner.
///
/// Edges are only ever used up, so each list is gone through once, however
/// often the corner is passed.
#[derive(Debug, Default)]
struct Meeting {
    all: Vec<usize>,
    /// Those that run on from here against their face.
    leaving: Vec<usize>,
    unused: usize,
    /// How many of each list are used up from its start.
    passed: [usize; 2],
}

impl Meeting {
    fn add(&mut self, strand: usize) {
        self.all.push(strand);
        self.unused += 1;
    }

    /// The edge that follows one that ends here: the first that runs on
    /// against its face. Faces of different pieces may run either way, so
    /// with one edge to follow its own direction does not matter.
    fn onward(&mut self, used: &[bool]) -> Option<usize> {
        let [leaving, all] = &mut self.passed;
        let next = |list: &[usize], passed: &mut usize| {
            while list.get(*passed).is_some_and(|&strand| used[strand]) {
                *passed += 1;
            }
            list.get(*passed).copied()
        };
        next(&self.leaving, leaving)
            .or_else(|| (self.unused == 1).then(|| next(&self.all, all)).flatten())
    }
}

/// Whether all faces of a component lie in one plane.
fn is_flat(soup: &Soup, members: &[usize]) -> bool {
    let plane = &soup.patches[members[0]].surface;
    members.iter().all(|&member| {
        let patch = &soup.patches[member];
        patch.surface.is_planar()
            && patch.loops.iter().flatten().all(|used| {
                let strand = &soup.strands[used.strand];
                [0.0, 0.3, 0.6].iter().all(|&fraction| {
                    let point = soup.at(used.strand, fraction);
                    let reach = strand.tolerance.unwrap_or(LINEAR).max(LINEAR);
                    foot(plane, point).is_some_and(|(on, _)| (on - point).length() <= reach)
                })
            })
    })
}

/// Cover every opening: flat ones with their plane, those that lie in one
/// plane within each other together, and any other with a surface through its
/// edges. Returns how many faces that took, and how many of them are curved.
pub(super) fn cover(
    soup: &mut Soup,
    openings: Vec<Opening>,
) -> Result<(usize, usize), CloseRefusal> {
    let mut flat: Vec<Flat> = Vec::new();
    let mut curved = Vec::new();
    for opening in openings {
        if let Some(plane) = plane(soup, &opening)? {
            flat.push(Flat::new(opening, plane));
        } else if let Some(parts) = flat_parts(soup, &opening) {
            for part in parts {
                if let Some(plane) = plane(soup, &part)? {
                    flat.push(Flat::new(part, plane));
                }
            }
        } else {
            curved.push(opening);
        }
    }
    let flat = flat_covers(soup, &flat)?;
    let counts = (flat.len() + curved.len(), curved.len());
    soup.patches.extend(flat);
    for opening in curved {
        let patch = fill(soup, opening)?;
        soup.patches.push(patch);
    }
    Ok(counts)
}

/// How many of the pieces the faces make up have an opening.
pub(super) fn open_pieces(soup: &Soup, components: &[Vec<usize>]) -> usize {
    let counts = soup.counts();
    let is_open = |members: &[usize]| {
        members
            .iter()
            .flat_map(|&member| soup.patches[member].loops.iter().flatten())
            .any(|used| counts[used.strand] == 1)
    };
    components
        .iter()
        .filter(|members| is_open(members) && !is_flat(soup, members))
        .count()
}

/// An opening that lies in a plane, which it runs round counter-clockwise.
struct Flat {
    opening: Opening,
    normal: Vec3,
    d: f64,
}

impl Flat {
    const fn new(opening: Opening, (normal, d): (Vec3, f64)) -> Self {
        Self { opening, normal, d }
    }

    /// Whether `other` lies in the plane of this one.
    fn is_level_with(&self, soup: &Soup, other: &Self) -> bool {
        let surface = FaceSurface::Plane {
            normal: self.normal,
            d: self.d,
        };
        let reach = (self.opening.iter().chain(&other.opening))
            .filter_map(|&(strand, _)| soup.strands[strand].tolerance)
            .fold(LINEAR, f64::max);
        other.opening.iter().all(|&(strand, _)| {
            [0.0, 0.3, 0.6, 1.0].iter().all(|&fraction| {
                let point = soup.at(strand, fraction);
                foot(&surface, point).is_some_and(|(on, _)| (on - point).length() <= reach)
            })
        })
    }
}

/// An opening with too many corners for one surface as flat ones along
/// straight new edges between its corners, as two missing sides of a box
/// have one. `None` where that does not work out.
fn flat_parts(soup: &mut Soup, opening: &Opening) -> Option<Vec<Opening>> {
    let corners = corners(soup, opening);
    if !(5..=MAX_CORNERS).contains(&corners.len()) {
        return None;
    }
    let strands = soup.strands.len();
    let mut rest = opening.clone();
    let mut parts = Vec::new();
    while let Some((part, others)) = cut_flat(soup, &rest) {
        parts.push(part);
        if matches!(plane(soup, &others), Ok(Some(_))) {
            parts.push(others);
            return Some(parts);
        }
        rest = others;
    }
    soup.strands.truncate(strands);
    None
}

/// The flat part of `opening` with the shortest straight edge to the rest,
/// and that.
fn cut_flat(soup: &mut Soup, opening: &Opening) -> Option<(Opening, Opening)> {
    let corners = corners(soup, opening);
    let start_of = |soup: &Soup, index: usize| {
        let (strand, forward) = opening[index];
        soup.strands[strand].ends[usize::from(!forward)]
    };
    let mut cuts: Vec<(f64, usize, usize)> = Vec::new();
    for (place, &a) in corners.iter().enumerate() {
        for &b in &corners[place + 1..] {
            if b - a < 2 || a + opening.len() - b < 2 {
                continue;
            }
            let [from, to] = [a, b].map(|at| soup.corners[start_of(soup, at)].point);
            cuts.push(((to - from).length(), a, b));
        }
    }
    cuts.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    for (_, a, b) in cuts {
        let strand = soup.strands.len();
        soup.strands.push(Strand {
            curve: EdgeCurve::Line,
            trim: (0.0, 1.0),
            ends: [start_of(soup, a), start_of(soup, b)],
            tolerance: None,
            untouched: false,
        });
        let mut inner = opening[a..b].to_vec();
        inner.push((strand, false));
        let mut outer = opening[b..].to_vec();
        outer.extend(&opening[..a]);
        outer.push((strand, true));
        for (part, others) in [(&inner, &outer), (&outer, &inner)] {
            if matches!(plane(soup, part), Ok(Some(_))) {
                return Some((part.clone(), others.clone()));
            }
        }
        soup.strands.pop();
    }
    None
}

/// The plane of an opening, if it has one.
fn plane(soup: &Soup, opening: &Opening) -> Result<Option<(Vec3, f64)>, CloseRefusal> {
    let mut scratch = Topology::new();
    let wire = wire(soup, opening, &mut scratch)?;
    match wire_plane(&scratch, wire) {
        Ok(plane) => Ok(Some(plane)),
        Err(TopologyError::NotPlanar) => Ok(None),
        // Two edges on one another, or a loop about nothing.
        Err(error) => Err(CloseRefusal::OpeningNotCovered {
            reason: error.to_string(),
        }),
    }
}

/// An opening as a wire of its own.
fn wire(soup: &Soup, opening: &Opening, scratch: &mut Topology) -> Result<WireId, CloseRefusal> {
    let mut corners = DetHashMap::default();
    let mut edges = Vec::with_capacity(opening.len());
    for &(strand, forward) in opening {
        let strand = &soup.strands[strand];
        let [start, end] = strand.ends.map(|corner| {
            *corners.entry(corner).or_insert_with(|| {
                let corner = soup.corners[corner];
                scratch.add_vertex(Vertex::new(corner.point, corner.tolerance))
            })
        });
        let mut edge = Edge::with_tolerance(start, end, strand.curve.clone(), strand.tolerance);
        if !matches!(strand.curve, EdgeCurve::Line) {
            edge.set_trim(Some(strand.trim));
        }
        edges.push(OrientedEdge::new(scratch.add_edge(edge), forward));
    }
    let wire = Wire::new(edges, true).map_err(crate::OperationsError::Topology)?;
    Ok(scratch.add_wire(wire))
}

/// Faces between the flat openings: one that lies within an odd number of
/// others of its plane bounds the inner side of the face round it, as the
/// bore of a pipe's end does.
fn flat_covers(soup: &Soup, flat: &[Flat]) -> Result<Vec<Patch>, CloseRefusal> {
    let mut levels: Vec<Vec<&Flat>> = Vec::new();
    for opening in flat {
        let level = levels
            .iter_mut()
            .find(|level| level[0].is_level_with(soup, opening));
        match level {
            Some(level) => level.push(opening),
            None => levels.push(vec![opening]),
        }
    }
    let mut covers = Vec::new();
    for level in levels {
        let parents = parents(soup, &level)?;
        let depth = |mut index: usize| {
            let mut depth = 0;
            while let Some(parent) = parents[index] {
                index = parent;
                depth += 1;
            }
            depth
        };
        for (index, outer) in level.iter().enumerate() {
            if depth(index) % 2 == 1 {
                continue;
            }
            let mut loops = vec![uses(&outer.opening, false)];
            for (hole, parent) in parents.iter().enumerate() {
                if *parent == Some(index) {
                    let turns_alike = level[hole].normal.dot(outer.normal) > 0.0;
                    loops.push(uses(&level[hole].opening, turns_alike));
                }
            }
            covers.push(Patch {
                surface: FaceSurface::Plane {
                    normal: outer.normal,
                    d: outer.d,
                },
                reversed: false,
                loops,
                source: None,
            });
        }
    }
    Ok(covers)
}

/// The opening right round each one of a plane.
fn parents(soup: &Soup, level: &[&Flat]) -> Result<Vec<Option<usize>>, CloseRefusal> {
    let mut scratch = Topology::new();
    let wires = level
        .iter()
        .map(|flat| wire(soup, &flat.opening, &mut scratch))
        .collect::<Result<Vec<_>, _>>()?;
    let report = wire_loop_nesting_report(&scratch, &wires, level[0].normal);
    match report.nesting {
        InnerLoopNesting::Nested(_) => report.parents.ok_or("their nesting is not known"),
        // Openings that touch each have their own face. Those that cross do
        // too, which then run through one another.
        InnerLoopNesting::Flat | InnerLoopNesting::Invalid => Ok(vec![None; level.len()]),
        InnerLoopNesting::Undecided(_) => {
            Err("whether one lies within another of its plane is not certain")
        }
    }
    .map_err(|reason| CloseRefusal::OpeningNotCovered {
        reason: reason.into(),
    })
}

fn uses(opening: &Opening, against: bool) -> Vec<Use> {
    let mut uses: Vec<Use> = opening
        .iter()
        .map(|&(strand, forward)| Use {
            strand,
            forward: forward != against,
            image: None,
        })
        .collect();
    if against {
        uses.reverse();
    }
    uses
}
