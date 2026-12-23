//! Exact G2 setback. The section and patch proof is in docs/design/fillet-setback-g2.md.

use super::{
    BTreeMap, BoundaryCurveOverride, Corner, EdgeCurve, EdgeId, FaceSpec, FaceSurface, Model,
    NurbsSurface, OperationsError, Point3, SolidId, Topology, Vec3, boundary, clearance, patch,
    prism, selection,
};
use crate::fillet::conic::{equal_area::SQUARE_CENTER as CENTER, equal_area_g2, g2_section};
use remus_math::compact_sort::CompactSort;

#[cfg(test)]
mod tests;

fn unsupported(reason: &str) -> OperationsError {
    OperationsError::Unsupported {
        operation: "fillet_setback_g2",
        reason: reason.into(),
    }
}

/// Round edges with the equal-area G² section and close each selected
/// triple with a symmetric curvature-continuous setback patch.
///
/// # Errors
///
/// Requires finite `setback > radius > 0` and a nonempty selection. With
/// triples, accepts rectangular prisms with disjoint trims and no two-way
/// mitres. Without triples, accepts parallel generators supported
/// by [`crate::fillet::fillet_g2`]. Stored control points must resolve the
/// target curvature. A placement that loses this precision can return
/// [`OperationsError::Unsupported`]. Errors preserve all live topology.
pub fn fillet_setback_g2(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    setback: f64,
) -> Result<SolidId, OperationsError> {
    let (all, triple) = selection(topo, solid, edges, radius, setback)?;
    if !triple {
        return equal_area_g2(topo, solid, edges, radius);
    }
    let corners = prism(topo, solid, &all, edges)?;
    clearance(&corners, radius, setback)?;
    let mut model = Model::default();
    let mut pending = BTreeMap::new();
    for c in &corners {
        model.g2_corner(c, radius, setback, &mut pending)?;
    }
    if !pending.is_empty() {
        return Err(unsupported("unpaired stripe"));
    }
    crate::blend_ops::preview_checks::transaction(topo, |topo| model.assemble(topo, solid))
}

struct End {
    apex: Point3,
    chord: Vec3,
    points: Vec<Point3>,
}

impl Model {
    fn g2_corner(
        &mut self,
        c: &Corner,
        r: f64,
        s: f64,
        pending: &mut BTreeMap<usize, End>,
    ) -> Result<(), OperationsError> {
        let mut rails: [Vec<Point3>; 3] = Default::default();
        let mut walls: [Vec<Point3>; 3] = Default::default();
        match c.count {
            0 => walls = [vec![c.p], vec![c.p], vec![c.p]],
            1 => {
                let a = c.p + c.axes[1] * r;
                let b = c.p + c.axes[2] * r;
                rails[0] = vec![a, b];
                walls = [vec![a, b], vec![b], vec![a]];
            }
            2 => return Err(unsupported("two-way mitres are not G2")),
            _ => {
                let charts = patch::g2::charts(c.p, c.axes, r, s);
                // Six rail ends, six side midpoints and the diagonal.
                self.add_patch(c, charts, 13, &mut rails, &mut walls)?;
            }
        }
        self.expected_vertices += [1, 2, 0, 13][c.count];
        for (id, points) in c.planes.iter().zip(walls) {
            self.walls.entry(id.index()).or_default().extend(points);
        }
        for (i, points) in rails.into_iter().take(c.count).enumerate() {
            let end = End {
                apex: if c.count == 3 {
                    c.p + c.axes[i] * s
                } else {
                    c.p
                },
                chord: c.axes[(i + 2) % 3] - c.axes[(i + 1) % 3],
                points,
            };
            let key = c.edges[i].index();
            if let Some(start) = pending.remove(&key) {
                self.g2_stripe(start, end, r)?;
            } else {
                pending.insert(key, end);
            }
        }
        Ok(())
    }

    fn g2_stripe(&mut self, mut a: End, mut b: End, r: f64) -> Result<(), OperationsError> {
        let chord = a.chord;
        for end in [&mut a, &mut b] {
            let origin = end.apex;
            end.points.compact_sort_by(|p, q| {
                (*p - origin)
                    .dot(chord)
                    .total_cmp(&(*q - origin).dot(chord))
            });
        }
        let first = a.points[0];
        let last = a.points[a.points.len() - 1];
        let curve = g2_section([first, a.apex, last], CENTER * r)?;
        let advance = b.apex - a.apex;
        let surface = NurbsSurface::new(
            curve.degree(),
            1,
            curve.knots().to_vec(),
            vec![0., 0., 1., 1.],
            curve
                .control_points()
                .iter()
                .map(|&p| vec![p, p + advance])
                .collect(),
            curve.weights().iter().map(|&w| vec![w, w]).collect(),
        )?;
        // Advancing the poles can lose precision on a long oblique
        // edge even with exactly representable rail endpoints. Check
        // the stored far row before publishing either section.
        let far = boundary(&surface, 3)?;
        crate::fillet::conic::qualify_g2_section(
            &far,
            [b.points[0], b.apex, b.points[b.points.len() - 1]],
            CENTER * r,
        )?;
        // Where two charts meet, publish two trims of one quintic.
        for (section, points) in [(curve, &a.points), (far, &b.points)] {
            let n = (points.len() - 1) as f64;
            for (i, pair) in points.windows(2).enumerate() {
                self.curves.push(BoundaryCurveOverride {
                    start: pair[0],
                    end: pair[1],
                    curve: EdgeCurve::NurbsCurve(section.clone()),
                    trim: (i as f64 / n, (i + 1) as f64 / n),
                });
            }
        }
        let reversed = surface
            .normal(0.5, 0.5)?
            .dot((first - a.apex) + (last - a.apex))
            > 0.;
        a.points.extend(b.points.into_iter().rev());
        self.faces.push(FaceSpec::Surface {
            vertices: a.points,
            surface: FaceSurface::Nurbs(surface),
            reversed,
            inner_wires: vec![],
        });
        Ok(())
    }
}
