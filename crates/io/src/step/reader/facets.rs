//! Strict, explicit import of a source triangulation.
mod decode;
mod qualify;
mod representation;

use std::collections::HashMap;

use remus_math::{predicates::orient3d, tolerance::Tolerance, vec::Point3};
use remus_operations::validate::validate_solid;
use remus_topology::{
    FaceId, SolidId, Topology, shell::Shell, solid::Solid, transaction::run_append_only,
    vertex::Vertex,
};

use super::{
    AttrSlotSpans, StepEntity, Wording, parse_ref_token, parse_step_entities, visit_step_statements,
};
use crate::{
    ImportLimits, IoError,
    limits::{ensure_input_size, ensure_limit},
    stl::import::build_triangle_face,
};

/// Provenance of one triangular planar face, in source expansion order.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct StepFacetOrigin {
    /// New planar face in the destination arena.
    pub face: FaceId,
    /// STEP triangulated face instance.
    pub source_face: u64,
    /// Optional linked surface. Its geometry was neither evaluated nor reconstructed.
    pub surface: Option<u64>,
}

/// One faceted solid built exclusively from the file's own triangles.
#[derive(Debug)]
#[non_exhaustive]
pub struct StepSourceFacets {
    /// New solid in the destination arena.
    pub solid: SolidId,
    /// STEP tessellated shape representation instance.
    pub representation: u64,
    /// STEP tessellated solid or shell instance.
    pub body: u64,
    /// Origin of each output face.
    pub faces: Vec<StepFacetOrigin>,
    /// Strip entries with a repeated vertex index, counted but emitting no face.
    pub repeated_strip_entries: usize,
    /// Sum of source triangle areas in square millimetres.
    pub area: f64,
    /// Signed volume of the outward source boundary in cubic millimetres.
    pub volume: f64,
}

type Entities<'a> = HashMap<u64, StepEntity<'a>>;
type Result<T> = std::result::Result<T, IoError>;

fn invalid(reason: &str) -> IoError {
    IoError::ParseError {
        reason: format!("STEP source facets: {reason}"),
    }
}

fn unsupported(entity: &str) -> IoError {
    IoError::UnsupportedEntity {
        entity: format!("STEP source facets: {entity}"),
    }
}

struct Triangle {
    vertices: [usize; 3],
    source: u64,
    surface: Option<u64>,
}

struct Boundary {
    points: Vec<Point3>,
    triangles: Vec<Triangle>,
    repeated_strip_entries: usize,
}

/// Import one closed, outward AP242 tessellated body as planar B-rep faces.
///
/// This opt-in path requires a tessellated shape representation and SI lengths.
/// A lone shape needs no product metadata. With product records present,
/// the representation must resolve to a single product through its definition.
/// It never recovers missing geometry from surfaces, welds nearby coordinates,
/// flips winding or substitutes a tessellation for an analytic body. The normal
/// STEP readers never call it. As with those readers, entities determine
/// support independently of the header schema label.
///
/// # Errors
/// Refuses mixed, multiple or placed bodies, unsupported representation
/// contexts, malformed indices, invalid or intersecting boundaries, exceeded
/// resource budgets and failed validation. On error the arena is unchanged.
pub fn read_step_source_facets(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<StepSourceFacets> {
    read_observed(input, topo, limits, || Ok(()))
}

// The observer lets tests stop after any allocation made by this reader.
fn read_observed(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
    mut allocated: impl FnMut() -> Result<()>,
) -> Result<StepSourceFacets> {
    ensure_input_size(input.len(), limits)?;
    let entities = parse_step_entities(input, limits)?;
    representation::check_sections(input, limits, Wording::AsWritten, entities.len())?;
    let part = representation::select(&entities, limits)?;
    let boundary = decode::read(&entities, &part, limits)?;
    let (area, volume) = qualify::check(&boundary, limits)?;
    run_append_only(topo, |topo| {
        let (solid, faces) = boundary.append(topo, &mut allocated)?;
        if !validate_solid(topo, solid)?.is_valid() {
            return Err(invalid("solid validation failed"));
        }
        let (measured_area, measured_volume) = shell_measures(topo, solid, boundary.points[0])?;
        // Compare independent integrations. These are roundoff budgets,
        // never distances used for merging points or changing topology.
        let relative = 64.0 * f64::EPSILON * faces.len() as f64;
        if !measured_area.is_finite()
            || !measured_volume.is_finite()
            || (measured_area - area).abs() > relative * area
            || (measured_volume - volume).abs() > relative * volume
        {
            return Err(invalid("solid and source mass properties disagree"));
        }
        Ok(StepSourceFacets {
            solid,
            representation: part.representation,
            body: part.body,
            faces,
            repeated_strip_entries: boundary.repeated_strip_entries,
            area,
            volume,
        })
    })
    .map(|(result, _)| result)
}

/// Refuse text that is not one whole DATA section of indexed entities, of
/// which there are `count`, in [`Wording::Plain`].
pub(super) fn check_sections(input: &str, limits: ImportLimits, count: usize) -> Result<()> {
    representation::check_sections(input, limits, Wording::Plain, count)
}

/// The same triangles as planar faces of one solid, whether or not they close.
///
/// For a caller that goes on to find out: nothing says that they bound
/// anything, or which way they face.
pub(super) fn read_open(
    entities: &Entities<'_>,
    topo: &mut Topology,
    limits: ImportLimits,
) -> Result<(SolidId, Vec<StepFacetOrigin>)> {
    let part = representation::select(entities, limits)?;
    let boundary = decode::read(entities, &part, limits)?;
    boundary.append(topo, &mut || Ok(()))
}

// Integrate the constructed shell through its directed coedges. Project
// each triangle's vector area onto the stored outward plane normal, using
// its first corner as the local origin. World-coordinate polygon sums
// lose small areas in the difference of large products. For signed volume
// use the same local tetrahedron apex as the source integration.
fn shell_measures(topo: &Topology, solid: SolidId, origin: Point3) -> Result<(f64, f64)> {
    let shell = topo.shell(topo.solid(solid)?.outer_shell())?;
    let (mut area, mut volume) = (0., 0.);
    for &id in shell.faces() {
        let normal = topo
            .face(id)?
            .effective_plane_normal()
            .ok_or_else(|| invalid("expected planar face"))?;
        let edges = topo.face_oriented_edges(id)?;
        let [first, second, third] = edges.as_slice() else {
            return Err(invalid("expected triangular face"));
        };
        let corner = |edge: &remus_topology::wire::OrientedEdge| -> Result<Point3> {
            let vertex = edge.oriented_start(topo.edge(edge.edge())?);
            Ok(topo.vertex(vertex)?.point())
        };
        let (a, b, c) = (corner(first)?, corner(second)?, corner(third)?);
        let projected = normal.dot((b - a).cross(c - a));
        if projected <= 0. {
            return Err(invalid("inconsistent plane orientation"));
        }
        area += 0.5 * projected;
        volume += orient3d(a, b, c, origin) / 6.;
    }
    Ok((area, volume))
}

impl Boundary {
    fn append(
        &self,
        topo: &mut Topology,
        allocated: &mut impl FnMut() -> Result<()>,
    ) -> Result<(SolidId, Vec<StepFacetOrigin>)> {
        let mut vertices = Vec::with_capacity(self.points.len());
        for &p in &self.points {
            vertices.push(topo.add_vertex(Vertex::new(p, Tolerance::new().linear)));
            allocated()?;
        }
        let mut edges = HashMap::new();
        let mut faces = Vec::new();
        for tri in &self.triangles {
            let [a, b, c] = tri.vertices.map(|i| vertices[i]);
            // Only share the planar face builder. Mesh import also welds,
            // drops degeneracies and reorients components.
            let face = build_triangle_face(topo, &mut edges, a, b, c)?;
            allocated()?;
            faces.push(StepFacetOrigin {
                face,
                source_face: tri.source,
                surface: tri.surface,
            });
        }
        let shell = Shell::new(faces.iter().map(|f| f.face).collect())?;
        let shell = topo.add_shell(shell);
        allocated()?;
        let solid = topo.add_solid(Solid::new(shell, Vec::new()));
        allocated()?;
        Ok((solid, faces))
    }
}

fn entity<'a>(map: &'a Entities<'_>, id: u64) -> Result<&'a StepEntity<'a>> {
    map.get(&id)
        .ok_or_else(|| invalid(&format!("missing #{id}")))
}

fn reference(s: &str) -> Result<u64> {
    parse_ref_token(s).ok_or_else(|| invalid("expected reference"))
}

fn inner(s: &str) -> Result<&str> {
    s.strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .map(str::trim)
        .ok_or_else(|| invalid("expected aggregate"))
}

fn slots(s: &str) -> impl Iterator<Item = &str> {
    AttrSlotSpans::new(s).map(str::trim)
}

fn fields<const N: usize>(s: &str) -> Result<[&str; N]> {
    let mut parts = slots(s);
    let mut out = [""; N];
    for part in &mut out {
        *part = parts.next().ok_or_else(|| invalid("missing field"))?;
    }
    if parts.next().is_some() || s.trim_end().ends_with(',') {
        return Err(invalid("extra field"));
    }
    Ok(out)
}

fn attrs<'a>(e: &'a StepEntity<'_>) -> &'a str {
    e.attrs_str().strip_suffix(')').unwrap_or_default().trim()
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use remus_operations::{measure::solid_volume, primitives::make_box};
    use remus_topology::attributes::EntityAttributes;

    #[test]
    fn abort_after_each_append_restores_existing_entities() {
        let input="DATA;
        #1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
        #2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1))REPRESENTATION_CONTEXT('',''));
        #3=COORDINATES_LIST('',4,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)));
        #4=TRIANGULATED_FACE('',#3,0,(),$,(),((1,3,2),(1,2,4),(2,3,4),(1,4,3)));
        #5=TESSELLATED_SOLID('',(#4),$);
        #6=TESSELLATED_SHAPE_REPRESENTATION('',(#5),#2);
        ENDSEC;";
        let mut topo = Topology::new();
        let old = make_box(&mut topo, 2., 3., 4.).unwrap();
        let label = EntityAttributes {
            name: Some("original".into()),
            color: None,
        };
        topo.set_solid_attributes(old, label.clone()).unwrap();
        let counts = |t: &Topology| {
            (
                t.num_vertices(),
                t.num_edges(),
                t.num_wires(),
                t.num_faces(),
                t.num_shells(),
                t.num_solids(),
                t.num_loops(),
                t.num_coedges(),
            )
        };
        let before = counts(&topo);
        for stop in 1..=10 {
            let mut n = 0;
            let result = read_observed(input, &mut topo, ImportLimits::default(), || {
                n += 1;
                if n == stop {
                    Err(invalid("injected"))
                } else {
                    Ok(())
                }
            });
            assert!(
                matches!(result,Err(IoError::ParseError{reason}) if reason.ends_with("injected"))
            );
            assert_eq!(counts(&topo), before);
            assert_eq!(topo.attributes().solid(old), Some(&label));
            assert!((solid_volume(&topo, old, 1e-7).unwrap() - 24.).abs() < 1e-10);
        }
        let retry = read_step_source_facets(input, &mut topo, ImportLimits::default()).unwrap();
        assert!(validate_solid(&topo, retry.solid).unwrap().is_valid());
    }
}
