# Sewing loose STEP faces

Tier: native

`remus_io::step::sew_step(text: &str, tolerance: f64, topo: &mut Topology)` returns
`Result<SolidId, IoError>`. Read source faces into a private arena and append
only the validated solid to the caller’s topology transactionally. Existing
handles remain valid on success and failure.
The positive finite sewing distance is in millimetres. Existing STEP readers
keep their root selection and import behaviour.

Read all loose planar ADVANCED_FACE records in one coordinate system with
the STEP reader's parser, limits, units and face builder. Require a single
closed polygon of straight EDGE_CURVE uses per face. The imported edge
endpoints define the finite trims. Refuse unsupported carriers, missing
geometry, solid roots, assemblies and mixed or incomplete face sets.

Match copies of a corner by pairwise Euclidean distance. Refuse chains,
multiple possible matches, collapsed corners and open or non-manifold
incidence. For simple polyhedra such as prisms, intersect the three incident
planes locally and check the resulting corner against every source trim.
This moves endpoints within the requested distance while preserving the
planes. Straight segments with corresponding ends within tolerance stay
within tolerance along their entire length.

Require one connected, orientable boundary. Propagate opposite edge uses,
choose the outward sense by signed volume and build fresh shared topology.
Use the validated shared-face constructor and strict solid validation.
The general loose-face sewing operation permits open sheets and rounds
points into cells, so its grouping alone cannot certify this query.

The quadratic match is limited to 4096 edge uses. Each corner must have
exactly three distinct incident faces with independent plane normals. A pair
of faces must have disjoint bounding boxes or a separating face plane away
from the shared boundary. This can refuse valid concave configurations.
This first scope excludes curved trims, holes, split edges, ambiguous
corners and general surface repair. No mesh fallback, browser binding or
change to default tolerances is involved.
