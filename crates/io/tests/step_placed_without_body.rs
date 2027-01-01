//! A component of an assembly whose shape is a sketch, a wire or some points
//! has no body. It is left out with a word, and the solids beside it are read
//! where they are placed.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod step_shape_support;

use std::collections::BTreeSet;
use std::fmt::Write as _;

use remus_io::IoError;
use remus_io::step::{
    StepCheckOptions, StepImportDiagnostic, StepRepairOptions, StepSolidOutcome, StepUnreadable,
    check_step_solids, read_step_bodies, read_step_structure, read_step_with_report,
    repair_step_solids,
};
use remus_math::diagnostic::ToDiagnostic;
use remus_operations::measure::solid_bounding_box;
use remus_topology::Topology;
use step_shape_support::{BOX, block, entities, list, refs, statement, wrapped};

const WIRES: &str = "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION";

/// A product with a shape.
#[derive(Clone, Copy)]
struct Part(usize);

struct Shape {
    kind: &'static str,
    items: Vec<u64>,
    context: u64,
    representation: u64,
    definition: u64,
    /// Whether another part has the same representation and writes it.
    is_shared: bool,
}

/// An assembly in the making. Entities are numbered as they are made, so a
/// part made first stands first in the file.
struct Scene {
    text: String,
    next: u64,
    shapes: Vec<Shape>,
}

impl Scene {
    fn new() -> Self {
        Self {
            text: String::new(),
            next: 100,
            shapes: Vec::new(),
        }
    }

    fn add(&mut self, record: &str) -> u64 {
        let id = self.next;
        self.next += 1;
        writeln!(self.text, "#{id}={record};").unwrap();
        id
    }

    /// The axes at `origin`, those of the space turned a quarter about Z if so
    /// said.
    fn axes(&mut self, origin: [f64; 3], turned: bool) -> u64 {
        let [x, y, z] = origin;
        let along = if turned { "0.,1.,0." } else { "1.,0.,0." };
        let origin = self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"));
        let up = self.add("DIRECTION('',(0.,0.,1.))");
        let along = self.add(&format!("DIRECTION('',({along}))"));
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{origin},#{up},#{along})"))
    }

    /// A product whose shape, a representation of `kind`, lists its own axes
    /// and `items`.
    fn part(&mut self, kind: &'static str, items: &[u64]) -> Part {
        let own = self.axes([0.0; 3], false);
        let uncertainty = self.add(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#1,'distance_accuracy_value','')",
        );
        let context = self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
             GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) \
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''))"
        ));
        let definition = self.product();
        let representation = self.next;
        self.next += 1;
        self.show(definition, representation);
        let mut all = vec![own];
        all.extend(items);
        self.shapes.push(Shape {
            kind,
            items: all,
            context,
            representation,
            definition,
            is_shared: false,
        });
        Part(self.shapes.len() - 1)
    }

    fn product(&mut self) -> u64 {
        let product = self.add("PRODUCT('part','part','',())");
        let formation = self.add(&format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        self.add(&format!("PRODUCT_DEFINITION('design','',#{formation},$)"))
    }

    /// Say that `representation` is the shape of the product `definition`.
    fn show(&mut self, definition: u64, representation: u64) {
        let shape = self.add(&format!("PRODUCT_DEFINITION_SHAPE('','',#{definition})"));
        self.add(&format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{shape},#{representation})"
        ));
    }

    /// Another product with the very representation of `part`.
    fn twin(&mut self, part: Part) -> Part {
        let definition = self.product();
        let Shape {
            kind,
            context,
            representation,
            ..
        } = self.shapes[part.0];
        self.show(definition, representation);
        self.shapes.push(Shape {
            kind,
            items: self.shapes[part.0].items.clone(),
            context,
            representation,
            definition,
            is_shared: true,
        });
        Part(self.shapes.len() - 1)
    }

    /// One more representation of `part`, in the same space: one its product
    /// has as well, or else one a relationship joins to the first.
    fn also(&mut self, part: Part, kind: &str, items: &[u64], by_product: bool) {
        let Shape {
            context,
            representation,
            definition,
            ..
        } = self.shapes[part.0];
        let other = self.add(&format!("{kind}('',({}),#{context})", list(items)));
        if by_product {
            self.show(definition, other);
        } else {
            self.add(&format!(
                "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{representation},#{other})"
            ));
        }
    }

    /// A block of 960 cubic millimetres from its own origin.
    fn block(&mut self) -> Part {
        let solid = self.solid();
        self.part("ADVANCED_BREP_SHAPE_REPRESENTATION", &[solid])
    }

    /// The solid of a block.
    fn solid(&mut self) -> u64 {
        let text = block();
        let brep = entities(&text, "MANIFOLD_SOLID_BREP")[0];
        let mut needed = BTreeSet::new();
        let mut pending = vec![brep];
        while let Some(id) = pending.pop() {
            if needed.insert(id) {
                pending.extend(refs(&text, id));
            }
        }
        let first = self.next;
        let moved = |record: &str| {
            let mut parts = record.split('#');
            let mut stated = parts.next().unwrap().to_string();
            for part in parts {
                let end = part.find(|c: char| !c.is_ascii_digit()).unwrap();
                let id: u64 = part[..end].parse().unwrap();
                write!(stated, "#{}{}", first + id, &part[end..]).unwrap();
            }
            stated
        };
        for &id in &needed {
            writeln!(
                self.text,
                "#{}={};",
                first + id,
                moved(statement(&text, id))
            )
            .unwrap();
        }
        self.next = first + needed.last().unwrap() + 1;
        first + brep
    }

    fn assembly(&mut self) -> Part {
        self.part("SHAPE_REPRESENTATION", &[])
    }

    /// A point, a line and an arc.
    fn curves(&mut self) -> [u64; 3] {
        let axes = self.axes([1.0, 2.0, 0.0], false);
        let point = self.add("CARTESIAN_POINT('',(3.,4.,5.))");
        let way = self.add("DIRECTION('',(0.,1.,0.))");
        let vector = self.add(&format!("VECTOR('',#{way},1.)"));
        let line = self.add(&format!("LINE('',#{point},#{vector})"));
        let line = self.add(&format!(
            "TRIMMED_CURVE('',#{line},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(5.)),.T.,.PARAMETER.)"
        ));
        let circle = self.add(&format!("CIRCLE('',#{axes},7.)"));
        [point, line, circle]
    }

    /// A sketch as its own product.
    fn sketch(&mut self) -> Part {
        let curves = self.curves();
        let set = self.add(&format!("GEOMETRIC_CURVE_SET('',({}))", list(&curves)));
        self.part(WIRES, &[set])
    }

    /// `child` in `parent`, from `origin` and turned a quarter about Z if so
    /// said.
    fn place(&mut self, child: Part, parent: Part, origin: [f64; 3], turned: bool) {
        let there = self.axes(origin, turned);
        self.shapes[parent.0].items.push(there);
        let [child, parent] = [child, parent].map(|part| {
            let shape = &self.shapes[part.0];
            (shape.items[0], shape.representation, shape.definition)
        });
        let occurrence = self.add(&format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#{},#{},$)",
            parent.2, child.2
        ));
        let shape = self.add(&format!("PRODUCT_DEFINITION_SHAPE('','',#{occurrence})"));
        let way = self.add(&format!(
            "ITEM_DEFINED_TRANSFORMATION('','',#{},#{there})",
            child.0
        ));
        let relation = self.add(&format!(
            "(REPRESENTATION_RELATIONSHIP('','',#{},#{}) \
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{way}) \
             SHAPE_REPRESENTATION_RELATIONSHIP())",
            child.1, parent.1
        ));
        self.add(&format!(
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relation},#{shape})"
        ));
    }

    fn representation(&self, part: Part) -> u64 {
        self.shapes[part.0].representation
    }

    fn text(&self) -> String {
        let mut text = self.text.clone();
        for shape in self.shapes.iter().filter(|shape| !shape.is_shared) {
            writeln!(
                text,
                "#{}={}('',({}),#{});",
                shape.representation,
                shape.kind,
                list(&shape.items),
                shape.context
            )
            .unwrap();
        }
        let file = wrapped("X", "", &text);
        let (start, end) = file.split_once("#5=X('',(),#4);\n").unwrap();
        format!("{start}{end}")
    }
}

/// Where a block placed at `origin`, turned a quarter about Z if so said,
/// reaches.
fn block_at(origin: [f64; 3], turned: bool) -> [[f64; 3]; 2] {
    let [x, y, z] = origin;
    let [length, width, height] = BOX;
    if turned {
        [[x - width, y, z], [x, y + length, z + height]]
    } else {
        [origin, [x + length, y + width, z + height]]
    }
}

/// What of `diagnostics` is said of components without a body.
fn said(diagnostics: &[StepImportDiagnostic]) -> Vec<(u64, usize)> {
    diagnostics
        .iter()
        .filter_map(|diagnostic| match *diagnostic {
            StepImportDiagnostic::ComponentsWithoutBody {
                representation_entity,
                representation_count,
            } => Some((representation_entity, representation_count)),
            _ => None,
        })
        .collect()
}

/// The file is read with its blocks at `expected`, and every way to read it
/// says once that `left_out` was: the first representation, and how many.
fn assert_reads(text: &str, solids: usize, expected: &[[[f64; 3]; 2]], left_out: (u64, usize)) {
    let mut topo = Topology::new();
    let flat = read_step_with_report(text, &mut topo).unwrap();
    assert_eq!(flat.solids().len(), solids);
    assert_eq!(said(flat.diagnostics()), [left_out]);

    let mut topo = Topology::new();
    let bodies = read_step_bodies(text, &mut topo).unwrap();
    assert_eq!((bodies.solids().len(), bodies.sheets().len()), (solids, 0));
    assert_eq!(said(bodies.diagnostics()), [left_out]);

    let mut topo = Topology::new();
    let structure = read_step_structure(text, &mut topo).unwrap();
    assert_eq!(said(&structure.diagnostics), [left_out]);
    let mut found: Vec<[[f64; 3]; 2]> = structure
        .solids
        .iter()
        .map(|&solid| {
            let reach = solid_bounding_box(&topo, solid).unwrap();
            [reach.min.0, reach.max.0]
        })
        .collect();
    found.sort_by(|one, other| one[0].partial_cmp(&other[0]).unwrap());
    assert_eq!(found.len(), expected.len());
    for (found, expected) in found.iter().zip(expected) {
        for (found, expected) in found.iter().flatten().zip(expected.iter().flatten()) {
            assert!((found - expected).abs() < 1e-9, "{found} for {expected}");
        }
    }

    let check = check_step_solids(text.as_bytes(), &StepCheckOptions::default());
    assert_eq!(check.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(check.solids.len(), expected.len());
    assert_eq!((check.loose_faces, check.unplaced_bodies), (0, 0));
    assert!((check.volume_mm3 - 960.0 * expected.len() as f64).abs() < 1e-6);
    assert_eq!(said(&check.diagnostics), [left_out]);

    let repair = repair_step_solids(text.as_bytes(), &StepRepairOptions::default()).unwrap();
    assert_eq!(repair.solids.len(), expected.len());
    assert_eq!(said(&repair.diagnostics), [left_out]);
    assert!(!repair.report.is_guess());
}

/// The file is refused as a whole, because its assembly places something no
/// body is read from.
fn assert_refused(text: &str) {
    let is_refusal = |error: &IoError| {
        matches!(error, IoError::ParseError { reason }
            if reason.starts_with("transformed representation relationship has invalid rep_"))
    };
    let mut topo = Topology::new();
    let flat = read_step_with_report(text, &mut topo).unwrap_err();
    assert!(is_refusal(&flat), "{flat}");
    let bodies = read_step_bodies(text, &mut topo).unwrap_err();
    assert!(is_refusal(&bodies), "{bodies}");
    let structure = read_step_structure(text, &mut topo).unwrap_err();
    assert!(is_refusal(&structure), "{structure}");
    assert_eq!(topo.solids().len(), 0);
    let check = check_step_solids(text.as_bytes(), &StepCheckOptions::default());
    assert!(
        matches!(check.outcome, StepSolidOutcome::Unreadable(_)),
        "{:?}",
        check.outcome
    );
    assert_eq!(check.solids.len(), 0);
    repair_step_solids(text.as_bytes(), &StepRepairOptions::default()).unwrap_err();
}

/// A block at 100, turned, in an assembly with a part whose shape is a
/// representation of `kind` with the items `make` makes; and that
/// representation.
fn beside_a_block(kind: &'static str, make: impl Fn(&mut Scene) -> Vec<u64>) -> (String, u64) {
    let mut scene = Scene::new();
    let items = make(&mut scene);
    let other = scene.part(kind, &items);
    let block = scene.block();
    let assembly = scene.assembly();
    scene.place(other, assembly, [0.0, 5.0, 0.0], true);
    scene.place(block, assembly, [100.0, 0.0, 0.0], true);
    (scene.text(), scene.representation(other))
}

#[test]
fn a_sketch_beside_a_solid_is_left_out_before_it_and_after_it() {
    for sketch_first in [true, false] {
        for turned in [false, true] {
            let mut scene = Scene::new();
            let (sketch, block) = if sketch_first {
                let sketch = scene.sketch();
                (sketch, scene.block())
            } else {
                let block = scene.block();
                (scene.sketch(), block)
            };
            let assembly = scene.assembly();
            let at = [100.0, 20.0, -3.0];
            let mut places = [(sketch, [0.0, 5.0, 0.0]), (block, at)];
            if !sketch_first {
                places.reverse();
            }
            for (part, origin) in places {
                scene.place(part, assembly, origin, turned);
            }
            let left_out = (scene.representation(sketch), 1);
            assert_reads(&scene.text(), 1, &[block_at(at, turned)], left_out);
        }
    }
}

#[test]
fn a_sketch_may_be_nested_and_may_hold_parts_itself() {
    // Both one level deeper.
    let mut scene = Scene::new();
    let sketch = scene.sketch();
    let block = scene.block();
    let inner = scene.assembly();
    scene.place(sketch, inner, [1.0, 2.0, 3.0], true);
    scene.place(block, inner, [0.0, 30.0, 0.0], false);
    let outer = scene.assembly();
    scene.place(inner, outer, [100.0, 0.0, 0.0], false);
    let left_out = (scene.representation(sketch), 1);
    let expected = [block_at([100.0, 30.0, 0.0], false)];
    assert_reads(&scene.text(), 1, &expected, left_out);

    // Only the sketch deeper, and the solid deeper than the sketch.
    for deeper in [false, true] {
        let mut scene = Scene::new();
        let block = scene.block();
        let sketch = scene.sketch();
        let inner = scene.assembly();
        let outer = scene.assembly();
        let (with_block, with_sketch) = if deeper {
            (inner, outer)
        } else {
            (outer, inner)
        };
        scene.place(block, with_block, [7.0, 0.0, 0.0], true);
        scene.place(sketch, with_sketch, [0.0; 3], true);
        scene.place(inner, outer, [0.0; 3], false);
        let left_out = (scene.representation(sketch), 1);
        let expected = [block_at([7.0, 0.0, 0.0], true)];
        assert_reads(&scene.text(), 1, &expected, left_out);
    }

    // The solid in the sketch: moved by both placements.
    let mut scene = Scene::new();
    let sketch = scene.sketch();
    let block = scene.block();
    let assembly = scene.assembly();
    scene.place(block, sketch, [0.0, 50.0, 0.0], false);
    scene.place(sketch, assembly, [200.0, 0.0, 4.0], true);
    let left_out = (scene.representation(sketch), 1);
    // A quarter turn takes (0, 50) to (-50, 0).
    let expected = [block_at([150.0, 0.0, 4.0], true)];
    assert_reads(&scene.text(), 1, &expected, left_out);
}

#[test]
fn a_sketch_may_be_used_several_times() {
    // One sketch of two products, each placed, the one twice; and another.
    let mut scene = Scene::new();
    let sketch = scene.sketch();
    let twin = scene.twin(sketch);
    let other = scene.sketch();
    let block = scene.block();
    let assembly = scene.assembly();
    scene.place(sketch, assembly, [1.0, 0.0, 0.0], true);
    scene.place(twin, assembly, [2.0, 0.0, 0.0], false);
    scene.place(block, assembly, [0.0; 3], false);
    scene.place(sketch, assembly, [3.0, 0.0, 0.0], false);
    scene.place(other, assembly, [4.0, 0.0, 0.0], false);
    scene.place(block, assembly, [40.0, 0.0, 0.0], true);
    let left_out = (scene.representation(sketch), 2);
    let expected = [block_at([0.0; 3], false), block_at([40.0, 0.0, 0.0], true)];
    assert_reads(&scene.text(), 1, &expected, left_out);
}

#[test]
fn points_curves_axes_and_sets_of_them_are_no_body() {
    type Make = fn(&mut Scene) -> Vec<u64>;
    const EDGES: &str = "EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION";
    let expected = [block_at([100.0, 0.0, 0.0], true)];
    let cases: [(&'static str, Make); 9] = [
        // Nothing but its own axes.
        (WIRES, |_| Vec::new()),
        // Points, listed and in a set.
        (WIRES, |s| {
            vec![
                s.add("CARTESIAN_POINT('',(3.,4.,5.))"),
                s.add("CARTESIAN_POINT('',(4.,4.,5.))"),
            ]
        }),
        (WIRES, |s| {
            let point = s.add("CARTESIAN_POINT('',(3.,4.,5.))");
            vec![s.add(&format!("GEOMETRIC_SET('',(#{point}))"))]
        }),
        // Curves no set holds.
        (WIRES, |s| s.curves().to_vec()),
        // Sets in sets, and one of several kinds.
        (WIRES, |s| {
            let curves = s.curves();
            let set = s.add(&format!("GEOMETRIC_CURVE_SET('',({}))", list(&curves)));
            let set = s.add(&format!("GEOMETRIC_SET('',(#{set},#{}))", curves[0]));
            vec![s.add(&format!(
                "(GEOMETRIC_CURVE_SET() GEOMETRIC_REPRESENTATION_ITEM() GEOMETRIC_SET((#{set})) \
                 REPRESENTATION_ITEM(''))"
            ))]
        }),
        // A spline of several kinds.
        (WIRES, |s| {
            let poles = [0, 1, 2].map(|x| s.add(&format!("CARTESIAN_POINT('',({x}.,0.,0.))")));
            vec![s.add(&format!(
                "(BOUNDED_CURVE() B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.) \
                 B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.) CURVE() \
                 GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,2.,1.)) \
                 REPRESENTATION_ITEM(''))",
                list(&poles)
            ))]
        }),
        // A wire of edges.
        (EDGES, |s| {
            let [point, line, _] = s.curves();
            let ends = s.add(&format!("VERTEX_POINT('',#{point})"));
            let edge = s.add(&format!("EDGE_CURVE('',#{ends},#{ends},#{line},.T.)"));
            let edges = s.add(&format!("CONNECTED_EDGE_SET('',(#{edge}))"));
            vec![s.add(&format!("EDGE_BASED_WIREFRAME_MODEL('',(#{edges}))"))]
        }),
        // What counts is what is held, not what it is called.
        ("GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION", |s| {
            s.curves().to_vec()
        }),
        ("CSG_SHAPE_REPRESENTATION", |s| s.curves().to_vec()),
    ];
    for (kind, make) in cases {
        let (text, other) = beside_a_block(kind, make);
        assert_reads(&text, 1, &expected, (other, 1));
    }
}

/// What holds a surface, a face, a body that is not read or something not
/// known is no sketch: what was said of it stays.
#[test]
fn a_component_with_anything_else_stays_refused() {
    type Make = fn(&mut Scene) -> Vec<u64>;
    let plane = |s: &mut Scene| {
        let axes = s.axes([0.0; 3], false);
        s.add(&format!("PLANE('',#{axes})"))
    };
    let cases: [Make; 9] = [
        |s| vec![s.add("CSG_SOLID('',$)")],
        |s| vec![s.add("SOMETHING_NEW('')")],
        |s| vec![s.add("!CIRCLE('',$,1.)")],
        |s| {
            let point = s.curves()[0];
            vec![point, s.add("(CURVE() SURFACE())")]
        },
        |s| vec![s.add("(GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM(''))")],
        |s| vec![s.add("GEOMETRIC_SET('',$)")],
        |s| vec![s.add("ADVANCED_FACE('',(),$,.T.)")],
        // Another sketch, moved.
        |s| {
            let sketch = s.sketch();
            let Shape { context, .. } = s.shapes[sketch.0];
            let own = s.axes([0.0; 3], false);
            let representation = s.add(&format!("{WIRES}('',(#{own}),#{context})"));
            let there = s.axes([1.0, 0.0, 0.0], true);
            let map = s.add(&format!("REPRESENTATION_MAP(#{own},#{representation})"));
            vec![s.add(&format!("MAPPED_ITEM('',#{map},#{there})"))]
        },
        // One the file does not state.
        |s| vec![s.add("GEOMETRIC_SET('',(#99))")],
    ];
    for make in cases {
        for kind in [WIRES, "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION"] {
            assert_refused(&beside_a_block(kind, make).0);
        }
    }
    for kind in [WIRES, "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION"] {
        // A surface by itself, among curves, and two sets down.
        assert_refused(&beside_a_block(kind, |s| vec![plane(s)]).0);
        let among = |s: &mut Scene| {
            let mut items = s.curves().to_vec();
            items.push(plane(s));
            s.add(&format!("GEOMETRIC_SET('',({}))", list(&items)))
        };
        assert_refused(&beside_a_block(kind, |s| vec![among(s)]).0);
        let down = |s: &mut Scene| {
            let set = among(s);
            vec![s.add(&format!("GEOMETRIC_SET('',(#{set}))"))]
        };
        assert_refused(&beside_a_block(kind, down).0);
    }
    // Beside a sketch that could be left out.
    let mut scene = Scene::new();
    let sketch = scene.sketch();
    let surface = plane(&mut scene);
    let surface = scene.part(WIRES, &[surface]);
    let block = scene.block();
    let assembly = scene.assembly();
    for part in [sketch, surface, block] {
        scene.place(part, assembly, [0.0; 3], false);
    }
    assert_refused(&scene.text());
}

/// A part may have several representations. What they hold together is what it
/// holds.
#[test]
fn all_representations_of_a_part_count() {
    for by_product in [false, true] {
        let scene = |add: &dyn Fn(&mut Scene, Part)| {
            let mut scene = Scene::new();
            let sketch = scene.sketch();
            add(&mut scene, sketch);
            let assembly = scene.assembly();
            scene.place(sketch, assembly, [100.0, 0.0, 0.0], true);
            (scene, sketch)
        };
        // A surface in the other one.
        let (surface, _) = scene(&|s, sketch| {
            let axes = s.axes([0.0; 3], false);
            let plane = s.add(&format!("PLANE('',#{axes})"));
            s.also(sketch, "SHAPE_REPRESENTATION", &[plane], by_product);
            let block = s.block();
            let assembly = s.assembly();
            s.place(block, assembly, [0.0; 3], false);
        });
        assert_refused(&surface.text());

        // More curves in the other one.
        let (curves, sketch) = scene(&|s, sketch| {
            let curves = s.curves();
            s.also(sketch, "SHAPE_REPRESENTATION", &curves, by_product);
            let block = s.block();
            let assembly = s.assembly();
            s.place(block, assembly, [0.0; 3], true);
        });
        let left_out = (curves.representation(sketch), 1);
        let expected = [block_at([0.0; 3], true)];
        assert_reads(&curves.text(), 1, &expected, left_out);

        // The solid itself in the other one: the part has a body, and is
        // placed by its sketch.
        let (solid, _) = scene(&|s, sketch| {
            let solid = s.solid();
            let kind = "ADVANCED_BREP_SHAPE_REPRESENTATION";
            s.also(sketch, kind, &[solid], by_product);
        });
        let mut topo = Topology::new();
        let structure = read_step_structure(&solid.text(), &mut topo).unwrap();
        assert_eq!(said(&structure.diagnostics), []);
        let reach = solid_bounding_box(&topo, structure.solids[0]).unwrap();
        let expected = block_at([100.0, 0.0, 0.0], true);
        for (found, expected) in [reach.min.0, reach.max.0].iter().zip(expected) {
            for (found, expected) in found.iter().zip(expected) {
                assert!((found - expected).abs() < 1e-9, "{found} for {expected}");
            }
        }
    }
}

#[test]
fn a_file_with_nothing_but_sketches_is_no_silent_success() {
    let mut scene = Scene::new();
    let sketch = scene.sketch();
    let other = scene.sketch();
    let assembly = scene.assembly();
    scene.place(sketch, assembly, [1.0, 0.0, 0.0], true);
    scene.place(other, assembly, [2.0, 0.0, 0.0], false);
    let left_out = (scene.representation(sketch), 2);
    // With a length unit, and without one: nothing needs it.
    let text = scene.text();
    let unitless = text
        .replace("(#1,#2,#3)", "(#2,#3)")
        .replace("LENGTH_MEASURE", "REAL")
        .replacen("#1=(LENGTH_UNIT()", "#1=(MASS_UNIT()", 1);
    for text in [&text, &unitless] {
        let mut topo = Topology::new();
        let flat = read_step_with_report(text, &mut topo).unwrap();
        assert_eq!(flat.solids().len(), 0);
        assert_eq!(said(flat.diagnostics()), [left_out]);
        let bodies = read_step_bodies(text, &mut topo).unwrap();
        assert_eq!(said(bodies.diagnostics()), [left_out]);
        let structure = read_step_structure(text, &mut topo).unwrap();
        assert_eq!(structure.solids.len(), 0);
        assert_eq!(said(&structure.diagnostics), [left_out]);
        let check = check_step_solids(text.as_bytes(), &StepCheckOptions::default());
        assert_eq!(
            check.outcome,
            StepSolidOutcome::Unreadable(StepUnreadable::NoFaces)
        );
        repair_step_solids(text.as_bytes(), &StepRepairOptions::default()).unwrap_err();
    }
    let mut topo = Topology::new();
    let flat = read_step_with_report(&text, &mut topo).unwrap();
    let diagnostic = flat.diagnostics()[0].diagnostic();
    assert_eq!(diagnostic.code(), "step_components_without_body");
}

/// A plain shape representation was always read, whatever it holds.
#[test]
fn what_was_read_before_is_read_the_same() {
    let (text, _) = beside_a_block("SHAPE_REPRESENTATION", |s| s.curves().to_vec());
    let mut topo = Topology::new();
    let flat = read_step_with_report(&text, &mut topo).unwrap();
    assert!(matches!(
        flat.diagnostics(),
        [StepImportDiagnostic::OccurrencesNotPlaced { .. }]
    ));
    let structure = read_step_structure(&text, &mut topo).unwrap();
    assert_eq!(structure.diagnostics, []);
    assert_eq!(structure.solids.len(), 1);
    let check = check_step_solids(text.as_bytes(), &StepCheckOptions::default());
    assert_eq!(check.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(check.diagnostics, []);
}

/// The check says the same however the file is written.
#[test]
fn a_sketch_is_told_in_any_wording() {
    let (text, sketch) = beside_a_block(WIRES, |s| {
        let curves = s.curves();
        vec![s.add(&format!("GEOMETRIC_CURVE_SET('',({}))", list(&curves)))]
    });
    let broken = text
        .replace("WIREFRAME_SHAPE", "WIREFRAME_\nSHAPE")
        .replace("GEOMETRIC_CURVE_SET(", "Geometric_Cur\r\nve_Set /* of */ (")
        .replace("TRIMMED_CURVE", "trimmed_\tcurve");
    assert_ne!(text, broken);
    for text in [text, broken] {
        let check = check_step_solids(text.as_bytes(), &StepCheckOptions::default());
        assert_eq!(check.outcome, StepSolidOutcome::ClosedSolids);
        assert_eq!(said(&check.diagnostics), [(sketch, 1)]);
    }
}

/// A sketch placed at 50 along X, to which `link` links a solid, a surface or
/// whatever else it makes, beside a block; and what `link` returns.
fn linked_to_a_sketch<T>(link: impl FnOnce(&mut Scene, Part) -> T) -> (Scene, Part, T) {
    let mut scene = Scene::new();
    let sketch = scene.sketch();
    let assembly = scene.assembly();
    scene.place(sketch, assembly, [50.0, 0.0, 0.0], false);
    let made = link(&mut scene, sketch);
    let block = scene.block();
    scene.place(block, assembly, [100.0, 0.0, 0.0], true);
    (scene, sketch, made)
}

/// A representation in the space of `part` that is linked to nothing yet.
fn beside(s: &mut Scene, part: Part, kind: &str, items: &[u64]) -> u64 {
    let context = s.shapes[part.0].context;
    s.add(&format!("{kind}('',({}),#{context})", list(items)))
}

fn plane(s: &mut Scene) -> u64 {
    let axes = s.axes([0.0; 3], false);
    s.add(&format!("PLANE('',#{axes})"))
}

/// The product graph follows one way to join two representations. A solid
/// joined to a sketch in any other would stand where it was drawn and not
/// where the sketch is placed.
#[test]
fn a_solid_joined_in_a_way_not_followed_keeps_the_file_refused() {
    type Link = fn(u64, u64) -> String;
    let links: [Link; 9] = [
        |sketch, solid| {
            format!(
                "(REPRESENTATION_RELATIONSHIP('','',#{sketch},#{solid}) \
                 SHAPE_REPRESENTATION_RELATIONSHIP())"
            )
        },
        |sketch, solid| {
            format!(
                "(REPRESENTATION_RELATIONSHIP('','',#{solid},#{sketch}) \
                 SHAPE_REPRESENTATION_RELATIONSHIP())"
            )
        },
        |sketch, solid| format!("REPRESENTATION_RELATIONSHIP('','',#{sketch},#{solid})"),
        |sketch, solid| format!("(REPRESENTATION_RELATIONSHIP('','',#{sketch},#{solid}))"),
        |sketch, solid| format!("SOMETHING_NEW(#{sketch},(#{solid}))"),
        |sketch, solid| {
            format!("(SHAPE_REPRESENTATION_RELATIONSHIP('','',#{sketch},#{solid}) SOMETHING_NEW())")
        },
        // Moved, and by no occurrence.
        |sketch, solid| {
            format!(
                "(REPRESENTATION_RELATIONSHIP('','',#{sketch},#{solid}) \
                 REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#1) \
                 SHAPE_REPRESENTATION_RELATIONSHIP())"
            )
        },
        // By what is a set or a placed item as well, which is all the check
        // goes on with. The first entity is a point.
        |sketch, solid| {
            format!(
                "(GEOMETRIC_SET((#100)) REPRESENTATION_RELATIONSHIP('','',#{sketch},#{solid}) \
                 SHAPE_REPRESENTATION_RELATIONSHIP())"
            )
        },
        |sketch, solid| {
            format!(
                "(MAPPED_ITEM(#100,#100) REPRESENTATION_RELATIONSHIP('','',#{solid},#{sketch}) \
                 SHAPE_REPRESENTATION_RELATIONSHIP())"
            )
        },
    ];
    for link in links {
        let (scene, ..) = linked_to_a_sketch(|s, sketch| {
            let solid = s.solid();
            let solid = beside(s, sketch, "ADVANCED_BREP_SHAPE_REPRESENTATION", &[solid]);
            let record = link(s.representation(sketch), solid);
            s.add(&record);
        });
        assert_refused(&scene.text());
    }
    // By what is a representation as well.
    let (scene, ..) = linked_to_a_sketch(|s, sketch| {
        let solid = s.solid();
        let solid = beside(s, sketch, "ADVANCED_BREP_SHAPE_REPRESENTATION", &[solid]);
        let Shape {
            context,
            representation,
            ..
        } = s.shapes[sketch.0];
        s.add(&format!(
            "(REPRESENTATION('',(#100),#{context}) \
             REPRESENTATION_RELATIONSHIP('','',#{representation},#{solid}) \
             SHAPE_REPRESENTATION() SHAPE_REPRESENTATION_RELATIONSHIP())"
        ));
    });
    assert_refused(&scene.text());
}

/// A record of several kinds is what it states with all of them, though the
/// check goes on with a plainer one.
#[test]
fn a_record_that_states_more_than_a_set_is_no_set() {
    type Make = fn(&mut Scene, u64) -> String;
    let point = |s: &mut Scene| s.add("CARTESIAN_POINT('',(3.,4.,5.))");
    let cases: [Make; 6] = [
        |_, point| format!("(GEOMETRIC_SET((#{point})) REPRESENTATION_ITEM('') SURFACE())"),
        |_, point| {
            format!(
                "(GEOMETRIC_REPRESENTATION_ITEM() GEOMETRIC_SET((#{point})) PLANE() \
                 REPRESENTATION_ITEM('') SURFACE())"
            )
        },
        |_, point| format!("(GEOMETRIC_SET((#{point})) REPRESENTATION_ITEM('') SOMETHING_NEW())"),
        |s, point| {
            let sketch = s.sketch();
            let map = s.axes([0.0; 3], false);
            let map = s.add(&format!(
                "REPRESENTATION_MAP(#{map},#{})",
                s.representation(sketch)
            ));
            let there = s.axes([1.0, 0.0, 0.0], true);
            format!(
                "(GEOMETRIC_SET((#{point})) MAPPED_ITEM(#{map},#{there}) REPRESENTATION_ITEM(''))"
            )
        },
        // A list in each of two kinds, in either order.
        |s, point| {
            let plane = plane(s);
            format!(
                "(GEOMETRIC_CURVE_SET((#{plane})) GEOMETRIC_SET((#{point})) \
                 REPRESENTATION_ITEM(''))"
            )
        },
        |s, point| {
            let plane = plane(s);
            format!(
                "(GEOMETRIC_CURVE_SET((#{point})) GEOMETRIC_SET((#{plane})) \
                 REPRESENTATION_ITEM(''))"
            )
        },
    ];
    for make in cases {
        for kind in [WIRES, "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION"] {
            // By itself, and in a set.
            for is_nested in [false, true] {
                let (text, _) = beside_a_block(kind, |s| {
                    let point = point(s);
                    let record = make(s, point);
                    let set = s.add(&record);
                    if is_nested {
                        vec![s.add(&format!("GEOMETRIC_SET('',(#{set}))"))]
                    } else {
                        vec![set]
                    }
                });
                assert_refused(&text);
            }
        }
    }
    // The same of a representation joined to the sketch.
    let (scene, ..) = linked_to_a_sketch(|s, sketch| {
        let [point, plane] = [point(s), plane(s)];
        let Shape {
            context,
            representation,
            ..
        } = s.shapes[sketch.0];
        let other = s.add(&format!(
            "(REPRESENTATION('',(#{point}),#{context}) SHAPE_REPRESENTATION() \
             SOMETHING_NEW(#{plane}))"
        ));
        s.add(&format!(
            "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{representation},#{other})"
        ));
    });
    assert_refused(&scene.text());
}

/// Whatever gives a component another representation counts.
#[test]
fn a_surface_of_a_property_or_another_definition_keeps_the_file_refused() {
    type Link = fn(&mut Scene, [u64; 3]) -> ();
    let links: [Link; 11] = [
        // The first entity is a point.
        |s, [shape, _, other]| {
            s.add(&format!(
                "(GEOMETRIC_SET((#100)) PROPERTY_DEFINITION_REPRESENTATION(#{shape},#{other}) \
                 SHAPE_DEFINITION_REPRESENTATION())"
            ));
        },
        |s, [shape, _, other]| {
            s.add(&format!(
                "(PROPERTY_DEFINITION_REPRESENTATION(#{shape},#{other}) \
                 SHAPE_DEFINITION_REPRESENTATION())"
            ));
        },
        |s, [shape, _, other]| {
            s.add(&format!(
                "PROPERTY_DEFINITION_REPRESENTATION(#{shape},#{other})"
            ));
        },
        |s, [shape, _, other]| {
            s.add(&format!("SOMETHING_NEW(#{shape},#{other})"));
        },
        |s, [_, definition, other]| {
            s.add(&format!("SOMETHING_NEW(#{definition},#{other})"));
        },
        // A property of its own, one of another kind and one of a property.
        |s, [_, definition, other]| {
            let property = s.add(&format!("PROPERTY_DEFINITION('','',#{definition})"));
            s.add(&format!(
                "PROPERTY_DEFINITION_REPRESENTATION(#{property},#{other})"
            ));
        },
        |s, [_, definition, other]| {
            let property = s.add(&format!(
                "(PROPERTY_DEFINITION('','',#{definition}) PRODUCT_DEFINITION_SHAPE())"
            ));
            s.add(&format!(
                "SHAPE_DEFINITION_REPRESENTATION(#{property},#{other})"
            ));
        },
        // An aspect of its shape.
        |s, [shape, _, other]| {
            let aspect = s.add(&format!("SHAPE_ASPECT('','',#{shape},.T.)"));
            let property = s.add(&format!("PROPERTY_DEFINITION('','',#{aspect})"));
            s.add(&format!(
                "SHAPE_DEFINITION_REPRESENTATION(#{property},#{other})"
            ));
        },
        // Where it is used: the shape of its occurrence.
        |s, [_, definition, other]| {
            let text = s.text.clone();
            let occurrence = entities(&text, "NEXT_ASSEMBLY_USAGE_OCCURRENCE")
                .into_iter()
                .find(|&id| refs(&text, id).contains(&definition))
                .unwrap();
            let shape = entities(&text, "PRODUCT_DEFINITION_SHAPE")
                .into_iter()
                .find(|&id| refs(&text, id).contains(&occurrence))
                .unwrap();
            s.add(&format!(
                "SHAPE_DEFINITION_REPRESENTATION(#{shape},#{other})"
            ));
        },
        // Another definition of the formation, and of the product.
        |s, [_, definition, other]| {
            let formation = refs(&s.text, definition)[0];
            let definition = s.add(&format!("PRODUCT_DEFINITION('other','',#{formation},$)"));
            s.show(definition, other);
        },
        |s, [_, definition, other]| {
            let formation = refs(&s.text, definition)[0];
            let product = refs(&s.text, formation)[0];
            let formation = s.add(&format!("PRODUCT_DEFINITION_FORMATION('b','',#{product})"));
            let definition = s.add(&format!("PRODUCT_DEFINITION('other','',#{formation},$)"));
            s.show(definition, other);
        },
    ];
    for link in links {
        for is_solid in [false, true] {
            let (scene, ..) = linked_to_a_sketch(|s, sketch| {
                let other = if is_solid {
                    let solid = s.solid();
                    beside(s, sketch, "ADVANCED_BREP_SHAPE_REPRESENTATION", &[solid])
                } else {
                    let plane = plane(s);
                    beside(s, sketch, "SHAPE_REPRESENTATION", &[plane])
                };
                let Shape {
                    representation,
                    definition,
                    ..
                } = s.shapes[sketch.0];
                // Written right after the number of the representation was
                // taken.
                link(s, [representation + 1, definition, other]);
            });
            assert_refused(&scene.text());
        }
    }
}

/// Numbers, words, points and approvals of a component are no doubt.
#[test]
fn properties_without_a_shape_leave_a_sketch_a_sketch() {
    let (scene, sketch, ()) = linked_to_a_sketch(|s, sketch| {
        let Shape {
            context,
            representation,
            definition,
            ..
        } = s.shapes[sketch.0];
        let shape = representation + 1;
        let point = s.add("CARTESIAN_POINT('centre of mass',(3.,4.,5.))");
        let word = s.add("DESCRIPTIVE_REPRESENTATION_ITEM('material','steel')");
        let number = s.add("MEASURE_REPRESENTATION_ITEM('length',LENGTH_MEASURE(5.),#1)");
        let several = s.add(
            "(LENGTH_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() \
             MEASURE_WITH_UNIT(LENGTH_MEASURE(5.),#1) REPRESENTATION_ITEM('length'))",
        );
        for items in [vec![point], vec![word, number, several]] {
            let property = s.add(&format!("PROPERTY_DEFINITION('','',#{definition})"));
            let stated = s.add(&format!("REPRESENTATION('',({}),#{context})", list(&items)));
            s.add(&format!(
                "PROPERTY_DEFINITION_REPRESENTATION(#{property},#{stated})"
            ));
        }
        // Curves of an aspect.
        let aspect = s.add(&format!("SHAPE_ASPECT('','',#{shape},.T.)"));
        let property = s.add(&format!("PROPERTY_DEFINITION('','',#{aspect})"));
        let curves = s.curves();
        let curves = beside(s, sketch, "SHAPE_REPRESENTATION", &curves);
        s.add(&format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{property},#{curves})"
        ));
        let formation = refs(&s.text, definition)[0];
        let product = refs(&s.text, formation)[0];
        s.add(&format!(
            "PRODUCT_RELATED_PRODUCT_CATEGORY('part','',(#{product}))"
        ));
        s.add(&format!(
            "CC_DESIGN_APPROVAL($,(#{formation},#{definition}))"
        ));
    });
    let expected = [block_at([100.0, 0.0, 0.0], true)];
    let left_out = (scene.representation(sketch), 1);
    assert_reads(&scene.text(), 1, &expected, left_out);
}

/// A representation is no item of another, whatever it is called.
#[test]
fn an_item_called_a_representation_is_not_known() {
    for kind in [
        "CUSTOM_SHAPE_REPRESENTATION",
        "SHAPE_REPRESENTATION",
        WIRES,
        "REPRESENTATION",
    ] {
        for is_in_a_set in [false, true] {
            let (text, _) = beside_a_block(WIRES, |s| {
                let point = s.add("CARTESIAN_POINT('',(3.,4.,5.))");
                let plane = plane(s);
                let item = s.add(&format!("{kind}('',(#{point}),#4,#{plane})"));
                if is_in_a_set {
                    vec![s.add(&format!("GEOMETRIC_SET('',(#{item}))"))]
                } else {
                    vec![item]
                }
            });
            assert_refused(&text);
        }
    }
}

/// A wire is made of edges and vertices, and a set and a representation state
/// nothing beside their list.
#[test]
fn what_known_items_are_made_of_counts() {
    type Make = fn(&mut Scene, u64) -> u64;
    let others: [Make; 3] = [
        |s, _| s.add("SOMETHING_NEW('')"),
        |_, plane| plane,
        |s, plane| {
            let face = s.add(&format!("ADVANCED_FACE('',(),#{plane},.T.)"));
            s.add(&format!("OPEN_SHELL('',(#{face}))"))
        },
    ];
    let holders = [
        "SHELL_BASED_WIREFRAME_MODEL('',(#))",
        "EDGE_BASED_WIREFRAME_MODEL('',(#))",
        "CONNECTED_EDGE_SET('',(#))",
        "WIRE_SHELL('',(#))",
        "(CONNECTED_EDGE_SET((#)) REPRESENTATION_ITEM('') TOPOLOGICAL_REPRESENTATION_ITEM())",
        "GEOMETRIC_SET('',(),#)",
    ];
    for other in others {
        for holder in holders {
            let (text, _) = beside_a_block(WIRES, |s| {
                let plane = plane(s);
                let other = other(s, plane);
                vec![s.add(&holder.replace('#', &format!("#{other}")))]
            });
            assert_refused(&text);
        }
    }
    let (text, sketch) = beside_a_block(WIRES, |s| s.curves().to_vec());
    let stated = statement(&text, sketch);
    let more = stated.strip_suffix(')').unwrap();
    assert_refused(&text.replace(stated, &format!("{more},(#100))")));
}
