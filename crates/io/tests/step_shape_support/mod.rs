//! STEP files with something wrong with them, made from exact bodies.
#![allow(dead_code, clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_io::step::{write_step, write_step_bodies};
use remus_math::vec::{Point3, Vec3};
use remus_operations::sew::make_sheet_body;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};

/// The box every small case starts from: 960 cubic millimetres.
pub const BOX: [f64; 3] = [12.0, 10.0, 8.0];

/// A block from the origin, as text.
pub fn block() -> String {
    let mut topo = Topology::new();
    let solid = remus_operations::primitives::make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    write_step(&topo, &[solid]).unwrap()
}

/// The corners of the faces of a block, outward: bottom, top, then the sides
/// `y = 0`, `x = max`, `y = max` and `x = 0`.
pub fn block_faces([x, y, z]: [f64; 3]) -> Vec<Vec<Point3>> {
    let p = |i: u8| {
        Point3::new(
            if i & 1 == 0 { 0.0 } else { x },
            if i & 2 == 0 { 0.0 } else { y },
            if i & 4 == 0 { 0.0 } else { z },
        )
    };
    [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [1, 3, 7, 5],
        [3, 2, 6, 7],
        [2, 0, 4, 6],
    ]
    .iter()
    .map(|corners| corners.iter().map(|&i| p(i)).collect())
    .collect()
}

pub fn shift(corners: &mut [Point3], by: Vec3) {
    for corner in corners {
        *corner = *corner + by;
    }
}

/// Each polygon a surface body of its own, the way most systems write them.
pub fn loose_polygons(polygons: &[Vec<Point3>]) -> String {
    let mut topo = Topology::new();
    let faces: Vec<FaceId> = polygons
        .iter()
        .map(|corners| remus_topology::builder::make_planar_face(&mut topo, corners, 1e-7).unwrap())
        .collect();
    loose_faces(&mut topo, &[], &faces)
}

/// `solids` whole, and each of `faces` a surface body of its own.
pub fn loose_faces(topo: &mut Topology, solids: &[SolidId], faces: &[FaceId]) -> String {
    let sheets: Vec<_> = faces
        .iter()
        .map(|&face| make_sheet_body(topo, &[face]).unwrap())
        .collect();
    write_step_bodies(topo, solids, &sheets).unwrap()
}

/// A solid without the faces `drop` picks, still written as a solid.
pub fn open_solid(topo: &mut Topology, solid: SolidId, drop: impl Fn(FaceId) -> bool) -> String {
    let faces: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| !drop(face))
        .collect();
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let open = topo.add_solid(Solid::new(shell, Vec::new()));
    write_step(topo, &[open]).unwrap()
}

/// The entity numbers of every instance of `kind`, in order.
pub fn entities(text: &str, kind: &str) -> Vec<u64> {
    let mut found: Vec<u64> = text
        .split(';')
        .filter_map(|statement| {
            let (id, rest) = statement.trim().split_once('=')?;
            let rest = rest.trim_start();
            (rest.split('(').next()?.trim() == kind).then(|| id.trim()[1..].parse().unwrap())
        })
        .collect();
    found.sort_unstable();
    found
}

/// `text` without the statement of entity `id`.
pub fn without(text: &str, id: u64) -> String {
    let head = format!("#{id}");
    let is_it = |statement: &&str| {
        statement
            .trim()
            .split_once('=')
            .is_some_and(|(name, _)| name.trim() == head)
    };
    let statements: Vec<&str> = text.split(';').collect();
    let kept: Vec<&str> = statements
        .iter()
        .copied()
        .filter(|statement| !is_it(statement))
        .collect();
    assert_eq!(kept.len() + 1, statements.len(), "no #{id}");
    kept.join(";")
}

/// Replace `from` with `to` in the statement of entity `id`.
pub fn edit(text: &str, id: u64, from: &str, to: &str) -> String {
    let head = format!("#{id}");
    let mut done = false;
    let statements: Vec<String> = text
        .split(';')
        .map(|statement| {
            let is_it = statement
                .trim()
                .split_once('=')
                .is_some_and(|(name, _)| name.trim() == head);
            if is_it {
                assert!(statement.contains(from), "{statement}");
                done = true;
                statement.replacen(from, to, 1)
            } else {
                statement.to_string()
            }
        })
        .collect();
    assert!(done, "no #{id}");
    statements.join(";")
}

/// The statements round some geometry: millimetres, a context and a
/// representation of `kind` listing `items`.
pub fn wrapped(kind: &str, items: &str, geometry: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\n\
         FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));\nENDSEC;\nDATA;\n\
         #1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
         #2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
         #3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n\
         #4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) \
         REPRESENTATION_CONTEXT('',''));\n\
         #5={kind}('',({items}),#4);\n{geometry}ENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// The faces of polygons as `FACE_SURFACE`s with `POLY_LOOP`s that share
/// their points, from entity `first`; and the numbers of the faces.
pub fn poly_faces(polygons: &[Vec<Point3>], first: u64) -> (String, Vec<u64>) {
    use std::collections::HashMap;
    use std::fmt::Write as _;
    let mut text = String::new();
    let mut next = first;
    let mut id = || {
        next += 1;
        next - 1
    };
    let mut points: HashMap<[u64; 3], u64> = HashMap::new();
    let mut faces = Vec::new();
    for corners in polygons {
        let mut refs = Vec::new();
        for corner in corners {
            let key = corner.0.map(f64::to_bits);
            let point = *points.entry(key).or_insert_with(|| {
                let point = id();
                let [x, y, z] = corner.0;
                writeln!(text, "#{point}=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));").unwrap();
                point
            });
            refs.push(point);
        }
        let normal = (corners[1] - corners[0])
            .cross(corners[2] - corners[0])
            .normalize()
            .unwrap();
        let along = (corners[1] - corners[0]).normalize().unwrap();
        let list: Vec<String> = refs.iter().map(|point| format!("#{point}")).collect();
        let [a, b, c, d, e, f, g] = std::array::from_fn(|_| id());
        let real = |v: Vec3| format!("({:?},{:?},{:?})", v.x(), v.y(), v.z());
        writeln!(text, "#{a}=POLY_LOOP('',({}));", list.join(",")).unwrap();
        writeln!(text, "#{b}=FACE_OUTER_BOUND('',#{a},.T.);").unwrap();
        writeln!(text, "#{c}=DIRECTION('',{});", real(normal)).unwrap();
        writeln!(text, "#{d}=DIRECTION('',{});", real(along)).unwrap();
        writeln!(text, "#{e}=AXIS2_PLACEMENT_3D('',#{},#{c},#{d});", refs[0]).unwrap();
        writeln!(text, "#{f}=PLANE('',#{e});").unwrap();
        writeln!(text, "#{g}=FACE_SURFACE('',(#{b}),#{f},.T.);").unwrap();
        faces.push(g);
    }
    (text, faces)
}

pub fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
    ids.join(",")
}

/// A ball of flat triangles between `rings` parallels, outward, and what it
/// encloses.
pub fn faceted_ball(rings: usize, radius: f64) -> (Vec<Vec<Point3>>, f64) {
    use std::f64::consts::PI;
    let around = 2 * rings;
    let at = |ring: usize, step: usize| {
        let (sin, cos) = (PI * ring as f64 / rings as f64).sin_cos();
        let (y, x) = (2.0 * PI * (step % around) as f64 / around as f64).sin_cos();
        if ring == 0 || ring == rings {
            Point3::new(0.0, 0.0, radius * cos.signum())
        } else {
            Point3::new(radius * sin * x, radius * sin * y, radius * cos)
        }
    };
    let mut triangles = Vec::new();
    for ring in 0..rings {
        for step in 0..around {
            let [a, b] = [at(ring, step), at(ring, step + 1)];
            let [c, d] = [at(ring + 1, step), at(ring + 1, step + 1)];
            if ring > 0 {
                triangles.push(vec![a, d, b]);
            }
            if ring + 1 < rings {
                triangles.push(vec![a, c, d]);
            }
        }
    }
    let origin = Point3::new(0.0, 0.0, 0.0);
    let volume = triangles
        .iter()
        .map(|t| (t[0] - origin).dot((t[1] - origin).cross(t[2] - origin)) / 6.0)
        .sum();
    (triangles, volume)
}

/// One solid of planar triangles that share their edges.
pub fn facet_solid(topo: &mut Topology, triangles: &[Vec<Point3>]) -> SolidId {
    let mut mesh = remus_operations::tessellate::TriangleMesh::default();
    let mut places = std::collections::HashMap::new();
    for corner in triangles.iter().flatten() {
        let index = *places.entry(corner.0.map(f64::to_bits)).or_insert_with(|| {
            mesh.positions.push(*corner);
            u32::try_from(mesh.positions.len() - 1).unwrap()
        });
        mesh.indices.push(index);
    }
    remus_io::stl::import::import_mesh(topo, &mesh, 1e-7).unwrap()
}

/// The statement of entity `id`, from its kind on.
pub fn statement(text: &str, id: u64) -> &str {
    let head = format!("#{id}");
    text.split(';')
        .filter_map(|statement| statement.trim().split_once('='))
        .find(|(name, _)| name.trim() == head)
        .unwrap_or_else(|| panic!("no #{id}"))
        .1
        .trim()
}

/// What entity `id` refers to, in the order it does.
pub fn refs(text: &str, id: u64) -> Vec<u64> {
    let digits = |part: &str| -> String { part.chars().take_while(char::is_ascii_digit).collect() };
    let parts = statement(text, id).split('#').skip(1);
    parts.map(|part| digits(part).parse().unwrap()).collect()
}

/// `text` with `edges` in the list of `EDGE_LOOP` `id`.
pub fn with_loop(text: &str, id: u64, edges: &[u64]) -> String {
    let (head, _) = statement(text, id).rsplit_once('(').unwrap();
    edit(
        text,
        id,
        statement(text, id),
        &format!("{head}({}))", list(edges)),
    )
}

/// `text` with more statements at its end.
pub fn with_more(text: &str, more: &str) -> String {
    let end = text.rfind("ENDSEC;").unwrap();
    format!("{}{more}{}", &text[..end], &text[end..])
}

/// `text` with `items` listed first in the representation of its solids, and
/// the statements they need.
pub fn listing(text: &str, items: &str, more: &str) -> String {
    let shape = entities(text, "ADVANCED_BREP_SHAPE_REPRESENTATION")
        .first()
        .copied()
        .unwrap_or_else(|| entities(text, "SHAPE_REPRESENTATION")[0]);
    with_more(&edit(text, shape, "(#", &format!("({items},#")), more)
}

/// What is turned of a face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Way {
    /// Its normal alone, so that its loops contradict it.
    Normal,
    /// Its normal and its loops.
    Both,
}

/// Both.
pub const WAYS: [Way; 2] = [Way::Normal, Way::Both];

/// `text` with `faces` turned.
pub fn turned(text: &str, faces: &[u64], way: Way) -> String {
    let mut ids: Vec<u64> = faces.to_vec();
    if way == Way::Both {
        for &face in faces {
            // The last one is the surface.
            let (_, bounds) = refs(text, face)
                .split_last()
                .map(|(a, b)| (*a, b.to_vec()))
                .unwrap();
            ids.extend(bounds);
        }
    }
    let ids: std::collections::HashSet<u64> = ids.into_iter().collect();
    let flip = |part: &str| {
        let id = part.trim().strip_prefix('#')?.split_once('=')?.0.trim();
        ids.contains(&id.parse().ok()?).then(|| {
            let at = part.rfind(".T.").max(part.rfind(".F.")).unwrap();
            let to = if part[at..].starts_with(".T.") {
                ".F."
            } else {
                ".T."
            };
            format!("{}{to}{}", &part[..at], &part[at + 3..])
        })
    };
    text.split(';')
        .map(|part| flip(part).unwrap_or_else(|| part.to_string()))
        .collect::<Vec<_>>()
        .join(";")
}

pub fn faces(text: &str) -> Vec<u64> {
    entities(text, "ADVANCED_FACE")
}
