//! scratch
use remus_topology::Topology;
use remus_mesh::carrier::distance;
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let size: f64 = args[1].parse().unwrap();
    for f in &args[2..] {
        let text = std::fs::read_to_string(f).unwrap();
        let mut topo = Topology::new();
        let solids = remus_io::step::read_step(&text, &mut topo).unwrap();
        let faces = remus_topology::explorer::solid_faces(&topo, solids[0]).unwrap();
        println!("== {f}");
        let o = remus_mesh::MeshOptions::new(size);
        let seed = remus_mesh::seed::seed_solid(&topo, solids[0], size).unwrap();
        let mut shortest: Vec<(f64, [u32;2])> = seed.chains.iter().map(|c| (c.carrier.length(), c.faces)).collect();
        shortest.sort_by(|a,b| a.0.total_cmp(&b.0));
        for c in seed.chains.iter().filter(|c| c.carrier.length() < 1e-3) {
            let (a, b) = (c.nodes[0], c.nodes[c.nodes.len()-1]);
            println!("tiny {:?} len {:e} s {:?}", c.nodes, c.carrier.length(), c.s);
            for t in seed.triangles.iter().filter(|t| t.contains(&a) || t.contains(&b)) { println!("  {t:?} {:?}", t.map(|v| seed.positions[v as usize].0)); }
        }
        println!("shortest edges {:?}", &shortest[..shortest.len().min(5)]);
        for (i, id) in faces.iter().enumerate() {
            let tag = topo.face(*id).unwrap().surface().type_tag();
            let mut worst = (0.0, 0, remus_math::vec::Point3::new(0.,0.,0.));
            for (t, g) in seed.triangles.iter().zip(&seed.tags) { if *g as usize == i { for v in t { let p = seed.positions[*v as usize]; if let Some(f) = seed.faces[i].project(p, None) { let d = distance(f.point, p); if d > worst.0 { worst = (d, *v, p); } } else { println!("noproj {i} {p:?}"); } } } }
            if worst.0 > 1e-6 { println!("seed face {i} {tag} worst {:.3e} node {} fixed {} at {:?}", worst.0, worst.1, seed.fixed[worst.1 as usize], worst.2.0); }
            if tag == "nurbs" { if let remus_topology::face::FaceSurface::Nurbs(n) = topo.face(*id).unwrap().surface() { println!("face {i} nurbs du {:?} dv {:?} ku {} kv {} deg {} {} peru {} perv {}", n.domain_u(), n.domain_v(), n.knots_u().len(), n.knots_v().len(), n.degree_u(), n.degree_v(), n.is_periodic_u(), n.is_periodic_v()); } }
        }
        let work = remus_mesh::remesh::remesh(seed, &o).unwrap();
        let mut bad: Vec<(f64, usize)> = (0..work.tris.len()).filter(|&t| work.is_live(t)).map(|t| (work.quality(t as u32), t)).collect();
        bad.sort_by(|a,b| a.0.total_cmp(&b.0));
        for (q, t) in bad.iter().take(6) { println!("q {q:.4} tag {} {}", work.tags[*t], topo.face(faces[work.tags[*t] as usize]).unwrap().surface().type_tag()); for v in work.tris[*t] { println!("   {:?} {:?} n {:?}", work.pos[v as usize].0, work.kind[v as usize], work.sides[v as usize].iter().map(|s| (s.tag, s.uv, s.normal.map(|n| n.0))).collect::<Vec<_>>()); } }
    }
}
