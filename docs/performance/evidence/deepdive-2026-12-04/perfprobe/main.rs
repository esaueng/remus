//! Sampling-profiler harness for Remus workloads (see README.md).
//!
//! perfprobe <workload> [seconds] [outdir]
#![allow(clippy::unwrap_used)]

use std::collections::HashMap;
use std::hint::black_box;
use std::time::{Duration, Instant};

use remus_topology::Topology;
use remus_topology::solid::SolidId;

const HOLDER: &str = include_str!(
    concat!(env!("CARGO_MANIFEST_DIR"), "/../../crates/io/tests/data/shapr3d_hammer_holder.step")
);

fn holder() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let s = remus_io::step::reader::read_step(HOLDER, &mut topo).unwrap();
    (topo, s[0])
}

type Work = Box<dyn FnMut()>;

fn fresh_caches() {
    drop(remus_wasm::kernel::RemusKernel::new());
    remus_algo::pcurve_memo::set_thread_pcurve_memo_capacity(0);
    remus_algo::wire_area_memo::set_thread_wire_area_memo_capacity(0);
    remus_algo::ray_geom_memo::set_thread_ray_geom_memo_capacity(0);
    remus_check::properties::face_cache::clear_thread_face_cache();
    remus_operations::measure::clear_thread_volume_memo();
    remus_operations::measure::clear_measurement_reuse();
    remus_operations::measure::clear_thread_nurbs_area_memo();
    remus_operations::measure::clear_thread_face_box_memo();
    remus_operations::tessellate::clear_face_mesh_cache();
    remus_operations::tessellate::clear_mesh_reuse();
    remus_operations::query::disable_thread_crossing_memo();
    drop(remus_wasm::kernel::RemusKernel::new());
}

fn moved_face(topo: &Topology, solid: SolidId) -> remus_topology::face::FaceId {
    use remus_topology::face::FaceSurface;
    let mut best = None;
    for face in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        let FaceSurface::Plane { normal, .. } = data.surface() else { continue };
        let nx = if data.is_reversed() { -normal.x() } else { normal.x() };
        if nx <= 0.99 { continue; }
        let gap = (remus_operations::measure::face_area(topo, face, 0.05).unwrap() - 1045.93).abs();
        if best.is_none_or(|(g, _)| gap < g) { best = Some((gap, face)); }
    }
    best.unwrap().1
}

fn workload(name: &str) -> Work {
    use remus_math::mat::Mat4;
    use remus_operations::boolean::{BooleanOp, boolean};
    use remus_operations::transform::transform_solid;
    use remus_operations::{measure, primitives, tessellate, validate};
    match name {
        "holder_import" => Box::new(|| {
            black_box(holder());
        }),
        "holder_validate" => {
            let (t, s) = holder();
            Box::new(move || {
                black_box(validate::validate_solid(&t, s).unwrap());
            })
        }
        "holder_mass" => {
            let (t, s) = holder();
            Box::new(move || {
                black_box(measure::mass_properties(&t, s).unwrap());
            })
        }
        "holder_volume" => {
            let (t, s) = holder();
            Box::new(move || {
                black_box(measure::solid_volume(&t, s, 0.01).unwrap());
            })
        }
        "holder_tess" => {
            let (t, s) = holder();
            Box::new(move || {
                black_box(tessellate::tessellate_solid(&t, s, 0.05).unwrap());
            })
        }
        "holder_tess_fine" => {
            let (t, s) = holder();
            Box::new(move || {
                black_box(tessellate::tessellate_solid(&t, s, 0.005).unwrap());
            })
        }
        "fuse_box_box" => Box::new(|| {
            let mut topo = Topology::new();
            let a = primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
            let b = primitives::make_box(&mut topo, 5.0, 5.0, 5.0).unwrap();
            transform_solid(&mut topo, b, &Mat4::translation(5.0, 5.0, 5.0)).unwrap();
            black_box(boolean(&mut topo, BooleanOp::Fuse, a, b).unwrap());
        }),
        "cut_box_cyl" => Box::new(|| {
            let mut topo = Topology::new();
            let a = primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
            let c = primitives::make_cylinder(&mut topo, 3.0, 20.0).unwrap();
            black_box(boolean(&mut topo, BooleanOp::Cut, a, c).unwrap());
        }),
        "intersect_box_sphere" => Box::new(|| {
            let mut topo = Topology::new();
            let a = primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
            let s = primitives::make_sphere(&mut topo, 8.0, 16).unwrap();
            black_box(boolean(&mut topo, BooleanOp::Intersect, a, s).unwrap());
        }),
        "mesh_sphere_fine" => {
            let mut topo = Topology::new();
            let s = primitives::make_sphere(&mut topo, 10.0, 16).unwrap();
            Box::new(move || {
                black_box(tessellate::tessellate_solid(&topo, s, 0.01).unwrap());
            })
        }
        "multi_boolean" => Box::new(|| {
            let mut topo = Topology::new();
            let mut result = primitives::make_box(&mut topo, 50.0, 50.0, 10.0).unwrap();
            for &x in &[-15.0, -5.0, 5.0, 15.0] {
                for &y in &[-15.0, -5.0, 5.0, 15.0] {
                    let cyl = primitives::make_cylinder(&mut topo, 3.0, 20.0).unwrap();
                    transform_solid(&mut topo, cyl, &Mat4::translation(x, y, -5.0)).unwrap();
                    result = boolean(&mut topo, BooleanOp::Cut, result, cyl).unwrap();
                }
            }
            black_box(result);
        }),
        "holder_move" => {
            let (t, s) = holder();
            let face = moved_face(&t, s);
            Box::new(move || {
                fresh_caches();
                let mut topo = t.clone();
                black_box(remus_operations::push_pull::move_faces(&mut topo, s, &[face], -6.0).unwrap());
            })
        }
        "holder_relations" => {
            let (t, s) = holder();
            Box::new(move || {
                fresh_caches();
                black_box(remus_operations::query::solid_edge_relations(&t, s, None).unwrap());
            })
        }
        "holder_recognize" => {
            let (t, s) = holder();
            Box::new(move || {
                fresh_caches();
                black_box(remus_operations::feature_recognition::recognize_features(&t, s, 0.08).unwrap());
            })
        }
        "holder_display_mesh" => {
            let (t, s) = holder();
            Box::new(move || {
                fresh_caches();
                black_box(tessellate::tessellate_solid(&t, s, 0.0148).unwrap());
            })
        }
        w if w.starts_with("fuse_in_doc_") => {
            let parked: usize = w["fuse_in_doc_".len()..].parse().unwrap();
            let mut topo = Topology::new();
            for i in 0..parked {
                let b = primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
                transform_solid(&mut topo, b, &Mat4::translation(10.0 + 2.0 * (i % 40) as f64, 2.0 * (i / 40) as f64, 0.0)).unwrap();
            }
            let a = primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
            let b = primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
            transform_solid(&mut topo, b, &Mat4::translation(0.5, 0.0, 0.0)).unwrap();
            Box::new(move || {
                black_box(boolean(&mut topo, BooleanOp::Fuse, a, b).unwrap());
            })
        }
        w if w.starts_with("kfuse_") || w.starts_with("kfusenocp_") => {
            let cp = w.starts_with("kfuse_");
            let parked: usize = w.rsplit('_').next().unwrap().parse().unwrap();
            let mut k = remus_wasm::kernel::RemusKernel::new();
            let mut ids = Vec::new();
            for i in 0..parked + 2 {
                let id = k.make_box_solid(1.0, 1.0, 1.0).unwrap();
                ids.push(id);
                let x = if i < parked { 1000.0 + i as f64 * 10.0 } else if i == parked + 1 { 0.5 } else { 0.0 };
                k.transform_solid_binding(id, vec![1., 0., 0., x, 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1.]).unwrap();
            }
            let (a, b) = (ids[parked], ids[parked + 1]);
            Box::new(move || {
                let c = if cp { Some(k.checkpoint().unwrap()) } else { None };
                black_box(k.fuse(a, b).unwrap());
                if let Some(c) = c { k.discard_checkpoint(c).ok(); }
            })
        }
        other => panic!("unknown workload {other}"),
    }
}

fn census() {
    use remus_topology::face::FaceSurface;
    let (t, s) = holder();
    let mut kinds = std::collections::BTreeMap::new();
    for f in remus_topology::explorer::solid_faces(&t, s).unwrap() {
        let face = t.face(f).unwrap();
        match face.surface() {
            FaceSurface::Nurbs(n) => {
                let w = n.weights().iter().flatten().copied().collect::<Vec<_>>();
                let uni = w.iter().all(|x| x.to_bits() == w[0].to_bits());
                let su = n.knots_u().windows(2).filter(|k| k[1] > k[0]).count();
                let sv = n.knots_v().windows(2).filter(|k| k[1] > k[0]).count();
                println!("nurbs deg {}x{} uniform_w {} spans {}x{} cps {}x{}", n.degree_u(), n.degree_v(), uni, su, sv, n.control_points().len(), n.control_points()[0].len());
            }
            other => { *kinds.entry(format!("{:?}", std::mem::discriminant(other))).or_insert(0) += 1; }
        }
    }
    println!("{kinds:?}");
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("census") { census(); return; }
    if std::env::args().nth(1).as_deref() == Some("lines") {
        for w in ["holder_validate", "holder_volume", "holder_mass", "holder_move"] {
            let mut work = workload(w);
            remus_check::perf::reset_integration();
            work();
            println!("{w}: {:?}", remus_check::perf::integration_snapshot());
        }
        return;
    }
    let args: Vec<String> = std::env::args().collect();
    let name = args.get(1).expect("workload").clone();
    let secs: f64 = args.get(2).map_or(10.0, |s| s.parse().unwrap());
    let out = args.get(3).cloned().unwrap_or_else(|| ".".into());
    let profile = std::env::var("NOPROF").is_err();
    let mut work = workload(&name);
    let t0 = Instant::now();
    work();
    let first = t0.elapsed();
    let guard = profile.then(|| {
        pprof::ProfilerGuardBuilder::default()
            .frequency(997)
            .blocklist(&["libc", "libgcc", "pthread", "vdso"])
            .build()
            .unwrap()
    });
    let start = Instant::now();
    let mut times = Vec::new();
    while start.elapsed() < Duration::from_secs_f64(secs) || times.len() < 3 {
        let t = Instant::now();
        work();
        times.push(t.elapsed().as_secs_f64() * 1e3);
    }
    times.sort_by(f64::total_cmp);
    let med = times[times.len() / 2];
    println!(
        "{name}: first {:.2} ms, runs {}, min {:.3} ms, median {:.3} ms, max {:.3} ms",
        first.as_secs_f64() * 1e3,
        times.len(),
        times[0],
        med,
        times[times.len() - 1]
    );
    let Some(guard) = guard else { return };
    let report = guard.report().build().unwrap();
    let svg = std::fs::File::create(format!("{out}/{name}.svg")).unwrap();
    report.flamegraph(svg).unwrap();
    let mut selfc: HashMap<String, isize> = HashMap::new();
    let mut incl: HashMap<String, isize> = HashMap::new();
    let mut total = 0isize;
    for (frames, count) in &report.data {
        total += count;
        let names: Vec<String> = frames
            .frames
            .iter()
            .flat_map(|f| f.iter().map(|s| clean(&s.name())))
            .collect();
        if let Some(leaf) = names.first() {
            *selfc.entry(leaf.clone()).or_default() += count;
        }
        let mut seen = std::collections::HashSet::new();
        for n in names {
            if seen.insert(n.clone()) {
                *incl.entry(n).or_default() += count;
            }
        }
    }
    let mut text = format!("{name}: {total} samples, median {med:.3} ms\n\n== self ==\n");
    let mut v: Vec<_> = selfc.into_iter().collect();
    v.sort_by(|a, b| b.1.cmp(&a.1));
    for (n, c) in v.iter().take(45) {
        text += &format!("{:6.2}% {}\n", 100.0 * *c as f64 / total as f64, n);
    }
    text += "\n== inclusive ==\n";
    let mut v: Vec<_> = incl.into_iter().collect();
    v.sort_by(|a, b| b.1.cmp(&a.1));
    for (n, c) in v.iter().filter(|(n, _)| n.contains("remus")).take(90) {
        text += &format!("{:6.2}% {}\n", 100.0 * *c as f64 / total as f64, n);
    }
    std::fs::write(format!("{out}/{name}.txt"), text).unwrap();
}

fn clean(s: &str) -> String {
    let s = match s.rfind("::h") {
        Some(i) if s.len() - i == 19 => &s[..i],
        _ => s,
    };
    s.to_string()
}
