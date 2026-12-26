//! The trim of a rim's `PCURVE`, derived where the file declares none, on
//! cylinders metres in size.
//!
//! The end of a rim's trace is the lift of its vertex one turn from the
//! start. The reader told it from the start by comparing the turn, divided
//! by the radius, with 1e-6 of the height, both in millimetres: past a
//! radius times a height of about 6.3 m^2 no lift was left and the file was
//! refused with "derives an empty parameter range" or "has no derived trim
//! certified on its 3D edge".
//!
//! The file is the reference kernel's cylinder of radius 8 and height 16 in
//! larger units. Its numbers do not change, only what one of them measures.
//!
//! An open rim can end as close to its start as the lift that is none: a rib
//! 10 mm wide on a shell 6 m across and 6 m tall sweeps 0.003 radians.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_io::step::read_step_with_report;
use remus_operations::measure::mass_properties;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;

const CYLINDER: &str = include_str!("data/reference_cylinder_r8_h16.step");
const MILLIMETRE: &str = "SI_UNIT(.MILLI.,.METRE.)";

#[test]
fn a_full_rim_trace_is_derived_at_every_size() {
    assert_eq!(CYLINDER.matches(MILLIMETRE).count(), 1);
    // Radius times height: 128 mm^2, 0.0128, 1.28, and past the old limit
    // 128 m^2 (a tank 16 m across).
    for (unit, millimetres) in [
        ("SI_UNIT(.MILLI.,.METRE.)", 1.0),
        ("SI_UNIT(.CENTI.,.METRE.)", 10.0),
        ("SI_UNIT(.DECI.,.METRE.)", 100.0),
        ("SI_UNIT($,.METRE.)", 1000.0),
    ] {
        let text = CYLINDER.replace(MILLIMETRE, unit);
        let mut topo = Topology::new();
        let read =
            read_step_with_report(&text, &mut topo).unwrap_or_else(|e| panic!("{unit}: {e}"));
        let [solid] = read.solids() else {
            panic!("{unit}: one solid expected");
        };
        assert_eq!(read.diagnostics(), [], "{unit}");
        let volume = mass_properties(&topo, *solid).unwrap().mass;
        let expected = PI * 64.0 * 16.0 * f64::powi(millimetres, 3);
        assert!(
            (volume - expected).abs() <= 1e-12 * expected,
            "{unit}: {volume} against {expected}"
        );
        assert!(validate_solid(&topo, *solid).unwrap().is_valid(), "{unit}");
    }
}

/// What every [`ring_sector`] states the same way.
const SECTOR_FRAME: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#5))
GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3,#4)) REPRESENTATION_CONTEXT('',''));
#2=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#3=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
#4=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());
#5=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#2,'distance_accuracy_value','');
#6=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#7),#1);
#7=MANIFOLD_SOLID_BREP('',#8);
#8=CLOSED_SHELL('',(#900,#901,#910,#911,#920,#921));
#9=(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT()
REPRESENTATION_CONTEXT('2D SPACE',''));
#10=DIRECTION('',(1.,0.,0.));
#11=DIRECTION('',(0.,0.,1.));
#12=DIRECTION('',(0.,0.,-1.));
#13=VECTOR('',#11,1.);
#14=DIRECTION('',(1.,0.));
#15=DIRECTION('',(-1.,0.));
";

/// A sector of the ring between `0.9 * radius` and `radius` whose outer rims
/// are `arc` long, turned to `start`, in millimetres. Each rim states a `LINE`
/// on its cylinder and no trim: the upper rims run with the turn, the lower
/// ones against it.
fn ring_sector(radius: f64, height: f64, arc: f64, start: f64) -> String {
    // An entity's number is its kind and then which one it is: `i` inner or
    // outer, `j` first or last, `k` lower or upper.
    let mut lines = Vec::new();
    let radii = [0.9 * radius, radius];
    let heights = [0.0, height];
    for j in 0..2 {
        let (sin, cos) = (start + [0.0, arc / radius][j]).sin_cos();
        let (nx, ny) = if j == 0 { (sin, -cos) } else { (-sin, cos) };
        for (i, r) in radii.into_iter().enumerate() {
            let (x, y) = (r * cos, r * sin);
            for (k, z) in heights.into_iter().enumerate() {
                lines.push(format!(
                    "#1{i}{j}{k}=CARTESIAN_POINT('',({x:.12},{y:.12},{z:.12}))"
                ));
                lines.push(format!("#2{i}{j}{k}=VERTEX_POINT('',#1{i}{j}{k})"));
            }
            // Up along the cylinder.
            lines.push(format!("#30{i}{j}=LINE('',#1{i}{j}0,#13)"));
            lines.push(format!(
                "#31{i}{j}=EDGE_CURVE('',#2{i}{j}0,#2{i}{j}1,#30{i}{j},.T.)"
            ));
        }
        // Outwards along the radius.
        lines.push(format!("#40{j}=DIRECTION('',({cos:.16},{sin:.16},0.))"));
        lines.push(format!("#41{j}=VECTOR('',#40{j},1.)"));
        for k in 0..2 {
            lines.push(format!("#42{j}{k}=LINE('',#10{j}{k},#41{j})"));
            lines.push(format!(
                "#43{j}{k}=EDGE_CURVE('',#20{j}{k},#21{j}{k},#42{j}{k},.T.)"
            ));
        }
        lines.push(format!("#44{j}=DIRECTION('',({nx:.16},{ny:.16},0.))"));
        lines.push(format!("#45{j}=AXIS2_PLACEMENT_3D('',#10{j}0,#44{j},#11)"));
        lines.push(format!("#46{j}=PLANE('',#45{j})"));
    }
    for (k, z) in heights.into_iter().enumerate() {
        let (axis, along, from, to) = [(12, 15, 1, 0), (11, 14, 0, 1)][k];
        lines.push(format!("#50{k}=CARTESIAN_POINT('',(0.,0.,{z:.12}))"));
        lines.push(format!("#51{k}=AXIS2_PLACEMENT_3D('',#50{k},#{axis},#10)"));
        lines.push(format!("#52{k}=PLANE('',#51{k})"));
        lines.push(format!("#53{k}=CARTESIAN_POINT('',(0.,{z:.12}))"));
        lines.push(format!("#54{k}=VECTOR('',#{along},1.)"));
        lines.push(format!("#55{k}=LINE('',#53{k},#54{k})"));
        lines.push(format!(
            "#56{k}=DEFINITIONAL_REPRESENTATION('',(#55{k}),#9)"
        ));
        for (i, r) in radii.into_iter().enumerate() {
            lines.push(format!("#60{i}{k}=CIRCLE('',#51{k},{r:.12})"));
            lines.push(format!("#61{i}{k}=PCURVE('',#63{i},#56{k})"));
            lines.push(format!(
                "#62{i}{k}=SURFACE_CURVE('',#60{i}{k},(#61{i}{k}),.PCURVE_S1.)"
            ));
            lines.push(format!(
                "#64{i}{k}=EDGE_CURVE('',#2{i}{from}{k},#2{i}{to}{k},#62{i}{k},.T.)"
            ));
        }
    }
    lines.push("#16=AXIS2_PLACEMENT_3D('',#500,#11,#10)".into());
    for (i, r) in radii.into_iter().enumerate() {
        lines.push(format!("#63{i}=CYLINDRICAL_SURFACE('',#16,{r:.12})"));
    }
    for (face, surface, same, uses) in [
        (900, 460, "T", ["4300T", "3110T", "4301F", "3100F"]),
        (901, 461, "T", ["4310F", "3101T", "4311T", "3111F"]),
        (910, 520, "T", ["6410T", "4300F", "6400F", "4310T"]),
        (911, 521, "T", ["6411T", "4311F", "6401F", "4301T"]),
        (920, 630, "F", ["6400T", "3100T", "6401T", "3101F"]),
        (921, 631, "T", ["6410F", "3111T", "6411F", "3110F"]),
    ] {
        for (at, name) in uses.into_iter().enumerate() {
            let (edge, sense) = name.split_at(4);
            lines.push(format!(
                "#{face}{at}=ORIENTED_EDGE('',*,*,#{edge},.{sense}.)"
            ));
        }
        lines.push(format!(
            "#{face}8=EDGE_LOOP('',(#{face}0,#{face}1,#{face}2,#{face}3))"
        ));
        lines.push(format!("#{face}9=FACE_OUTER_BOUND('',#{face}8,.T.)"));
        lines.push(format!(
            "#{face}=ADVANCED_FACE('',(#{face}9),#{surface},.{same}.)"
        ));
    }
    format!(
        "{SECTOR_FRAME}{};\nENDSEC;\nEND-ISO-10303-21;\n",
        lines.join(";\n")
    )
}

#[test]
fn a_short_arc_is_trimmed_at_every_height() {
    for (radius, height, arc) in [
        // Read before the end was told from the start by the whole turn.
        (3000.0, 6000.0, 10.0),
        (3000.0, 6000.0, 17.0),
        (8000.0, 16000.0, 100.0),
        // Read only since.
        (100.0, 1000.0, 5.0),
        (1500.0, 3000.0, 5.0),
        (1000.0, 10000.0, 11.0),
        // Lost to 1e-6 of the height either way.
        (1000.0, 10000.0, 5.0),
        (5000.0, 2000.0, 8.0),
        (2500.0, 3000.0, 5.0),
        (1500.0, 5000.0, 5.0),
        (8000.0, 16000.0, 0.5),
        // No short arc: past a quarter, a half and most of a turn.
        (1000.0, 10000.0, 2000.0),
        (1000.0, 10000.0, 4000.0),
        (1000.0, 10000.0, 6200.0),
    ] {
        // From the seam, off it, and across it.
        for start in [0.0, 1.0, TAU - 0.5 * arc / radius] {
            let case = format!("R={radius} H={height} arc={arc} from {start}");
            let mut topo = Topology::new();
            let text = ring_sector(radius, height, arc, start);
            let read = read_step_with_report(&text, &mut topo)
                .unwrap_or_else(|error| panic!("{case}: {error}"));
            let [solid] = read.solids() else {
                panic!("{case}: one solid expected");
            };
            assert_eq!(read.diagnostics(), [], "{case}");
            let volume = mass_properties(&topo, *solid).unwrap().mass;
            let expected = 0.5 * arc * radius * (1.0 - 0.81) * height;
            assert!(
                (volume - expected).abs() <= 1e-9 * expected,
                "{case}: {volume} against {expected}"
            );
            assert!(validate_solid(&topo, *solid).unwrap().is_valid(), "{case}");
        }
    }
}
