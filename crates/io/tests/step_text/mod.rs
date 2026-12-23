//! A STEP file written entity by entity, for fixtures whose exact statements
//! matter. Test files include it with `mod step_text;`.
#![allow(dead_code, clippy::unwrap_used)]

use std::fmt::Write as _;

use remus_io::limits::ImportLimits;
use remus_io::step::read_step_with_limits;
use remus_topology::Topology;

const fn flag(on: bool) -> &'static str {
    if on { ".T." } else { ".F." }
}

/// A STEP data section under construction: entities numbered from `#1`.
#[derive(Default)]
pub struct Step {
    data: String,
    next: u64,
}

impl Step {
    pub fn add(&mut self, body: &str) -> u64 {
        self.next += 1;
        writeln!(self.data, "#{} = {body};", self.next).unwrap();
        self.next
    }

    pub fn refs(ids: &[u64]) -> String {
        let ids: Vec<_> = ids.iter().map(|id| format!("#{id}")).collect();
        ids.join(",")
    }

    fn tuple(kind: &str, values: &[f64]) -> String {
        let values: Vec<_> = values.iter().map(|value| format!("{value:?}")).collect();
        format!("{kind}('',({}))", values.join(","))
    }

    pub fn point(&mut self, at: &[f64]) -> u64 {
        self.add(&Self::tuple("CARTESIAN_POINT", at))
    }

    pub fn direction(&mut self, along: &[f64]) -> u64 {
        self.add(&Self::tuple("DIRECTION", along))
    }

    pub fn vertex(&mut self, at: [f64; 3]) -> u64 {
        let point = self.point(&at);
        self.add(&format!("VERTEX_POINT('',#{point})"))
    }

    pub fn placement(&mut self, at: [f64; 3], axis: [f64; 3]) -> u64 {
        self.placement_along(at, axis, [1.0, 0.0, 0.0])
    }

    pub fn placement_along(&mut self, at: [f64; 3], axis: [f64; 3], x: [f64; 3]) -> u64 {
        let at = self.point(&at);
        let axis = self.direction(&axis);
        let reference = self.direction(&x);
        self.add(&format!(
            "AXIS2_PLACEMENT_3D('',#{at},#{axis},#{reference})"
        ))
    }

    pub fn line(&mut self, from: &[f64], along: &[f64]) -> u64 {
        let from = self.point(from);
        let along = self.direction(along);
        let vector = self.add(&format!("VECTOR('',#{along},1.)"));
        self.add(&format!("LINE('',#{from},#{vector})"))
    }

    /// A `PCURVE` on `surface` along a line.
    pub fn pcurve(&mut self, surface: u64, from: [f64; 2], along: [f64; 2]) -> u64 {
        let line = self.line(&from, &along);
        self.pcurve_of(surface, line)
    }

    /// A `PCURVE` on `surface` along the 2D curve `item`.
    pub fn pcurve_of(&mut self, surface: u64, item: u64) -> u64 {
        let context = self.add(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() \
REPRESENTATION_CONTEXT('2D SPACE','') )",
        );
        let representation = self.add(&format!(
            "DEFINITIONAL_REPRESENTATION('',(#{item}),#{context})"
        ));
        self.add(&format!("PCURVE('',#{surface},#{representation})"))
    }

    /// An edge from `from` to `to` with these pcurves on `curve`, which
    /// runs the same way when `same_sense`.
    pub fn edge(
        &mut self,
        curve: u64,
        (from, to): (u64, u64),
        pcurves: &[u64],
        same_sense: bool,
    ) -> u64 {
        let kind = if pcurves.len() == 2 {
            "SEAM_CURVE"
        } else {
            "SURFACE_CURVE"
        };
        let sense = flag(same_sense);
        let curve = if pcurves.is_empty() {
            curve
        } else {
            let pcurves = Self::refs(pcurves);
            self.add(&format!("{kind}('',#{curve},({pcurves}),.PCURVE_S1.)"))
        };
        self.add(&format!("EDGE_CURVE('',#{from},#{to},#{curve},{sense})"))
    }

    pub fn face(&mut self, uses: &[(u64, bool)], surface: u64, same_sense: bool) -> u64 {
        let uses: Vec<_> = uses
            .iter()
            .map(|&(edge, forward)| {
                self.add(&format!("ORIENTED_EDGE('',*,*,#{edge},{})", flag(forward)))
            })
            .collect();
        let edge_loop = self.add(&format!("EDGE_LOOP('',({}))", Self::refs(&uses)));
        let bound = self.add(&format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));
        self.add(&format!(
            "ADVANCED_FACE('',(#{bound}),#{surface},{})",
            flag(same_sense)
        ))
    }

    pub fn plane(&mut self, z: f64, up: f64) -> u64 {
        let placement = self.placement([0.0, 0.0, z], [0.0, 0.0, up]);
        self.add(&format!("PLANE('',#{placement})"))
    }

    /// The file of one solid with these faces, its angles in radians.
    pub fn file(self, faces: &[u64]) -> String {
        self.file_in(faces, false)
    }

    pub fn file_in(mut self, faces: &[u64], degrees: bool) -> String {
        let shell = self.add(&format!("CLOSED_SHELL('',({}))", Self::refs(faces)));
        let brep = self.add(&format!("MANIFOLD_SOLID_BREP('solid',#{shell})"));
        let length = self.add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )");
        let mut angle = self.add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )");
        if degrees {
            let exponents = self.add("DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.)");
            let measure = self.add(&format!(
                "PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({:?}),#{angle})",
                std::f64::consts::PI / 180.0
            ));
            angle = self.add(&format!(
                "( CONVERSION_BASED_UNIT('DEGREE',#{measure}) NAMED_UNIT(#{exponents}) PLANE_ANGLE_UNIT() )"
            ));
        }
        let solid_angle = self.add("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )");
        let uncertainty = self.add(&format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{length},'distance_accuracy_value','')"
        ));
        let context = self.add(&format!(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) \
GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid_angle})) REPRESENTATION_CONTEXT('','') )"
        ));
        self.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('solid',(#{brep}),#{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
FILE_NAME('solid.stp','2026-12-23T00:00:00',(''),(''),'','','');\n\
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.data
        )
    }
}

/// The fewest geometry items a budget has to allow for `step` to import.
pub fn geometry_items(step: &str) -> usize {
    (1..2000)
        .find(|&max_model_entities| {
            let limits = ImportLimits {
                max_model_entities,
                ..ImportLimits::default()
            };
            read_step_with_limits(step, &mut Topology::new(), limits).is_ok()
        })
        .unwrap()
}
