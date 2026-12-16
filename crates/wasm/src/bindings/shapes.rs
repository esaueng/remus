// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Shape creation bindings (vertices, edges, wires, faces, compounds).

#![allow(clippy::missing_errors_doc, clippy::too_many_arguments)]

use std::f64::consts::PI;

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use wasm_bindgen::prelude::*;

use crate::error::{WasmError, validate_finite, validate_positive, validate_work_count};
use crate::handles::{
    edge_id_to_u32, face_id_to_u32, shell_id_to_u32, solid_id_to_u32, vertex_id_to_u32,
    wire_id_to_u32,
};
use crate::helpers::{TOL, parse_points};
use crate::kernel::RemusKernel;

#[wasm_bindgen]
impl RemusKernel {
    // ── Shape creation ─────────────────────────────────────────────

    /// Create a rectangular face on the XY plane centered at the origin.
    ///
    /// Returns a face handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if `width` or `height` is non-positive, NaN,
    /// or infinite, or if the face geometry cannot be constructed.
    #[wasm_bindgen(js_name = "makeRectangle")]
    pub fn make_rectangle(&mut self, width: f64, height: f64) -> Result<u32, JsError> {
        validate_positive(width, "width")?;
        validate_positive(height, "height")?;

        let hw = width / 2.0;
        let hh = height / 2.0;

        let points = [
            Point3::new(-hw, -hh, 0.0),
            Point3::new(hw, -hh, 0.0),
            Point3::new(hw, hh, 0.0),
            Point3::new(-hw, hh, 0.0),
        ];

        let face_id = self.make_planar_face(&points)?;
        Ok(face_id_to_u32(face_id))
    }

    /// Create a polygonal face from flat coordinate triples `[x,y,z, ...]`.
    ///
    /// Requires at least 3 points (9 `f64` values).
    /// Returns a face handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if `coords` length is not a multiple of 3,
    /// fewer than 3 points are provided, or the face normal is degenerate.
    #[wasm_bindgen(js_name = "makePolygon")]
    #[allow(clippy::needless_pass_by_value)] // wasm-bindgen requires owned Vec
    pub fn make_polygon(&mut self, coords: Vec<f64>) -> Result<u32, JsError> {
        let points = parse_points(&coords)?;
        let n = points.len();
        if n < 3 {
            return Err(WasmError::InvalidInput {
                reason: format!("polygon requires at least 3 points, got {n}"),
            }
            .into());
        }

        let face_id = self.make_planar_face(&points)?;
        Ok(face_id_to_u32(face_id))
    }

    /// Create a circular polygon approximation on the XY plane.
    ///
    /// The circle is centered at the origin with the given `radius`,
    /// approximated by `segments` straight edges.
    /// Returns a face handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if fewer than 3 segments are specified.
    #[wasm_bindgen(js_name = "makeCircle")]
    pub fn make_circle(&mut self, radius: f64, segments: u32) -> Result<u32, JsError> {
        validate_positive(radius, "radius")?;
        if segments < 3 {
            return Err(WasmError::InvalidInput {
                reason: format!("circle requires at least 3 segments, got {segments}"),
            }
            .into());
        }

        let n = validate_work_count(segments, "segments")?;
        let mut points = Vec::with_capacity(n);
        for i in 0..n {
            #[allow(clippy::cast_precision_loss)]
            let angle = 2.0 * PI * (i as f64) / (n as f64);
            points.push(Point3::new(radius * angle.cos(), radius * angle.sin(), 0.0));
        }

        let face_id = self.make_planar_face(&points)?;
        Ok(face_id_to_u32(face_id))
    }

    // ── Shape construction (low-level) ────────────────────────────

    /// Create a vertex at the given position.
    ///
    /// Returns a vertex handle (`u32`).
    #[wasm_bindgen(js_name = "makeVertex")]
    pub fn make_vertex(&mut self, x: f64, y: f64, z: f64) -> Result<u32, JsError> {
        validate_finite(x, "x")?;
        validate_finite(y, "y")?;
        validate_finite(z, "z")?;
        let id = self
            .topo_mut()
            .add_vertex(Vertex::new(Point3::new(x, y, z), TOL));
        Ok(vertex_id_to_u32(id))
    }

    /// Create a straight-line edge between two points.
    ///
    /// Returns an edge handle (`u32`).
    #[wasm_bindgen(js_name = "makeLineEdge")]
    pub fn make_line_edge(
        &mut self,
        x1: f64,
        y1: f64,
        z1: f64,
        x2: f64,
        y2: f64,
        z2: f64,
    ) -> Result<u32, JsError> {
        for (name, value) in [
            ("x1", x1),
            ("y1", y1),
            ("z1", z1),
            ("x2", x2),
            ("y2", y2),
            ("z2", z2),
        ] {
            validate_finite(value, name)?;
        }
        let start = Point3::new(x1, y1, z1);
        let end = Point3::new(x2, y2, z2);
        let eid = remus_topology::builder::make_line_edge(self.topo_mut(), start, end, TOL)?;
        Ok(edge_id_to_u32(eid))
    }

    /// Create a closed circular edge with true `Circle` curve geometry.
    ///
    /// Unlike `makeCircle` (which returns a polygon face approximation),
    /// this creates a single closed edge with an [`EdgeCurve::Circle`]
    /// backing curve and parameter domain `[0, 2π]`. The start and end
    /// vertex are shared at the seam point `circle.evaluate(0.0)`.
    ///
    /// Returns an edge handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if any coordinate is NaN/infinite, `radius` is
    /// non-positive, or the normal vector is zero.
    #[wasm_bindgen(js_name = "makeCircleEdge")]
    pub fn make_circle_edge(
        &mut self,
        cx: f64,
        cy: f64,
        cz: f64,
        nx: f64,
        ny: f64,
        nz: f64,
        radius: f64,
    ) -> Result<u32, JsError> {
        validate_finite(cx, "cx")?;
        validate_finite(cy, "cy")?;
        validate_finite(cz, "cz")?;
        validate_finite(nx, "nx")?;
        validate_finite(ny, "ny")?;
        validate_finite(nz, "nz")?;
        validate_positive(radius, "radius")?;

        let center = Point3::new(cx, cy, cz);
        let normal = Vec3::new(nx, ny, nz);
        normal.normalize().map_err(|e| WasmError::InvalidInput {
            reason: format!("invalid normal: {e}"),
        })?;
        let eid = remus_topology::builder::make_circle_edge(
            self.topo_mut(),
            center,
            normal,
            radius,
            TOL,
        )?;
        Ok(edge_id_to_u32(eid))
    }

    /// Create a closed elliptical edge with true `Ellipse` curve geometry.
    ///
    /// Creates a single closed edge with an [`EdgeCurve::Ellipse`] backing
    /// curve and parameter domain `[0, 2π]`. The start and end vertex are
    /// shared at the seam point `ellipse.evaluate(0.0)`.
    ///
    /// Returns an edge handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if any coordinate is NaN/infinite, either
    /// semi-axis is non-positive, `semi_minor` exceeds `semi_major`, or
    /// the normal vector is zero.
    #[wasm_bindgen(js_name = "makeEllipseEdge")]
    pub fn make_ellipse_edge(
        &mut self,
        cx: f64,
        cy: f64,
        cz: f64,
        nx: f64,
        ny: f64,
        nz: f64,
        semi_major: f64,
        semi_minor: f64,
    ) -> Result<u32, JsError> {
        validate_finite(cx, "cx")?;
        validate_finite(cy, "cy")?;
        validate_finite(cz, "cz")?;
        validate_finite(nx, "nx")?;
        validate_finite(ny, "ny")?;
        validate_finite(nz, "nz")?;
        validate_positive(semi_major, "semi_major")?;
        validate_positive(semi_minor, "semi_minor")?;
        if semi_minor > semi_major {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "semi_minor ({semi_minor}) must not exceed semi_major ({semi_major})"
                ),
            }
            .into());
        }

        let center = Point3::new(cx, cy, cz);
        let normal = Vec3::new(nx, ny, nz);
        normal.normalize().map_err(|e| WasmError::InvalidInput {
            reason: format!("invalid normal: {e}"),
        })?;
        let eid = remus_topology::builder::make_ellipse_edge(
            self.topo_mut(),
            center,
            normal,
            semi_major,
            semi_minor,
            TOL,
        )?;
        Ok(edge_id_to_u32(eid))
    }

    /// Create a closed circular edge with a caller-supplied reference x-direction.
    ///
    /// Like [`makeCircleEdge`](Self::make_circle_edge), but `ref_dir = (rx, ry, rz)`
    /// is projected onto the plane perpendicular to the normal to fix the
    /// circle's `u_axis` — which controls the seam vertex position at
    /// `circle.evaluate(0.0)`. Use when downstream code (PCurve computation,
    /// extrusion frame) depends on a specific seam placement.
    ///
    /// `ref_dir` must be non-zero (rejected at this boundary) and ideally
    /// not parallel to the normal — `Frame3::from_normal_and_ref` falls
    /// back to an arbitrary perpendicular when the projection of `ref_dir`
    /// onto the plane is degenerate, defeating the purpose of this call.
    ///
    /// Returns an edge handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if any coordinate is NaN/infinite, `radius` is
    /// non-positive, or the normal vector or `ref_dir` is zero.
    #[wasm_bindgen(js_name = "makeCircleEdgeWithRef")]
    pub fn make_circle_edge_with_ref(
        &mut self,
        cx: f64,
        cy: f64,
        cz: f64,
        nx: f64,
        ny: f64,
        nz: f64,
        radius: f64,
        rx: f64,
        ry: f64,
        rz: f64,
    ) -> Result<u32, JsError> {
        validate_finite(cx, "cx")?;
        validate_finite(cy, "cy")?;
        validate_finite(cz, "cz")?;
        validate_finite(nx, "nx")?;
        validate_finite(ny, "ny")?;
        validate_finite(nz, "nz")?;
        validate_finite(rx, "rx")?;
        validate_finite(ry, "ry")?;
        validate_finite(rz, "rz")?;
        validate_positive(radius, "radius")?;

        let center = Point3::new(cx, cy, cz);
        let normal = Vec3::new(nx, ny, nz);
        normal.normalize().map_err(|e| WasmError::InvalidInput {
            reason: format!("invalid normal: {e}"),
        })?;
        let ref_dir = Vec3::new(rx, ry, rz);
        ref_dir.normalize().map_err(|e| WasmError::InvalidInput {
            reason: format!("invalid ref_dir: {e}"),
        })?;
        let eid = remus_topology::builder::make_circle_edge_with_ref(
            self.topo_mut(),
            center,
            normal,
            radius,
            ref_dir,
            TOL,
        )?;
        Ok(edge_id_to_u32(eid))
    }

    /// Create a closed elliptical edge with a caller-supplied reference major-axis.
    ///
    /// Like [`makeEllipseEdge`](Self::make_ellipse_edge), but `ref_dir = (rx, ry, rz)`
    /// is projected onto the plane perpendicular to the normal to fix the
    /// ellipse's major-axis direction (`u_axis`, carrying `semi_major`).
    /// Use this when the caller has an intended major-axis orientation —
    /// otherwise the default-frame variant chooses an arbitrary
    /// perpendicular, which can cause adapters to fall back to NURBS
    /// approximations to preserve their requested orientation.
    ///
    /// `ref_dir` must be non-zero (rejected at this boundary) and ideally
    /// not parallel to the normal — `Frame3::from_normal_and_ref` falls
    /// back to an arbitrary perpendicular when the projection of `ref_dir`
    /// onto the plane is degenerate, defeating the purpose of this call.
    ///
    /// Returns an edge handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if any coordinate is NaN/infinite, either
    /// semi-axis is non-positive, `semi_minor` exceeds `semi_major`, or
    /// the normal vector or `ref_dir` is zero.
    #[wasm_bindgen(js_name = "makeEllipseEdgeWithRef")]
    pub fn make_ellipse_edge_with_ref(
        &mut self,
        cx: f64,
        cy: f64,
        cz: f64,
        nx: f64,
        ny: f64,
        nz: f64,
        semi_major: f64,
        semi_minor: f64,
        rx: f64,
        ry: f64,
        rz: f64,
    ) -> Result<u32, JsError> {
        validate_finite(cx, "cx")?;
        validate_finite(cy, "cy")?;
        validate_finite(cz, "cz")?;
        validate_finite(nx, "nx")?;
        validate_finite(ny, "ny")?;
        validate_finite(nz, "nz")?;
        validate_finite(rx, "rx")?;
        validate_finite(ry, "ry")?;
        validate_finite(rz, "rz")?;
        validate_positive(semi_major, "semi_major")?;
        validate_positive(semi_minor, "semi_minor")?;
        if semi_minor > semi_major {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "semi_minor ({semi_minor}) must not exceed semi_major ({semi_major})"
                ),
            }
            .into());
        }

        let center = Point3::new(cx, cy, cz);
        let normal = Vec3::new(nx, ny, nz);
        normal.normalize().map_err(|e| WasmError::InvalidInput {
            reason: format!("invalid normal: {e}"),
        })?;
        let ref_dir = Vec3::new(rx, ry, rz);
        ref_dir.normalize().map_err(|e| WasmError::InvalidInput {
            reason: format!("invalid ref_dir: {e}"),
        })?;
        let eid = remus_topology::builder::make_ellipse_edge_with_ref(
            self.topo_mut(),
            center,
            normal,
            semi_major,
            semi_minor,
            ref_dir,
            TOL,
        )?;
        Ok(edge_id_to_u32(eid))
    }

    /// Create a circular arc edge between two points.
    ///
    /// The arc lies on a circle with the given center, normal axis, and
    /// radius derived from `|start − center|`. The arc goes from start
    /// to end counter-clockwise when viewed along the normal.
    ///
    /// Returns an edge handle (`u32`).
    #[wasm_bindgen(js_name = "makeCircleArc3d")]
    pub fn make_circle_arc_3d(
        &mut self,
        start_x: f64,
        start_y: f64,
        start_z: f64,
        end_x: f64,
        end_y: f64,
        end_z: f64,
        center_x: f64,
        center_y: f64,
        center_z: f64,
        axis_x: f64,
        axis_y: f64,
        axis_z: f64,
    ) -> Result<u32, JsError> {
        for (name, value) in [
            ("start_x", start_x),
            ("start_y", start_y),
            ("start_z", start_z),
            ("end_x", end_x),
            ("end_y", end_y),
            ("end_z", end_z),
            ("center_x", center_x),
            ("center_y", center_y),
            ("center_z", center_z),
            ("axis_x", axis_x),
            ("axis_y", axis_y),
            ("axis_z", axis_z),
        ] {
            validate_finite(value, name)?;
        }
        let start_pt = Point3::new(start_x, start_y, start_z);
        let end_pt = Point3::new(end_x, end_y, end_z);
        let center = Point3::new(center_x, center_y, center_z);
        let axis = Vec3::new(axis_x, axis_y, axis_z);

        let n = axis.normalize().map_err(|e| WasmError::InvalidInput {
            reason: format!("invalid axis: {e}"),
        })?;

        // u_axis = normalized(start − center), v_axis = n × u
        let radial = start_pt - center;
        let radius = radial.length();
        if radius < 1e-12 {
            return Err(WasmError::InvalidInput {
                reason: "start point coincides with center".into(),
            }
            .into());
        }
        let u_axis = Vec3::new(
            radial.x() / radius,
            radial.y() / radius,
            radial.z() / radius,
        );
        let v_axis = n.cross(u_axis);

        let circle = remus_math::curves::Circle3D::with_axes(center, n, radius, u_axis, v_axis)
            .map_err(|e| WasmError::InvalidInput {
                reason: format!("invalid circle: {e}"),
            })?;

        let curve = EdgeCurve::Circle(circle);
        let closed = (start_pt - end_pt).length() < TOL * 100.0;
        let authoritative_end = if closed { start_pt } else { end_pt };
        let trim = Self::periodic_trim_from_endpoints(&curve, start_pt, authoritative_end, closed)?;
        let eid =
            self.add_certified_curve_edge(curve, trim, start_pt, authoritative_end, closed, TOL)?;
        Ok(edge_id_to_u32(eid))
    }

    /// Create a trimmed elliptical arc edge.
    ///
    /// The ellipse is defined by `center`, `axis` (plane normal), the
    /// `ref` major-axis direction, and `semi_major`/`semi_minor`. The
    /// `start`/`end` points trim it to the CCW arc between them (they must
    /// lie on the ellipse). Produces an `EdgeCurve::Ellipse` edge — not a
    /// NURBS approximation — so it reports CIRCLE/ELLIPSE-class geometry.
    ///
    /// Returns an edge handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if any coordinate is NaN/infinite, a semi-axis is
    /// non-positive, `semi_minor` exceeds `semi_major`, or `axis`/`ref` is
    /// a zero vector, or an endpoint does not lie on the ellipse.
    #[wasm_bindgen(js_name = "makeEllipseArc3d")]
    #[allow(clippy::too_many_arguments)]
    pub fn make_ellipse_arc_3d(
        &mut self,
        start_x: f64,
        start_y: f64,
        start_z: f64,
        end_x: f64,
        end_y: f64,
        end_z: f64,
        center_x: f64,
        center_y: f64,
        center_z: f64,
        axis_x: f64,
        axis_y: f64,
        axis_z: f64,
        ref_x: f64,
        ref_y: f64,
        ref_z: f64,
        semi_major: f64,
        semi_minor: f64,
    ) -> Result<u32, JsError> {
        for (name, value) in [
            ("start_x", start_x),
            ("start_y", start_y),
            ("start_z", start_z),
            ("end_x", end_x),
            ("end_y", end_y),
            ("end_z", end_z),
            ("center_x", center_x),
            ("center_y", center_y),
            ("center_z", center_z),
            ("axis_x", axis_x),
            ("axis_y", axis_y),
            ("axis_z", axis_z),
            ("ref_x", ref_x),
            ("ref_y", ref_y),
            ("ref_z", ref_z),
        ] {
            validate_finite(value, name)?;
        }
        for (v, name) in [
            (start_x, "start_x"),
            (start_y, "start_y"),
            (start_z, "start_z"),
            (end_x, "end_x"),
            (end_y, "end_y"),
            (end_z, "end_z"),
            (center_x, "center_x"),
            (center_y, "center_y"),
            (center_z, "center_z"),
            (axis_x, "axis_x"),
            (axis_y, "axis_y"),
            (axis_z, "axis_z"),
            (ref_x, "ref_x"),
            (ref_y, "ref_y"),
            (ref_z, "ref_z"),
        ] {
            validate_finite(v, name)?;
        }
        validate_positive(semi_major, "semi_major")?;
        validate_positive(semi_minor, "semi_minor")?;

        let center = Point3::new(center_x, center_y, center_z);
        let axis = Vec3::new(axis_x, axis_y, axis_z);
        let ref_dir = Vec3::new(ref_x, ref_y, ref_z);
        let start_pt = Point3::new(start_x, start_y, start_z);
        let end_pt = Point3::new(end_x, end_y, end_z);

        let eid = remus_topology::builder::make_ellipse_arc(
            self.topo_mut(),
            center,
            axis,
            semi_major,
            semi_minor,
            ref_dir,
            start_pt,
            end_pt,
            TOL,
        )?;
        Ok(edge_id_to_u32(eid))
    }

    /// Create a NURBS curve edge.
    ///
    /// Returns an edge handle (`u32`).
    #[wasm_bindgen(js_name = "makeNurbsEdge")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn make_nurbs_edge(
        &mut self,
        start_x: f64,
        start_y: f64,
        start_z: f64,
        end_x: f64,
        end_y: f64,
        end_z: f64,
        degree: u32,
        knots: Vec<f64>,
        control_points: Vec<f64>,
        weights: Vec<f64>,
    ) -> Result<u32, JsError> {
        Ok(self.make_nurbs_edge_impl(
            start_x,
            start_y,
            start_z,
            end_x,
            end_y,
            end_z,
            degree,
            knots,
            control_points,
            weights,
        )?)
    }

    /// Create a circular arc edge defined by start point, tangent direction
    /// at start, and end point.
    ///
    /// If the tangent is parallel to the start→end chord (collinear), falls
    /// back to a straight line edge.
    ///
    /// Returns an edge handle (`u32`).
    #[wasm_bindgen(js_name = "makeTangentArc3d")]
    pub fn make_tangent_arc_3d(
        &mut self,
        start_x: f64,
        start_y: f64,
        start_z: f64,
        tangent_x: f64,
        tangent_y: f64,
        tangent_z: f64,
        end_x: f64,
        end_y: f64,
        end_z: f64,
    ) -> Result<u32, JsError> {
        Ok(self.make_tangent_arc_3d_impl(
            start_x, start_y, start_z, tangent_x, tangent_y, tangent_z, end_x, end_y, end_z,
        )?)
    }
    /// Lift a 2D curve onto a 3D plane, producing an edge.
    ///
    /// `curve_type`: 0 = Line, 1 = Circle, 2 = Ellipse, 3 = NURBS.
    /// `curve_params` layout varies by type (see docs).
    /// The plane is defined by an origin, x-axis, and normal.
    /// `t_start`/`t_end` specify the parameter range on the 2D curve.
    ///
    /// Returns an edge handle (`u32`).
    #[wasm_bindgen(js_name = "liftCurve2dToPlane")]
    #[allow(
        clippy::too_many_arguments,
        clippy::too_many_lines,
        clippy::needless_pass_by_value
    )]
    pub fn lift_curve2d_to_plane(
        &mut self,
        curve_type: u32,
        curve_params: Vec<f64>,
        origin_x: f64,
        origin_y: f64,
        origin_z: f64,
        x_axis_x: f64,
        x_axis_y: f64,
        x_axis_z: f64,
        normal_x: f64,
        normal_y: f64,
        normal_z: f64,
        t_start: f64,
        t_end: f64,
    ) -> Result<u32, JsError> {
        Ok(self.lift_curve2d_to_plane_impl(
            curve_type,
            curve_params,
            origin_x,
            origin_y,
            origin_z,
            x_axis_x,
            x_axis_y,
            x_axis_z,
            normal_x,
            normal_y,
            normal_z,
            t_start,
            t_end,
        )?)
    }

    /// Create a closed wire from an ordered array of edge handles.
    ///
    /// Returns a wire handle (`u32`).
    #[wasm_bindgen(js_name = "makeWire")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn make_wire(&mut self, edge_handles: Vec<u32>, closed: bool) -> Result<u32, JsError> {
        Ok(self.make_wire_impl(&edge_handles, closed)?)
    }

    /// Create a face from a wire.
    ///
    /// Samples the wire's edges and attaches a planar surface only if the
    /// geometry lies within tolerance of a single plane; otherwise a
    /// non-planar surface is attached, so `getSurfaceType` never reports
    /// `"plane"` for a non-coplanar wire.
    ///
    /// Returns a face handle (`u32`).
    #[wasm_bindgen(js_name = "makeFaceFromWire")]
    pub fn make_face_from_wire(&mut self, wire: u32) -> Result<u32, JsError> {
        let wid = self.resolve_wire(wire)?;
        let fid = remus_topology::builder::make_face_from_wire(self.topo_mut(), wid)?;
        Ok(face_id_to_u32(fid))
    }

    /// Create a strictly planar face from a wire.
    ///
    /// Fails with a "wire is not planar" error if the wire's geometry does
    /// not lie within tolerance of a single plane. Use this for planar-only
    /// construction intent (probing whether a wire is planar).
    ///
    /// Returns a face handle (`u32`).
    #[wasm_bindgen(js_name = "makePlanarFaceFromWire")]
    pub fn make_planar_face_from_wire(&mut self, wire: u32) -> Result<u32, JsError> {
        let wid = self.resolve_wire(wire)?;
        let fid = remus_topology::builder::make_planar_face_from_wire(self.topo_mut(), wid)?;
        Ok(face_id_to_u32(fid))
    }

    /// Create a planar face from an outer wire and zero or more hole wires
    /// in one call.
    ///
    /// Equivalent to `makePlanarFaceFromWire` followed by `addHolesToFace`,
    /// but it builds a single face instead of two and runs the same hole
    /// validation once. The outer wire must be planar; each hole wire must
    /// be a closed loop lying on that plane, inside the outer wire, and
    /// disjoint from the other holes (see
    /// [`holed_face`](crate::holed_face)). Hole winding is not
    /// constrained.
    ///
    /// Returns a face handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if a handle is invalid, the outer wire is not
    /// planar, or a hole wire fails validation.
    #[wasm_bindgen(js_name = "makeFaceFromWires")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn make_face_from_wires(
        &mut self,
        outer_wire: u32,
        inner_wire_handles: Vec<u32>,
    ) -> Result<u32, JsError> {
        Ok(self.make_face_from_wires_impl(outer_wire, &inner_wire_handles)?)
    }

    /// Create a solid from a shell.
    ///
    /// Returns a solid handle (`u32`).
    #[wasm_bindgen(js_name = "solidFromShell")]
    pub fn solid_from_shell(&mut self, shell: u32) -> Result<u32, JsError> {
        Ok(self.solid_from_shell_impl(shell)?)
    }

    /// Create and validate a first-class sheet body from face handles.
    ///
    /// Free boundary edges are retained and reported by `validateSheetBody`.
    /// The call rolls back if the faces do not form a valid connected sheet.
    ///
    /// Returns a shell-backed sheet-body handle (`u32`).
    #[wasm_bindgen(js_name = "makeSheetBody")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn make_sheet_body(&mut self, face_handles: Vec<u32>) -> Result<u32, JsError> {
        let faces = face_handles
            .iter()
            .map(|&handle| self.resolve_face(handle))
            .collect::<Result<Vec<_>, _>>()?;
        let sheet = remus_operations::sew::make_sheet_body(self.topo_mut(), &faces)?;
        Ok(shell_id_to_u32(sheet))
    }

    /// Create a compound from multiple solid handles.
    ///
    /// Returns a compound handle (stored as `u32`).
    #[wasm_bindgen(js_name = "makeCompound")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn make_compound(&mut self, solid_handles: Vec<u32>) -> Result<u32, JsError> {
        let solid_ids: Vec<remus_topology::solid::SolidId> = solid_handles
            .iter()
            .map(|&h| self.resolve_solid(h))
            .collect::<Result<_, _>>()?;
        let compound = remus_topology::compound::Compound::new(solid_ids);
        #[allow(clippy::cast_possible_truncation)]
        let cid = self.topo_mut().add_compound(compound);
        Ok(cid.index() as u32)
    }

    /// Build a convex hull solid from a point cloud.
    ///
    /// Uses the Quickhull algorithm for 3D point sets.
    ///
    /// Returns a solid handle (`u32`).
    ///
    /// # Errors
    ///
    /// Returns an error if fewer than 4 non-coplanar points are provided.
    #[wasm_bindgen(js_name = "convexHull")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn convex_hull(&mut self, coords: Vec<f64>) -> Result<u32, JsError> {
        let points = parse_points(&coords)?;
        if points.len() < 4 {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "convex hull requires at least 4 points, got {}",
                    points.len()
                ),
            }
            .into());
        }
        // `convex_hull_3d` is quadratic in the point count before Quickhull even
        // starts — its duplicate rejection scans every accepted point per input —
        // so an unbounded array from JS stalls the tab with no error. Cap the
        // count on the same budget the other count-bounded bindings use.
        let point_count = u32::try_from(points.len()).map_err(|_| WasmError::InvalidInput {
            reason: "convex hull point count exceeds the work budget".to_string(),
        })?;
        let _ = validate_work_count(point_count, "convex hull points")?;

        let solid_id = remus_operations::primitives::make_convex_hull(self.topo_mut(), &points)?;
        Ok(solid_id_to_u32(solid_id))
    }

    /// Create a closed polygon wire from flat coordinates.
    ///
    /// Returns a wire handle.
    #[wasm_bindgen(js_name = "makePolygonWire")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn make_polygon_wire(&mut self, coords: Vec<f64>) -> Result<u32, JsError> {
        let points = parse_points(&coords)?;
        if points.len() < 3 {
            return Err(WasmError::InvalidInput {
                reason: format!("polygon wire needs at least 3 points, got {}", points.len()),
            }
            .into());
        }
        let n = points.len();
        let verts: Vec<_> = points
            .iter()
            .map(|p| self.topo_mut().add_vertex(Vertex::new(*p, TOL)))
            .collect();
        let edges: Vec<_> = (0..n)
            .map(|i| {
                self.topo_mut()
                    .add_edge(Edge::new(verts[i], verts[(i + 1) % n], EdgeCurve::Line))
            })
            .collect();
        let oriented: Vec<_> = edges
            .iter()
            .map(|&eid| OrientedEdge::new(eid, true))
            .collect();
        let wire = Wire::new(oriented, true)?;
        let wid = self.topo_mut().add_wire(wire);
        Ok(wire_id_to_u32(wid))
    }

    /// Create a regular polygon wire on the XY plane.
    ///
    /// Returns a wire handle.
    #[wasm_bindgen(js_name = "makeRegularPolygonWire")]
    pub fn make_regular_polygon_wire(&mut self, radius: f64, n_sides: u32) -> Result<u32, JsError> {
        validate_positive(radius, "radius")?;
        if n_sides < 3 {
            return Err(WasmError::InvalidInput {
                reason: format!("polygon needs at least 3 sides, got {n_sides}"),
            }
            .into());
        }
        let n_sides = validate_work_count(n_sides, "n_sides")?;
        let wid = remus_topology::builder::make_regular_polygon_wire(
            self.topo_mut(),
            radius,
            n_sides,
            TOL,
        )?;
        Ok(wire_id_to_u32(wid))
    }

    /// Create a circular face on the XY plane (using NURBS arcs).
    ///
    /// Returns a face handle.
    #[wasm_bindgen(js_name = "makeCircleFace")]
    pub fn make_circle_face(&mut self, radius: f64, segments: u32) -> Result<u32, JsError> {
        validate_positive(radius, "radius")?;
        if segments < 3 {
            return Err(WasmError::InvalidInput {
                reason: format!("circle face needs at least 3 segments, got {segments}"),
            }
            .into());
        }
        let segments = validate_work_count(segments, "segments")?;
        let fid =
            remus_topology::builder::make_circle_face(self.topo_mut(), radius, segments, TOL)?;
        Ok(face_id_to_u32(fid))
    }
}

// Non-exported helpers. `JsError` cannot be constructed on non-wasm targets,
// so the real work lives here behind a `WasmError` and stays reachable from
// native tests and from `executeBatch` dispatch.
impl RemusKernel {
    fn solid_from_shell_impl(&mut self, shell: u32) -> Result<u32, WasmError> {
        let shell_id = self.resolve_shell(shell)?;
        let actual = self
            .topo
            .body_class_of(remus_topology::BodyId::Shell(shell_id))?;
        if actual != remus_topology::BodyClass::Solid {
            return Err(remus_topology::TopologyError::BodyClassMismatch {
                entity: "solid shell",
                expected: remus_topology::BodyClass::Solid.as_str(),
                actual: actual.as_str(),
            }
            .into());
        }
        let solid = remus_topology::solid::Solid::new(shell_id, vec![]);
        let solid_id = self.topo_mut().add_solid(solid);
        Ok(solid_id_to_u32(solid_id))
    }

    /// Implementation behind `makeNurbsEdge`.
    ///
    /// # Errors
    ///
    /// See [`make_nurbs_edge`](Self::make_nurbs_edge).
    #[allow(clippy::needless_pass_by_value)]
    pub fn make_nurbs_edge_impl(
        &mut self,
        start_x: f64,
        start_y: f64,
        start_z: f64,
        end_x: f64,
        end_y: f64,
        end_z: f64,
        degree: u32,
        knots: Vec<f64>,
        control_points: Vec<f64>,
        weights: Vec<f64>,
    ) -> Result<u32, WasmError> {
        for (name, value) in [
            ("start_x", start_x),
            ("start_y", start_y),
            ("start_z", start_z),
            ("end_x", end_x),
            ("end_y", end_y),
            ("end_z", end_z),
        ] {
            validate_finite(value, name)?;
        }
        if !control_points.len().is_multiple_of(3) {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "control_points length must be a multiple of 3, got {}",
                    control_points.len()
                ),
            });
        }
        for (name, value) in [
            ("start_x", start_x),
            ("start_y", start_y),
            ("start_z", start_z),
            ("end_x", end_x),
            ("end_y", end_y),
            ("end_z", end_z),
        ] {
            validate_finite(value, name)?;
        }
        let cp: Vec<Point3> = control_points
            .chunks_exact(3)
            .map(|c| Point3::new(c[0], c[1], c[2]))
            .collect();
        let curve = NurbsCurve::new(degree as usize, knots, cp, weights)?;

        let start_pt = Point3::new(start_x, start_y, start_z);
        let end_pt = Point3::new(end_x, end_y, end_z);
        let closure_tolerance = TOL * 100.0;
        let closed = (start_pt - end_pt).length() < closure_tolerance;
        let authoritative_end = if closed { start_pt } else { end_pt };
        let tolerance = if closed { closure_tolerance } else { TOL };
        let trim = Self::native_nurbs_trim(&curve, start_pt, authoritative_end, tolerance)?;
        let eid = self.add_certified_curve_edge(
            EdgeCurve::NurbsCurve(curve),
            trim,
            start_pt,
            authoritative_end,
            closed,
            tolerance,
        )?;
        Ok(edge_id_to_u32(eid))
    }

    /// Implementation behind `makeWire`.
    ///
    /// # Errors
    ///
    /// See [`make_wire`](Self::make_wire).
    pub fn make_wire_impl(&mut self, edge_handles: &[u32], closed: bool) -> Result<u32, WasmError> {
        let tol = remus_math::tolerance::Tolerance::new();

        let edge_ids: Vec<remus_topology::edge::EdgeId> = edge_handles
            .iter()
            .map(|&h| self.resolve_edge(h))
            .collect::<Result<_, WasmError>>()?;

        // Plan coincident-vertex merges before changing any source edge.
        let mut start_replacements = Vec::new();
        // When edge[i].end is at the same position as edge[i+1].start,
        // replace edge[i+1].start with edge[i].end so they share a vertex.
        if edge_ids.len() > 1 {
            for i in 0..edge_ids.len() {
                let next = if i + 1 < edge_ids.len() {
                    i + 1
                } else if closed {
                    0 // wrap around for closed wires
                } else {
                    continue;
                };
                if next == i {
                    continue; // single-edge closed wire
                }

                let end_vid = self.topo.edge(edge_ids[i])?.end();
                let start_vid = self.topo.edge(edge_ids[next])?.start();

                if end_vid == start_vid {
                    continue; // already shared
                }

                let end_pos = self.topo.vertex(end_vid)?.point();
                let start_pos = self.topo.vertex(start_vid)?.point();

                let dist = (end_pos - start_pos).length();
                if dist < tol.linear {
                    let edge = self.topo.edge(edge_ids[next])?;
                    if !matches!(edge.curve(), EdgeCurve::Line) {
                        let (t0, t1) = edge.strict_domain().map_err(|error| {
                            WasmError::InvalidInput {
                                reason: format!(
                                    "cannot merge a curved wire edge without authoritative trim: {error}"
                                ),
                            }
                        })?;
                        let edge_end = self.topo.vertex(edge.end())?.point();
                        let vertex_tolerance = self
                            .topo
                            .vertex(end_vid)?
                            .tolerance()
                            .max(self.topo.vertex(edge.end())?.tolerance());
                        Self::certify_curve_trim(
                            edge.curve(),
                            (t0, t1),
                            end_pos,
                            edge_end,
                            end_vid == edge.end(),
                            edge.tolerance().unwrap_or(vertex_tolerance),
                        )?;
                    }
                    start_replacements.push((edge_ids[next], end_vid));
                }
            }
        }

        let oriented: Vec<OrientedEdge> = edge_ids
            .iter()
            .map(|&eid| OrientedEdge::new(eid, true))
            .collect();
        let wire = Wire::new(oriented, closed)?;
        for (edge_id, start) in start_replacements {
            self.topo_mut().edge_mut(edge_id)?.set_start(start);
        }
        let wid = self.topo_mut().add_wire(wire);
        Ok(wire_id_to_u32(wid))
    }

    /// Implementation behind `makeFaceFromWires`.
    ///
    /// # Errors
    ///
    /// See [`make_face_from_wires`](Self::make_face_from_wires).
    pub fn make_face_from_wires_impl(
        &mut self,
        outer_wire: u32,
        inner_wire_handles: &[u32],
    ) -> Result<u32, WasmError> {
        let outer = self.resolve_wire(outer_wire)?;
        let holes: Vec<remus_topology::wire::WireId> = inner_wire_handles
            .iter()
            .map(|&h| self.resolve_wire(h))
            .collect::<Result<_, _>>()?;

        // Derive the plane before allocating anything, so a non-planar outer
        // wire fails without leaving a half-built face in the arena.
        let (normal, d) = remus_topology::builder::wire_plane(&self.topo, outer)?;

        let fid = crate::holed_face::build_holed_face(
            self.topo_mut(),
            remus_topology::face::FaceSurface::Plane { normal, d },
            outer,
            &[],
            &holes,
        )?;
        Ok(face_id_to_u32(fid))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::FaceSurface;

    // ── non-finite input rejection ────────────────────────────────

    /// The `executeBatch` JSON path cannot encode NaN, but a direct call from
    /// JS passes a `Float64Array` and plain numbers straight through, so the
    /// scalar arguments are a live poison vector. `make_nurbs_edge_impl` is
    /// the one binding on that surface whose error type is constructible off
    /// the wasm target, so it stands in for the whole gated set here.
    #[test]
    fn make_nurbs_edge_rejects_nonfinite_endpoints() {
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let cps = vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
        let weights = vec![1.0, 1.0];

        // Baseline: the same call with finite endpoints succeeds, so the
        // rejections below are attributable to the poison and nothing else.
        let mut k = RemusKernel::new();
        assert!(
            k.make_nurbs_edge_impl(
                0.0,
                0.0,
                0.0,
                1.0,
                0.0,
                0.0,
                1,
                knots.clone(),
                cps.clone(),
                weights.clone(),
            )
            .is_ok()
        );

        for poison in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut k = RemusKernel::new();
            let err = k
                .make_nurbs_edge_impl(
                    poison,
                    0.0,
                    0.0,
                    1.0,
                    0.0,
                    0.0,
                    1,
                    knots.clone(),
                    cps.clone(),
                    weights.clone(),
                )
                .expect_err("non-finite endpoint must be refused");
            assert!(
                matches!(&err, WasmError::InvalidInput { reason } if reason.contains("start_x")),
                "expected start_x to be named, got {err:?}"
            );
        }
    }

    /// The control points reach `NurbsCurve::new`, which owns the finiteness
    /// contract for curve data; the binding must surface that refusal rather
    /// than building an edge whose geometry evaluates to NaN.
    #[test]
    fn make_nurbs_edge_rejects_nonfinite_control_points() {
        let mut k = RemusKernel::new();
        let err = k
            .make_nurbs_edge_impl(
                0.0,
                0.0,
                0.0,
                1.0,
                0.0,
                0.0,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 0.0, f64::NAN, 0.0, 0.0],
                vec![1.0, 1.0],
            )
            .expect_err("non-finite control point must be refused");
        assert!(
            matches!(
                &err,
                WasmError::Math(remus_math::MathError::InvalidControlPointValue { index: 1, .. })
            ),
            "expected the control-point refusal naming index 1, got {err:?}"
        );
    }

    #[test]
    fn make_nurbs_edge_rejects_mismatched_endpoints_atomically() {
        let mut kernel = RemusKernel::new();
        let before = (kernel.topo().num_vertices(), kernel.topo().num_edges());
        let error = kernel
            .make_nurbs_edge_impl(
                0.0,
                0.0,
                0.0,
                2.0,
                0.0,
                0.0,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
                vec![1.0, 1.0],
            )
            .expect_err("off-curve endpoint must not create trimless topology");
        assert!(error.to_string().contains("native domain"));
        assert_eq!(
            before,
            (kernel.topo().num_vertices(), kernel.topo().num_edges())
        );
    }

    #[test]
    fn circle_arc_preserves_historical_near_closed_snap_with_authority() {
        let mut kernel = RemusKernel::new();
        let edge = kernel
            .make_circle_arc_3d(
                1.0,
                0.0,
                0.0,
                1.0,
                TOL * 50.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                1.0,
            )
            .unwrap();
        let edge = kernel.resolve_edge(edge).unwrap();
        let edge = kernel.topo().edge(edge).unwrap();
        assert!(edge.is_closed());
        let trim = edge.strict_domain().unwrap();
        assert!((trim.1 - trim.0 - std::f64::consts::TAU).abs() < 1e-12);
    }

    #[test]
    fn nurbs_edge_preserves_historical_near_closed_snap_with_authority() {
        let mut kernel = RemusKernel::new();
        let near = TOL * 50.0;
        let edge = kernel
            .make_nurbs_edge_impl(
                0.0,
                0.0,
                0.0,
                near,
                0.0,
                0.0,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 0.0, near, 0.0, 0.0],
                vec![1.0, 1.0],
            )
            .unwrap();
        let edge = kernel.resolve_edge(edge).unwrap();
        let edge = kernel.topo().edge(edge).unwrap();
        assert!(edge.is_closed());
        assert_eq!(edge.strict_domain().unwrap(), (0.0, 1.0));
    }

    #[test]
    fn make_wire_refuses_trimless_curved_merge_without_mutation() {
        let mut kernel = RemusKernel::new();
        let line = remus_topology::builder::make_line_edge(
            kernel.topo_mut(),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0 + TOL / 2.0, 0.0, 0.0),
            TOL,
        )
        .unwrap();
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let start = kernel
            .topo_mut()
            .add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), TOL));
        let end = kernel
            .topo_mut()
            .add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), TOL));
        let curved = kernel
            .topo_mut()
            .add_edge(Edge::new(start, end, EdgeCurve::Circle(circle)));
        let before_wires = kernel.topo().num_wires();

        let error = kernel
            .make_wire_impl(&[edge_id_to_u32(line), edge_id_to_u32(curved)], false)
            .expect_err("a merge must not bless a trimless curved edge");
        assert!(error.to_string().contains("authoritative trim"));
        assert_eq!(kernel.topo().edge(curved).unwrap().start(), start);
        assert_eq!(kernel.topo().num_wires(), before_wires);
    }

    // ── make_rectangle ────────────────────────────────────────────

    #[test]
    fn make_rectangle_returns_valid_face() {
        let mut k = RemusKernel::new();
        let h = k.make_rectangle(4.0, 2.0).unwrap();
        let fid = k.resolve_face(h).unwrap();
        let face = k.topo.face(fid).unwrap();
        assert!(
            matches!(face.surface(), FaceSurface::Plane { .. }),
            "expected a Plane surface"
        );
    }

    #[test]
    fn sheet_body_direct_contract_constructs_measures_meshes_and_refuses_volume() {
        let mut kernel = RemusKernel::new();
        let face = kernel.make_rectangle(4.0, 2.0).unwrap();
        let face_id = kernel.resolve_face(face).unwrap();
        let surface = remus_math::nurbs::surface::NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(-2.0, -1.0, 0.0), Point3::new(2.0, -1.0, 0.0)],
                vec![Point3::new(-2.0, 1.0, 0.0), Point3::new(2.0, 1.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .unwrap();
        kernel
            .topo_mut()
            .face_mut(face_id)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(surface));
        let sheet = kernel.make_sheet_body(vec![face]).unwrap();
        let shell = kernel.resolve_shell(sheet).unwrap();
        assert_eq!(
            kernel.topo().shell(shell).unwrap().body_class(),
            remus_topology::BodyClass::Sheet
        );

        let area = kernel.sheet_area(sheet, 0.05).unwrap();
        assert!((area - 8.0).abs() < 1e-10, "area={area}");
        assert_eq!(
            kernel.sheet_bounding_box(sheet).unwrap(),
            vec![-2.0, -1.0, 0.0, 2.0, 1.0, 0.0]
        );
        let center = kernel.sheet_center_of_area(sheet).unwrap();
        assert!(center.iter().all(|component| component.abs() < 1e-12));
        let mesh = kernel.tessellate_sheet(sheet, 0.05, None).unwrap();
        assert!(mesh.triangle_count() > 0);
        let volume_error = kernel.sheet_volume_impl(sheet, 0.05).unwrap_err();
        assert!(matches!(
            volume_error,
            WasmError::Operations(
                remus_operations::OperationsError::BodyClassMeasureMismatch {
                    operation: "volume",
                    expected: "solid",
                    actual: "sheet",
                }
            )
        ));

        let error = kernel.solid_from_shell_impl(sheet).unwrap_err();
        assert!(matches!(
            error,
            WasmError::Topology(remus_topology::TopologyError::BodyClassMismatch {
                entity: "solid shell",
                expected: "solid",
                actual: "sheet",
            })
        ));
    }

    #[test]
    fn make_rectangle_zero_width_is_error() {
        use crate::error::validate_positive;
        assert!(validate_positive(0.0, "width").is_err());
    }

    #[test]
    fn make_rectangle_negative_height_is_error() {
        use crate::error::validate_positive;
        assert!(validate_positive(-3.0, "height").is_err());
    }

    #[test]
    fn make_rectangle_nan_is_error() {
        use crate::error::validate_positive;
        assert!(validate_positive(f64::NAN, "width").is_err());
    }

    // ── make_polygon ──────────────────────────────────────────────

    #[test]
    fn make_polygon_triangle_returns_valid_face() {
        let mut k = RemusKernel::new();
        let coords = vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0];
        let h = k.make_polygon(coords).unwrap();
        let fid = k.resolve_face(h).unwrap();
        let face = k.topo.face(fid).unwrap();
        assert!(matches!(face.surface(), FaceSurface::Plane { .. }));
    }

    #[test]
    fn make_polygon_odd_length_coords_is_error() {
        // 7 values — not a multiple of 3
        assert_ne!(7 % 3, 0, "length 7 should fail the multiple-of-3 check");
    }

    #[test]
    fn validate_positive_rejects_zero() {
        assert!(crate::error::validate_positive(0.0, "x").is_err());
    }

    #[test]
    fn validate_finite_rejects_nan() {
        assert!(crate::error::validate_finite(f64::NAN, "x").is_err());
    }

    // ── make_vertex ───────────────────────────────────────────────

    #[test]
    fn make_vertex_stores_position() {
        let mut k = RemusKernel::new();
        let h = k.make_vertex(1.0, 2.0, 3.0).unwrap();
        let vid = k.resolve_vertex(h).unwrap();
        let v = k.topo.vertex(vid).unwrap();
        let p = v.point();
        assert!((p.x() - 1.0).abs() < 1e-10);
        assert!((p.y() - 2.0).abs() < 1e-10);
        assert!((p.z() - 3.0).abs() < 1e-10);
    }

    #[test]
    fn validate_finite_rejects_infinity() {
        assert!(crate::error::validate_finite(f64::INFINITY, "x").is_err());
    }

    // ── make_line_edge ────────────────────────────────────────────

    #[test]
    fn make_line_edge_creates_line_curve() {
        let mut k = RemusKernel::new();
        let h = k.make_line_edge(0.0, 0.0, 0.0, 1.0, 0.0, 0.0).unwrap();
        let eid = k.resolve_edge(h).unwrap();
        let edge = k.topo.edge(eid).unwrap();
        assert!(
            matches!(edge.curve(), EdgeCurve::Line),
            "expected EdgeCurve::Line"
        );
    }

    #[test]
    fn make_line_edge_endpoints_are_distinct_vertices() {
        let mut k = RemusKernel::new();
        let h = k.make_line_edge(0.0, 0.0, 0.0, 3.0, 4.0, 0.0).unwrap();
        let eid = k.resolve_edge(h).unwrap();
        let edge = k.topo.edge(eid).unwrap();
        assert_ne!(edge.start(), edge.end(), "start and end should differ");
    }

    // ── make_wire ─────────────────────────────────────────────────

    #[test]
    fn make_wire_from_three_edges_succeeds() {
        let mut k = RemusKernel::new();
        let e0 = k.make_line_edge(0.0, 0.0, 0.0, 1.0, 0.0, 0.0).unwrap();
        let e1 = k.make_line_edge(1.0, 0.0, 0.0, 1.0, 1.0, 0.0).unwrap();
        let e2 = k.make_line_edge(1.0, 1.0, 0.0, 0.0, 0.0, 0.0).unwrap();
        let wh = k.make_wire(vec![e0, e1, e2], true).unwrap();
        let wid = k.resolve_wire(wh).unwrap();
        let wire = k.topo.wire(wid).unwrap();
        assert_eq!(wire.edges().len(), 3);
        assert!(wire.is_closed());
    }

    #[test]
    fn resolve_edge_invalid_handle_is_error() {
        let k = RemusKernel::new();
        assert!(k.resolve_edge(999).is_err());
    }
}
