#!/usr/bin/env python3
"""Write crates/io/tests/data/pipe-tee-independent.step.

Usage: python3 scripts/generate-pipe-tee-step.py [--check]

An equal-diameter pipe tee written from closed-form geometry, with no part of
Remus involved: a run of outer diameter 30 and bore 24 along x from -50 to
50, and a branch of the same diameters along z from 0 to 50 standing on it
(the solid is the run and branch cylinders, unioned, less their bores).

Equal radii make each seam between the run and the branch two half-ellipses
in the planes x = z and x = -z, crossing at (0, +-R, 0). The faces follow the
patch layout a STEP structure import of the Remus-exported tee
(`pipe-tee.step`) produced at 7968ac36: each wall (outer and bore) is four
patches on the run's carrier and one on the branch's carrier:

- two quarter strips below the run's axis plane (y < 0 and y > 0, z < 0),
  the whole length of the run;
- the upper half of the run on either side of the branch, each ending on the
  seam's half-ellipses;
- the branch wall, closed on one straight seam ruling at +x.

The ends are three annular planes (x = -50, x = 50, z = 50). Every edge is a
line, a circle or an ellipse on its carriers; no pcurves are written. The
edge directions, carrier frames and loop order are this script's own, so the
file shares only the geometry and the patch layout with the Remus export.

The script checks the shell before writing: every edge is used exactly once
in each direction, every loop is a closed chain, and every edge vertex lies
on the edge's curve and on the carriers of both faces using it.

With --check the file is regenerated and the script fails if the committed
file differs. Re-running it is deterministic.
"""

import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "crates" / "io" / "tests" / "data" / "pipe-tee-independent.step"

# Half the run's length, the branch's height, and the two radii.
L = 50.0
H = 50.0
OUTER = 15.0
BORE = 12.0


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a):
    return math.sqrt(dot(a, a))


def unit(a):
    n = norm(a)
    return (a[0] / n, a[1] / n, a[2] / n)


def fmt(x):
    """A STEP real: shortest round-trip repr, always with a decimal point."""
    if x == 0.0:
        return "0."
    s = repr(float(x))
    if "e" in s or "E" in s:
        mantissa, exponent = s.lower().split("e")
        if "." not in mantissa:
            mantissa += "."
        return f"{mantissa}E{int(exponent)}"
    if "." not in s:
        s += "."
    return s


class Writer:
    def __init__(self):
        self.lines = []

    def add(self, text):
        self.lines.append(text)
        return len(self.lines)

    def point(self, p):
        return self.add(f"CARTESIAN_POINT('',({fmt(p[0])},{fmt(p[1])},{fmt(p[2])}))")

    def direction(self, d):
        return self.add(f"DIRECTION('',({fmt(d[0])},{fmt(d[1])},{fmt(d[2])}))")

    def placement(self, origin, axis, ref):
        o = self.point(origin)
        a = self.direction(axis)
        r = self.direction(ref)
        return self.add(f"AXIS2_PLACEMENT_3D('',#{o},#{a},#{r})")


class Conic:
    """A circle or ellipse: centre, normal, major direction, semi-axes."""

    def __init__(self, center, normal, major, a, b):
        self.center = center
        self.normal = unit(normal)
        self.d1 = unit(major)
        self.d2 = cross(self.normal, self.d1)
        self.a = a
        self.b = b

    def angle(self, p):
        q = sub(p, self.center)
        return math.atan2(dot(q, self.d2) / self.b, dot(q, self.d1) / self.a) % (2.0 * math.pi)

    def at(self, t):
        c, s = math.cos(t), math.sin(t)
        return tuple(
            self.center[i] + self.a * c * self.d1[i] + self.b * s * self.d2[i] for i in range(3)
        )

    def residual(self, p):
        q = sub(p, self.center)
        off_plane = abs(dot(q, self.normal))
        x, y = dot(q, self.d1) / self.a, dot(q, self.d2) / self.b
        return off_plane + abs(math.hypot(x, y) - 1.0) * max(self.a, self.b)


class Cylinder:
    def __init__(self, origin, axis, ref, radius):
        self.origin = origin
        self.axis = unit(axis)
        self.ref = unit(ref)
        self.radius = radius

    def residual(self, p):
        q = sub(p, self.origin)
        radial = sub(q, tuple(dot(q, self.axis) * c for c in self.axis))
        return abs(norm(radial) - self.radius)


class Plane:
    def __init__(self, origin, normal, ref):
        self.origin = origin
        self.normal = unit(normal)
        self.ref = unit(ref)

    def residual(self, p):
        return abs(dot(sub(p, self.origin), self.normal))


class Model:
    """Vertices, edges and faces of the shell, before they are written."""

    def __init__(self):
        self.vertices = {}
        self.edges = {}
        self.faces = []

    def vertex(self, name, p):
        self.vertices[name] = p

    def line(self, name, start, end):
        self.edges[name] = ("line", start, end, None, None)

    def conic(self, name, start, end, conic, through):
        """An arc of `conic` from `start` to `end` passing `through`.

        `start == end` is the whole conic. The edge's sense against the
        conic's own parameter is decided from where `through` lies.
        """
        if start == end:
            sense = True
        else:
            t0 = conic.angle(self.vertices[start])
            t1 = conic.angle(self.vertices[end])
            tm = conic.angle(through)
            span = (t1 - t0) % (2.0 * math.pi)
            sense = (tm - t0) % (2.0 * math.pi) < span
        self.edges[name] = ("conic", start, end, conic, sense)

    def face(self, name, surface, same_sense, loops):
        """`loops` lists (edge, forward) pairs per loop, outer loop first."""
        self.faces.append((name, surface, same_sense, loops))


def wall(model, tag, rho):
    """Vertices and edges of the wall of radius `rho`, named with `tag`."""
    v = lambda n, p: model.vertex(f"{tag}{n}", p)  # noqa: E731
    for side, x in (("-", -L), ("+", L)):
        v(f"A{side}", (x, -rho, 0.0))
        v(f"B{side}", (x, 0.0, -rho))
        v(f"C{side}", (x, rho, 0.0))
    v("M-", (0.0, -rho, 0.0))
    v("M+", (0.0, rho, 0.0))
    v("S", (rho, 0.0, rho))
    v("T", (rho, 0.0, H))

    e = lambda n: f"{tag}{n}"  # noqa: E731
    model.line(e("bottom"), e("B-"), e("B+"))
    model.line(e("ylo-l"), e("A-"), e("M-"))
    model.line(e("ylo-r"), e("M-"), e("A+"))
    model.line(e("yhi-l"), e("C-"), e("M+"))
    model.line(e("yhi-r"), e("M+"), e("C+"))
    model.line(e("seam"), e("S"), e("T"))
    for side, x in (("-", -L), ("+", L)):
        # End circles: placed on +x, starting from the run's top ruling.
        ring = Conic((x, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), rho, rho)
        q = rho / math.sqrt(2.0)
        model.conic(e(f"q1{side}"), e(f"A{side}"), e(f"B{side}"), ring, (x, -q, -q))
        model.conic(e(f"q2{side}"), e(f"B{side}"), e(f"C{side}"), ring, (x, q, -q))
        model.conic(e(f"half{side}"), e(f"C{side}"), e(f"A{side}"), ring, (x, 0.0, rho))
    # The seam: half-ellipses in the planes x = -z and x = z.
    left = Conic((0.0, 0.0, 0.0), (-1.0, 0.0, -1.0), (-1.0, 0.0, 1.0), rho * math.sqrt(2.0), rho)
    right = Conic((0.0, 0.0, 0.0), (-1.0, 0.0, 1.0), (1.0, 0.0, 1.0), rho * math.sqrt(2.0), rho)
    model.conic(e("ell-l"), e("M-"), e("M+"), left, (-rho, 0.0, rho))
    q = rho / math.sqrt(2.0)
    model.conic(e("ell-r1"), e("M-"), e("S"), right, (q, -q, q))
    model.conic(e("ell-r2"), e("S"), e("M+"), right, (q, q, q))
    top = Conic((0.0, 0.0, H), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), rho, rho)
    model.conic(e("top"), e("T"), e("T"), top, None)


def wall_faces(model, tag, rho, outward):
    """The wall's five patches; a bore (`outward` false) runs every loop back."""
    run = Cylinder((-L, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), rho)
    branch = Cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 1.0, 0.0), rho)
    e = lambda n: f"{tag}{n}"  # noqa: E731
    loops = {
        "low-y-": [("bottom", True), ("q1+", False), ("ylo-r", False), ("ylo-l", False), ("q1-", True)],
        "low-y+": [("bottom", False), ("q2-", True), ("yhi-l", True), ("yhi-r", True), ("q2+", False)],
        "up-x-": [("ylo-l", True), ("ell-l", True), ("yhi-l", False), ("half-", True)],
        "up-x+": [("ylo-r", True), ("half+", False), ("yhi-r", False), ("ell-r2", False), ("ell-r1", False)],
        "branch": [
            ("ell-r2", True),
            ("ell-l", False),
            ("ell-r1", True),
            ("seam", True),
            ("top", False),
            ("seam", False),
        ],
    }
    for name, loop in loops.items():
        surface = branch if name == "branch" else run
        loop = [(e(edge), forward) for edge, forward in loop]
        if not outward:
            loop = [(edge, not forward) for edge, forward in reversed(loop)]
        model.face(f"{tag}{name}", surface, outward, [loop])


def build():
    model = Model()
    wall(model, "o.", OUTER)
    wall(model, "i.", BORE)
    wall_faces(model, "o.", OUTER, True)
    wall_faces(model, "i.", BORE, False)

    def ring(tag, names):
        return [(f"{tag}{n}", True) for n in names]

    def back(loop):
        return [(edge, not forward) for edge, forward in reversed(loop)]

    minus = ring("o.", ("q1-", "q2-", "half-"))
    plus = ring("o.", ("q1+", "q2+", "half+"))
    model.face(
        "cap-x-",
        Plane((-L, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
        True,
        [back(minus), ring("i.", ("q1-", "q2-", "half-"))],
    )
    model.face(
        "cap-x+",
        Plane((L, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
        True,
        [plus, back(ring("i.", ("q1+", "q2+", "half+")))],
    )
    model.face(
        "cap-z",
        Plane((0.0, 0.0, H), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)),
        True,
        [[("o.top", True)], [("i.top", False)]],
    )
    return model


def check(model):
    """Each edge once each way, closed loops, vertices on every carrier."""
    uses = {}
    for name, surface, _, loops in model.faces:
        for loop in loops:
            ends = []
            for edge, forward in loop:
                kind, start, end, _, _ = model.edges[edge]
                uses.setdefault(edge, []).append((forward, name))
                ends.append((start, end) if forward else (end, start))
            for (_, end), (start, _) in zip(ends, ends[1:] + ends[:1]):
                assert end == start, f"{name}: loop broken at {end} -> {start}"
            for edge, _ in loop:
                kind, start, end, conic, _ = model.edges[edge]
                for vertex in (start, end):
                    p = model.vertices[vertex]
                    assert surface.residual(p) < 1e-12, f"{vertex} off {name}"
                    if conic is not None:
                        assert conic.residual(p) < 1e-12, f"{vertex} off {edge}"
    for edge in model.edges:
        directions = sorted(forward for forward, _ in uses.get(edge, []))
        assert directions == [False, True], f"{edge} used {uses.get(edge)}"


def write(model):
    w = Writer()
    length = w.add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )")
    angle = w.add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )")
    solid_angle = w.add("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )")
    uncertainty = w.add(
        f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{length},"
        "'distance_accuracy_value','confusion accuracy')"
    )
    context = w.add(
        f"( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) "
        f"GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid_angle})) "
        "REPRESENTATION_CONTEXT('tee','3D') )"
    )
    app = w.add("APPLICATION_CONTEXT('automotive design')")
    w.add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{app})")
    product_context = w.add(f"PRODUCT_CONTEXT('',#{app},'mechanical')")
    product = w.add(f"PRODUCT('pipe-tee','pipe-tee','',(#{product_context}))")
    formation = w.add(f"PRODUCT_DEFINITION_FORMATION('','',#{product})")
    definition_context = w.add(f"PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')")
    definition = w.add(f"PRODUCT_DEFINITION('design','',#{formation},#{definition_context})")
    shape = w.add(f"PRODUCT_DEFINITION_SHAPE('','',#{definition})")

    vertex_ids = {}
    for name, p in model.vertices.items():
        vertex_ids[name] = w.add(f"VERTEX_POINT('',#{w.point(p)})")

    edge_ids = {}
    for name, (kind, start, end, conic, sense) in model.edges.items():
        if kind == "line":
            a, b = model.vertices[start], model.vertices[end]
            direction = w.direction(unit(sub(b, a)))
            vector = w.add(f"VECTOR('',#{direction},{fmt(norm(sub(b, a)))})")
            curve = w.add(f"LINE('',#{w.point(a)},#{vector})")
            sense = True
        else:
            frame = w.placement(conic.center, conic.normal, conic.d1)
            if conic.a == conic.b:
                curve = w.add(f"CIRCLE('',#{frame},{fmt(conic.a)})")
            else:
                curve = w.add(f"ELLIPSE('',#{frame},{fmt(conic.a)},{fmt(conic.b)})")
        flag = ".T." if sense else ".F."
        edge_ids[name] = w.add(
            f"EDGE_CURVE('',#{vertex_ids[start]},#{vertex_ids[end]},#{curve},{flag})"
        )

    surface_ids = {}
    face_ids = []
    for name, surface, same_sense, loops in model.faces:
        key = id(surface)
        if key not in surface_ids:
            if isinstance(surface, Cylinder):
                frame = w.placement(surface.origin, surface.axis, surface.ref)
                surface_ids[key] = w.add(f"CYLINDRICAL_SURFACE('',#{frame},{fmt(surface.radius)})")
            else:
                frame = w.placement(surface.origin, surface.normal, surface.ref)
                surface_ids[key] = w.add(f"PLANE('',#{frame})")
        bounds = []
        for index, loop in enumerate(loops):
            oriented = [
                w.add(f"ORIENTED_EDGE('',*,*,#{edge_ids[edge]},{'.T.' if forward else '.F.'})")
                for edge, forward in loop
            ]
            edge_loop = w.add(f"EDGE_LOOP('',({','.join(f'#{o}' for o in oriented)}))")
            kind = "FACE_OUTER_BOUND" if index == 0 else "FACE_BOUND"
            bounds.append(w.add(f"{kind}('',#{edge_loop},.T.)"))
        flag = ".T." if same_sense else ".F."
        face_ids.append(
            w.add(
                f"ADVANCED_FACE('{name}',({','.join(f'#{b}' for b in bounds)}),"
                f"#{surface_ids[key]},{flag})"
            )
        )

    shell = w.add(f"CLOSED_SHELL('',({','.join(f'#{f}' for f in face_ids)}))")
    brep = w.add(f"MANIFOLD_SOLID_BREP('pipe-tee',#{shell})")
    origin = w.placement((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0))
    representation = w.add(
        f"ADVANCED_BREP_SHAPE_REPRESENTATION('pipe-tee',(#{origin},#{brep}),#{context})"
    )
    w.add(f"SHAPE_DEFINITION_REPRESENTATION(#{shape},#{representation})")

    out = [
        "ISO-10303-21;",
        "HEADER;",
        "FILE_DESCRIPTION(('equal-diameter pipe tee, generated from closed form by "
        "scripts/generate-pipe-tee-step.py'),'2;1');",
        "FILE_NAME('pipe-tee-independent.step','2026-12-16T00:00:00',(''),(''),"
        "'generate-pipe-tee-step.py','','');",
        "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));",
        "ENDSEC;",
        "DATA;",
    ]
    out += [f"#{i} = {text};" for i, text in enumerate(w.lines, start=1)]
    out += ["ENDSEC;", "END-ISO-10303-21;", ""]
    return "\n".join(out)


def main():
    model = build()
    check(model)
    text = write(model)
    if "--check" in sys.argv[1:]:
        if OUT.read_text() != text:
            sys.exit(f"{OUT.relative_to(ROOT)} is stale: run scripts/generate-pipe-tee-step.py")
        print(f"{OUT.relative_to(ROOT)} is up to date")
        return
    OUT.write_text(text)
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
