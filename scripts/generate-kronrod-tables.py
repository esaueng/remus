#!/usr/bin/env python3
"""Write the Gauss-Kronrod tables in crates/math/src/quadrature/kronrod_table.rs.

Usage: python3 scripts/generate-kronrod-tables.py [--check]

For every m in 1..=20 the (2m + 1)-point Kronrod extension of the m-point
Gauss-Legendre rule on [-1, 1] is computed in exact and high-precision
arithmetic, with no numerical library:

- the Stieltjes polynomial E (monic, degree m + 1, orthogonal to every
  polynomial of degree <= m against P_m) from a rational linear system;
- the roots of P_m and E by bisection in 90-digit decimal arithmetic;
- the Kronrod weights by elimination against the Legendre moments, also in
  90 digits.

Each rule is checked before anything is written: every monomial of degree
<= 3m + 1 integrates exactly to within 1e-60, every weight is positive, and
the Kronrod nodes interlace the Gauss nodes.

The Gauss nodes of the emitted table are the literals of `GAUSS_TABLES` in
crates/math/src/quadrature.rs, copied as text, so the Gauss subset of every
Kronrod rule is bit-equal to the Gauss rule the kernel already uses. Those
literals carry 15 to 17 significant digits; each is checked to lie within
1e-14 of the exact root it stands for. The Kronrod-only nodes and every
Kronrod weight are the exact values rounded to the nearest f64.

With --check the script regenerates the table and fails if the file in the
tree differs. Re-running it is deterministic.
"""

import re
import sys
from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as F
from pathlib import Path

getcontext().prec = 90

ROOT = Path(__file__).resolve().parent.parent
QUADRATURE = ROOT / "crates/math/src/quadrature.rs"
TABLE = ROOT / "crates/math/src/quadrature/kronrod_table.rs"
MAX_ORDER = 20


def legendre(n):
    """Coefficients (lowest degree first) of the Legendre polynomial P_n."""
    p0, p1 = [F(1)], [F(0), F(1)]
    if n == 0:
        return p0
    for k in range(1, n):
        # (k + 1) P_{k+1} = (2k + 1) x P_k - k P_{k-1}
        xp = [F(0)] + p1
        lower = p0 + [F(0)] * (len(xp) - len(p0))
        nxt = [((2 * k + 1) * xp[i] - k * lower[i]) / (k + 1) for i in range(len(xp))]
        p0, p1 = p1, nxt
    return p1


def moment(i):
    """Integral of x^i over [-1, 1]."""
    return F(2, i + 1) if i % 2 == 0 else F(0)


def integral_times_power(poly, shift):
    return sum(c * moment(i + shift) for i, c in enumerate(poly))


def solve_exact(matrix, rhs):
    n = len(matrix)
    m = [row[:] + [b] for row, b in zip(matrix, rhs)]
    for c in range(n):
        pivot = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[pivot] = m[pivot], m[c]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c] / m[c][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [m[i][n] / m[i][i] for i in range(n)]


def stieltjes(n):
    """Monic E_{n+1} with  integral P_n E x^k = 0  for k = 0..=n."""
    p = legendre(n)
    matrix = [[integral_times_power(p, k + j) for j in range(n + 1)] for k in range(n + 1)]
    rhs = [-integral_times_power(p, k + n + 1) for k in range(n + 1)]
    return solve_exact(matrix, rhs) + [F(1)]


def evaluate(poly, x):
    r = D(0)
    for c in reversed(poly):
        r = r * x + D(c.numerator) / D(c.denominator)
    return r


def roots(poly, count):
    """Every root in (-1, 1): sign changes on a fine grid, then bisection."""
    steps = 40000
    xs = [D(-1) + D(2) * D(i) / D(steps) for i in range(steps + 1)]
    found = []
    prev = evaluate(poly, xs[0])
    for i in range(1, steps + 1):
        cur = evaluate(poly, xs[i])
        if cur == 0:
            found.append(xs[i])
            prev = cur
            continue
        if prev != 0 and (prev < 0) != (cur < 0):
            a, b, fa = xs[i - 1], xs[i], prev
            for _ in range(280):
                mid = (a + b) / 2
                fm = evaluate(poly, mid)
                if (fm < 0) == (fa < 0):
                    a, fa = mid, fm
                else:
                    b = mid
            found.append((a + b) / 2)
        prev = cur
    if len(found) != count:
        raise SystemExit(f"expected {count} roots, found {len(found)}")
    return found


def legendre_at(k, x):
    p0, p1 = D(1), x
    if k == 0:
        return p0
    for j in range(1, k):
        p0, p1 = p1, ((2 * j + 1) * x * p1 - j * p0) / (j + 1)
    return p1


def weights(nodes):
    """Interpolatory weights: integrate P_0..P_{len-1} exactly."""
    m = len(nodes)
    rows = [[legendre_at(k, x) for x in nodes] + [D(2) if k == 0 else D(0)] for k in range(m)]
    for c in range(m):
        pivot = max(range(c, m), key=lambda r: abs(rows[r][c]))
        rows[c], rows[pivot] = rows[pivot], rows[c]
        for r in range(m):
            if r != c:
                f = rows[r][c] / rows[c][c]
                rows[r] = [x - f * y for x, y in zip(rows[r], rows[c])]
    return [rows[i][m] / rows[i][i] for i in range(m)]


def kronrod(n):
    """Sorted nodes, weights and Gauss flags of the (2n + 1)-point rule."""
    gauss = roots(legendre(n), n)
    extra = roots(stieltjes(n), n + 1)
    nodes = sorted(gauss + extra)
    w = weights(nodes)
    for d in range(3 * n + 2):
        s = sum(wi * (xi**d if d else D(1)) for wi, xi in zip(w, nodes))
        exact = D(2) / (d + 1) if d % 2 == 0 else D(0)
        if abs(s - exact) >= D(10) ** -60:
            raise SystemExit(f"m = {n}: degree {d} is not integrated exactly")
    if not all(wi > 0 for wi in w):
        raise SystemExit(f"m = {n}: a Kronrod weight is not positive")
    is_gauss = [any(abs(x - g) < D(10) ** -70 for g in gauss) for x in nodes]
    if is_gauss != [i % 2 == 1 for i in range(2 * n + 1)]:
        raise SystemExit(f"m = {n}: Kronrod nodes do not interlace the Gauss nodes")
    return nodes, w


def gauss_literals():
    """The x literals of GAUSS_TABLES, as written, per order."""
    src = QUADRATURE.read_text()
    start = src.index("static GAUSS_TABLES")
    body = src[start : src.index("];\n", start)]
    blocks = re.split(r"// Order \d+", body)[1:]
    if len(blocks) != MAX_ORDER:
        raise SystemExit(f"found {len(blocks)} Gauss orders in {QUADRATURE}")
    return [re.findall(r"x:\s*(-?[0-9_.]+)", block) for block in blocks]


def literal(value):
    """A Rust f64 literal for `value`, digits grouped in threes after the point."""
    text = repr(value)
    if "e" in text or "inf" in text or "nan" in text:
        raise SystemExit(f"unexpected literal {text}")
    sign = "-" if text.startswith("-") else ""
    whole, frac = text.lstrip("-").split(".")
    groups = [frac[i : i + 3] for i in range(0, len(frac), 3)]
    return sign + whole + "." + "_".join(groups)


def render():
    gauss_text = gauss_literals()
    out = [
        "// @generated by scripts/generate-kronrod-tables.py. Do not edit by hand.",
        "",
        "use super::{GaussPoint, MAX_ORDER};",
        "",
        "/// Gauss-Kronrod rules indexed by `m - 1`: the `2m + 1` nodes in increasing",
        "/// order with their Kronrod weights. The nodes at odd indices are the",
        "/// `m`-point Gauss nodes of `GAUSS_TABLES`, bit for bit.",
        "pub(super) static KRONROD_TABLES: [&[GaussPoint]; MAX_ORDER] = [",
    ]
    for n in range(1, MAX_ORDER + 1):
        nodes, w = kronrod(n)
        gauss = gauss_text[n - 1]
        if len(gauss) != n:
            raise SystemExit(f"order {n}: {len(gauss)} Gauss literals")
        out.append(f"    // m = {n}: {2 * n + 1} nodes, exact to degree {3 * n + 1}")
        out.append("    &[")
        for i, (x, wi) in enumerate(zip(nodes, w)):
            if i % 2 == 1:
                text = gauss[i // 2]
                if abs(D(text.replace("_", "")) - x) >= D("1e-14"):
                    raise SystemExit(f"order {n}: Gauss literal {text} is not the root {x}")
            else:
                text = literal(float(x))
            out.append("        GaussPoint {")
            out.append(f"            x: {text},")
            out.append(f"            w: {literal(float(wi))},")
            out.append("        },")
        out.append("    ],")
    out.append("];")
    return "\n".join(out) + "\n"


def main():
    text = render()
    if "--check" in sys.argv[1:]:
        if TABLE.read_text() != text:
            raise SystemExit(f"{TABLE} is out of date; run {Path(__file__).name}")
        print(f"{TABLE.relative_to(ROOT)} is up to date")
        return
    TABLE.parent.mkdir(parents=True, exist_ok=True)
    TABLE.write_text(text)
    print(f"wrote {TABLE.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
