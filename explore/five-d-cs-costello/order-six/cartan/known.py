"""All-input extraction by monomials in three independent brackets."""

from itertools import permutations
from functools import cache
from argparse import ArgumentParser
import sympy as sp
from math import isqrt
from math import lcm
from hashlib import sha256
from pathlib import Path
import json
from flint import fmpz_mat, fmpq_mat, fmpz_mpoly_ctx
from shift import UNIT, polynomial_tables
from soft import load, parity, vector

R = fmpz_mpoly_ctx.get(("x", "y", "z"))
x, y, z = R.gens()
exponents = [(a, b, 6 - a - b) for a in range(7) for b in range(7 - a)]
brackets = [
    [0, x, y, -x - y],
    [-x, 0, z, x - z],
    [-y, -z, 0, y + z],
    [x + y, -x + z, -y - z, 0],
]


def coeff(f):
    d = f.to_dict()
    assert d.keys() <= set(exponents)
    return [int(d.get(i, 0)) for i in exponents]


def extract():
    U, V, W = (x + y - z) ** 2, (x + y + z) ** 2, (-x + y + z) ** 2
    A = V**3 - W**3
    B = U * (V**2 - W**2)
    C = U**2 * (V - W)
    D = V * W * (V - W)
    rows = [coeff(p) for p in [-(A + 15 * B + 15 * C), B + C, B + D, B - C - D]]
    assert not any(b % 32 for b in rows[0])
    rows[0] = [b // 32 for b in rows[0]]
    table = fmpz_mat(rows)
    reduced = table.rref()[0]
    slots = [next(j for j, c in enumerate(row) if c) for row in reduced.tolist()]
    assert len(slots) == 4
    left = fmpz_mat([[row[j] for j in slots] for row in rows])
    inv = left.inv()
    return table, slots, left.det(), inv


@cache
def monomial(labels, i, j):
    a, b, c, d = labels
    return coeff(
        brackets[a][b] ** (6 - i - j) * brackets[d][c] ** i * brackets[a][c] ** j
    )


@cache
def multiple(order, i, j):
    rows = [[0] * 28 for _ in range(3)]
    for w in permutations(UNIT):
        a, b = w.index(0), w.index(1)
        k = a + b if a * b == 0 else 6 - a - b
        sign = parity(w)
        for r, t in enumerate(monomial(tuple(w[d] for d in order), i, j)):
            rows[k - 1][r] += sign * t
    return fmpz_mat(rows)


def contact(i, graph, color, entry, data):
    table, slots, _, inv = data
    order, terms = entry
    scale = lcm(*(a.denominator for _, _, row in terms for a in row))
    comp = [fmpz_mat(3, 28) for _ in range(5)]
    for a, b, row in terms:
        mat = multiple(tuple(order), a, b)
        for t, v in enumerate(row):
            if v:
                comp[t] += mat * int(v * scale)
    assert color["graph"] == i
    colors = fmpz_mat(vector(color)).transpose()
    parts = []
    for mat in comp:
        full = colors * mat
        coords = fmpz_mat([[full[d, k] for k in slots] for d in range(7)]) * inv
        assert coords * table == full
        assert coords[0, 3] == 0 and coords[1, 3] == 6 * coords[2, 3]
        assert all(coords[0, k] + coords[1, k] == 0 for k in range(3))
        parts.append(
            [coords[d, k] for d in (0, 2, 3, 4, 5, 6) for k in range(4) if d or k != 3]
        )
    return fmpq_mat(parts) / (scale * graph["aut"])


def reduced(q, n):
    # The odd and even powers come from paired and cyclic tensors respectively.
    a = [q[i] + sum(n**k * q[4 * k - 5 + i] for k in (2, 4, 6)) for i in range(3)] + [
        sum(n**k * q[4 * k - 2] for k in (2, 4, 6))
    ]
    b = [
        -n * q[i] + sum(n**k * q[4 * k - 5 + i] for k in (3, 5)) for i in range(3)
    ] + [6 * n * q[6] + n**3 * q[10] + n**5 * q[18]]
    if n == 3:
        return a[:3] + b[:3] + [a[3] + b[3]]
    if n == 2:
        return [b[i] - 2 * a[i] for i in range(3)] + [a[3] + b[3]]
    return a + b


def sym(m):
    return sp.Matrix([[sp.Rational(str(x)) for x in row] for row in m.tolist()])


def primitive(col):
    m = lcm(*(int(sp.denom(x)) for x in col))
    a = col * m
    return a / sp.gcd_list(list(a))


def quadratic(p, t):
    c = sp.Poly(p, t)
    a, b, d = map(int, c.primitive()[1].all_coeffs())
    disc = b * b - 4 * a * d
    assert a and disc > isqrt(disc) ** 2
    return [a, b, d]


def sizes(mixed):
    U, V = (sym(fmpq_mat([m.tolist()[i] for m in mixed])) for i in (3, 4))
    E, pivots = U.col_join(V).rref()
    assert len(pivots) == 6
    E = E[:6, :]
    A = U[:, pivots]
    B = V[:, pivots]
    assert A * E == U and B * E == V
    assert A.row_join(B).rank() == 6
    L = sp.zeros(6)
    # Coefficients of (A+tB)(h0+t h1+t^2 h2).
    T = sp.Matrix.vstack(
        A.row_join(L).row_join(L),
        B.row_join(A).row_join(L),
        L.row_join(B).row_join(A),
        L.row_join(L).row_join(B),
    )
    (h,) = T.nullspace()
    H = primitive(h).reshape(3, 6).T
    n, t = sp.symbols("n t")
    hv = H * sp.Matrix([1, t, t**2])
    assert ((A + t * B) * hv).applyfunc(sp.expand) == sp.zeros(6, 1)
    # A right kernel for the pencil gives a hyperplane containing the row space.
    D = sp.Matrix([reduced(list(E.row(i)), n) for i in range(6)])
    k = sp.Matrix([-96 * n**2, -32 * (n**2 - 3), n**2, -6, 32, 14])
    assert (k.T * D).applyfunc(sp.expand) == sp.zeros(1, 8)
    witness = D.extract([0, 1, 2, 4, 5], [0, 1, 3, 4, 7])
    assert sp.factor(witness.det()) == n**18 / 48
    P = sp.cancel(k.dot(hv) / (n * n - 4))
    assert not P.has(n)
    lower = quadratic(P, t)
    # For n=2 and 3, use the exact trace identities before taking ranks.
    K = {}
    dims = {}
    for m in (2, 3):
        d = sp.Matrix([reduced(list(E.row(i)), m) for i in range(6)])
        K[m] = d
        assert d.rank() == m + 1
        dim = (A * d).row_join(B * d).rank()
        assert dim == 5
        dims[m] = dim
    assert (
        D.subs(n, 3)[:, :3]
        .row_join(D.subs(n, 3)[:, 4:7])
        .row_join(D.subs(n, 3)[:, 3] + D.subs(n, 3)[:, 7])
        == K[3]
    )
    k2 = sp.Matrix([768, -560, 1, 0, 0, 0])
    assert k2.T * K[2] == sp.zeros(1, 4)
    low = quadratic(k2.dot(hv), t)
    # Control the two exceptional ratios from the independent pencil computation.
    summary = json.loads(
        (
            Path(__file__).resolve().parents[4]
            / "notes/reviews/2026-12-13-cartan-shift.json"
        ).read_bytes()
    )
    exc = summary["integrated_rank"]["mixed"]["exceptions"]
    checks = []
    for value in exc:
        Y = A + sp.Rational(value) * B
        assert Y.rank() == 4
        v = Y.nullspace()
        poly = sp.Poly(sp.gcd_list([sp.expand(k.dot(u)) for u in v]), n)
        g = poly.monic().as_expr()
        assert g in (1, n**2 - 4)
        checks.append(
            dict(
                ratio=value, gcd=str(g), ranks=[(Y * K[m]).rank() for m in (2, 3)] + [4]
            )
        )
    return dict(
        pivots=list(pivots),
        right_null=[list(map(int, row)) for row in H.tolist()],
        generic_quadratic=lower,
        two_quadratic=low,
        exceptional=checks,
        independent=[dims[2], dims[3], 6],
        reference=summary["digest"],
    )


def main(path):
    data = extract()
    terms = polynomial_tables()
    graphs = load("graphs_10")
    colors = load("six_loop_colors")
    digest = sha256()
    pure = []
    mixed = []
    rows = []
    for i, entry in sorted(terms.items()):
        r = contact(i, graphs[i], colors[i], entry, data)
        raw = []
        for a, b, c, u, v in r.transpose().tolist():
            raw += [str(t) for t in (a, b, c, u, -2 * u / 21, v)]
        digest.update(str([i] + raw).encode())
        rows.append([i, [list(map(str, z)) for z in r.transpose().tolist()]])
        if any(r[k, j] for k in (3, 4) for j in range(23)):
            assert all(not r[k, j] for j in range(19, 23) for k in range(5))
            mixed.append(r)
        else:
            pure.append(r.entries()[:69])
    M = fmpq_mat(pure)
    assert len(pure) == 182 and M.rank() == 67
    assert (
        fmpq_mat(
            [[w[23 * k + j] for k in range(3) for j in range(19, 23)] for w in pure]
        ).rank()
        == 10
    )
    assert (
        fmpq_mat([r + [0] * 46 for r in pure] + [m.entries() for m in mixed]).rank()
        == 73
    )
    test = sizes(mixed)
    assert test["reference"] == digest.hexdigest()
    stream = "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in rows)
    if path:
        Path(path).write_text(stream)
    return dict(
        graphs=len(rows),
        basis_monomials=[exponents[i] for i in data[1]],
        determinant=int(data[2]),
        coefficient_checks=len(rows) * 5 * 7 * 28,
        pure_rank=67,
        formal_rank=73,
        mixed=test,
        sha256=sha256(stream.encode()).hexdigest(),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--rows")
    print(json.dumps(main(parser.parse_args().rows), indent=2))
