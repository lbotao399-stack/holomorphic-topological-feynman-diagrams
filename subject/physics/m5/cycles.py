"""Two exact four-wave cycles for E(3|6), using no cohomology solver."""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import prod
from pathlib import Path

P = (1, 0, 0)
Q = (0, 1, 0)
R = (0, 0, 1)
MOM = (P, Q, (-1, 0, 0), (0, -1, 0))
TERMS = ("0231", "-0321", "-1230", "1320", "-2020", "2130", "3021", "-3131")
MATRIX = {"E": ((0, 1), (0, 0)), "F": ((0, 0), (1, 0)), "H": ((1, 0), (0, -1))}
SPIN = {"+": (1, 0), "-": (0, 1)}


def dot(x, y):
    return sum(i * j for i, j in zip(x, y))


def plus(x, y):
    return tuple(i + j for i, j in zip(x, y))


def act(A, u):
    return tuple(dot(row, u) for row in MATRIX[A])


def skew(u, v):
    return u[0] * v[1] - u[1] * v[0]


def det(p, q, r):
    return (
        p[0] * (q[1] * r[2] - q[2] * r[1])
        + p[1] * (q[2] * r[0] - q[0] * r[2])
        + p[2] * (q[0] * r[1] - q[1] * r[0])
    )


def pair(A, B):
    return sum(
        MATRIX[A][i][j] * MATRIX[B][j][i] for i, j in product(range(2), repeat=2)
    )


def current_data(path):
    out = []
    for row in Path(path).read_text().splitlines():
        kind, v, ds, a, b = row.split()
        if kind not in ("AAOO", "AAAA"):
            continue
        assert v == "-"
        out.append(
            (kind, tuple(tuple(map(int, x)) for x in ds.split(",")), int(a), int(b))
        )
    assert len(out) == 7
    return out


def current(weights, kind, tags, mom):
    """Determinant contractions in the input file, fully super-antisymmetrized."""
    ans = [0, 0]
    n = kind.count("A")
    for even in permutations(range(n)):
        sign = (-1) ** sum(i > j for k, i in enumerate(even) for j in even[k + 1 :])
        for odd in permutations(range(n, 4)):
            lower = tuple(mom[i] for i in even + odd) + (R,) * (4 - n)
            if odd:
                i, j = even
                u, v = odd
                spin = skew(SPIN[tags[u]], act(tags[i], act(tags[j], SPIN[tags[v]])))
            else:
                i, j, k, l = (tags[b] for b in even)
                spin = pair(i, j) * pair(k, l)
            for typ, ds, a, b in weights:
                if typ != kind:
                    continue
                z = prod(det(*(lower[j] for j in d)) for d in ds)
                ans[0] += a * sign * spin * z
                ans[1] += b * sign * spin * z
    return tuple(ans)


def frame_value(data, tags, mom):
    """Two odd covectors both equal R. Adjugates remain regular on the plane."""
    p, q, r, _ = mom
    w = (det(q, r, R), det(r, p, R), det(p, q, R))
    A, B = ("EHF".index(k) for k in tags[:2])
    u, v = ("+-".index(k) for k in tags[2:])
    return tuple(
        sum(
            w[i] * w[j] * data[0, 2, 2, A, B, 2 * i + u, 2 * j + v][m]
            for i, j in product(range(3), repeat=2)
        )
        for m in range(4)
    )


def boundary(tags, mom):
    """Boundary on AAOO with common odd covector. The OO bracket vanishes."""
    a, b, u, v = tags
    p, q, r, t = mom
    out = Counter()

    def insert(c, C, m, U, n, V, h):
        if c:
            out[(C, m, *sorted(((U, n), (V, h))))] += c

    comm = tuple(
        tuple(
            sum(
                MATRIX[a][i][k] * MATRIX[b][k][j] - MATRIX[b][i][k] * MATRIX[a][k][j]
                for k in range(2)
            )
            for j in range(2)
        )
        for i in range(2)
    )
    for h, c in zip("EHF", (comm[0][1], comm[0][0], comm[1][0])):
        insert(c, h, plus(p, q), u, r, v, t)
    for left, x, right, y, sign in ((a, p, b, q, 1), (b, q, a, p, -1)):
        for U, l, V, h in ((u, r, v, t), (v, t, u, r)):
            for k, c in zip("+-", act(left, SPIN[U])):
                insert(sign * c, right, y, k, plus(x, l), V, h)
    return {k: v for k, v in out.items() if v}


def noncovariant(chain):
    """One local AOO primitive. The single witness by itself does not protect against it."""
    return sum(
        c * p[0] ** 2 * p[1] ** 2
        for (tag, p, (a, _), (b, _)), c in chain.items()
        if tag == "E" and a == b == "-"
    )


def check(frame, words):
    rows = [tuple(map(int, x.split())) for x in Path(frame).read_text().splitlines()]
    data = {row[:7]: row[7:] for row in rows}
    assert len(data) == len(rows) == 1021
    weights = current_data(words)
    trial = "HE--"
    value = current(weights, "AAOO", trial, MOM)
    initial = frame_value(data, trial, MOM)
    defect = noncovariant(boundary(trial, MOM))
    assert value == (-96, -24) and initial == (-32, -8, 0, 0) and defect == 2
    print("HE--", value, initial, "noncovariant boundary", defect)

    total = [0] * 6
    ch = Counter()
    visits = Counter()
    for term in TERMS:
        sign = -1 if term[0] == "-" else 1
        mom = tuple(MOM[int(i)] for i in term.lstrip("-"))
        assert all(not sum(x) for x in zip(*mom))
        tags = "EF+-"
        for key, c in boundary(tags, mom).items():
            ch[key] += sign * c
            visits[key] += 1
        x = current(weights, "AAOO", tags, mom)
        y = frame_value(data, tags, mom)
        p, q, r, _ = mom
        D = det(p, q, R)
        assert x[0] == 4 * x[1] == -48 * D * D - 192 * D * det(plus(p, q), r, R)
        assert x == (3 * y[0] + 12 * y[2] - 24 * y[3], 3 * y[1] + 3 * y[2] - 6 * y[3])
        print(term, x, y, "exchange", F(y[0], 32))
        total = [a + sign * b for a, b in zip(total, x + y)]
    assert len(ch) == 12 and set(visits.values()) == {2} and set(ch.values()) == {0}
    assert total == [768, 192, 256, 64, 0, 0]
    print("boundary", sum(visits.values()), "terms in", len(ch), "rows, all cancelled")
    print("signed planar sum", total)
    planar = tuple(F(-v, 8) for v in total)

    mom = (P, Q, R, (-1, -1, -1))
    assert all(not sum(x) for x in zip(*mom))
    cartan = current(weights, "AAAA", "HHHH", mom) + data[0, 4, 0, 1, 1, 1, 1]
    assert cartan == (1152, 0, 384, 0, 0, 0)
    for wave in (cartan, planar):
        a, b = wave[:2]
        free = F(a, 1152) - F(b, 288)
        green = F(wave[2], 32)
        assert (free, green) == ((1, 12) if wave == cartan else (0, -1))
        # Q5^3 and Q5 coefficients after removing the common (2 pi i)^(-3).
        assert F(a, 1152) == F(green, 12)
        assert -F(b, 288) == free - F(green, 12)
        print(
            "cycle",
            ("Cartan" if wave == cartan else "planar"),
            "free",
            free,
            "exchange",
            green,
        )
    print("All exact checks passed")


def ladder_controls(code):
    """Direct comparison with the existing reduced circuit engine."""
    sys.path.insert(0, str(Path(code).resolve()))
    from htk.brute import currents, density
    from htk.graph import ladder

    full = (P, Q, R, (-1, -1, -1))
    G = ((2, 1, 1), (1, -1, 0), (0, 1, 2))

    def transformed(p):
        return tuple(dot(row, p) for row in G)

    assert det(*G) == -5

    def one(n):
        graph, _, a, b = ladder(n)
        t = list(range(1, graph.ne + 1))
        slots = (a(0), b(0), a(n), b(n))

        def lam(mom):
            return dict(zip(slots, mom))

        def weight(mom):
            return density(graph, t, lam(mom)).rational()

        base = weight(full)
        assert base
        mixed = weight(tuple(map(transformed, full)))
        assert mixed == base * (-5) ** n
        scaled = tuple(tuple(-2 * x for x in p) for p in full)
        y = currents(graph, t, lam(full))
        u = currents(graph, t, lam(scaled))
        assert all(all(c == -2 * d for c, d in zip(v, w)) for v, w in zip(u, y))
        active = [(e, j) for e, v in enumerate(y) for j, z in enumerate(v) if z]

        def word(tensor):
            return prod(tensor[e][j] for e, j in active[:n])

        assert word(y) and len(active) >= n
        assert weight(scaled) * word(u) == base * word(y) * (-2) ** (4 * n)
        for k in TERMS:
            mom = tuple(MOM[int(i)] for i in k.lstrip("-"))
            assert not weight(mom)
        print(
            "ladder",
            n,
            "mixed/base",
            mixed / base,
            "scaled with",
            n,
            "currents",
            (-2) ** (4 * n),
            "planar 0/8 nonzero",
        )

    for n in range(1, 7):
        one(n)


if __name__ == "__main__":
    check(*sys.argv[1:3])
    if len(sys.argv) == 4:
        ladder_controls(sys.argv[3])
