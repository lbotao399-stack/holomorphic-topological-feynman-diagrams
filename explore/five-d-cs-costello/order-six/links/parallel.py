"""Two attached marked diamonds. Full balanced source polynomial and original colour reduction."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations
from math import comb, factorial
from pathlib import Path
from random import Random
import json
import sys

from flint import fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diamonds"))
from scalar import Q, RANKS, gamma, period, cross, original, reduce
from right import CYCLE, THROUGH, SMALL, local, det4, substitute

CASES = tuple(range(4313, 4324))
PAIRS = (
    ((3, 4), (3, 2), (3, 8), (4, 2), (4, 8), (0, 8), (9, 2)),
    ((5, 6), (5, 1), (5, 7), (6, 1), (6, 7), (0, 7), (9, 1)),
)


def parse(i, t):
    records = {}
    segments = iter(t)
    for path in reduce.graphs[i]["chains"]:
        lengths = tuple(next(segments) for _ in path[1:])
        records[frozenset((path[0], path[-1]))] = (path[0], lengths, tuple(a - 10 for a in path[1:-1]))

    def side(pair):
        T = []
        tails = []
        indices = []
        marks = []
        for j, (x, y) in enumerate(pair):
            a, l, m = records[frozenset((x, y))]
            T.append(sum(l))
            if x != a:
                l, m = l[::-1], m[::-1]
            for z, i in enumerate(m):
                marks.append(j)
                tails.append(sum(l[z + 1 :]) / sum(l))
                indices.append(i)
        return tuple(marks), tuple(indices), T, tails

    return [side(pair) for pair in PAIRS]


@cache
def inputs(marks, x, y):
    q, l, v, w = forms(marks)
    h = cross(x, y)
    P = tuple(-a - b for a, b in zip(x, y))
    assert h
    return q, l, (x[0] * v + P[0] * w, x[1] * v + P[1] * w), P


def predicted(i, t, p):
    A, B = parse(i, t)

    def data(rec):
        marks, indices, T, tails = rec
        x, y = [p[j] for j in indices]
        q, l, (v, w), P = inputs(marks, x, y)
        b, _, tree = local(T[:5])
        e, f = T[5:]
        H = b * (e + f) + tree
        args = T[:5] + tails
        X = tuple(f * b * P[j] - substitute(g, args) for j, g in enumerate((v, w)))
        N = cross(X, P)
        delta = -cross(x, y)
        Q = delta**2 * substitute(q, args)

        def L(Y):
            u = cross(Y, P) / delta
            v = cross(x, Y) / delta
            return delta**2 * substitute(l, args + [u, v])

        return b, H, X, N, Q, L

    l, r = data(A), data(B)
    a, b = t[2], l[0] * r[0]
    U = l[1] * r[1] + a * (l[0] * r[1] + r[0] * l[1])

    def part(l, r):
        B, H, X, N, Q, L = l
        C, I, Y, M, _, _ = r
        Z = tuple(((I + a * C) * x - a * B * y) / U for x, y in zip(X, Y))
        return N * L(Z) + ((I + a * C) * N - 2 * a * B * M) * Q / U

    P = part(l, r) * part(r, l) + 6 * a * a * b * l[3] * r[3] * l[4] * r[4] / U**2

    # Also evaluate the separated polynomial in its own normalized source frame.
    def normalized(rec):
        marks, indices, T, tails = rec
        q, _, v, w = forms(marks)
        b, _, tree = local(T[:5])
        e, f = T[5:]
        args = T[:5] + tails
        return [
            a * b,
            b * (e + f) + tree,
            -substitute(v, args),
            f * b - substitute(w, args),
            substitute(q, args),
        ]

    x, y, z, w = [p[j] for j in A[1] + B[1]]
    delta = cross(x, y)
    c, d = Q(cross(w, z), delta), Q(cross(x, z), delta)
    args = normalized(A) + normalized(B) + [c, d]
    lifted = substitute(formula(A[0], B[0]), args)
    assert lifted * delta**6 == P * U**4
    return P / (8 * b * U**3), U


@cache
def forms(marks):
    """Local calculation of diamonds/right.py extended to (0,0) and (0,3)."""
    m, a, b, h, k, r, s, x, y = SMALL.gens()
    t = (m, a, b, h, k)
    u, harmonic, _ = local(t)
    adj = (a + b + h + k, -a - h, m + a + h)

    def coupling(i, j):
        v, w = CYCLE[i], CYCLE[j]
        return v[0] * (adj[0] * w[0] + adj[1] * w[1]) + v[1] * (adj[1] * w[0] + adj[2] * w[1])

    assert all(
        harmonic[i] == u * THROUGH[i] - sum(coupling(i, j) * t[j] * THROUGH[j] for j in range(5))
        for i in range(5)
    )
    i, j = marks
    f, g = ((1, 0), (-1, -1))
    fixed = [[0] * 5 for _ in range(2)]
    for edge, p, tail in ((i, f, r), (j, g, s)):
        for z in range(2):
            if edge == 0:
                fixed[z][3] += p[z]
            if edge in (2, 4):
                fixed[z][4] -= p[z]
                fixed[z][3] += p[z]
            fixed[z][edge] += p[z] * tail
    current = [
        tuple(
            harmonic[l] * v
            + u * fixed[z][l]
            - sum(coupling(l, e) * t[e] * fixed[z][e] for e in range(5))
            for z, v in enumerate((x, y))
        )
        for l in range(5)
    ]
    voltage = [sum(t[e] * harmonic[e] * fixed[z][e] for e in range(5)) for z in range(2)]

    def column(l, p):
        return [v * w for v in p for w in CYCLE[l]]

    beta = omega = 0
    for l, n in combinations(range(1, 5), 2):
        a1, a2 = [e for e in range(1, 5) if e not in (l, n)]
        coefficient = original.parity((l, n, a1, a2)) * cross(CYCLE[l], CYCLE[n])
        coefficient *= det4(
            (column(a1, current[a1]), column(a2, current[a2]), column(i, f), column(j, g))
        )
        beta += coefficient * harmonic[l] * harmonic[n]
        omega += coefficient * coupling(l, n)
    assert not beta % (m * u**2) and not omega % (m * u**2)
    q, l = beta // (m * u**2), omega // (m * u**2)
    assert all(not any(w[7:]) for w in q.monoms())
    assert all(not any(w[:7]) and sum(w) <= 2 for w in l.monoms())
    return q, l, *voltage


CTX = fmpz_mpoly_ctx.get(("A", "H", "X", "Y", "Q", "B", "I", "Z", "W", "R", "c", "d"))


@cache
def formula(l, r):
    A, H, X, Y, K, B, I, Z, W, R, c, d = CTX.gens()
    G = H * I + A * I + B * H

    def lift(m, u, v, t):
        return sum(
            int(a) * u ** int(k[7]) * v ** int(k[8]) * t ** int(2 - k[7] - k[8])
            for k, a in forms(m)[1].terms()
        )

    left = lift(l, (I + B) * X - A * c * Z, (I + B) * Y + A * (d * Z + W), G)
    right = lift(r, (H + A) * c * Z - B * X, (H + A) * c * W + B * (d * X + c * Y), G * c)
    lhs = X * left + ((I + B) * X + 2 * c * A * Z) * K * G
    rhs = Z * right + ((H + A) * c * Z + 2 * B * X) * R * G * c
    return -c * (lhs * rhs + 6 * c * c * A * B * X * Z * K * R * G**2)


@cache
def completed(row, level):
    return period((*row, Q(7, 2)), level)


@cache
def raw(m, x, y, z):
    q, l, v, w = forms(m)
    poly = (-v) ** x * (-w) ** y * q**z
    level = Q(7, 2) + x + y + z
    weights = Counter()
    for k, a in poly.terms():
        row = tuple(1 + int(r) + m.count(j) for j, r in enumerate(k[:5]))
        s, t = map(int, k[5:7])
        weights[row] += Q(int(a), (t + 1) * ((s + t + 2) if m[0] == m[1] else (s + 1)))
    result = [Q(0), Q(0)]
    for row, weight in weights.items():
        a, b = completed(row, level)
        result[0] += weight * a
        result[1] += weight * b
    return tuple(result)


@cache
def shape(m, x, y, z):
    r = x + y + z
    out = [Q(0), Q(0)]
    assert r > y and z < 2
    for j in range(y + 1):
        k = r - j
        factor = (
            Q(comb(y, j) * factorial(j) * factorial(k - 1), factorial(r + 1))
            / gamma(Q(7, 2))
            * gamma(Q(7, 2) + k)
            / gamma(k)
        )
        for idx, v in enumerate(raw(m, x, y - j, z)):
            out[idx] += factor * v
    return tuple(out)


@cache
def central(a, b):
    return gamma(Q(13, 2) - a - b) * gamma(Q(1, 2) + a) * gamma(Q(1, 2) + b) / gamma(Q(15, 2)) / 8


@cache
def integrate(l, r):
    f = formula(l, r)
    result = Counter()
    for k, a in f.terms():
        k = tuple(map(int, k))
        assert sum(k[:5]) == sum(k[5:10]) == 5
        v, w = shape(l, *k[2:5])
        s, t = shape(r, *k[7:10])
        weight = int(a) * central(k[0], k[5])
        for j, z in enumerate((v * s, v * t + w * s, w * t)):
            result[k[10:], j] += z * weight
    return {
        key: tuple(result[key, j] for j in range(3))
        for key in sorted({key for key, j in result if result[key, j]})
    }


def frame_checks(i):
    edges = [(x, y) for path in reduce.graphs[i]["chains"] for x, y in zip(path, path[1:])]
    signs = set()
    checks = []
    frames = [
        [(1, 0), (-1, 1), (2, 3), (-2, -4)],
        [(2, -1), (3, 2), (-1, 2), (-4, -3)],
        [(3, 2), (-4, -1), (-1, 3), (2, -4)],
    ]
    for j, p in enumerate(frames):
        seed = i + j
        t = [Q(x) for x in Random(seed).sample(range(1, 50), 19)]
        actual, U = original.density(edges, t, p, omit=9 * j)
        value, V = predicted(i, t, p)
        assert U == V and value and actual**2 == value**2
        signs.add(int(actual / value))
        checks.append(dict(seed=seed, U=int(U), value=str(actual)))
    assert len(signs) == 1
    return signs.pop(), checks


def evaluate(source_order, polynomial, p):
    x, y, z, w = [original.P[p[i]] for i in source_order]
    a, b, c = cross(x, y), cross(w, z), cross(x, z)
    return tuple(
        sum(a ** (6 - u - v) * b**u * c**v * coeff[j] for (u, v), coeff in polynomial.items())
        for j in range(3)
    )


def physical():
    assert tuple(i for i, g in enumerate(reduce.graphs) if g["core"] == 63) == CASES
    terms = {}
    raw = {}
    totals = Counter()
    assignments = checks = 0
    for i in CASES:
        sign, calibration = frame_checks(i)
        (l, idx, _, _), (r, jdx, _, _) = parse(i, (Q(1),) * 19)
        order = idx + jdx
        f = formula(l, r)
        poly = {k: tuple(sign * x for x in v) for k, v in integrate(l, r).items()}
        assert all(sum(k) <= 6 for k in poly)
        terms[i] = dict(
            orientation=sign,
            grounded=calibration,
            marks=[l, r],
            source_order=order,
            terms=len(f),
            polynomial=[[u, v, *map(str, row)] for (u, v), row in poly.items()],
        )
        values = {p: evaluate(order, poly, p) for p in permutations(range(4))}
        weights = original.color_weights(i)
        assert set(weights) == set(values)
        for p, row in values.items():
            assignments += 1
            for action, s in reduce.actions(i):
                alt = tuple(p[action.index(j)] for j in range(4))
                assert row == tuple(s * v for v in values[alt])
                checks += 1
            for k, c in weights[p].items():
                for j, x in enumerate(row):
                    totals[k, j] += x * c
        raw[i] = {"".join(map(str, p)): list(map(str, w)) for p, w in values.items()}
    return dict(
        original_graphs=list(CASES),
        details=terms,
        original_geometric=raw,
        assignments=assignments,
        signed_automorphism_checks=checks,
        completed_settings=completed.cache_info().currsize,
        local_profiles=shape.cache_info().currsize,
        before_64={k: [str(totals[k, j]) for j in range(3)] for k in RANKS},
        after_64={k: [str(Q(totals[k, j]) / 64) for j in range(3)] for k in RANKS},
    )


def assemble(path, emit=None):
    prev = json.loads((HERE.parent / "diamonds/assembly.json").read_text())
    assert sha256(path.read_bytes()).hexdigest() == prev["remaining_sha256"]
    data = physical()
    digest = sha256()
    removed = Counter()
    remaining = Counter()
    used = set()
    residual = set()
    sparse = Counter()
    with path.open("rb") as f:
        for line in f:
            i, p, weights = json.loads(line)
            if i in CASES:
                used.add(i)
                removed["representatives"] += 1
                removed["coefficients"] += len(weights)
                row = data["original_geometric"][i]["".join(map(str, p))]
                for k, w in weights:
                    for j, x in enumerate(row):
                        sparse[k, j] += Q(w) * Q(x)
            else:
                residual.add(i)
                remaining["representatives"] += 1
                remaining["coefficients"] += len(weights)
                digest.update(line)
                if emit:
                    emit.write(line)
    assert used == set(CASES)
    assert all(str(sparse[k, j]) == data["before_64"][k][j] for k in RANKS for j in range(3))
    assert len(residual) + len(used) == prev["remaining_outside_mixed"]["graphs"]
    assert all(removed[k] + remaining[k] == prev["remaining_outside_mixed"][k] for k in remaining)
    finite = {
        k: [str(Q(x) + Q(y)) for x, y in zip(prev["finite_channels"][str(k)], data["after_64"][k])]
        for k in RANKS
    }
    pending = prev["pending_including_mixed"]
    data.update(
        sparse_sha256=prev["remaining_sha256"],
        remaining_sha256=digest.hexdigest(),
        removed_sparse=dict(removed),
        remaining_outside_mixed=dict(graphs=len(residual), **remaining),
        pending_including_mixed=dict(
            graphs=pending["graphs"] - len(used),
            representatives=pending["representatives"] - removed["representatives"],
        ),
        finite_channels=finite,
        full_i6_computed=False,
    )
    return data


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("stream", type=Path)
    ap.add_argument("--emit", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    if args.emit:
        assert args.emit.resolve() != args.stream.resolve()
        with args.emit.open("wb") as out:
            data = assemble(args.stream, out)
    else:
        data = assemble(args.stream)
    dest = HERE / "parallel.json"
    text = json.dumps(data, sort_keys=True, indent=2) + "\n"
    if args.write:
        dest.write_text(text)
    else:
        assert dest.read_text() == text
    print(
        json.dumps(
            {k: v for k, v in data.items() if k not in ("details", "original_geometric")}, indent=2
        )
    )
