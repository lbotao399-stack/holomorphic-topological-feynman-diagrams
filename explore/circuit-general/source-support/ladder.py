"""Exact spatial ladder kernels at loop orders two through seven."""

import argparse, os
from hashlib import sha256
from collections import defaultdict
from functools import cache
from itertools import permutations, product, combinations
from flint import fmpq as Q, fmpq_mat as Matrix, nmod_mat as Mod
from math import factorial, prod
from pathlib import Path
import json, sys

os.environ["SV_WMAX"] = "9"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "zigzag-angular"))
import integrate_z5 as z5
import multiply as mul, paired, star

f = factorial


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def digest(data):
    return sha256(
        json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def packed(terms):
    return [[list(k), str(v)] for k, v in sorted(terms.items())]


def strict(u, v, hub):
    """Check all complete vertex subsets in the dual graph with the original powers."""
    edges = [(0, d + 1, hub)]
    for i in range(1, d + 1):
        edges.extend(
            [
                (0, i, d + 1 if i == 1 else u if i == d else 1),
                (d + 1, i, v if i == d else 1),
            ]
        )
        if i > 1:
            edges.append((i - 1, i, d))
    check(sum(w for a, b, w in edges) == q * (d + 1), "Scalar degree")
    margins = [
        q * (r - 1) - sum(w for a, b, w in edges if a in J and b in J)
        for r in range(2, d + 2)
        for J in combinations(range(d + 2), r)
    ]
    check(min(margins) > 0, "Divergent subset")
    return [u, v, hub, len(margins), min(margins)]


def endpoint():
    terms = defaultdict(Q)
    for u, v, sgn in ((d + 1, d + 2, 1), (d + 2, d + 1, 1), (d + 2, d + 2, -1)):
        note["cuts"].append(strict(u, v, 1 if sgn < 0 else 2))
        if d == 2:
            terms[u, v, 0, 0, 0] += sgn * common
            continue
        P, a, b, t = star.star(q, u, v, d)
        check(t == 0, "Endpoint diagonal")
        for (i, j, k, l, r), c in P.terms():
            check(k == l == r == 0 and c > 0, "Endpoint polynomial")
            terms[1 + a - int(i), 1 + b - int(j), d, 1, 1] += sgn * c * common
    return {k: x for k, x in terms.items() if x}


def hubs(t):
    u, v, w, a, b = t
    return (u, v, 2 * q - u - v - w), (a, b, 2 * q - d - w - a - b)


def orders(t):
    if not t[2]:
        return hubs(t)[1]
    return tuple(b + max(0, a + t[2] - q) for a, b in zip(*hubs(t)))


def candidates(lim):
    for a, b in product(range(1, q), repeat=2):
        t = (0, 0, 0, a, b)
        if min(orders(t)) > 0 and all(x <= y for x, y in zip(orders(t), lim)):
            yield t
    for u, v, w in product(range(1, q), repeat=3):
        if not 1 <= 2 * q - u - v - w < q:
            continue
        for j in (1, 0, 2):
            for a in range(1, q):
                b = 2 * q - d - w - a
                if not 1 <= b < q:
                    continue
                M = [a, b]
                M.insert(j, 0)
                t = (u, v, w, *M[:2])
                if all(x <= y for x, y in zip(orders(t), lim)):
                    yield t


@cache
def expand(u, v, w):
    P, a, b, h = star.star(q, u, v, w) if w else (star.ctx.constant(1), 0, 0, 0)
    return [
        ((int(i) - a, int(j) - b, int(k), int(l), int(m)), v)
        for (i, j, k, l, m), v in (P * star.D ** (q - 2 - h)).terms()
    ]


def vector(t):
    u, v, w, a, b = t
    return {(i - a, j - b, k, l, m): c for (i, j, k, l, m), c in expand(u, v, w)}


def merge(terms):
    out = defaultdict(Q)
    for t, x in terms.items():
        for power, c in vector(t).items():
            out[power] += x * c
    return {k: v for k, v in out.items() if v}


P = 1000003


@cache
def res(c):
    return int(c.p) * pow(int(c.q), -1, P) % P


def piv(mat):
    r, rank = mat.rref()
    i = 0
    for j in range(rank):
        while not r[j, i]:
            i += 1
        yield i
        i += 1


def replace(wanted, lim):
    cand = list(candidates(lim))
    cand.sort(key=lambda t: (bool(t[2]), bool(t[3] and t[4]), t))
    target = merge(wanted)
    columns = [vector(t) for t in cand] + [target]
    N = {k: i for i, k in enumerate(sorted(set().union(*columns)))}

    m = Mod(len(N), len(columns), P)
    for j, v in enumerate(columns):
        for k, c in v.items():
            m[N[k], j] = res(c)
    pos = list(piv(m))

    check(pos[-1] < len(cand), "Endpoint outside span")
    rows = list(piv(Mod([[int(m[i, j]) for i in range(len(N))] for j in pos], P)))
    keys = list(N)
    M = Matrix([[columns[j].get(keys[i], 0) for j in pos] for i in rows])
    b = Matrix([[target.get(keys[i], 0)] for i in rows])
    X = M.solve(b)
    out = {cand[j]: X[k, 0] for k, j in enumerate(pos) if X[k, 0]}
    check(merge(out) == target, "Exact Laurent polynomial")
    note["solves"].append(
        dict(
            limits=lim,
            rows=len(N),
            columns=len(cand),
            pivots=len(pos),
            terms=packed(out),
        )
    )
    return out


def permute(t, perm):
    u, v, w, a, b = t
    S, T = hubs(t)
    i, j, k = perm
    return S[i] if w else 0, S[j] if w else 0, w, T[i], T[j]


def lift(P):
    return P.compose(
        paired.Z, paired.B, paired.U, paired.V, paired.F, paired.G, paired.K
    )


@cache
def side(t):
    u, v, w, a, b = t
    if not w:
        P, r, s, h = mul.triangle(q, a, b, d)
        return lift(P), r, s, h
    check((a == 0) != (b == 0), "Expected a missing finite arm")
    reflect = not a
    path = (u, w, d, v, b) if reflect else (v, w, d, u, a)
    gamma = prod(Q(f(q - x - 1), f(x - 1)) for x in path[:3])
    P = paired.numerator(q, paired.shape(q, path), reflect) * gamma
    return P, q - 2 + int(reflect), q - 1 - int(reflect), 2 * q - 3


@cache
def attached(t):
    u, v, w, a, b = t
    P, r, s, h = mul.triangle(q, u, v, w)
    return lift(P), r + a, s + b, h


W = paired.Z - paired.B


def plane(left, right):
    terms = []
    for l, x in left.items():
        for r, y in right.items():
            if d <= 4:
                key = l
                L, a, b, k = attached(l)
                if d == 4:
                    R, c, e, g = attached(r)
                else:
                    R = paired.C.constant(1)
                    c, e, g = r[0], r[1], 0
            else:
                perm = next(
                    p
                    for p in permutations(range(3))
                    if (not l[2] or hubs(l)[1][p[1]] == 0)
                    and (d == 5 or not r[2] or not prod(hubs(r)[1][j] for j in p[:2]))
                )
                key = permute(l, perm)
                L, a, b, k = side(key)
                R, c, e, g = (side if d == 6 else attached)(permute(r, perm))
                for i, (s, t) in enumerate(zip(orders(l), orders(r))):
                    check(max(s, t) < q, "Local divergence")
                    if d == 5:
                        check(s + t + d < 2 * q, "Joint divergence")
                    else:
                        h = (1, 1, 4)[i]
                        check(
                            max(s, t) + h + d < 2 * q and s + t + h + 2 * d < 3 * q,
                            "Joint divergence",
                        )
                if d == 6:
                    h = (1, 1, 4)
                    a += h[perm[0]]
                    b += h[perm[1]]
            terms.append((a + c, b + e, k + g - (2 * q - 2), x * y, L, R, key))
    i, j, z = [max(0, max(t[h] for t in terms)) for h in range(3)]
    blocks = defaultdict(lambda: paired.C.constant(0))
    ps = {}
    for a, b, k, x, L, R, key in terms:
        ps[key] = L
        blocks[key] += x * R * paired.A ** (i - a) * paired.E ** (j - b) * W ** (z - k)
    P = sum(ps[k] * v for k, v in blocks.items()) * Q((-1) ** (q - 1), f(2 * q - 2))
    note.update(products=len(terms), blocks=len(blocks), denominator=[i, j, z])
    return list(paired.rows(P, (i, j, z)))


@cache
def zeta(s):
    # Euler acceleration of the alternating Dirichlet series.
    diffs = [Q(1, j**s) for j in range(1, 161)]
    a = Q(0)
    for j in range(160):
        a += diffs[0] / (2 ** (j + 1))
        diffs = [x - y for x, y in zip(diffs, diffs[1:])]
    return [x / (1 - Q(1, 2 ** (s - 1))) for x in (a, a + Q(1, 2**160))]


def cell(channels):
    lo = hi = Q(0)
    for label, c in channels.items():
        tags = [] if label == "1" else [int(h[1:]) for h in label.split("*")]
        x, y = sorted(Q(c) * prod(zeta(s)[i] for s in tags) for i in range(2))
        lo += x
        hi += y
    unit = 10**24
    a = int((lo * unit).floor())
    check(a < lo * unit <= hi * unit < a + 1 and ((-1) ** d) * a > 0, "Cell")
    return str(a)


def run(n, export):
    global d, q, common, note
    d = n - 1
    q = d + 3
    note = dict(n=n, cuts=[], solves=[])
    for fn in (expand, side, attached):
        fn.cache_clear()
    common = Q((-1) ** d * f(d - 1) ** d * f(d) ** 2, 2 * q)
    if d == 1:
        value = Q(-1, 12) * Q(f(0) * f(1) ** 2, f(4))
        channels = {"1": str(value)}
    else:
        r = endpoint()
        note["endpoint"] = packed(r)
        l = {(d + 1, 1, d, 0, 0): Q(1)}
        if d >= 5:
            target = (d + 1, 1, d, 1, 1)
            l = replace({target: Q(1)}, orders(target))
        if d == 6:
            r = replace(r, (4, 4, 5))
        rows = plane(l, r)
        note.update(plane_rows=len(rows), plane_sha256=digest(sorted(rows)))
        if export:
            export.mkdir(exist_ok=True, parents=True)
            (export / f"{n}.plane.json").write_text(json.dumps(rows))
        proof = {}
        channels = z5.integrate(rows, receipt=proof, tangent=True)
        check(not proof["diagonal_terms"], "Diagonal residue")
        note.update(
            simple_poles=len(proof["simple_poles"]),
            boundary=proof["boundary"],
            poles_sha256=digest(sorted(proof["simple_poles"])),
        )
    note.update(channels=channels, floor_at_10_24=cell(channels))
    print(n, channels, file=sys.stderr, flush=True)
    return note


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path)
    parser.add_argument(
        "--loops", type=int, choices=range(2, 8), nargs="+", default=range(2, 8)
    )
    args = parser.parse_args()
    print(
        json.dumps([run(n, args.export) for n in args.loops], sort_keys=True, indent=1)
    )
