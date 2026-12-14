"""Ring enumeration and independent signed linearization of four-input wave rows."""

from collections import Counter
from functools import cache
from importlib import import_module
from itertools import combinations
import json
from math import prod, factorial
from flint import fmpz_mat as Z, fmpq as Q, fmpq_mat as M

g = import_module("2026-12-13-three-ghost")
ref = json.loads(
    (g.BASE / "taxonomy/10d-order-four/lower/bare/check.json").read_bytes()
)
core = [(i, (i + 1) % 4) for i in range(4)] + [(i, 4) for i in range(4)]
C = g.flow(core, 4, None)[0].transpose().tolist()


def admissible(width, d):
    for n in range(1, 8):
        for I in combinations(range(8), n):
            # I is a deleted set. The remaining cycle space is the kernel.
            k = 4 - Z([C[i] for i in I]).rank()
            if k and sum(width[j] for j in range(8) if j not in I) <= d * k:
                return False
    return True


def rings():
    for leaf in (0, 1):
        n = 17 - leaf
        for other in combinations(range(1, n), 3):
            sites = [0, *other]
            w = [b - a for a, b in zip(sites, sites[1:] + [n])]
            if not leaf and w[0] <= max(w[1:]):
                continue
            if max(w) > 5:
                continue
            if not admissible(w + [1 + leaf, 1, 1, 1], 5):
                continue
            ring = [v for v in range(n) if v not in sites]
            for u in ([None] if leaf else range(13)):
                x = 16 if leaf else ring[u]
                F = [v for v in ring if v != x]
                for r in range(12):
                    out = [x] + F[r:] + F[:r]
                    axis = [
                        4 if leaf and v == 16 else sum(t < v for t in other)
                        for v in out
                    ]
                    yield [leaf, w, u, r], sites, out, axis


def ribbon(shape, sites, out, reverse):
    leaf, w, u, r = shape
    n = 17 - leaf
    edge = [(v, (v + 1) % n) for v in range(n)]
    if leaf:
        edge.append((0, 16))
    groups = [list(range(a, a + b)) for a, b in zip(sites, w)]
    groups += [[16, 17] if leaf else [17], [18], [19], [20]]
    spokes = sites[:] if not leaf else [16] + sites[1:]
    edge += [(v, 17) for v in spokes]
    # External tokens encode 4 input slots and 13 outputs.
    incoming = [2 * ((j - 1) % n) + 1 for j in range(n)]
    flags = []
    for v in range(n):
        if v in out[1:]:
            triple = [incoming[v], 38 + out.index(v), 2 * v]
        else:
            label = (
                32 if leaf and v == 0 else 34 + spokes.index(v) if v in spokes else 38
            )
            triple = [incoming[v], 2 * v, label]
        flags.append(triple)
    if leaf:
        flags.append([33, 38, 34] if reverse else [33, 34, 38])
    nxt = {a: b for f in flags for a, b in zip(f, f[1:] + f[:1])}

    def cycle(root):
        a = root
        word = []
        while True:
            if a >= 34:
                word.append(a)
            a = nxt[a ^ 1 if a < 34 else a]
            if a == root:
                return word

    assert cycle(39) == list(range(39, 51))
    inputs = cycle(38)[1:]
    assert sorted(inputs) == list(range(34, 38))
    # Remove head then tail and move inputs to the front of the remainder.
    F = sum(flags, [])
    k = 0
    for j in [v ^ 1 for v in range(34)] + inputs + list(range(38, 51)):
        k += F.index(j)
        F.remove(j)
    assert not F
    return (-1) ** k, edge, groups


def powers(row):
    wave = row["wave"]
    count = Counter()
    polynomials = []
    signs = []
    for shape, sites, out, axis in rings():
        sets = [[e for i, e in enumerate(axis) if wave[i] == q] for q in range(5)]
        if any(Z([C[j] for j in I]).rank() < len(I) for I in sets):
            continue
        kept = sum(sets[2:], [])
        if not admissible([1 + kept.count(i) for i in range(8)], 3):
            continue
        signs_edges = [ribbon(shape, sites, out, rev) for rev in range(1 + shape[0])]
        assert all(rec == signs_edges[0] for rec in signs_edges)
        sign, edges, paths = signs_edges[0]
        rhs = [[0] * 5 for _ in range(17)]
        for v, q in zip(out, wave):
            rhs[v][q] = 1
        size, local = g.signedpoly(edges, paths, rhs)
        polynomials.append(size)
        signs.append([shape, sign * len(signs_edges)])
        for a, c in local.items():
            count[a] += c * sign * len(signs_edges)
    assert [[k, abs(z)] for k, z in signs] == [
        [c["shape"], abs(c["multiplicity"])] for c in row["survivors"]
    ]
    support = {a: c for a, c in count.items() if c}
    assert len(support) == row["powers"]
    return support, polynomials, [z for k, z in signs]


from flint import fmpq_poly as P


def histograms(raw):
    hist = Counter()
    for a, c in raw.items():
        assert sum(a) == 36 and min(a) > 0 and max(a) < 9
        # Invert the original eight lengths. The planar dual is another wheel.
        p = [9 - q for q in a[:4]]
        r = [9 - q for q in a[5:] + a[4:5]]
        B = 0
        nodes = []
        for i in range(4):
            B += p[i] + r[i - 1] - 9
            nodes.extend(range(B, B + r[i]))
        assert B == 0 and sum(r) > 9
        m = tuple(nodes.count(k) for k in range(min(nodes), max(nodes) + 1))
        assert max(m) <= 4 and len(m) <= 8
        factor = prod(factorial(8 - p0) * factorial(r0 - 1) for p0, r0 in zip(p, r))
        hist[min(m, m[::-1])] += Q(c * factor, prod(factorial(z - 1) for z in a))
    return {m: c for m, c in hist.items() if c}


@cache
def samples(m):
    points = [(i, r) for i, r in enumerate(m) if r]
    values = [Q(0)] * 90
    for a, n in points:
        local = prod((a - i) ** r for i, r in points if a != i)
        shifts = [
            sum(Q(r, (i - a) ** j) for i, r in points if i != a) for j in range(1, n)
        ]
        for t in range(90):
            s = t + 8
            coeff = [Q(1, local * prod((s - a + i) ** r for i, r in points))]
            log = [
                z + sum(Q(r, (s - a + i) ** j) for i, r in points)
                for j, z in enumerate(shifts, 1)
            ]
            for k in range(1, n):
                coeff.append(sum(log[j] * coeff[k - 1 - j] for j in range(k)) / k)
            values[t] += coeff[-1]
    return values


def mult(s):
    return Q(2 * s * s * prod(s * s - j * j for j in range(1, 8)), factorial(16))


def periods(hist):
    orders = {h: 6 - int(h == 0) for h in range(-7, 8)}
    x = P([0, 1])
    D = prod((x - h) ** k for h, k in orders.items())
    values = [Q(0)] * 90
    for m, c in hist.items():
        for t, z in enumerate(samples(m)):
            values[t] += c * z
    F = P([])
    basis = P([1])
    for s, y in enumerate(values, 8):
        F += (D(s) * mult(s) * y - F(s)) / basis(s) * basis
        basis *= x - s
    assert F.degree() <= D.degree() - 2
    ans = Counter()
    for h, k in orders.items():
        U = F(x + h)
        V = (D // (x - h) ** k)(x + h)
        c = []
        for i in range(k):
            a = (U[i] - sum(c[l] * V[i - l] for l in range(i))) / V[0]
            c.append(a)
            ans[k - i] += a
            ans[0] -= a * sum(Q(1, j ** (k - i)) for j in range(1, 8 - h))
    assert all(not z or j in (0, 3, 5) for j, z in ans.items())
    return [ans[j] for j in (0, 3, 5)]


def run():
    counts = Counter(s[0] for s, *_ in rings())
    assert counts == {0: 156, 1: 84}
    matrix = []
    records = []
    for row in ref["rows"]:
        raw, counts0, signs = powers(row)
        h = histograms(raw)
        vals = periods(h)
        assert list(map(str, vals)) == row["coefficients"]
        matrix.append(vals)
        records.append(
            dict(
                terms=counts0,
                flags=signs,
                powers=len(raw),
                dual_histograms=len(h),
                coefficients=list(map(str, vals)),
            )
        )
    det = str(M(matrix).det())
    assert det == ref["determinant"]
    return dict(direct=counts[0], leaf=2 * counts[1], records=records, determinant=det)


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
