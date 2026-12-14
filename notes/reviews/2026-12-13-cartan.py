"""Two-loop Cartan transgression from ordered theta paths and matrix units."""

from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial, prod
from collections import defaultdict
from flint import fmpz_mat
import json


def determinant(mat):
    return int(fmpz_mat(mat).det())


def sign(l):
    return (-1) ** sum(u > v for i, u in enumerate(l) for v in l[i + 1 :])


def trace(a, b, c):
    return int(a[1] == b[0] and b[1] == c[0] and c[1] == a[0]) - int(
        a[1] == c[0] and c[1] == b[0] and b[1] == a[0]
    )


def colors(N, double, paths):
    h = [1, 0, 0, -1] + [0] * (N - 4)
    sigma = [0] * 6
    ext = [(0, 1), (1, 2), (2, 0)]
    if double:
        ext = [None, (1, 2), (2, 1)]

    def walk(ab, seq):
        a, b = ab
        if not seq:
            yield [ab], 1
            return
        uv = ext[seq[0]]
        if uv is None:
            moves = [(a, b, h[a] - h[b])]
        else:
            u, v = uv
            moves = []
            if a == u:
                moves.append((v, b, 1))
            if b == v:
                moves.append((a, u, -1))
        for x, y, q in moves:
            if q:
                for p, r in walk((x, y), seq[1:]):
                    yield [ab] + p, r * q

    for a, b, c in product(range(N), repeat=3):
        ini = ((a, b), (b, c), (c, a))
        for starts, wt in [(ini, 1), ((ini[0], ini[2], ini[1]), -1)]:
            for combo in product(*(walk(s, seq) for s, seq in zip(starts, paths))):
                w = wt * prod(z[1] for z in combo) * trace(*(p[-1][::-1] for p, _ in combo))
                if w:
                    for i, (r, s) in enumerate(t for p, _ in combo for t in p):
                        sigma[i] += w * (h[r] - h[s])
    return [Q(s, 1 + int(double)) for s in sigma]


def geometry(paths, double):
    C = [(1, 0), (0, 1), (-1, -1)]
    p = [(1, 0), (0, 1), (-1, -1)]
    v = (0, -1) if double else (1, 0)

    def col(i, v):
        return [a * b for a in v for b in C[i]]

    e = 0
    columns = []
    verts = [[] for _ in range(5)]
    mat = []
    jac = []
    sep = 3
    markers = []
    for i, seq in enumerate(paths):
        r = len(seq)
        for j, x in enumerate(seq):
            columns.append(col(i, p[x]))
        for j, (s, t) in enumerate(zip((3,) + seq, seq + (4,))):
            verts[s].append(3 + 2 * e)
            verts[t].append(4 + 2 * e)
            if t < 3:
                verts[t].append(t)
            mat.append([int(k == s) - int(k == t) for k in range(4)] + list(C[i]))
            row = [int(j == 0), int(i == 0 and j == 0), int(i == 1 and j == 0)] + [0] * 3
            if j > 0:
                row[sep + j - 1] += 1
            if j < r:
                row[sep + j] -= 1
            jac.append(row)
            e += 1
            markers.append(i)
        sep += r
    orient = sign(sum(verts, [])) * (1 if determinant(mat) > 0 else -1) * determinant(jac)
    assert abs(orient) == 1

    def moments(i):
        d = -determinant([col(i, v)] + columns)
        if not d:
            return Q(0)
        alpha = [len(path) + 1 + int(i == k) for k, path in enumerate(paths)]
        assert max(alpha) <= 3 and sum(alpha) == 7
        beta = prod(prod(Q(2 * k + 1, 2) for k in range(3 - a)) for a in alpha) * Q(4, 15)
        return (
            orient
            * d
            * beta
            / prod(factorial(len(path) + int(i == k)) for k, path in enumerate(paths))
        )

    return [moments(i) for i in markers]


def cases():
    for a in range(4):
        for b in range(4 - a):
            for seq in permutations(range(3)):
                yield seq[:a], seq[a : a + b], seq[a + b :]


def run():
    results = {}
    for double in (False, True):
        geo = [(paths, geometry(paths, double)) for paths in cases()]
        assert len(geo) == 60
        rows = {}
        for n in (4, 5, 6, 7, 8):
            vals = defaultdict(Q)
            for paths, weights in geo:
                vals[tuple(sorted(map(len, paths)))] += (
                    sum(x * y for x, y in zip(weights, colors(n, double, paths))) / 12
                )
            assert vals[(0, 0, 3)] == 0
            assert vals[(0, 1, 2)] == (Q(4 * n, 5) if double else -Q(n * n + 16, 20))
            assert vals[(1, 1, 1)] == (Q(n, 5) if double else -Q(1, 5))
            rows[n] = [str(x) for x in [vals[k] for k in sorted(vals)] + [sum(vals.values())]]
        results["double" if double else "cyclic"] = rows
    return dict(paths=["003", "012", "111", "total"], **results)


from functools import cache
from pathlib import Path
from flint import fmpq_mpoly_ctx, fmpq
import sympy as sp

# Matrix units and the identity (empty tuple). Traceless external colors.
unit = ()
zero = None


def mm(a, b):
    if a is zero or b is zero:
        return zero
    if a == unit:
        return b
    if b == unit:
        return a
    return (a[0], b[1]) if a[1] == b[0] else zero


def tr(a, n):
    if a == unit:
        return n
    return int(a is not zero and a[0] == a[1])


def transfer(n, double, paths, parity):
    """Multiply from left to right. Work with N times each traceless pairing."""
    h = [1, 0, 0, -1] + [0] * (n - 4)
    ext = [[(1, (0, 1))], [(1, (1, 2))], [(1, (2, 0))]]
    if double:
        ext[0] = [(1, (0, 0)), (-1, (3, 3))]
        ext[2] = [(1, (2, 1))]

    def lam(e):
        return 0 if not e else h[e[1]] - h[e[0]]

    @cache
    def forward(x, seq):
        result = defaultdict(int)
        for a, w0 in ((x, n), (unit, -tr(x, n))):
            if not w0:
                continue
            if not seq:
                result[a, (lam(a),)] += w0
            else:
                s = seq[0]
                for f, m in ext[s]:
                    for y, w1 in ((mm(a, m), 1), (mm(m, a), 2 * parity[s] - 1)):
                        if y is not zero:
                            for (z, weights), mult in forward(y, seq[1:]).items():
                                result[z, (lam(a),) + weights] += f * w0 * w1 * mult
        return {k: v for k, v in result.items() if v}

    ans = [0] * 6
    for a, b, c in product(range(n), repeat=3):
        # Transpose the left-hub units for the first propagator.
        triple = ((b, a), (c, b), (a, c))
        for sign0, ini in [(1, triple), (2 * parity[3] - 1, (triple[0], triple[2], triple[1]))]:
            for ((x, xw), xv), ((y, yw), yv), ((z, zw), zv) in product(
                *(forward(a, p).items() for a, p in zip(ini, paths))
            ):
                sf = tr(mm(x, mm(y, z)), n) + (2 * parity[4] - 1) * tr(mm(x, mm(z, y)), n)
                if sf:
                    weight = sign0 * sf * xv * yv * zv
                    for j, m in enumerate(xw + yw + zw):
                        ans[j] += weight * m
    forward.cache_clear()
    return [fmpq(u, n**6 * (1 + int(double))) for u in ans]


ctx = fmpq_mpoly_ctx.get(("u", "v", "r", "s", "t"))


def chart(paths):
    """Two reciprocal stick variables and three ordinary interval variables."""
    u, v, *a = ctx.gens()
    h = [u, (1 - u) * v, (1 - u) * (1 - v)]
    p = [(1, 0), (0, 1), (-1, -1)]

    def br(x, y):
        return x[0] * y[1] - x[1] * y[0]

    jac = ctx.constant(1)
    lengths = []
    d = []
    for chain in paths:
        old = ctx.constant(1)
        d.append([ctx.constant(0), ctx.constant(0)])
        for label in chain:
            jac *= old
            new = old * a[label]
            lengths.append(old - new)
            for k in range(2):
                d[-1][k] += new * p[label][k]
            old = new
        lengths.append(old)
    # Solve the two-cycle system using its explicit inverse.
    # Effective coefficients of d0,d1,d2 sum to zero across the three rows.
    initial = [
        [d[i][k] - h[i] * (d[0][k] + d[1][k] + d[2][k]) for k in range(2)] for i in range(3)
    ]
    areas = [None] * 5
    areas[3] = br(*initial[:2])
    for y, chain in zip(initial, paths):
        for label in chain:
            areas[label] = br(p[label], y)
            for k in range(2):
                y[k] -= p[label][k]
    areas[4] = br(*initial[:2])
    return areas, lengths, jac


@cache
def rising(n2, k):
    return prod(range(n2, n2 + 2 * k, 2))


def normalized(shape, m):
    # First reciprocal stick then second conditioned on the first.
    a, b, c = shape
    x, y, *j = m
    return fmpq(
        rising(a, x) * rising(b, y),
        rising(a + b + c, x) * rising(b + c, y) * prod(i + 1 for i in j),
    )


def moments(paths, double):
    areas, lengths, jac = chart(paths)
    weights = geometry(paths, double)
    sources = {}
    for i, x in enumerate(weights):
        if not x:
            continue
        ix = next(j for j in range(3) if sum(len(p) + 1 for p in paths[: j + 1]) > i)
        shape = tuple(5 - 2 * (len(row) + int(j == ix)) for j, row in enumerate(paths))
        z = x * prod(factorial(len(row) + int(j == ix)) for j, row in enumerate(paths))
        sources[i] = shape, fmpq(z.numerator, z.denominator)

    @cache
    def moment(shape, m):
        return normalized(shape, m)

    ans = {}
    for deg in product(range(5), repeat=5):
        if sum(deg) > 4:
            continue
        f = prod((area**a for area, a in zip(areas, deg) if a), start=jac)
        vals = [0] * 6
        for i, (shape, z) in sources.items():
            vals[i] = z * sum(c * moment(shape, m) for m, c in (f * lengths[i]).terms())
        ans[deg] = vals
    return ans


def decorated():
    # Include all parity placements at every graph. The physical scalar
    # multipliers are applied only after interpolation of the color factors.
    C = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/cartan"
    reference = json.loads((C / "cartan.json").read_text())
    N, t = sp.symbols("N pi2")
    k = (
        1,
        1,
        -(3 * N**2 + 10) / 20,
        -(2 * N**2 + 5) / 30,
        sp.Rational(1, 24)
        + N**2 * (sp.Rational(1102559, 5443200) - sp.Rational(35701, 1935360) * t)
        + N**4 * (sp.Rational(4216, 212625) - sp.Rational(130727, 92897280) * t),
    )

    def rational(x):
        return sp.Rational(str(x))

    report = []
    for shapes, group in [
        ("111", [((0,), (1,), (2,))]),
        ("210", [(p[:2], p[2:], ()) for p in permutations(range(3))]),
    ]:
        for double in (False, True):
            numbers = [0] * 5
            tested = 0
            for paths in group:
                integrals = moments(paths, double)
                by_colors = {}
                for deg, values in integrals.items():
                    if not any(values):
                        continue
                    odd = tuple(d % 2 for d in deg)
                    count = sum(odd)
                    if odd not in by_colors:
                        # At most four poles in the traceless contractions.
                        samples = {n: transfer(n, double, paths, odd) for n in range(4, 12)}
                        if not count:
                            assert all(
                                list(map(str, t)) == list(map(str, colors(n, double, paths)))
                                for n, t in samples.items()
                            )
                        polys = []
                        for row in zip(*samples.values()):
                            data = [(n, rational(u) * n**4) for n, u in zip(samples, row)]
                            poly = sp.interpolate(data[:7], N)
                            assert poly.subs(N, 11) == data[-1][1]
                            polys.append(poly / N**4)
                        by_colors[odd] = polys
                        tested += 6 * len(samples)
                    result = sum(rational(x) * p for x, p in zip(values, by_colors[odd]) if x)
                    numbers[sum(deg)] += (
                        prod(k[a] for a in deg) * (-N * N / 4) ** (count // 2) * result / 2
                    )
            numbers = [sp.expand(x) for x in numbers]
            for j, v in enumerate(numbers):
                ref = sp.sympify(
                    reference[str(j + 2)][shapes][int(double)].replace("^", "**"),
                    locals={"N": N, "pi2": t},
                )
                assert v == ref, (shapes, double, j, v, ref)
            report.append(
                dict(
                    shape=shapes,
                    detector="double" if double else "cyclic",
                    color_checks=tested,
                    orders_2_to_6=list(map(str, numbers)),
                )
            )
    return report


def trace_checks(n=4):
    h = (1, 3, -7, 3)
    labels = [(h[i] - h[j], {(i, j): 1}) for i, j in permutations(range(n), 2)]
    labels += [(0, {(i, i): 1, (n - 1, n - 1): -1}) for i in range(n - 1)]

    def diag(a):
        return sum(t * h[i] for (i, j), t in a.items() if i == j)

    def J(a):
        z = defaultdict(int)
        for (i, j), t in a.items():
            z[i, j] += n * t * (h[i] + h[j])
        for i in range(n):
            z[i, i] -= 2 * diag(a)
        return z

    def cycle(a, b, c):
        return sum(
            x * y * c.get((l, i), 0)
            for (i, j), x in a.items()
            for (k, l), y in b.items()
            if j == k
        )

    def fd(a, b, c):
        x, y = cycle(a, b, c), cycle(a, c, b)
        return x - y, x + y

    count = 0
    for row in product(labels, repeat=3):
        t = [v for w, v in row]
        deriv = []
        pair = []
        for j, a in enumerate(t):
            b, c = t[(j + 1) % 3], t[(j + 2) % 3]
            deriv.append(fd(J(a), b, c))
            pair.append(diag(a) * sum(x * c.get((l, k), 0) for (k, l), x in b.items()))
        f, d = fd(*t)
        for c in [(1, 0, -1), (0, 1, -1)]:
            dot = row[0][0] * c[1] - row[1][0] * c[0]
            B = sum(x * y for x, y in zip(c, pair))
            assert sum(u * a for u, (a, _) in zip(c, deriv)) == -n * dot * d
            assert sum(u * a for u, (_, a) in zip(c, deriv)) == -n * dot * f - 4 * B
            count += 2
    return count


if __name__ == "__main__":
    rec = run()
    rec["tree_checks"] = trace_checks()
    rec["decorated"] = decorated()
    print(json.dumps(rec, indent=2))
