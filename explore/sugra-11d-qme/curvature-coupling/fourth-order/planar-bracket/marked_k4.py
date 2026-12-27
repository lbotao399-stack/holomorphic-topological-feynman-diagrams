"""Once-marked planar four-loop contacts from the eight tetrahedral graphs."""

import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache, partial
from itertools import groupby
from math import comb, lcm, prod
from pathlib import Path

import flint

sys.path.insert(0, str(Path(__file__).resolve().parent))
import soft_k4 as k
from marked_sp import SP, original

CTX = flint.fmpz_mpoly_ctx.get((*k.ctx.names()[:6], "a", "b"))
TIMES = flint.fmpz_mpoly_ctx.get(k.ctx.names()[:6])
TAIL = flint.fmpz_mpoly_ctx.get((*k.ctx.names()[:6], "a"))


def shape(i, j, velocity):
    # Split only the two time offsets. Keep the six exterior squares
    # separate until after the split to bound intermediate memory.
    if j >= 2:
        numerator = k.ctx.constant(0)
        for q in k.ORBIT:
            U, A, S, z, pairs = k.norm(i, j, q)
            assert not k.coeff(A, 0) and not k.coeff(A, 1)
            numerator += k.coeff(A, 2) * k.coeff(z[j - 2], 1)
        p, q, *_ = pairs
        assert k.coeff(k.area(p, q), 0) == 1
        assert not k.coeff(z.pop(j - 2), 0)
        values = [k.coeff(f, 0) for f in z]
        e0 = k.split2(prod(sorted([numerator, *values], key=len)))
        s0 = k.split2(sum(v * v for v in values))
        x = k.split2(k.coeff(k.area(S, p), 0))
        v = k.split2(k.coeff(k.area(S, q), 0))
        assert len(x) == len(v) == 2 and x[0, 1] == -v[1, 0]
        return e0, {}, s0, {}, [x[0, 0], v[0, 0], x[0, 1], U]

    U, A, S, z, pairs = k.norm(i, 0, velocity)
    p, q, *_ = pairs
    E0, E1 = k.ctx.constant(1), k.ctx.constant(0)
    for f in sorted([A, *z], key=len):
        t, u = k.powers(f)
        E1, E0 = E1 * t + E0 * u, E0 * t
    s0 = k.split2(sum(k.coeff(f, 0) ** 2 for f in z))
    s1 = k.split2(sum(2 * prod(k.powers(f)) for f in z))
    assert not k.coeff(k.area(S, p), 0)
    x = k.split2(k.coeff(k.area(S, p), 1))
    v = k.split2(k.coeff(k.area(S, q), 1))
    V0 = k.coeff(k.area(S, q), 0)
    assert len(x) == len(v) == 2 and x[0, 1] == -v[1, 0] and V0.degrees()[6:8] == (0, 0)
    return (
        k.split2(E0),
        k.split2(E1),
        s0,
        s1,
        [x[0, 0], v[0, 0], x[0, 1], k.coeff(U * k.area(p, q), 1), V0],
    )


def compress(data, point):
    *maps, gens = k.sample_data(data) if point else data

    def reduced(p):
        assert all(t <= 0 for t in (*p.degrees()[6:8], p.degrees()[10]))
        return p.project_to_context(CTX)

    return (
        *[{key: reduced(p) for key, p in f.items()} for f in maps],
        [reduced(p) for p in gens],
    )


def convolution(*pairs):
    out = {}
    for first, second in pairs:
        for (h, j), p in first.items():
            for (a, b), q in second.items():
                key = h + a, j + b
                if key in out:
                    out[key] += p * q
                else:
                    out[key] = p * q
    return out


@cache
def inner6(odd, point):
    # The share is integrated with its normalized arcsine measure.
    if point:
        ring = flint.fmpq_mpoly_ctx.get(["X", "V", "B"])
        X, V, B = ring.gens()
        u, m, n = [flint.fmpq(v.numerator, v.denominator) for v in k.TEST_P[2:5]]
    else:
        ring = flint.fmpz_mpoly_ctx.get(["X", "V", "B", "u", "m", "n"])
        X, V, B, u, m, n = ring.gens()
    z = k.inner(odd, X, V, B, u, m, n)
    f = prod(z) * sum(t * t for t in z) * (u * u if odd else u * (1 - u))
    assert f.degrees()[1] < 6
    out = defaultdict(lambda: defaultdict(F))
    for powers, coeff in f.terms():
        x, y, t, *rest = map(int, powers)
        if point:
            out[x, y, t][0, 0] += F(int(coeff.numerator), int(coeff.denominator))
        else:
            a, b, c = rest
            out[x, y, t][b, c] += int(coeff) * F(comb(2 * a, a), 4**a)
    return out


@cache
def weight(N, point, odd, x, y, z, h, b):
    if N == 4:
        return (k.point_weight if point else k.weight)(odd, x, y, z, h, b)
    assert N == 6 and x + y + z == 6
    terms = inner6(odd, point).get((x, y, z), {})
    if point:
        R, L, _, m, n, _, _ = k.TEST_P
        return terms.get((0, 0), F(0)) * (L + R * m) ** h * (L + R * n) ** b
    return sum((c * k.moment(odd, h, b, u, v) for (u, v), c in terms.items()), F(0))


def project_outer(N, odd, e0, point):
    integral = partial(weight, N, point)
    for exp in k.indices(N, 4):
        weights = k.shapes(odd, exp, e0, integral)
        if weights:
            yield tuple(t for t, p in enumerate(exp) for _ in range(p)), [(e0, weights)]


def project_inner(N, odd, e0, e1, point, slot):
    # The two inner slots can be swapped only with H and K and
    # X and V exchanged, and B negated. Keep each slot for point checks.
    integral = partial(weight, N, point)
    table = defaultdict(list)

    def put(E, x, z, dh, db, c, *index):
        y = N - x - z
        row = {}
        for h, b in E:
            v = F(0)
            if slot != 1:
                v += integral(odd, x, y, z, h + dh, b + db)
            if slot != 0:
                v += (-1) ** z * integral(odd, y, x, z, b + db, h + dh)
            if v:
                row[h, b] = v * c
        if row:
            table[tuple(sorted(index))].append((E, row))

    # X and B are linear in the soft variable. Keep x+z=1 or 2.
    for x, z, db, r in [(1, 0, 0, 0), (1, 0, 1, 2), (0, 1, 0, 3)]:
        put(e1, x, z, 0, db, 1, 4, r)
        put(e0, x, z, 0, db, N - 1, 1, r)
        put(e0, x, z, 1, db, -(N - 1), 2, r)
    for x in range(3):
        z = 2 - x
        for b in range(x + 1):
            put(e0, x, z, 0, b, comb(x, b), *([0] * (x - b) + [2] * b + [3] * z))
    return table.items()


def evaluate(table, gens):
    # A single denominator for the scalar moments. Evaluate by Horner
    # in the generators, retaining one coefficient at a time.
    table = sorted(table)
    den = lcm(
        *(v.denominator for _, rows in table for _, row in rows for v in row.values())
    )

    def nested(items, level):
        if level == len(items[0][0]):
            assert len(items) == 1
            return sum(
                (
                    E[key] * int(v * den)
                    for E, row in items[0][1]
                    for key, v in row.items()
                ),
                CTX.constant(0),
            )
        out = CTX.constant(0)
        for idx, group in groupby(items, lambda v: v[0][level]):
            out += gens[idx] * nested(list(group), level + 1)
        return out

    return (nested(table, 0) if table else CTX.constant(0)), den


def combine(groups):
    den = lcm(*(v for _, v in groups))
    out = sum((t * (den // v) for t, v in groups), TIMES.constant(0))
    return out, den


def powers(f, name):
    variable = f.context().gens()[f.context().names().index(name)]
    j = 0
    while f:
        c = f.subs({name: 0})
        if c:
            yield j, c
        f = (f - c) // variable
        j += 1


def integrate_ab(i, poly, tail):
    # Integrate poly times the final V_0 power by tail moments.
    # This keeps the product of all twelve areas out of memory.
    contributions = []
    for b, coefficient in powers(tail, "b"):
        bden, Q = (poly * CTX.gens()[7] ** b).integral("b")
        if i >= 9:
            Q = Q.project_to_context(TAIL, mapping={j: min(j, 6) for j in range(8)})
        else:
            Q = Q.subs({"b": 1}).project_to_context(TAIL)
        for a, t in powers(coefficient, "a"):
            aden, Z = (Q * TAIL.gens()[6] ** a).integral("a")
            value = Z.subs({"a": 1}).project_to_context(TIMES)
            contributions.append(
                (value * t.project_to_context(TIMES), int(bden * aden))
            )
    return combine(contributions)


def check_moments():
    a, b = CTX.gens()[6:8]
    poly = sum((-1) ** i * (i + 1) * a**i * b ** (13 - i) for i in range(14))
    tail = (1 - 3 * a + 2 * b) ** 4
    for i in (3, 9):
        integrated, den = integrate_ab(i, poly, tail)
        assert integrated.is_constant()
        value = F(int(integrated(*([0] * 6))), den)
        moment = F(0)
        for p, c in (poly * tail).terms():
            h, j = map(int, p[6:])
            moment += F(int(c), (j + 1) * (h + j + 2 if i == 9 else h + 1))
        assert value == moment


def calculate(i, j, N, e0, e1, gens, point, slot=None):
    odd = i % 2
    if j >= 2:
        y, den = evaluate(project_outer(N, odd, e0, point), gens)
        factor = (-1) ** j
        den *= 27
    else:
        y, den = evaluate(project_inner(N, odd, e0, e1, point, slot), gens)
        factor = j
        den *= 3
    coeff = 2 * factor * (1 if odd else -1)
    den *= 4 * k.graphs[i]["aut"]
    tail = gens[-1] ** (N - 2) if j < 2 else CTX.constant(1)
    if point:
        y *= tail
        assert y.is_constant()
        return F(coeff * int(y(*([0] * 8))), den)
    z, tail_den = integrate_ab(i, y, tail)
    return z * coeff, den * tail_den


def layers(data):
    e0, e1, s0, s1, gens = data
    yield 6, e0, e1, gens
    f0 = convolution((e0, s0))
    f1 = convolution((e1, s0), (e0, s1))
    yield 4, f0, f1, gens


def original_slots(i):
    T, coords = k.TEST_T, k.TEST_P
    k.check(i, T, coords, [(2, 1), (1, 4), (-2, 3), (-1, -8)])
    times, jac = k.times(i, T, coords)
    _, unmarked, marked = original(i, times)
    x, _, u, *_ = coords
    scale = u * (1 - u) / (T[1] * x)
    assert sum(unmarked) * jac * u * (1 - u) * scale**15 == k.full(i, T, coords)
    positions = (3, 2, 0, 1) if i % 2 else (2, 3, 0, 1)
    factor = jac * u * (1 - u) * scale**17 / (4 * k.graphs[i]["aut"])
    return [marked[h] * factor for h in positions]


def controls(i, j, data, point):
    for N, e0, e1, g in layers(data):
        for h in (i, i + 1):
            expected = calculate(h, j, N, e0, e1, g, True)
            if j >= 2:
                point[h][j] += expected
            else:
                values = [calculate(h, j, N, e0, e1, g, True, slot) for slot in (0, 1)]
                assert sum(values) == expected
                for v, t in enumerate(values):
                    point[h][v] += t


# For the outer slots j=2,3, shape() sums over the full cyclic orbit.
# For inner slots, j=1,-3 are the weights after the velocity reduction.
CASES = [(2, None), (3, None), (1, (1, -1)), (-3, (0, 1))]


def collect(f):
    out = defaultdict(int)
    for p, c in f.terms():
        alpha = k.to_alpha(p)
        assert sum(alpha) == F(105, 2) and min(alpha) > 0 and max(alpha) < F(35, 2)
        assert all(
            sum(alpha[j] for j in indices) > F(35, 2) for indices in k.period.TRIANGLES
        )
        out[k.canonical(alpha)] += int(c)
    return {key: c for key, c in out.items() if c}


def process(i, j, Q, point):
    v = shape(i, j, Q)
    controls(i, j, compress(v, True), point)
    v = compress(v, False)
    terms = {h: [] for h in (i, i + 1)}
    for N, e0, e1, gens in layers(v):
        for h, group in terms.items():
            group.append(calculate(h, j, N, e0, e1, gens, False))
    return {h: combine(group) for h, group in terms.items()}


def compute(i):
    point = {h: [F(0)] * 4 for h in (i, i + 1)}
    terms = {h: [] for h in point}
    for j, Q in CASES:
        columns = process(i, j, Q, point)
        for h, pair in columns.items():
            terms[h].append(pair)
    result = {}
    for h, group in terms.items():
        assert point[h] == original_slots(h)
        f, d = combine(group)
        c = collect(f)
        print(
            "graph",
            h,
            "four original slots checked, monomials",
            len(f),
            "periods",
            len(c),
            flush=True,
        )
        result[h] = c, d
    return result


def atan_bounds(q, n):
    # n even. Alternating partial sums bracket atan(1/q).
    assert n % 2 == 0
    z = sum(F((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(n))
    return z, z + F(1, (2 * n + 1) * q ** (2 * n + 1))


def sign(a, b):
    low, high = atan_bounds(5, 24)
    l239, u239 = atan_bounds(239, 10)
    lpi = 16 * low - 4 * u239
    upi = 16 * high - 4 * l239
    assert 3 < lpi < upi < 4
    x = a + b * lpi**2
    y = a + b * upi**2
    assert x * y > 0
    return 1 if x > 0 else -1


def periods(graphs):
    keys = sorted(set().union(*(v.keys() for v, d in graphs.values())))
    assert len(keys) == 72430 and {v[0] for v in keys} == set(range(2, 17))
    print("distinct tetrahedra", len(keys), flush=True)
    per = {}
    for n, group in groupby(keys, lambda t: t[0]):
        group = list(group)
        for alpha in group:
            per[alpha] = k.period._period(35, *alpha[1:])
        k.period._calculator(35).cache_clear()
        k.period._period.cache_clear()
        example = next((v for v in group if per[v][1]), group[0])
        _, a, b, c, h, e = example
        check = k.soft_core.odd_three_point.tetrahedron(
            (F(n) + F(1, 2), a, b), (c, e, h), F(35, 2)
        )
        assert per[example] == check, (example, per[example], check)
    A = B = F(0)
    for i, (row, d) in sorted(graphs.items()):
        a, b = [sum(per[key][r] * v for key, v in row.items()) / d for r in (0, 1)]
        A += a
        B += b
        assert sign(a, b) == (-1, -1, 1, 1, -1, -1, 1, -1)[i - 3]
        print("graph", i, "pi2", a, "pi4", b, flush=True)
    print("sum pi2", A, "pi4", B, flush=True)
    print("cum pi2", A + SP, "pi4", B, flush=True)
    assert A == F(
        8373632889844405090377988473311, 9706393734401044133760602297508105600000000
    )
    assert B == F(-124594946916134752729813, 1204076936456824639299740762112000000)
    assert A + SP == F(
        96273152817844617564422304113, 111567744073575219928282785028828800000000
    )
    assert sign(A, B) == sign(A + SP, B) == -1


if __name__ == "__main__":
    assert __debug__
    check_moments()
    graphs = {}
    for i in (3, 5, 7, 9):
        graphs.update(compute(i))
    periods(graphs)
