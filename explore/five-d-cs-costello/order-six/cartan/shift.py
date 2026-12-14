"""Optimal constant shifts by known detector powers on the Cartan graphs."""

import json
import sys
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
from math import gcd, lcm, prod
from pathlib import Path

import soft
from flint import fmpz_mat, nmod_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "paired"))
import contacts

UNIT = tuple(range(4))
# Order of the shifts in each row is constant, cubic, quintic rank powers.
OPT = ((-F(29, 18), -1, F(18, 5)), (-F(1, 36), 0, F(1, 10)))
SCALE = 180
P = 1000000007


def polynomial_tables():
    known = {}
    for i, (order, rows) in contacts.tables().items():
        known[i] = order, [
            (a, b, list(map(F, z)) + [F(0)] * (5 - len(z))) for a, b, *z in rows
        ]
    for name in ("bipartite", "unaligned", "aligned"):
        data = json.loads((HERE.parent / name / "evaluate.json").read_bytes())
        for i, terms in data["polynomial"].items():
            assert int(i) not in known
            rows = []
            for a, b, *z in terms:
                u, v, *r = map(F, z)
                if name == "aligned":
                    (w,) = r
                    s = t = F(0)
                else:
                    s, log, t, *other = r
                    assert 2 * s + 21 * log == 0
                    w = other[0] if other else F(0)
                rows.append((a, b, [u, v, w, s, t]))
            known[int(i)] = UNIT, rows
    assert len(known) == 188
    return known


def differentiated(order, rows, perm, pair):
    # The negative derivative in an original four-point graph.
    p = ((0, 0),) + soft.mom
    v = (0, -1) if pair else (1, 0)
    vel = (v, (0, 0), (0, 0), (-v[0], -v[1]))
    a, b, c, d = [perm[i] for i in order]
    pairs = ((a, b), (d, c), (a, c))
    x = [soft.bracket(p[i], p[j]) for i, j in pairs]
    y = [soft.bracket(p[i], vel[j]) + soft.bracket(vel[i], p[j]) for i, j in pairs]
    ans = [F(0)] * 5
    for i, j, z in rows:
        powers = (6 - i - j, i, j)
        coef = -sum(
            m
            * y[k]
            * prod(b ** (l - int(r == k)) for r, (b, l) in enumerate(zip(x, powers)))
            for k, m in enumerate(powers)
            if m and y[k]
        )
        for k, c in enumerate(z):
            ans[k] += c * coef
    return ans


def remove_solved(known):
    graphs = soft.load("graphs_10")
    colors = soft.load("six_loop_colors")
    accum = [[F(0)] * 5 for d in range(7)]
    for i, (order, rows) in known.items():
        assert colors[i]["graph"] == i
        weights = soft.vector(colors[i])
        for w in permutations(UNIT):
            for pair in (0, 1):
                h = w.index(0)
                k = w.index(1 if pair else 2)
                partner = (h + k if h * k == 0 else 6 - h - k) - 1
                factor = F(soft.parity(w), graphs[i]["aut"])
                values = differentiated(order, rows, w, pair)
                for d in range(pair, 7, 2):
                    scale = factor * weights[partner][d]
                    for j, c in enumerate(values):
                        accum[d][j] += scale * c
    assert all(x + y == 0 for x, y in zip(*accum[:2]))
    return accum


def lower():
    resolved = json.loads((HERE / "resolve.json").read_bytes())["bare_six_loop"]
    # Coefficients of the two detectors excluding the three unknowns.
    return [
        [sum(F(z[j]) * u for z, u in zip(row, (6, -12, -12, 0))) for j in range(2)]
        + [F(0)] * 3
        for row in resolved
    ]


def adjust(v):
    return [
        v[d] + sum(coeff * v[i] for i, coeff in zip((0, 3, 5), w))
        for d, w in zip((2, 4, 6), (*OPT, (0, 0, 0)))
    ]


def shifted(v):
    z = [x * SCALE for x in adjust(v)]
    assert all(int(x) == x for x in z)
    return list(map(int, z))


def residual(known):
    total, cores, counts = soft.collect()
    assert len(total) == 2148 and counts == {"marked": 4 * 4420}
    info, _, cnt = soft.collect(known)
    assert cnt == {"marked": 4 * (4420 - 188)}
    matrices = {}
    raw = []
    points = []
    dropped = []
    for j, (g, m) in enumerate(sorted(total)):
        _, edges = soft.census.expanded_graph(cores[g], [1 + k for k in m], 10)
        cut = list(soft.critical(edges))
        if len(cut) > 1 or (cut and cut[0][0] % 2 == 0):
            continue
        _, C, f = soft.frame(edges)
        before = soft.upper(edges, cut, total[g, m], C, f)
        active = any(any(v) for v in before)
        if (g, m) not in info:
            if active:
                dropped.append(j)
            continue
        row = info[g, m]
        V = soft.upper(edges, cut, row, C, f)
        if not any(any(v) for v in V):
            if active:
                dropped.append(j)
            continue
        assert active
        assert all(v[0] + v[1] == 0 for v in V)
        matrices[j] = V
        original = [
            [row[e, a][d] for e in range(18) for a in range(2)] for d in range(7)
        ]
        points.append(" ".join(map(str, [j] + sum(C + f + original, []))))
        # Use W_0 instead of W_1 in the adjustment, even before restriction.
        new = list(zip(*(shifted((v[0], -v[0], *v[2:])) for v in zip(*original))))
        denominator = 16 * row["scale"][0] * SCALE
        assert denominator > 0
        raw.append([j, g, m, denominator, new])
    assert len(dropped) == 10 and len(raw) == 1293
    return matrices, raw, points, dropped


def rank_counts(A, B):
    hist = Counter()
    for j, V in A.items():
        a = fmpz_mat(V).rank()
        b = nmod_mat(B[j], P).rank()
        assert a == b, (j, a, b)
        hist[a] += 1
    return dict(
        histogram=dict(sorted(hist.items())), total=sum(k * v for k, v in hist.items())
    )


def verified_ranks(M, points):
    samples, digest = soft.modular(points)
    assert M.keys() == samples.keys()
    ranks = {}
    for name, fn in [
        ("all", list),
        ("before", lambda v: [v[2], v[4], v[6]]),
        ("shifted", shifted),
    ]:

        def apply(d):
            return {j: [fn(v) for v in V] for j, V in d.items()}

        a = apply(M)
        b = apply(samples)
        counts = rank_counts(a, b)
        support = [
            sum(any(v[i] for v in V) for V in a.values())
            for i in range(len(next(iter(a.values()))[0]))
        ]
        assert support == [
            sum(any(v[i] for v in V) for V in b.values()) for i in range(len(support))
        ]
        ranks[name] = dict(**counts, support=support)
    return ranks, digest


def primitive(row):
    g = gcd(*row)
    if not g:
        return None
    if next(x for x in row if x) < 0:
        g = -g
    return tuple(x // g for x in row)


def pivot(r):
    return next(i for i, x in enumerate(r) if x)


def eliminate(b, k, r):
    if not r[k]:
        return r
    return primitive([x * b[k] - y * r[k] for x, y in zip(r, b)])


def meet(t, u, affine=True):
    """Intersect systems. Last entry is a constant for affine systems."""
    for r in u:
        for b in t:
            r = eliminate(b, pivot(b), r)
            if not r:
                break
        if not r:
            continue
        i = pivot(r)
        if i == len(r) - 1 and affine:
            return None
        t = tuple(sorted([eliminate(r, i, b) for b in t] + [r], reverse=True))
    return t


def basis(rows, affine=True):
    return meet((), [r for v in rows if (r := primitive(v))], affine)


def defects(matrices):
    # Variable order x0,x3,x5,y0,y3,y5,p03,p05,p35,one.
    groups = [Counter(), Counter()]
    forced = 0
    powers = (6, 2, 4, 0, 3, 5)
    sextic = 0
    for V in matrices.values():
        rref = basis([[v[d] for d in powers] for v in V], affine=False)
        sextic += int(bool(rref[0][0]))
        forced += int(len(rref) == 5 and not rref[0][0])
        # Keep independent equations on the domain where W6 vanishes.
        K = [r[1:] for r in rref if not r[0]]
        g = groups[int(any(r[-1] for r in K))]
        linear = []
        for r in K:
            linear.append(r[2:] + (0,) * 6 + (r[0],))
            linear.append((0,) * 3 + r[2:] + (0,) * 3 + (r[1],))
        minors = []
        for (a, b, *u), (c, d, *w) in combinations(K, 2):
            minors.append(
                [r * d - s * b for r, s in zip(u, w)]
                + [a * s - c * r for r, s in zip(u, w)]
                + [u[i] * w[j] - u[j] * w[i] for i, j in combinations(range(3), 2)]
                + [a * d - b * c]
            )
        g[basis(linear)] += 1
        g[basis(minors)] += 1
    assert forced > sextic
    return groups, forced, sextic


def search(s, threshold, prefix=()):
    """Record intersections of weight >= threshold. No lattice truncation."""
    s = s.copy()
    base = s.pop((), 0)
    s.pop(None, None)
    found = Counter()

    def visit(cases, value, prefix):
        if value >= threshold:
            found[prefix] = max(found[prefix], value)
        targets = sorted(cases, key=lambda r: -(cases[r] * len(r)))
        while targets and value + sum(cases.values()) >= threshold:
            x = targets.pop(0)
            steps = value + cases.pop(x)
            fresh = Counter()
            for y, n in cases.items():
                z = meet(x, y)
                if z == x:
                    steps += n
                elif z is not None:
                    fresh[z] += n
            visit(fresh, steps, x)

    visit(s, base, prefix)
    return found


def restrict(s, t):
    result = Counter()
    for k, n in s.items():
        if k is None:
            continue
        y = meet(t, k)
        if y is not None:
            result[y if y != t else ()] += n
    return result


def fixed(t):
    assert len(t) == 5
    d = {pivot(r): -F(r[-1], r[pivot(r)]) for r in t}
    assert d.keys() == {0, 1, 3, 4, 6}
    assert d[6] == d[0] * d[4] - d[1] * d[3]
    # p_i5 = x_i y_5 - x_5 y_i is now linear.
    rows = list(t)
    for i in range(2):
        row = [F(0)] * 10
        row[7 + i] = 1
        row[5] = -d[i]
        row[2] = d[3 + i]
        mult = lcm(*(v.denominator for v in row))
        rows.append([int(v * mult) for v in row])
    return basis(rows)


def packing(matrices):
    (s, t), forced, sextic = defects(matrices)
    one = Counter({k: v for k, v in t.items() if k and len(k) == 1})
    many = Counter({k: v for k, v in t.items() if k and len(k) > 1})
    assert not search(one, 27) and not search(many, 12) and t[()] == 7
    budget = 26 + 11 + t[()]
    target = 134
    candidates = search(s, target - budget)
    good = []
    for flat, n in candidates.items():
        if search(restrict(t, flat), target - n, flat):
            good.append((flat, n))
    ((flat, n),) = good
    eq = fixed(flat)
    winners = search(restrict(t, eq), target - n, eq)
    ((final, m),) = winners.items()
    assert len(final) == 9 and n + m == target
    shift = [-F(r[-1], r[i]) for i, r in enumerate(final)]
    assert shift[:6] == list(OPT[0] + OPT[1])
    assert 2 * len(matrices) + sextic - target == 2490
    return dict(
        forced=forced,
        sextic=sextic,
        groups=[
            dict(
                tautology=z[()],
                impossible=z[None],
                nontrivial=sum(v for k, v in z.items() if k),
            )
            for z in (s, t)
        ],
        second_ranks=[sum(one.values()), sum(many.values())],
        second_bound=budget,
        first_threshold=target - budget,
        intersections=len(candidates),
        surviving=len(good),
        score=[n, m],
        solution=list(map(str, shift)),
    )


def signs(finite):
    def arctan_sum(n):
        return 4 * sum(
            (-1) ** j
            * F(1, 2 * j + 1)
            * (F(1, 2) ** (2 * j + 1) + F(1, 3) ** (2 * j + 1))
            for j in range(n)
        )

    lo, hi = arctan_sum(26), arctan_sum(27)
    floors = []
    for a, b, c, s, t in finite:
        assert s == t == 0 and b > 0 and b + 2 * c * hi**2 > 0
        floor = lambda x: (a + b * x**2 + c * x**4) * 10**14 // 1
        assert floor(lo) == floor(hi) < 0
        floors.append(floor(lo))
    return floors


def run(path):
    known = polynomial_tables()
    z = remove_solved(known)
    r = lower()
    # Known geometric part minus the target with the cubic unknowns set to zero.
    delta = [[x - y for x, y in zip(a, b)] for a, b in zip(z, r)]
    finite = list(zip(*[[a / 6 for a in adjust(v)] for v in zip(*delta)]))
    assert all(t[3:] == [0, 0] for t in z)
    matrices, raw, points, dropped = residual(known)
    ranks, digest = verified_ranks(matrices, points)
    proof = packing(matrices)
    assert ranks["shifted"]["total"] == 2490
    stream = "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in raw)
    if path:
        Path(path).write_text(stream)
    return dict(
        removed=len(known),
        dropped=dropped,
        graphs=len(raw),
        channels=["1", "pi^2", "pi^4"],
        powers=[2, 4, 6],
        known_derivatives=[list(map(str, t[:3])) for t in z],
        finite=[list(map(str, t[:3])) for t in finite],
        floors_10_14=signs(finite),
        ranks=ranks,
        proof=proof,
        outputs_sha256=sha256(stream.encode()).hexdigest(),
        witness_sha256=digest,
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--rows")
    print(json.dumps(run(parser.parse_args().rows), indent=2))
