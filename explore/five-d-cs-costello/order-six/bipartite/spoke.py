"""Exact vacant-spoke positions for the bipartite six-vertex reduction."""

from hashlib import sha256
from itertools import permutations, product
import sys, json
from pathlib import Path
from functools import cache
from collections import Counter
from fractions import Fraction as F
from flint import fmpq as Q, fmpq_mat

HERE = Path(__file__).resolve().parent
import reduce, bond, direct
from reduce import E, EDGES, V, GROUP, check

sys.path.insert(0, str(HERE.parent / "unaligned"))
import mzero, star, one, one_bounds

sys.path.pop(0)
from mzero import gamma, EDGES as OTHER


def oriented(p):
    return min(tuple(p[i] for i in g) for g in GROUP if not p[g[6]])


def key(p):
    p = oriented(p)
    return (p[4] + p[5] + p[14], p[14], max(p[4], p[5]), sum(i * i for i in p), p)


def tag(p):
    assert not min(p[6:14]) and min(p[4:]) == 0 and min(p[:4]) >= -5
    if not p[14]:
        return "bond"
    if not p[4] or not p[5]:
        if any(f(p)[4] == f(p)[11] == f(p)[13] == 0 for f in reduce.ACT):
            return "triple"
        return "diag"
    zero = p.count(0)
    if zero == 1:
        return None
    p = oriented(p)
    if zero == 2 and not p[12]:
        return None
    for v in V:
        if sum(1 for j in V if v != j and p[E[v, j]]) == 3:
            return "triple"
    assert zero == 2 and (not p[11] or not p[13]), p
    return "ring"


def norm(bet, gam):
    f = bet[-1]
    assert not f % 2 and f > 0 and all(v > 0 and v % 2 for v in bet[:-1])
    C = [
        sum(26 - 2 * gam[i] - bet[i - 1] - bet[i] for i in range(j + 1))
        for j in range(len(bet))
    ]
    assert C[-1] == 0
    D = [(11 - v) // 2 for v in bet[:-1]]
    h = 13 - f
    poles = []
    for sgn in (1, -1):
        P = []
        for i, k in enumerate(D):
            z, rem = divmod(f - bet[i] + sgn * C[i], 2)
            assert not rem and k >= 0
            P.extend(z - 2 * j for j in range(k + 1))
        assert max(Counter(P).values()) <= 2
        poles.append(tuple(sorted(P)))
    assert 13 - h > sum(max(0, max(p)) for p in poles)
    return h, *sorted(poles)


def oriented_ring(p):
    q = min(f(p) for f in reduce.ACT if f(p)[6] == f(p)[11] == 0)
    z = tuple(q[E[i]] for i in OTHER)
    z, coeff, k = mzero.flip(z, 4, 1, 2)
    assert k == 4
    a = tuple(z[OTHER.index(e)] for e in EDGES)
    r = (0, 1, 4, 5)
    b = tuple(a[E[i, j]] for i, j in zip(r, r[1:] + r[:1]))
    g = tuple(a[E[i, 2]] for i in r)
    return "mix", b, g, coeff, 1


def triple(p):
    v = next(v for v in V if sum(1 for j in V if v != j and p[E[v, j]]) == 3)
    nb = [j for j in V if v != j and p[E[v, j]]]
    x = list(p)
    fac = Q(1)
    k = 0
    for i in nb:
        r = p[E[i, v]]
        assert 0 < r < 13
        k += r % 2
        fac *= gamma(13 - r) / gamma(r)
        a, b = [j for j in nb if i != j]
        x[E[a, b]] += 13 - r
        x[E[i, v]] = 0
    assert max(x) < 13
    other = tuple(i for i in V if i != v)
    sols = []
    for a, b, c, t, _ in permutations(other):
        if a > c:
            continue
        rim = tuple(x[E[i, j]] for i, j in ((a, b), (b, c), (c, a)))
        hub = tuple(x[E[i, t]] for i in (a, b, c))
        if not (rim[0] % 2 and rim[1] % 2):
            continue
        if rim[-1] % 2:
            if any(j % 2 for j in hub):
                continue
            assert k == 2
            return "odd", rim, hub, fac, 2 - k // 2
        if min(rim) > 0:
            sols.append((sum(rim), rim, hub))
    assert k == 0 and sols, (p, x, k)
    _, rim, hub = max(sols)
    return "mix", rim, hub, fac, 1


def mix(rim, hub, coeff):
    h, P, U = norm(rim, hub)
    out = dict(one.exchange(h, P, U))
    u, y, z, o = map(lambda k: F(out.get(k, 0)), ["", "xx", "tc", "lcc"])
    k = out.get("sxtc", 0)
    assert out.get("cc", 0) == -z
    assert (
        out.get("sctx", 0) == k and out.get("stcx", 0) == 2 * k and out.get("stxc", 0) == 2 * k
    )
    assert out.get("lxx", 0) == -o and 2 * out.get("xtx", 0) == o
    assert not set(out) - set(
        ["", "xx", "tc", "cc", "lcc", "lxx", "xtx", "sxtc", "sctx", "stcx", "stxc"]
    )
    fac = coeff * gamma(13) / gamma(h) ** 2
    for i in rim:
        fac *= gamma(13 - i) / gamma(i)
    return tuple(
        fac * Q(v.numerator, v.denominator) for v in (u, y / 8 - z / 24, 21 * o / 16, -o / 8, k)
    )


def exterior(p):
    t = tag(p)
    if t is None:
        return
    if t == "diag":
        return direct.terminal(p)
    if t == "bond":
        return bond.period(p)
    kind, rim, hub, fac, j = triple(p) if t == "triple" else oriented_ring(p)
    out = [Q(0)] * 10
    if kind == "odd":
        u, v = star.angular(rim, hub)
        out[j], out[j + 1] = fac * u, fac * v
    else:
        out[1], out[2], out[7], out[8], out[9] = mix(rim, hub, fac)
    return tuple(out)


@cache
def basis():
    b = reduce.solve(HERE / "spoke.txt", exterior, key)
    assert len(b) == 88326
    return b


def period(p):
    p = reduce.canonical(p)
    check(p)
    v = exterior(p)
    return v if v is not None else basis()[p]


def exhaust(b):
    """Generate representatives separately from the equation tags."""
    reps = set()
    for rim in product(range(-5, 12, 2), repeat=4):
        if rim > rim[::-1]:
            continue
        for d02, d13 in product(range(2, 13, 2), repeat=2):
            d45 = sum(rim) + d02 + d13 - 26
            if not 2 <= d45 <= 12:
                continue
            s = tuple(26 - rim[k - 1] - rim[k] - (d02, d13)[k % 2] for k in range(4))
            if s[0] not in range(2, 13, 2):
                continue
            for y, z in product(
                range(max(2, s[1] - 12), min(13, s[1] - 1), 2),
                range(max(2, s[2] - 12), min(13, s[2] + 1), 2),
            ):
                w = 26 - d45 - y - z
                if not (2 <= w <= 12 and 2 <= s[3] - w <= 12):
                    continue
                p = rim + (d02, d13, 0, y, z, w, s[0], s[1] - y, s[2] - z, s[3] - w, d45)
                if any(p[i] + p[j] + p[k] >= 26 for i, j, k in reduce.TRIS):
                    continue
                reps.add(reduce.canonical(p))
    assert reps == b.keys()
    return sum(len({f(p) for f in reduce.ACT}) for p in b)


def intervals():
    # Truncate all positive constants outwards to a common rational grid.
    def form(n):
        return 4 * sum(
            Q((-1) ** i, 2 * i + 1) * (Q(1, 2 ** (2 * i + 1)) + Q(1, 3 ** (2 * i + 1)))
            for i in range(n)
        )

    pi2 = (form(80) ** 2, form(81) ** 2)
    n = 160
    L = sum(Q(1, k * 2**k) for k in range(1, n + 1))
    diff = [Q(1, k**3) for k in range(1, n + 1)]
    z = 0
    for k in range(1, n + 1):
        z += diff[0] / 2**k
        diff = [a - b for a, b in zip(diff, diff[1:])]
    K = tuple(Q(v.numerator, v.denominator) for v in one_bounds.bracket(136))
    zeta = tuple(Q(4, 3) * h for h in (z, z + Q(1, 2**n)))
    logs = (pi2[0] * L, pi2[1] * (L + Q(1, 2**n)))
    constants = ((Q(1), Q(1)), pi2, tuple(x * x for x in pi2), zeta, logs, K)
    d = 10**36
    return [(Q(int(a * d), d), Q(int(b * d) + 1, d)) for a, b in constants]


def verify(b):
    iv = intervals()
    piv = []
    names = []
    support = Counter()
    digest = sha256()
    least = None
    for p in sorted(b):
        v = b[p]
        assert v[0] == v[4] == v[5] == v[6] == 2 * v[7] + 21 * v[8] == 0
        row = [v[j] for j in (1, 2, 3, 7, 8, 9)]
        lo = sum(t * (h if t < 0 else l) for t, (l, h) in zip(row, iv, strict=True))
        assert lo > 0
        if least is None or lo < least:
            least = lo
        support[min(p[:4])] += 1
        digest.update((str(p) + str(v) + "\n").encode())
        if len(names) < 5:
            r = row[:4] + row[5:]
            if fmpq_mat(piv + [r]).rank() > len(names):
                names.append(p)
                piv.append(r)
    assert len(names) == 5 and fmpq_mat(piv).det()
    return dict(
        orbits=len(b),
        labelled=exhaust(b),
        sha256=digest.hexdigest(),
        rim_minimum=dict(sorted(support.items())),
        lower_bound_floor_1e30=int(least * 10**30),
        witnesses=names,
        columns=[1, 2, 3, 7, 9],
        values=[list(map(str, r)) for r in piv],
        determinant=str(fmpq_mat(piv).det()),
    )


def substitution(b):
    leaves = {}
    selected = set()
    stats = Counter()

    def value(p):
        if p in b:
            return b[p]
        if p not in leaves:
            leaves[p] = exterior(p)
            t = tag(p)
            if t == "triple":
                t = "triangle_" + triple(p)[0]
            stats[t] += 1
        return leaves[p]

    def test(row):
        cols = [(c, value(q)) for q, c in row.items()]
        for j in range(10):
            assert not sum(c * v[j] for c, v in cols)

    for txt, row in zip(
        (HERE / "spoke.txt").read_text().splitlines(),
        reduce.equations(HERE / "spoke.txt"),
        strict=True,
    ):
        p = tuple(int(t, 18) - 5 for t in txt[:15])
        x, y, j = map(int, txt[15:])
        assert not p[6] and y < j and {y, j} <= {1, 2, 3, 5}
        selected.add((p, x, y, j))
        test(row)
    assert len(selected) == len(b)
    extra = 0
    for q in sorted(b)[::29]:
        p = oriented(q)
        for x, y, j in reduce.MOVES:
            if y >= j or (p, x, y, j) in selected:
                continue
            row = Counter()
            try:
                for t, c in reduce.identity(p, x, y, j):
                    if c:
                        row[reduce.canonical(t)] += c
            except AssertionError:
                # Omit every proposed consistency check outside the strict domain.
                continue
            row = {k: v for k, v in row.items() if v}
            if row and all(r in b or r in leaves for r in row):
                test(row)
                extra += 1
        if extra >= 5000:
            break
    assert extra >= 5000
    return dict(
        boundary_orbits=len(leaves),
        methods=dict(sorted(stats.items())),
        selected_equations=len(selected),
        extra_equations=extra,
    )


if __name__ == "__main__":
    b = basis()
    print(json.dumps(dict(interior=verify(b), audit=substitution(b)), indent=2))
