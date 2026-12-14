"""Independent allowable-sign and monotone sweep replay for six interior points."""

from itertools import combinations, permutations
from pathlib import Path
from collections import Counter
import json, sys
from math import comb

D = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/planar/triangle"
sys.path.insert(0, str(D))
import tri

sys.path.pop(0)
triples = sorted(combinations(range(8), 3), key=lambda t: t[::-1])
idx = {t: i for i, t in enumerate(triples)}
bits = [1 << i for i in range(len(triples))]


def build():
    disks = tri.tri(6)
    good = json.loads((D / "support.json").read_text())[-1]["witnesses"]
    yes = [0] * 56
    no = [0] * 56
    W = Counter()
    copies = 0
    for i, _ in good:
        T = disks[i]
        deg = sum(1 in e for e in tri.diags(T)) - 1
        assert deg > 0
        orient = []
        for v in T:
            if 2 in v:
                k = v.index(2)
                orient.append((v[(k + 1) % 3], v[(k + 2) % 3]))
        for p in permutations(range(1, 7)):
            L = (0, 7, 8, *p)
            if not all(L[a] < L[b] for a, b in orient):
                continue
            b = 1 << copies
            W[deg] |= b
            for v in T:
                if 2 in v:
                    continue
                t = tuple(L[a] for a in v)
                i = idx[tuple(sorted(t))]
                # The sorted triple must be positive exactly when the triangle permutation is even.
                (yes if tri.sign(t) > 0 else no)[i] |= b
            copies += 1
    return (1 << copies) - 1, yes, no, sorted(W.items())


def ranks():
    # y-order signs as those of triples involving a point infinitely far to the right.
    ords = tuple(permutations(range(1, 7)))
    s = [
        [
            sum(1 << j for j, x in enumerate(ords) if i and (not k or x[i - 1] > x[k - 1]))
            for k in range(7)
        ]
        for i in range(7)
    ]
    cond = []
    for i, j, k in triples:
        if k == 7:
            cond.append((-1, s[i][j]))
            continue
        a, b, c = s[i][j], s[i][k], s[j][k]
        # At most one sign change in (current,a,b,c).
        cond.append((~a | b & c, a | ~(b | c)))
    return (1 << len(ords)) - 1, cond


def successors():
    return [
        [tuple(1 << idx[t] for t in ((r, i, j), (r, i, k), (r, j, k))) for r in range(i)]
        for i, j, k in triples
    ]


def run():
    start, yes, no, weights = build()
    Y0, condition = ranks()
    prev = successors()
    sizes = Counter()
    scores = {}

    def score(p):
        return sum(w * (v & p).bit_count() for w, v in weights)

    def visit(j, M, p, y):
        if j == 35:
            sizes["base"] += 1
        if j == 56:
            sizes["full"] += 1
            sizes["pairs"] += y.bit_count()
            v = score(p)
            z = M >> 35
            while z:
                b = z & -z
                z ^= b
                m = M ^ (b << 35)
                if m in scores:
                    v = max(v, scores[m][0] + score(p & yes[34 + b.bit_length()]))
            scores[M] = v, y
            return
        can = 3
        for a, b, c in prev[j]:
            x, i, t = bool(a & M), bool(b & M), bool(c & M)
            if x != i and i != t:
                return
            if x != t:
                can &= 1 << t
                if not can:
                    return
        if can & 1 and (z := y & condition[j][0]):
            visit(j + 1, M, p & ~yes[j], z)
        if can & 2 and (z := y & condition[j][1]):
            visit(j + 1, M | bits[j], p & ~no[j], z)

    visit(0, 0, start, Y0)
    sizes["placements"] = start.bit_count()
    assert sizes["base"] == 24698 and sizes["full"] == 330948 and sizes["pairs"] == 2930040
    return sizes, scores


from functools import lru_cache


@lru_cache(None)
def perm_R():
    return [1 << idx[(7 - k, 7 - j, 7 - i)] for i, j, k in triples]


def reflect(M):
    out = 0
    v = perm_R()
    while M:
        b = M & -M
        out |= v[b.bit_length() - 1]
        M ^= b
    return out


@lru_cache(None)
def swap_mask(s):
    # Interchange 7 and 8, reverse disk orientation and obtain cyclic order about the new 8.
    positions = [1] * 6
    bits = s << 35
    for i, j in combinations(range(1, 7), 2):
        positions[(i if (bits >> idx[i, j, 7]) & 1 else j) - 1] += 1
    assert sorted(positions) == list(range(1, 7))
    l = [0] + [positions.index(i) + 1 for i in range(1, 7)] + [8]
    b0 = 0
    out = []
    for h, x in enumerate(triples):
        t = tuple(l[i] for i in x)
        z = tuple(sorted(t))
        if tri.sign(t) == 1:
            b0 |= 1 << h
        if z[-1] == 8:
            b0 ^= 1 << h
        else:
            out.append((1 << idx[z], 1 << h))
    return b0, out


def change(M):
    # Bits of (i,j,7), i,j interior, determine ordering. Ignore 0 triples (always negative).
    out, ops = swap_mask(M >> 35)
    for a, b in ops:
        if a & M:
            out ^= b
    return out


def orbit(M):
    r = reflect(M)
    u = change(M)
    v = change(r)
    w = reflect(u)
    z = reflect(v)
    assert change(z) == w and change(w) == z
    return M, r, u, w, v, z


def integrate(scores):
    hist = [Counter(), Counter(), Counter()]
    seen = set()
    ords = Counter()
    for M in scores:
        if M in seen:
            continue
        orb = orbit(M)
        seen.update(orb)
        ords[len(set(orb))] += 1
        s = sum(scores[m][0] for m in orb)
        for m in set(orb):
            a, y = scores[m]
            hist[0][a] |= y
            hist[1][a + scores[reflect(m)][0]] |= y
            hist[2][s] |= y
    total = []
    for cov in hist:
        m = 0
        t = 0
        for a, y in sorted(cov.items(), reverse=True):
            t += a * (y & ~m).bit_count()
            m |= y
        assert m.bit_count() == 720
        total.append(t)
    assert total == [273101, 503358, 1495054], total
    return dict(orbits=dict(sorted(ords.items())), sweep=total)


from fractions import Fraction as F
from math import factorial as fac


def expected():
    values = []
    for fixed in range(3):
        for k in range(1, 4 + fixed):
            if fixed == 0:

                def beta(x, y):
                    return F(fac(x - 1) * fac(y - 1), fac(x + y - 1))

                avg = F(96, (k + 1) * (k + 2) * (k + 3) * (2 * k + 6)) * sum(
                    comb(k + 3, j) * beta(j, k + 3 - j) * beta(k + 2, k + 4 - j)
                    for j in range(1, k + 3)
                )
            if fixed == 1:
                avg = F(2, k + 2) ** 2 * F(2, (k + 1) * (k + 2))
            if fixed == 2:
                avg = F(2, (k + 1) * (k + 2))
                if k == 1:
                    continue
            values.append(comb(3, fixed) * comb(6, 3 - fixed) * comb(3 + fixed, k) * avg)
    return values


def triangle_sides():
    for i, j, k in combinations(range(9), 3):
        f = sum(x in (0, 7, 8) for x in (i, j, k))
        if f == 3:
            continue
        yield f, (i * 9 + j, j * 9 + k, k * 9 + i), (i * 9 + k, k * 9 + j, j * 9 + i), (
            0 if k == 8 else 1 << idx[i, j, k]
        )


def bit_table():
    table = [0] * 81
    g = {1 << i: [] for i in range(56)}
    for i, j, k in combinations(range(9), 3):
        for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
            if c in (0, 7, 8):
                continue
            if k == 8:
                table[a * 9 + b] |= 1 << c
            else:
                table[b * 9 + a] |= 1 << c
                g[1 << idx[i, j, k]].append((b * 9 + a, a * 9 + b, 1 << c))
    return table, g


def cell_multiplier(areas):
    base, g = bit_table()
    sides = list(triangle_sides())
    groups = [(0, *areas[:3]), (0, *areas[3:7]), (0, 0, *areas[7:])]
    weights = [[sum(v * comb(s, i) for i, v in enumerate(c)) for s in range(7)] for c in groups]

    def multiplier(M):
        table = base[:]
        a = M
        while a:
            b = a & -a
            for i, j, z in g[b]:
                table[i] ^= z
                table[j] ^= z
            a ^= b
        val = 0
        for t, u, v, r in sides:
            i, j, k = u if (not r or r & M) else v
            val += weights[t][(table[i] & table[j] & table[k]).bit_count()]
        return val

    return multiplier


def priced(scores, prices, area):
    val = cell_multiplier(area)
    seen = set()
    inv = sorted((p, 1 << i) for i, p in enumerate(prices))

    @lru_cache(30000)
    def least(y):
        return next(p for p, b in inv if b & y)

    largest = -(10**18)
    for M in scores:
        if M in seen:
            continue
        orb = orbit(M)
        seen.update(orb)
        loss = sum(10000 * scores[m][0] - least(scores[m][1]) for m in orb) - 6 * val(M)
        largest = max(largest, loss)
    avg = (
        F(sum(prices), 720)
        + sum(v * p for v, p in zip(expected(), area, strict=True))
        + F(largest, 6)
    )
    return dict(
        moments=list(map(str, expected())),
        max_gap=largest,
        envelope=str(avg / (10000 * 64 * 720)),
    )


if __name__ == "__main__":
    sizes, scores = run()
    vals = list(map(int, (D / "prices.txt").read_text().split()))
    data = priced(scores, vals[:720], vals[720:])
    ref = json.loads((D / "envelope.json").read_text())
    assert data["max_gap"] == ref["max_gap"]
    assert data["moments"] == ref["means"]
    assert data["envelope"] == ref["T6_over_six_bound"]
    # Independent alternating Machin bounds.
    r, s = map(F, json.loads((D / "low.json").read_text())["k6_minus_T6_over_six"])

    def arc(a, k):
        return sum(F((-1) ** i, (2 * i + 1) * a ** (2 * i + 1)) for i in range(k))

    lo, hi = 16 * arc(5, 12) - 4 * arc(239, 5), 16 * arc(5, 13) - 4 * arc(239, 4)
    assert s > 0 and r + s * lo**2 - F(data["envelope"]) > -F(1, 202)
    assert r + s * hi**2 + F(data["envelope"]) < F(1, 211)
    print(json.dumps(dict(sizes, **integrate(scores), **data), indent=2))
