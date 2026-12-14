"""A mixed-parity wheel and its undeformed contribution on core 32."""

from fractions import Fraction
from collections import Counter
from itertools import combinations
from pathlib import Path
from functools import cache
from math import prod, factorial as fact
import sys, json
from flint import fmpz_mpoly_ctx

from leading import panel, pi_bounds
from periods import Core, GRAPHS, LABELS, IDX, FOUR, multiply, endpoints

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from aligned import wheel as w
from aligned.wheel import X, ONE, Q

LINKS = [
    (0, 2),
    (1, 2),
    (0, 1),
    (3, 4),
    (0, 4),
    (0, 3),
    (2, 5),
    (3, 5),
    (2, 3),
    (4, 5),
    (2, 4),
    (1, 4),
]
IDS = [-1, 3, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14]
WEIGHTS = [3, 0, 0, 0, 0, 0, 3, 3, -1, -4, -3, 3, -4, 3, 0]
MINIMUM = -51


def check_tree(c):
    table = Counter()
    for pos in combinations(range(12), 5):
        reach = {0}
        for j in range(5):
            for i in pos:
                a, b = LINKS[i]
                if a in reach or b in reach:
                    reach.update([a, b])
        if len(reach) != 6:
            continue
        z = tuple(IDS[i] for i in pos if i)
        for f in (
            [(0, 1), (0, 2), (1, 5), (2, 5), (1, 2)] if 0 in pos else [(1,), (2,)]
        ):
            table[tuple(sorted(z + f))] += 1
    assert table == Counter({k: 1 for k in c.det})


def tied(c, P, w, z):
    # Sum every tie as in stars.py, retaining all contributing labels.
    blocks = {}
    S, W, tree, test = P
    vals = {K: sum(w[i] for i in K) for K in c.det}
    u = min(vals.values())
    uc = sum(prod(z[j] for j in K) for K, v in vals.items() if v == u)
    assert uc
    h = {}
    for p, L in W.items():
        r = min(sum(w[t] for t in D) for D, v in L)
        h[p] = r, sum(
            prod(z[t] for t in D) * v for D, v in L if sum(w[t] for t in D) == r
        )

    @cache
    def met(K):
        if not K:
            return (0, 1)
        scores = Counter()
        for l in range(1, len(K)):
            t, v = h[K[0], K[l]]
            p, r = met(K[1:l] + K[l + 1 :])
            scores[t + p] += v * r
        k = min(scores)
        return k, scores[k]

    pos = {}
    for m, v0 in tree.items():
        pos[m] = {}
        for e, L in v0.items():
            r = min(vals[K] for K, v in L)
            F = [0] * 3
            for K, v in L:
                if vals[K] == r:
                    t = prod(z[j] for j in K)
                    for j in range(3):
                        F[j] += v[j] * t
            pos[m][e] = r, F
    ans = {}
    for key, (a, b, den, tab, signs, sigma) in test.items():
        coeff = 0
        n = 0
        x, y = pos[a], pos[b]

        def one(z, L):
            return sum(z[l][0] for l in L)

        cx = {I: one(x, I) for I in FOUR if all(j in x for j in I)}
        cy = {I: one(y, I) for I in FOUR if all(j in y for j in I)}
        target = min(
            met(K)[0] + cx[I] + cy[J] for I, J, K, d in signs if I in cx and J in cy
        )
        cost = target - 6 * u + sum(w[j] for j in a + b) - w[14]
        for I, J, K, d in signs:
            if not I in cx or not J in cy:
                continue
            k, hv = met(K)
            k += cx[I] + cy[J]
            if k > target:
                continue
            n += 1
            if cost > MINIMUM:
                continue
            A = multiply(x[l][1] for l in I)
            B = multiply(y[l][1] for l in J)
            coeff += (
                hv
                * d
                * sum(
                    sum(A[j] * v for j, v in g) * sum(B[j] * v for j, v in y1)
                    for g, y1 in tab
                )
            )
        ans[key] = [cost, n]
        if cost > MINIMUM:
            continue
        assert cost == MINIMUM
        num = -sigma * coeff * prod(z[i] for i in a + b)
        mm, r = divmod(num, uc**6 * z[14])
        assert not r
        face = {
            tuple(map(int, a)): Fraction(int(b), 8 * den)
            for a, b in mm.to_dict().items()
        }
        blocks[key] = face
    return ans, blocks


LAMBDA = Q(13, 2)
M = 2 * X * prod(X * X - Q(j * j, 4) for j in range(1, 13, 2)) / fact(13)


@cache
def transfers(h):
    if not h:
        return {(0, 0): (ONE, ONE)}
    terms = {}
    for (delta, j), (a, b) in transfers(h - 1).items():
        s = X + delta
        for sign in [1, -1]:
            w.combine(terms, (delta, j + sign), a, b)
            w.combine(terms, (delta + sign, j), -a * (s + sign * LAMBDA), b * s)
    return terms


def shifts(rim, hub, h, j):
    c = []
    v = 0
    for i in range(4):
        v += 15 - hub[i] - (rim[i] + rim[i - 1]) // 2
        v += h + j if i == 0 else h - j if i == 2 else 0
        c.append(v)
    assert v == 0
    return tuple(c)


def spectral(rim, hub, h):
    assert h >= 0 and all(1 <= b <= 13 and b % 2 for b in rim)
    ds = [(13 - b) // 2 for b in rim]
    margin = min(w.margin(rim, shifts(rim, hub, h, j)) for j in {-h, h})
    assert margin > 0 and sum(ds) >= 4
    out = {}
    peak = Q(-100)
    for (delta, j), (a, b) in transfers(h).items():
        left, right = [], []
        for i, (center, d) in enumerate(zip(shifts(rim, hub, h, j), ds)):
            shift = delta if i >= 2 else 0
            left.extend(range(center - d - shift, center + d - shift + 1, 2))
            right.extend(range(center - d + shift, center + d + shift + 1, 2))
        low = min(left + right)
        # Half steps are retained. No common-parity hypothesis.
        l, r = [tuple(sorted(Q(t - low, 2) for t in col)) for col in (left, right)]
        peak = max(peak, max(l) - min(r))
        u, v = w.radial(l, r)
        w.combine(out, 0, a * u, b * v)
    assert peak < LAMBDA
    u, v = out[0]
    u *= M
    g = u.gcd(v)
    u, v = u // g, v // g
    assert u.degree() + 2 <= v.degree()
    assert u(-X) * v == u * v(-X)
    return u, v, margin, int(2 * peak)


def sum_series(num, den):
    result = Counter()
    coeff = Counter()
    total = 0
    for node, power in den.roots():
        total += power
        j = 2 * node
        assert int(j) == j and power <= 4 and abs(j) <= 11
        factor = (den // ((X - node) ** power))(X + node)
        top = num(X + node)
        a = []
        for t in range(power):
            v = (top[t] - sum(a[l] * factor[t - l] for l in range(t))) / factor[0]
            a.append(v)
            k = power - t
            m = 13 - int(j)
            coeff[k, m % 2] += v
            result[0] -= v * sum(Q(2, r) ** k for r in range(1 if m % 2 else 2, m, 2))
    assert total == den.degree()
    for (k, odd), v in coeff.items():
        if v:
            assert k % 2 == 0
            zeta = (-1) ** (k // 2 + 1) * 2 ** (k - 1) * w.bernoulli(k) / fact(k)
            result[k] += v * zeta * ((2**k - 1) if odd else 1)
    return tuple(Fraction(str(result[i])) for i in [0, 2, 4])


def ratio(A, B, odd):
    assert sum(z % 2 for z in A) - sum(z % 2 for z in B) == odd and min(A + B) > 0
    return prod(map(w.gamma, A)) / prod(map(w.gamma, B))


def fused(a):
    r = 2 * sum(a[i] for i in [0, 1, 2, 5]) - 15
    y = 2 * (a[1] + a[2]) - 15
    u = ratio(
        [15 - 2 * a[2], 15 - 2 * a[1], 2 * a[0], 2 * a[5], y],
        [30 - 2 * a[1] - 2 * a[2], r],
        2,
    )
    return r, Fraction(str(u))


def angular(f, g, h, j, k, l):
    S = f + g + h
    R = 27 - 2 * S
    A = [2 * f, 2 * g, 2 * h]
    # Vertex 5 is eliminated first. Merge into links 23, 24, 34.
    merge = ratio(
        [2, 2, 2, 5 + 2 * j, 5 + 2 * k, 3 + 2 * l], [7 + 2 * j, 7 + 2 * k, 5 + 2 * l], 0
    )
    residual = ratio([R, *A, 5 + 2 * l, 2, 8, 7 + 2 * j, 7 + 2 * k], [], 4)
    swap = ratio([2 * S - 15] + [15 - t for t in A], [30 - 2 * S] + A, 4)
    rim = (7 + 2 * j, 5 + 2 * l, 15 - 2 * h, 15 - 2 * f)
    hub = (R + 2 * f + 2 * g - 15, 8, 2 + 2 * g + 2 * h - 15, 15 - 2 * g)
    H = 4 - k - f - h
    num, den, m, peak = spectral(rim, hub, H)
    row = sum_series(num, den)
    coeff = Fraction(
        str(
            merge
            * residual
            * swap
            * prod(Q(fact((13 - b) // 2)) / w.gamma(b) for b in rim)
        )
    )
    vals = [coeff * v for v in row]
    return (
        dict(
            tip=[f, g, h],
            split=[j, k, l],
            rim=rim,
            spokes=hub,
            diagonal=H,
            margin=m,
            twice_max_gap=peak,
            coefficient=str(coeff),
            value=list(map(str, vals)),
        ),
        vals,
    )


def run():
    labels = [v for v in LABELS if GRAPHS[v[0]]["core"] == 32]
    c = Core(endpoints(250))
    check_tree(c)
    assert len(labels) == 18 and all(endpoints(i) == c.edges for i, t, q in labels)
    z = fmpz_mpoly_ctx.get([f"t{i}" for i in IDX]).gens()
    ans, blocks = tied(c, panel(c, labels), WEIGHTS, z)
    assert len(blocks) == 6
    all_terms = sorted(set().union(*(set(v) for v in blocks.values())))
    assert len(all_terms) == 886
    target = []
    groups = {}
    for u in all_terms:
        assert sum(i * j for i, j in zip(u, WEIGHTS)) == MINIMUM and sum(u) == 30
        assert tuple(u[i] for i in [0, 6, 7, 8, 9, 10, 11, 12, 13]) == (
            0,
            0,
            0,
            3,
            5,
            4,
            0,
            4,
            0,
        )
        if u[3] + u[14] > 1:
            continue
        a = tuple(i + 1 for i in u)
        tip = a[3], a[4], a[14]
        r, d = fused(a)
        assert r == 27 - 2 * sum(tip)
        val = Counter()
        for i, t, q in labels:
            v = blocks.get((i, tuple(t)), {}).get(u, 0)
            for j, z in q:
                val[j] += v * Fraction(z)
        target.append(
            dict(powers=a, fusion=str(d), weights=[str(val[i]) for i in [2, 4, 6]])
        )
        V = groups.setdefault(tip, Counter())
        for j, v in val.items():
            V[j] += v * d
    assert len(target) == 66 and len(groups) == 5
    result = [[Fraction(0) for _ in range(3)] for j in range(3)]
    rows = []
    for tip, V in sorted(groups.items()):
        for j in [(0, 1, 1), (1, 0, 1), (1, 1, 0)]:
            row, v = angular(*tip, *j)
            rows.append(row)
            for i, k in enumerate([2, 4, 6]):
                for m, x in enumerate(v):
                    result[i][m] += V[k] * x
    lo, hi = pi_bounds()

    def enclose(row):
        a, b, c = row
        left = a + min(b * lo**2, b * hi**2) + min(c * lo**4, c * hi**4)
        right = a + max(b * lo**2, b * hi**2) + max(c * lo**4, c * hi**4)
        w = 10**40
        n = w * left // 1
        assert n < w * left and w * right < n + 1 and n not in (-1, 0)
        return n

    return dict(
        cotrees=c.U,
        costs=[
            [i, t, *ans[i, tuple(t)], len(blocks.get((i, tuple(t)), {}))]
            for i, t, q in labels
        ],
        terms=target,
        groups=[
            [list(k), *[str(v[i]) for i in [2, 4, 6]]]
            for k, v in sorted(groups.items())
        ],
        wheels=rows,
        coefficients=[list(map(str, v)) for v in result],
        floor40=list(map(enclose, result)),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
