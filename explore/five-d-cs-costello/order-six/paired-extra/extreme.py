"""Degree-thirteen faces of the star powers on core 28 and their intersection with the joint maximum."""

from collections import Counter, defaultdict
from math import prod
from itertools import product
from functools import cache
from leading import panel, pi_bounds
from periods import IDX, FOUR, multiply, Core, GRAPHS, endpoints, LABELS
from fractions import Fraction
import json, subprocess, tempfile
from hashlib import sha256
from pathlib import Path
from stars import J, links, q, adds, ratio, scale, zero, kernel, split, tri
import stars
import mixed_wheel
from flint import fmpz_mpoly_ctx


class Node:
    def __init__(self, n):
        self.n = n

    def __add__(self, k):
        if not k:
            return self
        return join("+", self, number(k))

    __radd__ = __add__

    def __mul__(self, k):
        if not k:
            return 0
        if k == 1:
            return self
        return join("*", self, number(k))

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)


lines = []


def assign(code):
    m = len(lines)
    lines.append(code)
    return Node(m)


@cache
def const(k):
    return assign(("k", k, 0))


def number(k):
    return k if isinstance(k, Node) else const(k)


def join(op, x, y):
    return combine(op, min(x.n, y.n), max(x.n, y.n))


@cache
def combine(op, x, y):
    return assign((op, x, y))


def circuits(c, P, star):
    S, W, tree, test = P
    w = [-int(i in star) for i in IDX]
    vals = {K: sum(w[j] for j in K) for K in c.det}
    z = [assign(("v", i, 0)) for i in IDX]

    def mon(Y):
        return prod(z[j] for j in Y)

    u = min(vals.values())
    assert u == -3
    uc = sum(mon(K) for K, v in vals.items() if v == u)
    h = {}
    for p, L in W.items():
        r = min(sum(w[t] for t in D) for D, v in L)
        h[p] = r, [(D, v) for D, v in L if sum(w[t] for t in D) == r]

    @cache
    def wick(p):
        return sum(mon(D) * v for D, v in h[p][1])

    @cache
    def met(K):
        if not K:
            return 0, []
        a = []
        for l in range(1, len(K)):
            p = K[0], K[l]
            k = K[1:l] + K[l + 1 :]
            b, _ = met(k)
            a.append((h[p][0] + b, p, k))
        t = min(v for v, p, k in a)
        return t, [(p, k) for v, p, k in a if v == t]

    @cache
    def haf(K):
        if not K:
            return 1
        return sum(wick(p) * haf(k) for p, k in met(K)[1])

    pos = {}
    for m, v0 in tree.items():
        pos[m] = {}
        for e, L in v0.items():
            r = min(vals[K] for K, v in L)
            pos[m][e] = r, [(K, v) for K, v in L if vals[K] == r]

    @cache
    def current(m, e):
        F = [0] * 3
        for K, v in pos[m][e][1]:
            t = mon(K)
            for j in range(3):
                F[j] += v[j] * t
        return F

    @cache
    def block(m, I, tab):
        V = multiply(current(m, i) for i in I)
        return [sum(V[j] * v for j, v in row) for row in tab]

    result = {}
    for key, (a, b, den, tab, signs, sigma) in test.items():
        coeff = 0
        x, y = pos[a], pos[b]
        cx = {I: sum(x[i][0] for i in I) for I in FOUR if all(j in x for j in I)}
        cy = {I: sum(y[i][0] for i in I) for I in FOUR if all(j in y for j in I)}
        partitions = []
        for I, J, K, d in signs:
            if I not in cx or J not in cy:
                continue
            v = met(K)[0] + cx[I] + cy[J] - 6 * u + sum(w[j] for j in a + b) - w[14]
            assert v >= -13
            if v == -13:
                A = block(a, I, tuple(p for p, q in tab))
                B = block(b, J, tuple(q for p, q in tab))
                coeff += haf(K) * d * sum(r * s for r, s in zip(A, B))
                partitions.append((I, J, K))

        # Prove box maxima and minima from every tied constituent.
        @cache
        def bounds(K, j, sign):
            if not K:
                return 0
            return min(
                min(sign * int(j in D) for D, v in h[p][1]) + bounds(k, j, sign)
                for p, k in met(K)[1]
            )

        def cut(j, sign):
            def at(m, I):
                return sum(min(sign * int(j in K) for K, v in pos[m][e][1]) for e in I)

            return (
                min(at(a, I) + at(b, J) + bounds(K, j, sign) for I, J, K in partitions)
                - 6 * min(sign * int(j in K) for K, v in vals.items() if v == u)
                + sign * ((a + b).count(j) - int(j == 14))
            )

        lo = [max(0, cut(j, 1)) for j in IDX]
        hi = [min(6, -cut(j, -1)) for j in IDX]
        assert sum(lo[j] for j in star) == sum(hi[j] for j in star) == 13
        for i in star:
            assert lo[i] == hi[i]
        result[key] = (lo, hi, number(coeff * mon(a + b) * (-sigma)).n, den * 8)
    return uc.n, result


def prepare(star, exe, c, P):
    lines.clear()
    combine.cache_clear()
    const.cache_clear()
    uc, r = circuits(c, P, star)
    pivot = 13 if 14 in star else 14
    degrees = [
        max(data[1][j] - data[0][j] for data in r.values()) if j != pivot else 0
        for j in IDX
    ]
    limit = max(30 - sum(data[0]) for data in r.values())
    header = [str(t) for t in [len(lines), uc, len(r), limit, *degrees]]
    txt = [" ".join(header)] + [f"{t} {i} {j}" for t, i, j in lines]
    txt += [" ".join(map(str, [o, *lo])) for lo, hi, o, d in r.values()]
    assert all(abs(k) < 2**62 for op, k, j in lines)
    result = (
        subprocess.check_output([exe], input=("\n".join(txt) + "\n").encode())
        .decode()
        .splitlines()
    )
    index = list(r)
    rows = {k: {} for k in index}
    for z in result[1:]:
        j, i, v = map(int, z.split())
        key = index[j]
        lo, hi, o, d = r[key]
        p = list(lo)
        for t in IDX:
            p[t] += i % (degrees[t] + 1)
            i //= degrees[t] + 1
        p[pivot] += 30 - sum(p)
        assert all(a <= b <= f for a, b, f in zip(lo, p, hi))
        rows[key][tuple(p)] = Fraction(v, d)
    return (
        dict(
            nodes=int(result[0]),
            powers=degrees,
            total=limit,
            pivot=pivot,
            raw_bounds=[[lo, hi] for lo, hi, _, _ in r.values()],
        ),
        rows,
    )


def joint(c, P):
    z = fmpz_mpoly_ctx.get([f"t{i}" for i in IDX]).gens()
    old = mixed_wheel.MINIMUM
    try:
        mixed_wheel.MINIMUM = -24
        cost, blocks = mixed_wheel.tied(
            c, P, [-int(i in (6, 7, 9, 10, 13, 14)) for i in IDX], z
        )
        assert min(n for n, m in cost.values()) == -24
    finally:
        mixed_wheel.MINIMUM = old
    return {k: blocks.get(k, {}) for k in cost}


def shifted(rows, L, flip):
    # Integrate positions and fuse the initial four edges.
    W = {(i, tuple(t)): {j: Fraction(b) for j, b in z} for i, t, z in L}
    terms = defaultdict(Counter)
    for key, src in rows.items():
        for p, c in src.items():
            v = terms[p]
            for j, s in W[key].items():
                v[j] += s * c
    nets = defaultdict(Counter)
    for p, v in terms.items():
        a = [n + 1 for n in p]
        h = a[1] + a[2] - q
        r = a[0] + a[5] + h
        F = ratio([q - a[1], q - a[2], h, a[0], a[5]], [15 - a[1] - a[2], r], 2)
        t = (r, a[3], a[4], *a[6:])
        if flip:
            t = (
                r,
                a[4],
                a[3],
                a[9],
                a[10],
                a[11],
                a[6],
                a[7],
                a[8],
                a[12],
                a[14],
                a[13],
            )
        assert sum(t) == 5 * q
        for j, u in v.items():
            nets[t][j] += F * u
    return terms, nets


def transform(a):
    # The borderline delta=0 uses m=1 in (7).
    if sum(a) < 15:
        yield from kernel(a)
        return
    assert sum(a) == 15
    from math import factorial as fac

    for i in range(3):
        orders = [q - v - int(index == i) for index, v in enumerate(a)]
        n = [int(abs(k)) for k in orders]
        for j in product(*(range(t + 1) for t in n)):
            p = 7 - sum(j)
            assert p > 0
            c = prod(fac(t + u) // (fac(u) * fac(t - u)) for t, u in zip(n, j))
            yield int(orders[0] + Fraction(1, 2)) + j[0], int(
                orders[1] + Fraction(1, 2)
            ) + j[1], p, c * fac(p - 1)


@cache
def work(a, b, x, y):
    z = Counter()
    for (i, j, p, c), (k, l, r, d) in product(transform(a), transform(b)):
        z[
            tuple(sorted([2 * x - 1 + i + k, 2 * y - 1 + j + l], reverse=True))
            + (p + r,)
        ] += (c * d)
    return z


def summed(norms):
    Z = defaultdict(Counter)
    for key, v in norms.items():
        E = dict(zip(links(4), key))
        assert 15 <= sum(r for e, r in E.items() if 5 in e) <= 16
        for F, x, y in split(E, 5):
            a = tri(F, 0)
            b = tri(F, 4)
            assert sum(a) < 15 and sum(b) <= 15
            m = int(sum(b) == 15)
            z = ratio(
                x + [F[1, 3]], y + [q, 7, 15 - sum(a), 15 - sum(b) + m], -1
            ) / 2 ** (8 + 2 * m)
            for K, t in work(a, b, F[1, 2], F[2, 3]).items():
                Z[K].update({j: t * z * w for j, w in v.items()})
    return Z


@cache
def moment(a, b, c):
    assert a >= b and a <= 13 and a + b + c > 13 and a > 0 and c > 0
    if b >= 0:
        return J(a, b, c)
    return adds(
        adds(scale(moment(a, b + 1, c - 1), 2), moment(a, b + 1, c), -1),
        moment(a - 1, b + 1, c),
        -1,
    )


all_moments = set()


def evaluate(M):
    all_moments.update(M)
    row = {j: zero for j in (2, 4)}
    for k, V in M.items():
        s = moment(*k)
        for j, v in V.items():
            row[j] = adds(row[j], s, v)
    return row


def digest(rows):
    return sha256(
        json.dumps(
            [[list(map(str, k)), str(v[2]), str(v[4])] for k, v in sorted(rows.items())]
        ).encode()
    ).hexdigest()


def display(row):
    return {j: list(map(str, v)) for j, v in row.items()}


def record(rows, L, flip):
    terms, nets = shifted(rows, L, flip)
    M = summed(nets)
    out = evaluate(M)
    return (
        dict(
            labels=[[i, t, len(V)] for (i, t), V in rows.items()],
            distinct=len(terms),
            post_sum=sum(any(v.values()) for v in terms.values()),
            fused=len(nets),
            moments=len(M),
            term_hash=digest(terms),
            moment_hash=digest(M),
            answer=display(out),
        ),
        out,
    )


def signed_bounds(v):
    a, b, c = v
    assert not b
    l, r = pi_bounds()
    scale = 10**45
    x, y = sorted([scale * (a + c * l * l), scale * (a + c * r * r)])
    k = x // 1
    assert k < x <= y < k + 1 and k not in (-1, 0)
    return k


def run():
    all_moments.clear()
    c = Core(endpoints(176))
    L = [v for v in LABELS if GRAPHS[v[0]]["core"] == 28]
    assert stars.check_tree(c) and all(endpoints(i) == c.edges for i, t, z in L)
    P = panel(c, L)
    both = joint(c, P)
    old = json.loads(Path(__file__).with_name("stars.json").read_text())
    original = {tuple(v): Fraction(w) for v, w in old["monomials"]}
    assert original == both[176, (0, 3, 1, 2)]
    output = {}
    complete = {j: zero for j in (2, 4)}
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "grid"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                str(Path(__file__).with_suffix(".cpp")),
                "-lgmpxx",
                "-lgmp",
                "-o",
                str(exe),
            ],
            check=True,
        )
        for star in ((6, 7, 14), (9, 10, 13)):
            stats, rows = prepare(star, exe, c, P)
            W = record(rows, L, star[0] == 9)
            for key, v in both.items():
                tied = {
                    p: t
                    for p, t in rows[key].items()
                    if sum(p[i] for i in (6, 7, 9, 10, 13, 14)) == 24
                }
                for p, t in tied.items():
                    original_value = v.pop(p)
                    assert original_value == t
            stats.update(W[0])
            output[str(star)] = stats
            for j in complete:
                complete[j] = adds(complete[j], W[1][j])
    R, vals = record(both, L, False)
    output["both_15"] = R
    prior = old["physical"]
    new = {}
    for j in complete:
        complete[j] = adds(complete[j], vals[j])
        new[j] = adds(complete[j], tuple(map(Fraction, prior[str(j)])), -1)
    output["complete"] = display(complete)
    output["increment_after_stars"] = display(new)
    output["floor45"] = {j: signed_bounds(v) for j, v in new.items()}
    output["moments"] = [
        [list(k), list(map(str, moment(*k)))] for k in sorted(all_moments)
    ]
    return output


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
