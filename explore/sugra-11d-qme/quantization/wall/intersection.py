"""Quadratic presentation for polynomial jets through total excess 32."""

from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from random import Random

P = 1009
TESTS = 8


def tot(s):
    return sum(s, Counter())


def pairbound(a, b, third):
    """Multiplicity bound for the pair image times the remaining hook."""
    aa = list(hor((2, 2), a + b))
    if min(a, b) == 0:
        aa = aa[:2]
    return tot(hook(i, third) for i in aa)


def hor(shape, t):
    d = Counter()
    for x in product(*(range(i - j + 1) for i, j in zip(shape, shape[1:] + (0,)))):
        if sum(x) > t:
            continue
        d[tuple(i + j for i, j in zip(shape + (0,), (t - sum(x),) + x) if i + j)] += 1
    return d


def one(shape):
    d = Counter()
    for i in range(min(5, len(shape) + 1)):
        if i and shape[i - 1] == (shape[i] if i < len(shape) else 0):
            continue
        v = list(shape + (0,) * (i == len(shape)))
        v[i] += 1
        d[tuple(v)] += 1
    return d


def hook(shape, t):
    return sum((one(a) for a in hor(shape, t + 1)), Counter()) - hor(shape, t + 2)


def c(p):
    return sum(j - i for i, k in enumerate(p) for j in range(k))


def permute(orders):
    return [orders[i:] + orders[:i] for i in range(3)]


def candidates(k):
    orders = (0, 1, k)
    bs = [pairbound(*t) for t in permute(orders)]
    targ = hor((3, 3), k + 1)
    return [
        (p, [b[p] for b in bs], targ[p])
        for p in sorted(set.intersection(*map(set, bs)))
    ]


def tabs(shape, content):
    """Products of leading minors from chains of horizontal strips."""
    if not content:
        if not shape:
            yield ()
        return
    i = max(range(len(content)), key=content.__getitem__)
    t = content[i]
    for q in product(*(range(r - s + 1) for r, s in zip(shape, shape[1:] + (0,)))):
        if sum(q) != t:
            continue
        short = tuple(r - s for r, s in zip(shape, q) if r > s)
        subs = content[:i] + content[i + 1 :]
        for prev in tabs(short, subs):
            rows = [tuple(a + (a >= i) for a in row) for row in prev]
            rows.extend([()] * (len(shape) - len(rows)))
            yield tuple(a + (i,) * r for a, r in zip(rows, q))


def flat(t):
    return tuple(
        a for i in range(len(t[0])) for row in t if i < len(row) for a in [row[i]]
    )


def heights(q):
    return tuple(sum(i < j for j in q) for i in range(q[0]))


def addbasis(b, x):
    x = list(x)
    for a, v in b.items():
        if x[a]:
            x = [(u - x[a] * t) % P for u, t in zip(x, v)]
    if not any(x):
        return False
    i = next(i for i, j in enumerate(x) if j)
    inv = pow(x[i], -1, P)
    b[i] = tuple(v * inv % P for v in x)
    return True


def rank(vs):
    b = {}
    for v in vs:
        addbasis(b, v)
    return len(b)


def intersect(bases):
    zs = (0,) * TESTS
    rows = []
    for i, vs in enumerate(bases):
        for v in vs:
            rows.append(
                tuple(
                    z
                    for j in [1, 2]
                    for z in (v if j == i else tuple(-t for t in v) if not i else zs)
                )
            )
    return len(rows) - rank(rows)


def evaluate(p, k):
    r = Random(sum(p) * 100 + 7)
    points = [
        [[r.randrange(P) for _ in range(TESTS)] for j in range(5)] for i in range(6)
    ]

    @lru_cache(None)
    def val(cols):
        if not cols:
            return (1,) * TESTS
        if len(set(cols)) < len(cols):
            return (0,) * TESTS
        out = [0] * TESTS
        for i, x in enumerate(cols):
            sign = (-1) ** (len(cols) - 1 - i)
            rim = val(cols[:i] + cols[i + 1 :])
            out = [
                u + sign * v * w for u, v, w in zip(out, points[x][len(cols) - 1], rim)
            ]
        return tuple(u % P for u in out)

    hs = heights(p)

    @lru_cache(None)
    def dag(blocks):
        if not blocks:
            return (1,) * TESTS
        head = val(blocks[0])
        if not any(head):
            return head
        return tuple(a * b % P for a, b in zip(head, dag(blocks[1:])))

    @lru_cache(None)
    def ev(ids):
        blocks = []
        start = 0
        for n in hs:
            blocks.append(ids[start : start + n])
            start += n
        return dag(tuple(sorted(blocks)))

    def mon(ids, i, j, third, orders):
        # test [(x_i)^a (x_j)^b] and pair of (x_i wedge y_i), (x_j wedge y_j) plus [x_l... wedge y_l].
        a, b, _ = orders
        its = [tuple(h for h, k0 in enumerate(ids) if k0 == u) for u in range(5)]
        src = list(ids)
        for h in its[0]:
            src[h] = 2 * (i if a > b else j)
        for h in its[3]:
            src[h] = 2 * third
        src[its[4][0]] = 2 * third + 1
        acc = Counter()
        for h1, h2 in permutations(its[1]):
            for h3, h4 in permutations(its[2]):
                for flip1, flip2 in product(range(2), repeat=2):
                    src[h1] = 2 * i + flip1
                    src[h3] = 2 * i + 1 - flip1
                    src[h2] = 2 * j + flip2
                    src[h4] = 2 * j + 1 - flip2
                    sg = (-1) ** (flip1 + flip2)
                    for dh in its[0] if min(a, b) else [None]:
                        if dh is not None:
                            src[dh] = 2 * (i if a <= b else j)
                        acc[tuple(src)] += sg * len(its[3])
                        for dx in its[3]:
                            x = its[4][0]
                            src[x], src[dx] = src[dx], src[x]
                            acc[tuple(src)] -= sg
                            src[x], src[dx] = src[dx], src[x]
                        if dh is not None:
                            src[dh] = 2 * (i if a > b else j)
        out = [0] * TESTS
        for labels, fac in acc.items():
            if fac:
                out = [v + fac * w for v, w in zip(out, ev(labels))]
        return tuple(v % P for v in out)

    B = []
    for orders, ijk in zip(permute((0, 1, k)), permute((0, 1, 2))):
        a, b, third = orders
        bd = pairbound(*orders)[p]
        basis = {}
        for t in tabs(p, (a + b, 2, 2, third + 1, 1)):
            m = mon(flat(t), *ijk, orders)
            addbasis(basis, m)
            if len(basis) == bd:
                break
        if len(basis) != bd:
            print(k, p, "insufficient", orders, len(basis), bd)
            raise SystemExit(2)
        B.append(list(basis.values()))
    result = intersect(B)
    for f in val, ev, dag:
        f.cache_clear()
    return result


def main():
    print("excess shapes pair_multiplicities equation_rank intersection target")
    for R in range(1, 33):
        k = R - 1
        # A sector with three positive orders would have shape in this product.
        if R >= 3:
            m = R - 2
            assert all(c(x) != c((m + 1, 1)) - 9 for x in hook((2, 2, 2), m))
        allp = candidates(k)
        # Full test rank must detect every allowed pair summand.
        shapes = {p for p, _, _ in allp}
        for a, b, m in permute((0, 1, k)):
            allowed = list(hor((2, 2), a + b))[: (2 if min(a, b) == 0 else 3)]
            for mu in allowed:
                assert set(hook(mu, m)).intersection(shapes)
        size = 0
        got = 0
        target = hor((3, 3), R)
        for p, bs, tar in allp:
            z = evaluate(p, k)
            assert z == tar, (R, p, z, tar)
            size += sum(bs)
            got += z
        assert got == sum(target.values())
        print(R, len(allp), size, size - got, got, sum(target.values()))


if __name__ == "__main__":
    main()
