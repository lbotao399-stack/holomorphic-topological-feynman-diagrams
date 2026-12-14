"""Wick sums by color walks with all pairings, versus invariant trace reduction."""

from functools import lru_cache
from itertools import product, combinations
from math import comb
from hashlib import sha256
import json


def add(a, b, f=1):
    for k, v in b.items():
        a[k] = a.get(k, 0) + v * f
        if not a[k]:
            del a[k]
    return a


def mul(a, b):
    r = {}
    for i, v in a.items():
        for j, w in b.items():
            if i & j:
                continue
            t = i
            s = 1
            while t:
                s *= (-1) ** ((j & ((t & -t) - 1)).bit_count())
                t &= t - 1
            k = i | j
            r[k] = r.get(k, 0) + s * v * w
            if not r[k]:
                del r[k]
    return r


def parity(u):
    return (u.count("X") + u.count("Y")) % 2


def verify(n, L, G):
    # lambda_i=i+1, hbar=3, no fractional entries through n=4.
    inds = range(n)
    D = [
        dict(
            A={0: i + 1},
            B={0: 2 * i * i + 1},
            C={0: 2 - i**3},
            X={1 << (2 * i): 1},
            Y={1 << (2 * i + 1): 1},
        )
        for i in inds
    ]

    def covariance(i, j):
        assert i != j and 6 % (i - j) == 0
        v = [add(D[i][ch].copy(), D[j][ch], -1) for ch in "XY"]
        return add({}, mul(*v), -6 // (i - j))

    W = {(i, j): covariance(i, j) for i in inds for j in inds if i != j}

    @lru_cache(3000)
    def paths(word):
        walks = {}

        def extend(i, root, u, arcs, coeff):
            if not coeff:
                return
            if not u:
                if root == i:
                    add(walks.setdefault(tuple(sorted(arcs)), {}), coeff)
                return
            z = u[0]
            extend(i, root, u[1:], arcs, mul(coeff, D[i][z]))
            if z in "BC":
                for j in inds if len(u) > 1 else (root,):
                    if j != i:
                        e = (i, j, 1) if z == "C" else (j, i, -1)
                        extend(j, root, u[1:], arcs + (e,), coeff)

        for i in inds:
            extend(i, i, word, (), {0: 1})
        return {a: b for a, b in walks.items() if b}

    @lru_cache(20000)
    def moment(edges):
        # Sum all complete pairings recursively, with multiplicities.
        if not edges:
            return {0: 1}
        i, j, t = edges[0]
        out = {}
        for k in range(1, len(edges)):
            if edges[k] == (i, j, -t):
                add(out, mul(W[i, j], moment(edges[1:k] + edges[k + 1 :])))
        return out

    @lru_cache(50000)
    def wk(u):
        out = {}
        for edges, coeff in paths(u).items():
            add(out, mul(moment(edges), coeff))
        return out

    def both(u, v):
        out = {}
        for e, f in paths(u).items():
            for g, h in paths(v).items():
                add(out, mul(moment(e + g), mul(f, h)))
        return out

    def split(u, v):
        r = mul(wk("XY" + u), wk(v))
        add(r, mul(wk(u), wk("XY" + v)))
        for x, y, s in (("Y", "X", 1), ("X", "Y", -1)):
            add(r, mul(wk(x + u), wk(y + v)), s * (-1) ** parity(u))
        return r

    rows = []
    products = []
    sym = {}
    wt = 0
    nz = 0
    for degree in range(L + 1):
        for letters in product("ABCXY" if degree <= G else "ABC", repeat=degree):
            u = "".join(letters)
            w = wk(u)
            key = "".join(sorted(u))
            if key.count("X") <= 1 and key.count("Y") <= 1:
                sign = (
                    -1 if "Y" in u and "X" in u and u.index("Y") < u.index("X") else 1
                )
                r = sym.setdefault(key, {})
                add(r, w, sign)
                add(r, paths(u).get((), {}), -sign)
            rows.append([u, sorted(w.items())])
            wt = max(
                wt,
                max(
                    ((k.bit_count() - u.count("X") - u.count("Y")) // 2 for k in w),
                    default=0,
                ),
            )
            if degree >= 2:
                a, b = u[:2]
                rhs = {}
                for t in ("BCA", "CAB", "ABC"):
                    if {a, b} == set(t[:2]):
                        for i, z in enumerate(u):
                            if i >= 2 and z == t[2]:
                                add(
                                    rhs,
                                    split(u[2:i], u[i + 1 :]),
                                    6 if a == t[0] else -6,
                                )
                lhs = add(
                    w.copy(), wk(b + a + u[2:]), -((-1) ** (parity(a) * parity(b)))
                )
                assert lhs == rhs, (n, u, lhs, rhs)
                nz += bool(lhs)
            if degree <= G:
                for j in range(1, degree):
                    if ("B" in u[:j] and "C" in u[j:]) or (
                        "C" in u[:j] and "B" in u[j:]
                    ):
                        v = both(u[:j], u[j:])
                        assert v == mul(wk(u[:j]), wk(u[j:])), (n, u, j)
                        products.append([u, j, sorted(v.items())])
    assert all(not z for z in sym.values())

    top = []
    for r in range(1, n):
        for p in range(8):
            u = "A" * p + "B" * r + "C" * r
            actual = {k: v for k, v in wk(u).items() if k.bit_count() == 2 * r}
            expected = {}
            for S in combinations(inds, r + 1):
                star = {0: 1}
                for j in S[1:]:
                    star = mul(star, add({}, W[S[0], j], j - S[0]))
                h = [1] + [0] * 7
                for i in S:
                    for z in range(1, 8):
                        h[z] += (i + 1) * h[z - 1]
                if p >= r:
                    add(expected, star, h[p - r])
            assert actual == expected, (n, p, r, actual, expected)
            assert bool(actual) == (p >= r)
            top.append([r, p, sorted(actual.items())])

    def digest(x):
        return sha256(json.dumps(x, separators=(",", ":")).encode()).hexdigest()

    return dict(
        n=n,
        words=len(rows),
        nonzero_swaps=nz,
        symmetrizations=len(sym),
        through_wick_pairs_in_words=wt,
        highest_case=n - 1,
        top_tests=len(top),
        top_sha256=digest(top),
        sha256=digest(rows),
        products=len(products),
        product_sha256=digest(products),
    )


def series(homogeneous):
    def count(d):
        if homogeneous:
            a, b, c = comb(d + 2, 2), d // 2 + 1, int(d % 3 == 0)
        else:
            a, b, c = comb(d + 3, 3), (d // 2 + 1) * ((d + 1) // 2 + 1), d // 3 + 1
        q = (
            a * (a - 1) * (a - 2)
            + 3 * b * (b * b - 3 * a + 2)
            + 2 * (c**3 - 3 * c * c + 2 * a)
        )
        assert q >= 0 and q % 36 == 0
        return q // 36

    i, j, k = (7, 3, 1) if homogeneous else (10, 5, 3)
    denom = [1]
    for v in [[1, -1]] * i + [[1, 1]] * j + [[1, 1, 1]] * k:
        w = [0] * (len(denom) + len(v) - 1)
        for a, x in enumerate(denom):
            for b, y in enumerate(v):
                w[a + b] += x * y
        denom = w
    num = [
        sum(x * count(d - a) for a, x in enumerate(denom) if a <= d)
        for d in range(2 * len(denom))
    ]
    assert not any(num[len(denom) - 1 :])
    while not num[-1]:
        num.pop()
    assert sum(num) and sum((-1) ** d * x for d, x in enumerate(num))
    assert len(set(sum(num[d::3]) for d in range(3))) > 1
    return dict(
        denominator_powers=(i, j, k),
        numerator=num,
        counts=[count(d) for d in range(12)],
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                Wick=[verify(3, 7, 5), verify(4, 7, 4)],
                full=series(False),
                homogeneous=series(True),
            ),
            indent=1,
        )
    )
