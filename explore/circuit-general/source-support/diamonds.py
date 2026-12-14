"""Fixed-dimensional late moments from electrical currents and beta integrals."""

import json
from itertools import product, combinations_with_replacement
from functools import cache
from hashlib import sha256
from math import factorial as fact, comb, prod
from flint import fmpq as Q
from verify import solve


def chart(m, shift):
    W = 2 * m + 1
    edges = [(0, W)]
    F = [[1, 0]]
    t = [Q(1)]
    data = []
    jac = Q(1)
    for j in range(m):
        v = 2 * j + 1
        edges.extend([(0, v), (0, v + 1), (v + 1, v), (v, W)])
        F.extend([[0, 0], [0, 1], [0, -1], [0, 0]])
        R = Q(3 + j, 1 + shift)
        p = Q(1 + (j + 3 * shift) % 7, 8)
        s = Q(1 + (j + shift) % 4, 5)
        a = Q(2 * ((3 * j + shift) % 8) - 7, 9)
        r = R * s
        t.extend([r / (1 - p), r * (1 + a) / (2 * p), r * (1 - a) / (2 * p), R - r])
        jac *= R * r**2 / (2 * p**3 * (1 - p) ** 2)
        data.append((R, p, s, a))
    u0 = 1 / (1 + sum(1 / R for R, *_ in data))
    total = sum(s * a for R, p, s, a in data)
    currents = [[u0, u0 * total]]
    target = (-1) ** m * u0
    jac /= u0
    metric = 1 / u0
    for R, p, s, a in data:
        u = u0 / R
        b = u * total - s * a
        c = p * b - (1 - p) * a
        currents.extend([[(1 - p) * u, b - c], [p * u, 1 + c], [p * u, c - 1], [u, b]])
        target *= u * (1 - p) * a
        metric *= R * R * s / (p * (1 - p))
        jac *= R / u
    d, U, Y = solve(edges, t, F)
    assert Y.tolist() == currents and metric == U and d * jac == target and d
    return str(d)


@cache
def series(m, s):
    if not m:
        return Q(int(s == 0))
    return sum((series(m - 1, s - j) / fact(j + 2) for j in range(1, s + 1, 2)), Q(0))


def finite(m, s):
    n = s + 2 * m
    # Expand (exp(z)-exp(-z)-2z)^m.
    return sum(
        Q(
            comb(m, k)
            * (-2) ** k
            * comb(m - k, j)
            * (-1) ** j
            * (m - k - 2 * j) ** (n - k),
            2**m * fact(n - k),
        )
        for k in range(m + 1)
        for j in range(m - k + 1)
    )


def direct(m, r, s):
    return (
        (-1) ** m * series(m, s) * fact(s) * fact(r + s + 1) / fact(r + s + 2 * m + 1)
    )


def choices(e):
    # Each row gives a sign, a branch for the simplex variable u,
    # a fixed local parameter index, a factor p, a factor 1-p,
    # and twice the local integral of s or 1-s or 1.
    if e == 0:
        return [(1, 0, None, None, None, 1)]
    j, t = divmod(e - 1, 4)
    j += 1
    if t == 0:
        return [(1, j, None, None, j, 1), (1, None, j, None, j, 1)]
    if t == 3:
        return [(1, j, None, None, None, 1), (-1, None, j, None, None, 1)]
    return [
        (1, j, None, j, None, 1),
        (-1, None, j, j, None, 1),
        (-1, None, j, None, j, 2),
    ]


@cache
def word(w):
    m = len(w)
    ans = Q(0)
    for opts in product(*(choices(e) for e in w)):
        sg, u, j, p, q, s = zip(*opts)
        if len(set(j) - {None}) != len(j) - j.count(None):
            continue
        g = j.count(None)
        unit = Q(prod(fact(1 + u.count(i)) for i in range(m + 1)), fact(2 * m + 1 + g))
        arms = prod(
            Q(
                fact(p.count(i)) * fact(1 + q.count(i)),
                fact(p.count(i) + q.count(i) + 2),
            )
            for i in range(1, m + 1)
        )
        ans += unit * arms * fact(g) * prod(sg) * prod(s)
    return ans * Q(-1, 3) ** m


def moments(m):
    # The two Z edges differ only by a constant, immaterial at minimal length.
    assert word((0,) * m) == direct(m, 0, m)

    def entry(tup):
        return word(tuple(sorted(e - 1 if e % 4 == 3 else e for e in tup)))

    for tail in combinations_with_replacement(range(4 * m + 1), m - 1):
        assert (
            entry((0,) + tail) + sum(entry((4 * j + 4,) + tail) for j in range(m)) == 0
        )
        for j in range(m):
            assert entry((4 * j + 1,) + tail) + entry((4 * j + 2,) + tail) == entry(
                (4 * j + 4,) + tail
            )
    out = [str(entry(w)) for w in product(range(4 * m + 1), repeat=m)]
    if m == 1:
        assert out == ["-1/72", "-1/36", "1/24", "1/24", "1/72"]
    return dict(
        blocks=m,
        total=len(out),
        nonzero=len(out) - out.count("0"),
        sha256=sha256(("\n".join(out) + "\n").encode()).hexdigest(),
        values=out if m <= 2 else [],
    )


def one_edge(m, n, kind):
    # Number j of nonconstant second readings, k of these from
    # all other blocks. i counts selected local terms carrying s.
    total = Q(0)
    for k in range(m - 1, n):
        rest = series(m - 1, k)
        if not rest:
            continue
        for j in range(k + 1, n + 1, 2):
            a = j - k
            if kind in (1, 4) and n > j:
                continue
            sign = -1 if kind != 1 else 1
            if kind == 3:
                sign *= (-1) ** (n - j)
            for i in range(a + 1):
                if kind == 4 and i != a:
                    continue
                p = k + i if kind in (2, 3) else 0
                q = (a - i if kind in (2, 3) else j if kind == 1 else 0) + 1
                arm = Q(fact(p) * fact(q), fact(p + q + 1))
                s = Q(1, i + 1)
                # short path uses (1-s+us)^a, other paths use
                # (1-p+p(1-u)s)^a or ((1-u)s)^a in absolute value.
                if kind == 1:
                    s = Q(fact(i) * fact(a - i), fact(a + 1))
                    simplex = Q(fact(1 + k + i), fact(2 * m + 1 + k + i))
                else:
                    simplex = Q(
                        fact(1 + k) * fact(2 * m - 1 + i),
                        fact(2 * m - 1) * fact(2 * m + 1 + k + i),
                    )
                total += (
                    sign
                    * comb(n, j)
                    * comb(j, k)
                    * fact(k)
                    * rest
                    * Q(2, a + 2)
                    * comb(a, i)
                    * arm
                    * s
                    * simplex
                )
    return (-1) ** m * total


def single_grid(m):
    vals = []
    for n in range(m + 10):
        short, up, down, end = (one_edge(m, n, k) for k in range(1, 5))
        assert down == (-1) ** (n + m) * up
        assert bool(up) == (n >= m)
        assert bool(short) == bool(end) == bool(direct(m, 0, n))
        assert (-1) ** m * short >= 0 and (-1) ** m * end <= 0 and (-1) ** m * up <= 0
        assert (
            down == sum(comb(n, i) * (-2) ** (n - i) * vals[i] for i in range(n)) + up
        )
        vals.append(up)
        if n == m and m <= 4:
            assert [short, up, down, end] == [word((i,) * m) for i in range(1, 5)]
    return [str(v) for v in vals[m:]]


def main():
    charts = []
    for m in range(1, 13):
        for s in range(3 * m + 9):
            assert finite(m, s) == series(m, s)
            for r in (0, 1, 2, 13):
                assert bool(direct(m, r, s)) == (s >= m and (s - m) % 2 == 0)
        assert direct(m, 0, m) == Q(
            (-1) ** m * fact(m) * fact(m + 1), 6**m * fact(3 * m + 1)
        )
        charts.append(
            dict(
                blocks=m,
                densities=[chart(m, k) for k in range(4)],
                first=str(direct(m, 0, m)),
                up=single_grid(m),
                higher=str(direct(m, 2, m + 4)),
            )
        )
    return dict(charts=charts, words=[moments(m) for m in range(1, 5)])


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
