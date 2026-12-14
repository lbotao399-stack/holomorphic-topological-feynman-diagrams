"""Independent checks of the normal invariant ring and the point ambiguities."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from pathlib import Path
import json

root = Path(__file__).resolve().parents[2]
original = json.loads(
    (
        root
        / "explore/twisted-holography-N4/annular-handle/perpendicular/finite_tags.json"
    ).read_text()
)


def parity(p):
    return (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])


def dimensions(limit):
    # Two independent torus coordinates. The third exponent is 3r-x-y.
    coeff = [defaultdict(int) for _ in range(limit + 1)]
    coeff[0][0, 0] = 1
    for a in range(4):
        for b in range(4 - a):
            for r in range(1, limit + 1):
                for (i, j), n in coeff[r - 1].items():
                    coeff[r][i + a, j + b] += n
    dims = []
    for r, row in enumerate(coeff):
        assert sum(row.values()) == comb(r + 9, 9)
        d = sum(
            parity(p) * row.get((r + p[0], r + p[1] - 1), 0)
            for p in permutations(range(3))
        )
        assert d == sum((r - 6 * i) % 4 == 0 for i in range(r // 6 + 1))
        dims.append(d)
    assert dims[:25] == original["dimensions"]
    return dims


def det(rows):
    return sum(
        parity(p) * prod(rows[i][j] for i, j in enumerate(p))
        for p in permutations(range(3))
    )


def decomposed(a, b):
    # Cubes of seven linear forms, the first three axial.
    points = [(1, 0, 0), (0, 1, 0), (0, 0, 1)] + [
        (1, i, j) for i, j in product((1, -1), repeat=2)
    ]
    coefficients = [a] * 3 + [Q(i * j * b, 4) for _, i, j in points[3:]]
    S = (
        sum(
            prod(coefficients[i] for i in sel)
            * prod(det([points[j] for j in sel if j != i]) for i in sel)
            for sel in combinations(range(7), 4)
        )
        * 24
    )
    assert S == 24 * (b**4 - a**3 * b)
    # Hesse Hessian derivative decomposes into two scalar lines,
    # one trace-zero block and two three-cycles. The factor 72 is common.
    c = [b * b, a * a, -2 * a * b]
    T = 72**3 * (
        2 * (-3 * b * b) ** 3
        + 6
        * sum(
            prod(c[i] for i in tup)
            for tup in product(range(3), repeat=3)
            if sum(tup) % 3 == 0
        )
    )
    assert T == 6 * 72**3 * (a**6 - 20 * a**3 * b**3 - 8 * b**6)
    return [a, b, int(S), T]


# Ordered exterior products by disjoint bit masks.
def sign(x, y):
    if x & y:
        return 0
    count = 0
    while x:
        i = x & -x
        count += (y & (i - 1)).bit_count()
        x -= i
    return (-1) ** count


def multiply(A, B):
    out = defaultdict(int)
    byrow = defaultdict(list)
    for (j, k, y), b in B.items():
        byrow[j].append((k, y, b))
    for (i, j, x), a in A.items():
        for k, y, b in byrow[j]:
            if not x & y:
                out[i, k, x | y] += a * b * sign(x, y)
    return {k: v for k, v in out.items() if v}


def trace(X, Y, r, N):
    W = defaultdict(int, multiply(X, Y))
    for k, c in multiply(Y, X).items():
        W[k] -= c
    V = {(i, i, 0): 1 for i in range(N)}
    for _ in range(r):
        V = multiply(V, W)
    return sum(V.get((i, i, (1 << (2 * r)) - 1), 0) for i in range(N))


def even(r):
    m = r - 1
    # Exterior order a,b,x1,y1,...,xm,ym
    X = {(0, i, 1 << (2 * i)): 1 for i in range(1, m + 1)}
    X[1, 0, 1] = 1
    Y = {(i, 0, 1 << (2 * i + 1)): 1 for i in range(1, m + 1)}
    Y[0, 1, 2] = 1
    t = trace(X, Y, r, r)
    assert t == r * r * factorial(r - 2)
    if r == 4:
        order = [2, 4, 6, 0, 1, 3, 5, 7]
        assert t * parity(order) == original["ghost"]["trace"] == -32
    return [r, t, t * factorial(r)]


def triple():
    # X and Y in the basis e01,e10,diag(1,-1), consecutive exterior triples.
    X = {(0, 1, 1): 1, (1, 0, 2): 1, (0, 0, 4): 1, (1, 1, 4): -1}
    Y = {(i, j, g << 3): c for (i, j, g), c in X.items()}
    top = trace(X, Y, 3, 2)
    assert abs(top) == 24

    # Exterior order bar_11,psi_11,bar_12,psi_12,bar_21,psi_21,bar_22,psi_22.
    def meson(a, b):
        out = {}
        for i in range(2):
            x = 1 << (4 * b + 2 * i)
            y = 1 << (4 * a + 2 * i + 1)
            out[0, 0, x | y] = sign(x, y)
        return out

    addresses = [(0, 0), (0, 1), (1, 0)]
    total = defaultdict(int)
    for p in permutations(range(3)):
        m = {(0, 0, 0): parity(p)}
        for i in range(3):
            m = multiply(m, meson(addresses[p[i]][0], addresses[p[(i + 1) % 3]][1]))
        for k, v in m.items():
            total[k] += v
    assert total[0, 0, 63] == -9
    return dict(ghost=top, endpoint=total[0, 0, 63], joint=top * total[0, 0, 63])


def rank_three():
    # Three equal quartic inputs, two loops and eight tangent ghost jets.
    X = {(i, j, 1 << k): 1 for k, (i, j) in enumerate([(0, 1), (0, 2), (1, 0), (1, 2)])}
    Y = {
        (i, j, 1 << (k + 4)): 1
        for k, (i, j) in enumerate([(0, 1), (1, 0), (2, 0), (2, 1)])
    }
    t = trace(X, Y, 4, 3)
    assert t == -44
    f = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    p = sum(det(triple) ** 4 for triple in product(f, repeat=3))
    assert p == 6
    return dict(ghost=t, normal=p, paired=t * p * factorial(3))


def bounds():
    # Let a be the number of negative ghost degrees in D3 letters.
    # Let b be the total derivative count contributed by these and by scalars.
    result = []
    for n in range(1, 5):
        m = n * n
        tests = 0
        for d in range(1, 2 * m + 2):
            for g0 in range(m + 1):
                # q=r-t and a enter only through q+a.
                for qa in range(g0 + 1):
                    other = 2 * d + qa - g0
                    if other < 0:
                        continue
                    # At most 2m of the remaining ghosts are at order 1.
                    above = max(0, other - 2 * m)
                    if other + above > 2 * d:
                        continue
                    assert d <= 2 * m - qa
                    if g0 == 0:
                        assert qa == 0 and other == 2 * d and d <= m
                    tests += 1
        result.append([n, tests])
    return result


def main():
    for k, N, n, r in original["endpoints"]:
        m = k * N
        assert n == m * (m + 1) * (2 * m + 1) // 6 and r == m
    print(
        json.dumps(
            dict(
                sizes=len(original["endpoints"]),
                dimensions=dimensions(40),
                normal=[
                    decomposed(a, b)
                    for a, b in [(1, 0), (0, 1), (1, 1), (1, 2), (-2, 3)]
                ],
                even=[even(r) for r in range(2, 14, 2)],
                triple=triple(),
                rank_three=rank_three(),
                bounds=bounds(),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
