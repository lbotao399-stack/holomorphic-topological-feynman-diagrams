"""Integer orientations, direct Wick moments and ordered resistance checks."""

from math import comb, prod, factorial
from functools import lru_cache
from flint import fmpz_mat, fmpq_mat, fmpq as R
import json


def geometry(n, t):
    m = n - 1
    v = 2 * m
    E = 3 * n - 1
    edges = []
    K = []
    for i in range(n):
        ki = [int(j == i) for j in range(n)]
        edges.extend(
            [
                (2 * (i - 1) + j if i else v + j, 2 * i + j if i < m else v + j + 2)
                for j in (0, 1)
            ]
        )
        K.extend([ki + [1], [-x for x in ki] + [0]])
        if i < m:
            edges.append((2 * i, 2 * i + 1))
            K.append([int(j == i) - int(j == i + 1) for j in range(n)] + [0])
    flags = [
        k
        for i in [v, v + 1, v + 2, v + 3] + list(range(v))
        for k, a in enumerate(sum(edges, ()))
        if a == i
    ]
    eps = (-1) ** sum(x > y for i, x in enumerate(flags) for y in flags[i + 1 :])
    assert eps == -1
    signs = []
    for j, slots in enumerate(([v, v + 1], [v + 2, v + 3], [])):
        rows = list(slots) + list(range(v))
        D = [[int(u == i) - int(r == i) for i in rows] for u, r in edges]
        select = (
            [3 * i for i in range(1, n)]
            if j == 0
            else (
                [3 * i for i in range(m)]
                if j == 1
                else sorted([3 * i for i in range(n)] + [1])
            )
        )
        cy = [k[1:n] if j == 0 else k[: n - 1] if j == 1 else k for k in K]
        assert (fmpz_mat(cy).transpose() * fmpz_mat(D)).is_zero()
        wt = int(fmpz_mat([cy[i] for i in select]).det())
        residual = int(
            fmpz_mat([row for i, row in enumerate(D) if i not in select]).det()
        )
        sh = (-1) ** (sum(select) + comb(len(select), 2))
        signs.append((sh, residual, wt))
    assert signs == [((-1) ** m, 1, 1), (1, 1, 1), ((-1) ** m, 1, (-1) ** m)]
    sign = eps * (-1) ** (E + comb(E, 2) + 1 + comb(n, 2) + n)
    assert sign == 1
    C = fmpz_mat(K).transpose()
    gram = C * fmpz_mat([[a * t[i] for a in row] for i, row in enumerate(K)])
    Q = fmpz_mat([row[:-1] for row in gram.tolist()[:-1]])
    H = Q.inv()
    h = H.tolist()
    b = t[2::3]
    assert h[0][-1] * Q.det() == prod(b)
    assert all(
        h[i][j] * h[j][k] == h[j][j] * h[i][k]
        for i in range(n)
        for j in range(i, n)
        for k in range(j, n)
    )
    real = [t[3 * i] for i in range(n)]
    pairs = [t[3 * i] + t[3 * i + 1] for i in range(n)]
    X = [h[i][i + 1] / h[i + 1][i + 1] for i in range(m)]
    Y = [h[i][i + 1] / h[i][i] for i in range(m)]
    p = [u * (1 - w) / (1 - u * w) for u, w in zip(X, Y)] + [0]
    q = [0] + [w * (1 - u) / (1 - u * w) for u, w in zip(X, Y)]
    d = [1 - p[i] - q[i] for i in range(n)]
    assert all(d[i] == h[i][i] * pairs[i] for i in range(n))
    xx = [z / (1 - z) for i in range(m) for z in [p[i], q[i + 1]]]
    assert prod(xx) == h[0][-1] ** 2 / (h[0][0] * h[-1][-1])
    assert all(0 < u * w < 1 for u, w in zip(xx, xx[1:]))
    original = (C.transpose() * gram.inv()).tolist()
    current = [row[-1] * gram.det() / Q.det() for row in original]
    assert (
        sum(R(real[i], pairs[i]) * d[i] * prod(X[:i]) for i in range(n)) == current[1]
    )
    assert (
        sum(R(real[i], pairs[i]) * d[i] * prod(Y[i:]) for i in range(n)) == current[-1]
    )
    # Ordinary Jacobian to inverse diagonal and first off-diagonal by dH=-H dQ H
    slots = [(i, i) for i in range(n)] + [(i, i + 1) for i in range(m)]
    jac = fmpq_mat(
        [
            [h[i][u] * h[w][j] + (h[i][w] * h[u][j] if u != w else 0) for u, w in slots]
            for i, j in slots
        ]
    ).det()
    den = prod((h[i][i] * h[i + 1][i + 1] - h[i][i + 1] ** 2) ** 3 for i in range(m))
    assert jac * prod(h[i][i] ** 2 for i in range(1, m)) == den
    return h, b, C, gram, Q, edges


# Taylor series in the rotation increment. Divide out the constant exponential.
def rotation(n, c, s, f, L, M):
    derivative = {(1, 0): R(1)}
    for _ in range(n - 1):
        tmp = {}
        for (i, j), v in derivative.items():
            for a, k in [
                (i * v, (i - 1, j + 1)),
                (-j * v, (i + 1, j - 1)),
                (2 * f * L * M * v, (i + 1, j)),
            ]:
                if a:
                    tmp[k] = tmp.get(k, 0) + a
        derivative = tmp
    return sum(w * s**i * c**j for (i, j), w in derivative.items())


def wick(h, b, c, s, L, M):
    n = len(h)

    # Variables in interleaved order (A_1,B_1,A_2,B_2,...).
    def mu(i):
        return h[i // 2][0] * L if i % 2 == 0 else h[i // 2][-1] * M

    def cov(i, j):
        return h[i // 2][j // 2] * (c if (i + j) % 2 else -1) / (2 * s * s)

    @lru_cache(None)
    def pair(x):
        if not x:
            return R(1)
        i = x[0]
        return mu(i) * pair(x[1:]) + sum(
            cov(i, j) * pair(x[1:k] + x[k + 1 :]) for k, j in enumerate(x) if k
        )

    value = 0
    for mask in range(1 << (n - 2)):
        x = [1, 2 * n - 2]
        for i in range(n - 2):
            j = (mask >> i) & 1
            x.extend([2 * i + 2 + j, 2 * i + 5 - j])
        value += (-1) ** mask.bit_count() * pair(tuple(sorted(x)))
    f = h[0][-1]
    expected = (
        f * rotation(n, c, s, f, L, M) / ((2 * s) ** (n - 2) * 2 * s * s * prod(b[1:]))
    )
    assert expected == value
    return pair, value


def determinant_check(h, b, C, gram, Q, edges, c, s, L, M):
    n = len(h)
    m = n - 1
    v = 2 * m
    E = 3 * n - 1
    pair, value = wick(h, b, c, s, L, M)
    # Explicit exterior polynomial in A,B variables. At each vertex choose a
    # neighbouring row of the tridiagonal matrix, before Wick contractions.
    spectral = C.transpose() * gram.inv()
    K = C.tolist()[:-1]
    from itertools import product as words

    rows = list(range(1, n)) + list(range(m))
    answer = 0
    count = 0
    for choices in words(*[range(max(0, i - 1), min(n, i + 2)) for i in rows]):
        mat = [[K[i][a] * K[j][a] for a in range(E)] for i, j in zip(rows, choices)]
        mat.extend([[spectral[a, n] * C[i, a] for a in range(E)] for i in range(n + 1)])
        term = fmpq_mat(mat).det()
        if term:
            count += 1
            answer += term * pair(
                tuple(sorted(2 * u + int(i >= m) for i, u in enumerate(choices)))
            )
    result = (
        value
        * (-1) ** (comb(n, 2) + 1 + n)
        * (R(int(Q.det()), int(gram.det()))) ** n
        / b[0]
    )
    assert result == answer
    # Full 3E rows versus cycle rows at a generic integral substitution.
    x = [(i**2 + 11 * i + 7) % 29 for i in range(E)]
    y = [(2 * i**2 + 3 * i + 5) % 31 for i in range(E)]
    z = [(3 * i**3 + 2 * i + 1) % 37 for i in range(E)]
    full = []
    for e, (p, q) in enumerate(edges):
        for f in range(3):
            full.append(
                [int(j == e) * [x, y, z][f][e] for j in range(E)]
                + [
                    int(f == j // 2) * (int(p == v + j) - int(q == v + j))
                    for j in range(4)
                ]
                + [
                    int(f == j) * (int(p == l) - int(q == l))
                    for l in range(v)
                    for j in range(3)
                ]
            )
    reduced = []
    for lo, hi, r in [(1, n, x), (0, m, y), (0, n + 1, z)]:
        reduced.extend([[C[i, j] * r[j] for j in range(E)] for i in range(lo, hi)])
    det = int(fmpz_mat(full).det())
    assert det != 0 and det == (-1) ** comb(E, 2) * int(fmpz_mat(reduced).det())
    return dict(n=n, terms=count, wick=str(answer), oriented_determinant=det)


def main():
    values = []
    geometry_count = wick_count = 0
    for n in range(2, 14):
        for k in range(1, 4):
            t = [1 + ((i + 3) * (i + k + 1) + 7 * i * i) % 23 for i in range(3 * n - 1)]
            g = geometry(n, t)
            geometry_count += 1
            for a, z, r in [(0, 1, 1), (3, 4, 5), (-5, 12, 13)]:
                for sigma in [-1, 1]:
                    if n <= 7:
                        u = wick(*g[:2], R(a, r), R(z, r), -k, sigma * (k + 3))[1]
                        wick_count += 1
                    if n <= 5 and k == 1 and a == 3 and sigma == 1:
                        values.append(
                            determinant_check(*g, R(a, r), R(z, r), -k, sigma * (k + 3))
                        )
    print(
        json.dumps(
            dict(
                geometry=geometry_count,
                ordered_gap_moments=wick_count,
                determinants=values,
            ),
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
