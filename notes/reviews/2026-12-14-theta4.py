from flint import fmpq_mpoly_ctx, fmpq as q
from math import factorial, prod
from itertools import product

C = fmpq_mpoly_ctx.get(("r", "s", "a", "b", "c", "X", "Y", "Z"))
r, s, *x = C.gens()
w = x[:3]
t = x[3:]


def avg(p, g):
    v = q(0)
    for (i, j, a, b, c, A, B, D), u in p.to_dict().items():
        if g == 113:
            rr = q(1, (i + 1) * (i + j + 2))
            z = (2 + a - A, 2 + b - B, c - D)
        else:
            rr = q(1, (i + 1) * (j + 1))
            z = (2 + a - A, 1 + b - B, 1 + c - D)
        assert min(z) >= 0
        v += u * rr * q(prod(map(factorial, z)), 16 * factorial(2 + sum(z)))
    return v


def evaluate(c, i, j, g):
    d = [q(1, 2) - r, q(1, 2) - s]
    Z = [-2 * d[0], -2 * d[1], q(2)]

    def phi(i, j):
        if g == 113:
            return [
                w[2] * Z[j] / 2,
                [[q(1, 2), 1, 0], [0, q(1, 2), 0]][i][j] - [r, s, 0][j],
            ]
        return [w[1 + i] * Z[j] / 2, d[i] * int(i == j)]

    den = [2 * t[1] * r * (1 - r), 2 * t[2] * s * (1 - s)]
    X = phi(0, i)
    Y = phi(1, j)
    f, h = sum(X), sum(Y)
    p = 2 * Z[c] * f * h
    N = 5 * p + 2 * Z[c] * (X[0] * h + Y[0] * f)
    if g == 113:
        return avg(-(2 * (t[0] + t[1]) * N + 4 * (t[0] ** 2 + t[1] ** 2) * p) / 3, 113)

    def insertion(m, k):
        B = [w[1 + m] * den[a] * int(a == k) / 2 for a in range(2)]
        B[m] += den[m] * int(m == k) / 2 - d[m] * Z[k]
        return (*B, -d[m] * den[1 - m] * int((1 - m) == k))

    f1, f2, f12 = insertion(0, i)
    h1, h2, h12 = insertion(1, j)
    mixed = Z[c] * (f12 * h + f1 * h2 + f2 * h1 + f * h12)
    mixed += den[0] * int(c == 0) * (f2 * h + f * h2) + den[1] * int(c == 1) * (
        f1 * h + f * h1
    )
    return avg((2 * t[0] * N + 4 * t[0] ** 2 * p) / 3 - 2 * mixed, 122)


from itertools import combinations
import json


def colours():
    E = list(combinations(range(8), 2))
    f = {}
    for i, j, k in combinations(range(8), 3):
        a, b, c = map(E.index, ((i, j), (j, k), (i, k)))
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            f[x, y, z] = -2
            f[x, z, y] = 2
    data = [(i, j, c) for (n, i, j), c in f.items() if n == 0]
    v = w = 0
    for i, j, c in data:
        for m, n, d in data:
            for a in range(28):
                w += c * d * f.get((a, i, m), 0) * f.get((a, j, n), 0)
                if j == m:
                    v += (
                        c
                        * d
                        * sum(
                            f.get((a, b, i), 0) * f.get((a, b, n), 0) for b in range(28)
                        )
                    )
    disk = -sum(x * x for x in f.values()) // 8
    assert (v, w, disk) == (-2304, 1152, -168)
    return (v, w, disk)


def checks():
    v, w, disk = colours()
    e = q(v, 64) * q(-1, 24) + q(w, 64) * q(1, 48)
    assert -e / 4 == q(-15, 32)
    result = {}
    for c, i, j in product(range(3), repeat=3):
        if [c, i, j].count(2) % 2:
            a = evaluate(c, i, j, 113)
            b = evaluate(c, i, j, 122)
            result[f"{c+1}{i+1}{j+1}"] = [str(a), str(b), str(-disk * (a + b) / 4)]
    assert [
        q(result[z][2]) * 4320 / 7 for z in ("123", "132", "231", "213", "321", "312")
    ] == [16, -8, 16, -8, 124, -29]
    assert sum(bool(q(z[2])) for z in result.values()) == 6
    assert -(q(result["321"][2]) + q(result["312"][2])) / 3 == q(-133, 2592)
    return dict(raw_colours=[v, w, disk], gauge=str(-e / 4), disks=result)


if __name__ == "__main__":
    print(json.dumps(checks(), indent=1))
