"""Affine double-disk kernel and exact polynomial moment tensors for open marks."""

import itertools as it
import json
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, prod

import sympy as s


def pair():
    r = s.Symbol("r")
    z, w = s.symbols("z w")
    nz = 1
    nw = 1 + w * r
    c = 1
    g = 1 + r * z
    D = nw - c * g
    A = nw**4 * s.Matrix([2 * nz * c, nz * nw + c * g, 2 * nw * g]) / D**3
    B = s.Matrix([2 * nw * g, nz * nw + c * g, 2 * nz * c]) / D**3
    vals = {z: 0, w: r}
    S = r**6 / nw.subs(w, r) ** 4 * s.Matrix.hstack(A, A.diff(z)).subs(vals)
    T = r**6 * s.Matrix.hstack(B, B.diff(w)).subs(vals)
    matrix = (S.T * s.diag(1, -2, 1) * T).applyfunc(s.cancel)
    assert matrix == s.Matrix([[-2 * r**4, 4 * r**3], [-4 * r**3, 4 * r**2]])
    halfdiv = s.Rational(1, 2 * 3) - s.Rational(2, 3 * 4)
    vector = s.Rational(1, 3 * 4) - s.Rational(2, 3 * 4 * 5)
    assert halfdiv == 0 and vector / 6 == s.Rational(1, 120)

    x, y = s.symbols("x y")
    f = x * x * y * y

    def moment(a):
        return sum(
            6 * coef * s.factorial(i) * s.factorial(j) / s.factorial(i + j + 3)
            for (i, j), coef in s.Poly(a, x, y).terms()
        )

    d = f * (1 - 4 * x) + x * (1 - x) * f.diff(x) - x * y * f.diff(y)
    assert s.expand(d - f * (3 - 8 * x)) == 0
    p, q = d.diff(x), d.diff(y)
    grad = x * (1 - x) * p * p + y * (1 - y) * q * q - 2 * x * y * p * q
    drift = f * (x * (1 - x) * p - x * y * q)
    assert moment(drift) == -moment(d * d)
    result = moment(grad + 4 * drift) / 120
    assert result == s.Rational(17, 1801800)
    return dict(
        matrix=[[str(a) for a in row] for row in matrix.tolist()],
        gradient=str(moment(grad)),
        square=str(moment(d * d)),
        marked=str(result),
    )


@lru_cache(None)
def mean(m, columns):
    # A column is the list of coefficients of x_0,...,x_{m-1}.
    # A product is integrated exactly on the unit simplex with probability mass.
    total = 0
    for terms in it.product(*[[(i, x) for i, x in enumerate(c) if x] for c in columns]):
        inds, weights = zip(*terms)
        total += prod(weights) * prod(factorial(inds.count(j)) for j in range(m))
    return F(total * factorial(m - 1), factorial(m - 1 + len(columns)))


def integrated(m, slots, orders):
    # Eliminate the last momentum. Compute directly from labelled line times
    # for each cyclic order. v_i uses the covariance on a polygon of length m.
    result = {}
    for indices in it.product(range(m - 1), repeat=len(slots)):
        partial = 0
        for order in orders:
            idx = {lab: order.index(lab) for lab in range(m)}
            vv = []
            for label, k in zip(slots, indices):
                p = [int(j == k) - int(j == m - 1) for j in order]
                q = [sum(p[j + 1 :]) for j in range(m)]
                i = idx[label]
                vv.append(tuple(p[i] + 2 * q[i] - 2 * q[j] for j in range(m)))
            if m == 4:
                partial += mean(m, tuple(sorted(vv))) / 2 ** len(vv)
            else:
                assert slots == (0, 1, 2)
                # d_i is the area derivative plus the derivative on its line.
                for label, k in zip(slots, indices):
                    i = idx[label]
                    others = [v for j, v in enumerate(vv) if j != label]
                    for h in range(m):
                        p = int(order[h] == k) - int(order[h] == m - 1)
                        if p:
                            factors = others + [
                                tuple(int(a == b) for a in range(m))
                                for b in [h, (h - 1) % m]
                            ]
                            partial += (
                                p
                                * (1 if i == h else -1)
                                * mean(m, tuple(sorted(factors)))
                                / 4
                            )
        result[indices] = partial / len(orders)
    return result


def check_four(slots):
    orders = [(0,) + p for p in it.permutations((1, 2, 3))]
    direct = integrated(4, slots, orders)
    for indices, actual in direct.items():
        expected = 0
        for sigma in it.permutations(slots):
            if any(i == j for i, j in zip(slots, sigma)):
                continue
            weight = (
                F(-1, 12)
                if len(slots) == 2
                else F(1, 144 if sigma[sigma[0]] == 0 else 720)
            )
            expected += weight * prod(
                int(j == k) - int(j == 3) for j, k in zip(sigma, indices)
            )
        assert actual == expected, (indices, expected, actual)
    return len(direct)


def triangle():
    arr = integrated(3, (0, 1, 2), [(0, 1, 2), (0, 2, 1)])
    # Tensor averaged over the two cyclic orders, against k0,k1 with k2 eliminated.
    return {"".join(map(str, k)): str(v) for k, v in arr.items()}


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                bubble=pair(),
                mixed_moments=check_four((0, 1)),
                four_disk_moments=check_four((0, 1, 2, 3)),
                three_disk_mean=triangle(),
            ),
            sort_keys=True,
            indent=2,
        )
    )
