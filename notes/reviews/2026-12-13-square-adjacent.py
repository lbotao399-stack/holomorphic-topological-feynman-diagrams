"""Graph 3 from reversed transverse integration and global coefficient solves."""

from functools import cache
from importlib import import_module
from math import comb, factorial, prod
from flint import fmpq as Q, fmpq_mat as M
import json

opp = import_module("2026-12-13-square-opposite")
x = opp.x


@cache
def moment(q, i, j, D, k):
    m = (q - 3) // 2
    nrange = range(1, m + 1)
    basis = [(1 - 2 * n) * x ** (m - n) * (1 + x) ** (m + 1) for n in nrange]
    basis.extend(x**m * (1 + (1 - 2 * n) * x) * (1 + x) ** (m - n) for n in nrange)
    basis.append(x**m * (1 + x) ** m)
    target = sum(
        (-1) ** (j - a)
        * comb(j, a)
        * D ** (2 * m - 1 - 2 * (i + a))
        * x ** (i + a)
        * (1 + x) ** (m - i)
        for a in range(j + 1)
    )
    v = opp.linear(basis, target, 2 * m + 1)
    scale = Q(2 ** (i + 2) * factorial(i), prod(q - 2 * n for n in range(1, i + 2))) * (
        (1 + D**2) / k
    ) ** (i - j)
    lower = sum(
        v[n - 1] * D ** (1 - 2 * n) + v[m + n - 1] * D / (1 + D**2) ** n for n in nrange
    )
    return -scale * lower, scale * v[-1]


@cache
def inner(r, h, s, t, U, V, Z, W):
    L = U * V
    A = L + (Z + W + Z * W - L) * x
    B = L + (U + V) * x
    C = Z * W + (Z + W) * x
    numer = x**r * (1 - x) ** h * B ** max(0, s) * C ** max(0, t)
    denom = A * B ** max(0, -s) * C ** max(0, -t)
    pol, rem = divmod(numer, denom)
    out = [sum(c / Q(j + 1) for j, c in enumerate(pol)), Q(0), Q(0), Q(0)]
    poles = [(1, A, 1)] + [
        (col, F, d) for col, F, p in [(2, B, s), (3, C, t)] for d in range(1, 1 - p)
    ]
    vals = opp.linear([denom // (F**d) for _, F, d in poles], rem, len(poles))
    for (col, F, d), v in zip(poles, vals):
        v /= F[1]
        if d == 1:
            out[col] += v
        else:
            out[0] += v * (F(1) ** (1 - d) - F(0) ** (1 - d)) / (1 - d)
    return out


def coefficient(q, terms, D, k, U, V):
    Z, W = k - 1, (1 + D**2) / k - 1
    m = (q - 3) // 2
    v = [Q(0)] * 8
    for (a, b, i, j, e, f, g, h), p in terms:
        scale = p * U ** (m - b) * V ** (m - a) * (W - U) ** f * (Z - V) ** g
        L = inner(
            m + 1 - e,
            m + 1 - h,
            a + b + e - 2 * m - 1,
            2 * m - a - b - e - f - g,
            U,
            V,
            Z,
            W,
        )
        for z, B in enumerate(moment(q, i, j, D, k)):
            for l, value in enumerate(L):
                v[4 * z + l] += B * value * scale
    return [str(t / (1179648 * k)) for t in v]


def jac(U, V, Z, W, j, D, X, H, Y):
    M0 = opp.jac([Z, W, j])
    u, v, w = U / M0, V / M0, j / M0
    N = u * v + w * (u + v)
    cols = [v, u, w]
    grad = [v + w, u + w, u + v]
    J = M(
        [
            [(grad[b] * val - N * int(b == [1, 0, 2][a])) / val**2 for b in range(3)]
            for a, val in enumerate(cols)
        ]
    )
    assert J.det() == -(N**3) / (u * v * w) ** 2
    c, d = Q(3, 2), Q(5, 7)
    vals = N / v, N / u, c, d, N / w, (W - U) / M0, (Z - V) / M0, 1 / (1 - j)

    def at(F):
        return sum(
            int(p) * prod(t ** int(n) for t, n in zip(vals, a)) for a, p in F.terms()
        )

    L = (vals[0] + vals[1] + vals[4]) / M0 / (1 - j)
    assert at(H) == L * D**2
    assert at(X) == ((1 - j) * U * V + j * D**2) / M0 / j / (1 - j)
    assert at(Y) == L * (1 + (1 + Z) * c + (1 + W) * d + D**2 * c * d)


def check():
    data = json.loads((opp.BASE / "square-adjacent/check.json").read_text())
    key, X, H, Y, channels, rows = list(opp.resistance.cores())[3]
    checks = []
    for F, q in channels:
        terms = [(tuple(map(int, a)), int(p)) for a, p in F.terms()]
        assert len(terms) == {7: 535, 9: 3365}[q]
        for record in data["channels"][str(q)]["examples"]:
            D, k, u, v = map(Q, record["point"])
            Z, W = k - 1, (1 + D**2) / k - 1
            U, V = u * W, v * Z
            for j in (Q(3, 8), Q(4, 9)):
                jac(U, V, Z, W, j, D, X, H, Y)
            ans = coefficient(q, terms, D, k, U, V)
            dual = coefficient(q, terms, D, W + 1, V, U)
            assert (
                ans == record["coefficients"] == [str(Q(t) * (W + 1) / k) for t in dual]
            )
            checks.append(dict(q=q, point=record["point"], coefficients=ans))
    return dict(
        samples=checks,
        reversed=moment.cache_info().currsize,
        divisions=inner.cache_info().currsize,
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=1))
