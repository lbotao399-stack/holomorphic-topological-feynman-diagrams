"""Two disjoint chains. Exact conditional Jacobi coefficients and signed moments."""

from functools import cache
from fractions import Fraction as F
from math import comb, factorial, prod
from pathlib import Path
import json
from flint import fmpq as Q, fmpq_mat as Mat
from simultaneous import frame, moment, rise, ROWS


def exact(x):
    return F(int(x.p), int(x.q))


def beta(a, b):
    return F(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


def average(shape, total, k):
    return F(rise(shape, k), rise(total, k))


def plus(values):
    pairs = list(values)
    return tuple(sum(x[i] for x in pairs) for i in (0, 1))


def scale(c, x):
    return (c * x[0], c * x[1])


def encode(pair):
    return list(map(str, pair))


@cache
def integral(u, v, w, d):
    """Euler integral with denominator (1-d t)^w, as a pair for 1, log(1-d)."""
    assert min(u, v, w) > 0 and 0 <= d < 1
    if not d:
        return beta(u, v), F(0)
    r = 1 - d
    a = b = F(0)
    for i in range(u):
        for j in range(v):
            f = (-1) ** i * comb(u - 1, i) * comb(v - 1, j) * (-r) ** (v - 1 - j)
            e = i + j - w + 1
            if e:
                a += f * (1 - r**e) / e
            else:
                b -= f
    return scale(d ** (1 - u - v), (a, b))


@cache
def polynomial(k, n, q):
    """Monic polynomial of degree k for Beta(n,q-n) by exact orthogonalization."""
    row = [F(0)] * k + [F(1)]
    for d in range(k):
        p = polynomial(d, n, q)
        c = inner(row, p, n, q) / inner(p, p, n, q)
        for i, x in enumerate(p):
            row[i] -= c * x
    return tuple(row)


def inner(a, b, n, q):
    return sum(
        x * y * average(n, q, i + j) for i, x in enumerate(a) for j, y in enumerate(b)
    )


def signed_eigen(k, n, q, u, v, d):
    c = (-d) ** k * average(n, v, k) * average(q - u, q - n, k)
    return scale(c, integral(v + k, q - v + k, u + k, d))


def check(n, H, L, M, d, N):
    q = n + H
    u = n + L - 1
    v = n + M - 1

    @cache
    def raw(i, j):
        # Direct omission monomials integrated with the total share of A first.
        c = average(n, u, i) * average(n, v, j)
        return plus(
            scale(
                c * comb(j, h) * (-d) ** h * average(u, q, i + h),
                integral(v + j, q - v + h, u + h, d),
            )
            for h in range(j + 1)
        )

    modes = []
    for m in range(N + 1):
        p = polynomial(m, n, q)
        norm = inner(p, p, n, q)
        assert norm == F(
            factorial(m) * rise(n, m) * rise(H, m), rise(q, 2 * m) * rise(q + m - 1, m)
        )
        val = signed_eigen(m, n, q, u, v, d)
        assert scale(1 / beta(v, q - v), val) == scale(
            1 / beta(u, q - u), signed_eigen(m, n, q, v, u, d)
        )
        for k in range(N + 1):
            t = polynomial(k, n, q)
            actual = plus(
                scale(x * y, raw(i, j))
                for i, x in enumerate(p)
                for j, y in enumerate(t)
            )
            assert actual == scale(norm * int(k == m), val)
        modes.append(encode(val))
    return dict(
        n=n,
        H=H,
        lengths=[L, M],
        delta=str(d),
        unnormalized_modes=modes,
        count=(N + 1) ** 2,
    )


def circuit(row):
    ed = row["edges"]
    e, f = [k for k, (i, j) in enumerate(ed) if i >= 8]
    assert ed[e] == [8, 9] and ed[f] == [10, 11]
    ends = [next(i for i, j in ed if j == w and i < 8) for w in range(8, 12)]
    p, r, s, t = ends
    assert len(set(ends)) == 4
    outside = [(i, j) for i, j in ed if j < 8]
    assert len(outside) == 10
    B = Mat([[int(k == i) - int(k == j) for k in range(7)] for i, j in outside])
    P = Mat(
        [[int(k == i) - int(k == j) for k in range(7)] for i, j in ((p, r), (s, t))]
    )
    lengths = [Q(2 * i + 5, i + 3) for i in range(10)]
    weighted = Mat([[x / y for x in line] for line, y in zip(B.tolist(), lengths)])
    R = P * (B.transpose() * weighted).inv() * P.transpose()
    u, v, c = R[0, 0], R[1, 1], R[0, 1]
    d = c * c / (u * v)
    assert 0 <= d < 1 and R.det() == u * v * (1 - d)
    J = None
    for k in (2, 5, 11):
        ext = iter(lengths)
        z = [next(ext) if j < 8 else Q(k + i + 4, k * k + i + 1) for i, j in ed]
        S = sum(z[i] for i, (a, b) in enumerate(ed) if b in (8, 9))
        T = sum(z[i] for i, (a, b) in enumerate(ed) if b in (10, 11))
        F1 = z[e] / S
        F2 = z[f] / T
        D = (S + u) * (T + v) - c * c
        eta = S * (T + v) / D
        w = T * u / (R.det() + T * u)
        h = d * w * (1 - w) / (1 - d * w)
        theta = w - eta * h
        Y, _, jac = frame(row, (e, f), z)
        assert Y[e, 0] == 1 - F1 * eta and Y[f, 1] == 1 - F2 * theta
        assert Y[e, 1] == F2 * c * T / D and Y[f, 0] == F1 * c * S / D
        assert Y[e, 1] * Y[f, 0] == F1 * F2 * eta * (1 - eta) * h
        # frame fixes time 15 and uses logarithmic differentials.
        trial = jac * D**8 / (z[e] ** 4 * z[f] ** 4 * prod(z))
        assert J is None or trial == J
        J = trial
    return dict(
        index=row["index"],
        terminals=ends,
        delta=str(d),
        density=str(J),
        mode1=encode(signed_eigen(1, 5, 8, 7, 7, exact(d))),
        mass=encode(signed_eigen(0, 5, 8, 7, 7, exact(d))),
    )


def ladder(N):
    modes = []
    for i in range(N + 1):
        p = polynomial(i, 3, 8)
        lam = (
            (-1) ** i * F(rise(8, 2 * i), rise(3, i) * rise(5, i)) * moment(0, 0, i, i)
        )
        assert lam == (-1) ** i * prod(
            average(a, a + b, i) for a, b in ((1, 4), (1, 5), (2, 4), (2, 5), (3, 4))
        )
        norm = inner(p, p, 3, 8)
        for j in range(N + 1):
            q = polynomial(j, 3, 8)
            assert sum(
                x * y * moment(a, b) for a, x in enumerate(p) for b, y in enumerate(q)
            ) == lam * norm * int(i == j)
        modes.append(str(lam))
    assert modes[1] == "-1/735"
    return modes


if __name__ == "__main__":
    indices = [
        c["index"]
        for c in json.loads(Path(__file__).with_name("simultaneous.json").read_text())[
            "charts"
        ]
    ]
    charts = [circuit(ROWS[i]) for i in indices]
    params = [
        (5, 3, 3, 3, F(0)),
        (5, 3, 3, 3, F(1, 3)),
        (4, 2, 1, 2, F(2, 5)),
        (2, 4, 4, 2, F(4, 5)),
        (3, 3, 1, 1, F(15, 16)),
        (6, 5, 3, 2, F(3, 8)),
    ]
    print(
        json.dumps(
            dict(
                charts=charts, checks=[check(*p, 7) for p in params], graph0=ladder(12)
            ),
            indent=1,
        )
    )
