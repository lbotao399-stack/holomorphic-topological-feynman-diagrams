"""Independent verification via full divergence-free polynomial jets."""

from flint import fmpq_mat, fmpq, fmpz_mat
from math import comb, factorial
from functools import cache
from hashlib import sha256
import json


@cache
def degree(m):
    return tuple((i, j, m - i - j) for i in range(m + 1) for j in range(m - i + 1))


def pure(m, l):
    a, b, c = l
    return {
        d: comb(m, d[0]) * comb(m - d[0], d[1]) * a ** d[0] * b ** d[1] * c ** d[2]
        for d in degree(m)
    }


def matrix(m):
    rows = []
    choices = []
    for i, j, _ in degree(m + 1):
        l = (1, i, j)
        p = pure(m, l)
        for v in ((-i, 1, 0), (-j, 0, 1)):
            rows.append([d * p[t] for d in v for t in degree(m)])
            choices.append((l, v))
    return fmpz_mat(rows).transpose(), choices


def add(*ps):
    r = {}
    for p in ps:
        for t, v in p.items():
            r[t] = r.get(t, 0) + v
    return {t: v for t, v in r.items() if v}


def scale(p, d):
    return {t: v * d for t, v in p.items() if v * d}


def mul(p, q, n):
    r = {}
    for i, a in p.items():
        for j, b in q.items():
            k = tuple(x + y for x, y in zip(i, j))
            if sum(k) <= n:
                r[k] = r.get(k, 0) + a * b
    return {t: v for t, v in r.items() if v}


def derivative(p, v):
    r = {}
    for i in range(3):
        if v[i]:
            for t, a in p.items():
                if t[i]:
                    k = t[:i] + (t[i] - 1,) + t[i + 1 :]
                    r[k] = r.get(k, 0) + a * t[i] * v[i]
    return r


def integrate(p):
    return {(i, j, k + 1): v / fmpq(k + 1) for (i, j, k), v in p.items()}


def shear(p, m, l, v, c, n):
    # Pull back by z -> z+c*l(z)^m v; the derivative lowers total degree by one.
    out = p
    for a in range(1, n // (m - 1) + 1):
        p = derivative(p, v)
        if not p:
            break
        out = add(out, scale(mul(p, pure(m * a, l), n), c**a / factorial(a)))
    return out


def target(n):
    # f=x+x²+y²+z². Inverse x=(sqrt(1+4(u-y²-z²))-1)/2.
    # Integrate (1+4(u-y²-z²))^(-1/2) in z at fixed u,y, then substitute.
    x, y, z = [{tuple(int(i == j) for j in range(3)): 1} for i in range(3)]
    unit = {(0, 0, 0): 1}
    f = add(x, mul(x, x, n), mul(y, y, n), mul(z, z, n))
    b = add(x, scale(mul(y, y, n), -1), scale(mul(z, z, n), -1))
    q = unit
    total = {}
    for k in range(n):
        total = add(total, scale(q, (-1) ** k * comb(2 * k, k)))
        q = mul(q, b, n)
    poly = integrate(total)
    powers = [unit]
    for i in range(n):
        powers.append(mul(powers[-1], f, n))
    g = add(*(mul(powers[i], {(0, j, k): v}, n) for (i, j, k), v in poly.items()))
    df = [derivative(f, v) for v in ((1, 0, 0), (0, 0, 1))]
    dg = [derivative(g, v) for v in ((1, 0, 0), (0, 0, 1))]
    assert add(mul(df[0], dg[1], n - 1), scale(mul(df[1], dg[0], n - 1), -1)) == unit
    return [x, y, z], [f, y, g]


def check(n):
    initial, goal = target(n)
    current = initial
    history = []
    for m in range(2, n + 1):
        M, choices = matrix(m)
        demand = [
            goal[i].get(t, 0) - current[i].get(t, 0)
            for i in range(3)
            for t in degree(m)
        ]
        system = fmpq_mat([r + [d] for r, d in zip(M.tolist(), demand)])
        rref, rank = system.rref()
        assert rank == M.rank()
        for row in rref.tolist()[:rank]:
            if row[-1]:
                i = next(i for i, x in enumerate(row) if x)
                l, v = choices[i]
                c = row[-1]
                history.append((m, l, v, c))
                current = [shear(p, m, l, v, c, n) for p in current]
        for a, b in zip(current, goal):
            assert {t: v for t, v in add(a, scale(b, -1)).items() if sum(t) <= m} == {}
    assert current == goal
    for m, l, v, c in reversed(history):
        current = [shear(p, m, l, v, -c, n) for p in current]
    assert current == initial
    rows = [(m, l, v, str(c)) for m, l, v, c in history]
    return dict(
        through=n,
        counts=[sum(m == i for m, _, _, _ in history) for i in range(2, n + 1)],
        digest=sha256(json.dumps(rows).encode()).hexdigest(),
    )


if __name__ == "__main__":
    ranks = []
    for m in range(2, 11):
        M, _ = matrix(m)
        r = M.rank()
        assert r == (m + 1) * (m + 3)
        ranks.append(dict(degree=m, coefficients=M.nrows(), shears=M.ncols(), rank=r))
    print(json.dumps(dict(ranks=ranks, full_jet=check(6)), indent=2))
