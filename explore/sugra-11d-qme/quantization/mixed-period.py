"""Independent radial-moment replay by two Lagrange inversions."""

from fractions import Fraction as F
from itertools import pairwise
from math import comb


def power(p, dp, alpha, n):
    """Coefficients of (p + eps*dp)^alpha through degree n, eps^2=0."""
    assert p[0] == 1 and dp[0] == 0
    q, dq = [F(1)], [F(0)]
    for i in range(1, n + 1):
        v = dv = F(0)
        for j in range(1, i + 1):
            c = ((alpha + 1) * j - i) / F(i)
            v += c * p[j] * q[i - j]
            dv += c * (p[j] * dq[i - j] + dp[j] * q[i - j])
        q.append(v)
        dq.append(dv)
    return q, dq


def g(n):
    return F(comb(2 * n, n), 4**n)


def residue(N, d):
    E = (N - 2) * d // 2 + N + 1
    da = comb(E, 2)
    p = [F(comb(d, j), comb(d, 2)) for j in range(2, 2 * N + 1)]
    dp = [comb(E, j + 2) - da * v for j, v in enumerate(p)]
    period, dperiod = [], []
    for i in range(N):
        L, dL = power(p, dp, -i - F(1, 2), 2 * i)
        period.append(g(i) * L[-1] / (i + 1))
        dperiod.append(g(i) * (dL[-1] - i * da * L[-1]) / (i + 1))
    R, dR = power(period, dperiod, -N, N - 1)
    return (dR[-1] + (1 + N // 2) * da * R[-1]) / N


def f(j):
    assert j >= 3
    return F(2 * (-1) ** (j - 3), j * (j - 1) * (j - 2))


def variation(N):
    product = F(1, 2 * N + 2) - f(2 * N + 2) - (2 * N - 1) * f(2 * N + 1)
    separate = sum(
        f(2 * j) * g(j) * comb(2 * N - 1, 2 * (N + 1 - j)) * g(N + 1 - j)
        for j in range(2, N + 1)
    )
    return g(N) * F(N - 4, 4 * N) + (N + 1) * (separate - g(N + 1) * product)


for N in range(2, 13, 2):
    values = [residue(N, d) for d in range(2, 2 * N + 5)]
    assert values[0] == 0
    derivative = F(0)
    diff = values
    for i in range(1, 2 * N + 2):
        diff = [b - a for a, b in pairwise(diff)]
        derivative += (-1) ** (i - 1) * diff[0] / i
    assert not any(diff)
    assert derivative == variation(N)
    assert derivative / g(N) < -F(N**2 + 2 * N + 2, 4 * N * (N + 1))
    assert values[1]
    print("T", N - 1, "derivative", derivative, "d=3", values[1])
