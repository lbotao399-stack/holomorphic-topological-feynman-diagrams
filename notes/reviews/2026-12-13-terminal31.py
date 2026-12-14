"""Mellin evaluation of both terminal integrands in terminal31.json."""

import json
from pathlib import Path
from flint import fmpq as Q, fmpq_poly as Pol

L = Pol([0, 1])
from math import comb, factorial, prod


def harm(n):
    return sum(Q(1, k) for k in range(1, n + 1))


def shift(k, r):
    if k < 0:
        return -sum(Q(2, 2 * i + 1) ** r for i in range(k, 0))
    return sum(Q(2, 2 * i + 1) ** r for i in range(k))


def gam(k):
    if k < 0:
        return 1 / prod(Q(2 * i + 1, 2) for i in range(k, 0))
    return prod(Q(2 * i + 1, 2) for i in range(k))


def compute(R):
    # linear form coefficients 1, log2, pi^2, pole
    A, B, C, D = map(Q, [0] * 4)
    for a, b, l, k, P in R:
        if k == "T":
            assert any(
                (a, b, l) == (t, u, h) and z == "P" and -2 * w == P
                for t, u, h, z, w in R
            )
            continue
        if a % 2 == 0:
            assert k == "P"
            W = (P * L ** (a // 2))(1 - L)
            for i, x in enumerate(W):
                q = -b // 2 - i - 1
                assert q >= 1
                if l:
                    A += x * (Q(4**q, comb(2 * q, q)) - 1) / q**2
                    D -= x / q
            continue
        for i, x in enumerate(P):
            u = (a + 1) // 2 + i
            if k == "P":
                M = -b // 2 - 1
                fac = (
                    x
                    * (-1) ** M
                    * prod(Q(2 * (u - j) + 1, 2) for j in range(1, M + 1))
                    / factorial(M)
                )
                delta = harm(M) - shift(u - M, 1)
                if l:
                    A += fac * shift(u - M, 2)
                    C -= fac / 2
                    fac *= shift(u, 1) - shift(u - M, 1)
                A += fac * delta
                B += 2 * fac
                D += fac
            else:
                v = (b + 1) // 2
                fac = x * gam(u) * gam(v)
                if u + v + 1 <= 0:
                    if l:
                        A += fac * (-1) ** (-u - v - 1) * factorial(-u - v - 1)
                else:
                    fac /= factorial(u + v)
                    if l:
                        A += fac * (shift(u, 1) - harm(u + v))
                        B -= 2 * fac
                    else:
                        A += fac
    return A, B, C, D


if __name__ == "__main__":
    src = (
        Path(__file__).resolve().parents[2]
        / "explore/five-d-cs-costello/order-six/planar/triangle/terminal31.json"
    )
    cases = json.loads(src.read_bytes())
    for name in ("bare", "S2"):
        data = cases[name]
        rows = [
            (a, b, l, k, Pol(list(map(Q, v))))
            for a, b, l, k, v in data["last_integrand"]
        ]
        assert all(l in (0, 1) and (k == "R") == (b % 2 == 1) for a, b, l, k, v in rows)
        result = compute(rows)
        assert result[1] == result[3] == 0
        assert list(map(str, result[:3])) == data["one_log2_pi2"]
        print(name, *result)
