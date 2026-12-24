"""Gluing the ordinary Laurent solutions in degrees one through three."""

from functools import cache
from itertools import product
from math import comb
from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np

seeds = run_path(str(Path(__file__).with_name("seeds.py")))
ss = seeds["ss"]
chars = seeds["chars"]
p = seeds["p"]
inv = seeds["inv"]
rank = seeds["rank"]
ker = seeds["ker"]
traces = seeds["traces"]
coords = seeds["coords"]
evalmat = seeds["evalmat"]
basis = seeds["basis"]
solve = seeds["solve"]
tris = seeds["tris"]


def samples(n, kind, last=3, degree=35):
    """Generic restriction rows on products of invariants and the Laurent coefficients."""
    rng = Random(142 + 7 * kind)
    if kind == 42:
        u = traces(4, n)
        S, M = coords(u)
        FF = evalmat(S, M)
        z = np.array([rng.randrange(1, p) for i in range(n)], dtype=np.int64)
        T = np.column_stack([u, z, -z % p])
        xx = np.zeros((n, 4, 4), dtype=np.int64)
        xx[:, 1] = 1
        xx[:, 2] = np.arange(4)
        xx[:, 0] = (
            -np.array([inv(int(k)) for k in u[:, 0]])[:, None]
            * (u[:, 1, None] + u[:, 2, None] * np.arange(4))
            % p
        )
        xx = (xx - xx.sum(axis=1, keepdims=True) * inv(4)) % p

        def raw(a, b):
            R = np.zeros((n, 4, 4), dtype=np.int64)
            for k in range(min(a + 1, 4)):
                R[:, k, :] = (
                    comb(a, k)
                    * pow(-inv(3), a - k, p)
                    * np.einsum("ni,nij->nj", u**b % p, xx**k % p)
                    % p
                )
            R[:, 0, :] = (
                R[:, 0, :] + pow(2 * inv(3), a, p) * (z**b % p + (-z) ** b % p)[:, None]
            ) % p
            return R

        @cache
        def vals(t):
            if len(t) == 1:
                return raw(*t[0])
            F = vals(t[:-1])
            G = raw(*t[-1])
            V = np.zeros_like(F)
            for r in range(4):
                V[:, r, :] = sum(F[:, i, :] * G[:, r - i, :] for i in range(r + 1)) % p
            return V

        def tagged(t):
            v = vals(t)
            return np.column_stack(
                [
                    np.einsum("ni,nwi->nw", v[:, i, :], M[i]) % p
                    for i in range(min(sum(k for k, _ in t) + 1, 4))
                ]
            )

        def test(v):
            H, R = solve(v, last)
            mats = [FF(d, v - 4) @ basis(v, d)[0] % p for d in range(4)]
            power = np.array([pow(int(y), 39 - v, p) for y in z])[:, None, None]
            for d in range(1, last + 1):
                M = np.concatenate(
                    [
                        (mats[i] @ R[d][H == i] % p).reshape(
                            n, 1 + int(i == 1 or i == 2), -1
                        )
                        for i in range(min(4, d + 1))
                    ],
                    axis=1,
                )
                yield (M * power % p).reshape(n * M.shape[1], -1)

        Y = [list(test(v)) for v in range(11, 40, 2)]
    else:
        U = traces(3, 2 * n)
        T = np.column_stack([U[:n], U[n:]])
        U, V = U[:n], U[n:]

        def pp(t):
            return (-np.sum(t**2 % p, axis=1) * inv(2) % p, np.prod(t, axis=1) % p)

        def tau(t):
            return (t[:, [1, 2, 0]] - t[:, [2, 0, 1]]) % p

        @cache
        def val(t, sw):
            u = (U, V)[sw]
            d, a, b = t
            g = (
                np.sum((u**2 % p) * tau(u), axis=1) % p
                if d
                else np.ones(n, dtype=np.int64)
            )
            x, y = pp(u)
            for _ in range(a):
                g = g * x % p
            for _ in range(b):
                g = g * y % p
            return g

        def tagged(t):
            A = np.zeros((n, 4), dtype=np.int64)
            A[:, 0] = 1
            for r, b in t:
                B = np.zeros_like(A)
                for i, u in enumerate([U, V]):
                    x = (2 * i - 1) * inv(2)
                    B[:, 0] = (B[:, 0] + pow(x, r, p) * np.sum(u**b % p, axis=1)) % p
                    B[:, 1 + i] = (
                        r * pow(x, r - 1, p) * np.sum((u**b % p) * tau(u), axis=1) % p
                    )
                Z = np.zeros_like(A)
                for i, j in product(range(4), repeat=2):
                    if i & j == 0:
                        Z[:, i + j] += A[:, i] * B[:, j]
                A = Z % p
            return A[:, : 3 if sum(k for k, _ in t) == 1 else 4]

        def test(v):
            L, R = tris(v, last)
            for d in range(1, last + 1):
                A = np.zeros((n, 3 if d == 1 else 4, len(L)), dtype=np.int64)
                for k, (a, b) in enumerate(L):
                    h = a[0] + b[0]
                    if h > d:
                        continue
                    for sw in range(2):
                        pos = (a, b)[sw][0] + 2 * (a, b)[1 - sw][0]
                        A[:, pos, k] += (
                            val(a, sw)
                            * val(b, 1 - sw)
                            * pp((U, V)[1 - sw])[1]
                            * (-1) ** (sw * (d - h))
                            % p
                        )
                yield A.reshape(-1, len(L)) @ R[d] % p

        Y = [list(test(v)) for v in range(6, 33, 2)]

    @cache
    def poly(g):
        if not g:
            return np.ones(n, dtype=np.int64)
        return np.sum(T ** g[0] % p, axis=1) * poly(g[1:]) % p

    @cache
    def pure(e):
        return np.array([poly(g) for g in ss["mons"](e, 6)]).T

    for d in range(1, last + 1):
        L = []
        for t in ss["tags"](6, d):
            S = tagged(t)
            Q = pure(degree - sum(k for _, k in t))
            L.append(
                ((S[:, :, None] * Q[:, None, :]) % p)
                .reshape(n * S.shape[1], -1)
                .astype(np.uint8)
            )
        A = np.column_stack(L)
        Z = np.column_stack([x[d - 1] for x in Y])
        if degree == 41:
            Z = Z * np.repeat(np.prod(T, axis=1) % p, len(Z) // n)[:, None] % p
        else:
            assert degree == 35
        yield A, Z


def dimensions():
    """Check divisibility by the six weights on the kernel of the 5+1 restriction."""
    for d, dim in enumerate((672, 1401, 2262), 1):
        assert dim == chars["fixed"](6, d, 35)
        a = rank(ss["samples"](6, d, {0: 110, 2: 190, 3: 140})(35))
        b = rank(ss["samples"](6, d, {1: 200})(41))
        n = chars["fixed"](6, d, 41)
        print("degree", d, "product and 5+1 ranks", a, b, "total", n, flush=True)
        assert a == dim and a + b == n


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    dimensions()
    eq = []
    for d, ((A, B), (C, D)) in enumerate(
        zip(samples(330, 42), samples(250, 33), strict=True), 1
    ):
        assert B.shape[1] == 294 and D.shape[1] == 240
        X = np.vstack([A, C])
        Z = np.zeros((len(X), 534), dtype=np.int64)
        Z[: len(B), :294] = B
        Z[len(B) :, 294:] = D
        N = ker(X.T.astype(np.int64))
        r = len(X) - N.shape[1]
        assert r == (622, 1107, 1444)[d - 1]
        R = N.T @ Z % p
        eq.append(R)
        gain = rank(np.vstack(eq))
        print(
            "degree",
            d,
            "rows columns rank",
            *X.shape,
            r,
            "conditions",
            rank(R),
            "cumulative",
            gain,
            flush=True,
        )
        assert gain == (192, 309, 335)[d - 1]
    print("split upper", 534 - gain, "plane upper", 3986 - gain)


if __name__ == "__main__":
    main()
