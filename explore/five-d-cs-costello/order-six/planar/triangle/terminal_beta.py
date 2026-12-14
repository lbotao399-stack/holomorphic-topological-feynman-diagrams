"""Complete beta series on the edge placement. Test its physical coefficients."""

from fractions import Fraction as F
from math import lcm
import sys
import numpy as np
import json
from hashlib import sha256
from flint import fmpz_mpoly_ctx, fmpq as Q0
from terminal_edge import T as disk, beta, witness
from terminal_pair import mul, add, det

N = fmpz_mpoly_ctx.get(tuple("uvwxyzabcde"))


def numer(T, Q, R, Z, b, l, w, h, s, u, v, z):
    t = R * T
    q = R * Q
    d = 1 - b
    L = 1 - h
    X = Z * (1 - q)
    Y = (1 - t) * (1 - Z)
    E = X + Y
    G = 1 - q * Z
    D = 1 - w * (b * G + d * l * (1 - Z))
    e = l * w * (1 - Z)
    P = 1 - d * e
    M = b * Q + d * T * L
    B = 1 - d * h
    A = l * X * u + (1 - l) * E * z
    B1 = l * Y * v + (1 - l) * E * (1 - z)
    C = X * (1 - u) + Y * (1 - v)
    J = (1 - l) * z * (t * X * (1 - u) + (1 - t) * G * (1 - v)) + l * X * (
        1 - t
    ) * u * (1 - v)
    RN = D * A * C - w * (1 - Z) * (1 - e) * d * J * E
    W = (1 - s) * E + s * B1
    F0 = (
        (1 - e) * u * l * C * v * d * t * X * Y
        + b
        * A
        * B1
        * ((1 - w * G) * (1 - v) * Y + (1 - u) * (1 - w * G + w * d * E) * X)
        - b * l * w * (1 - u) * A * v * d * X * Y * E
    )
    F = L * (L - s * h * P) * F0 + b * h * (
        L * (W + s * B1) * RN + s * D * A * C * (L * B1 + h * P * W)
    )
    yn = (A, B1)
    vn = (t * X * u, (1 - t) * G * v)
    diff = add(yn, mul(-1, vn))
    Ym = add(mul(D, yn), mul(d * e, diff))
    Um = add(mul(D, ((E - q * Y) * u, q * Y * v)), mul(-b * w * q * (1 - Z), diff))
    Vm = add(mul(D, vn), mul(-b * w * G, diff))
    Z0 = (s * A, W)
    X0 = add(mul(L, Ym), mul(h * D, Z0))
    U0 = add(mul(b * Q, X0), mul(d * T * L, Um))
    V0 = add(mul(b, X0), mul(d * L, Vm))
    return (
        (E, D, M, B),
        J * F,
        [(1, 0), (0, 1), (0, 0), Z0, X0, U0, V0],
        [1, 1, 1, E, E * D, E * D * M, E * D * B],
    )


def moment(A, B):
    """Beta(A,B) divided by pi for paired half-odd arguments."""
    A = F(A)
    B = F(B)
    z = 1
    if A.denominator == B.denominator == 2:
        while A > 1:
            A -= 1
            z = z * A / (A + B)
        while B > 1:
            B -= 1
            z = z * B / (A + B)
    else:
        assert A.denominator == 1 or B.denominator == 1
        if B.denominator != 1:
            A, B = B, A
        while B > 1:
            B -= 1
            z = z * B / (A + B)
        z = z / A
    return z


def factors(sector, k, indices):
    """Powers shifted by a coefficient of the four simultaneous expansions."""
    assert sector in (0, 1) and k in (0, 1)
    assert len(indices) == 9 and min(indices) >= 0
    i, j, g, l, m, n, u, v, w = indices
    if not sector:
        assert n == 0
    powers = [
        (j if sector else i + v, u + n),
        (i + j + n, m),
        (j + m + n, i + g + l),
        (0, 0),
        (0, 0),
        (0, 0),
        (l, 0),
        (0, 0),
        (g + l + m + n, 0),
        (g + m + n + (u if sector else 0), l + v + w + (0 if sector else u)),
        (v + w, 0),
    ]
    mult = F(1)
    for a, group in [
        (F(11, 2) + 2 * k, (i, j)),
        (F(9, 2) + 2 * k, (g, l, m, n)),
        (3 + 2 * k, (u, v)),
        (3 + 2 * k, (w,)),
    ]:
        for t in group:
            for p in range(t):
                mult *= F(a, p + 1)
                a += 1
    return powers, mult


def expand(shape, n, powers):
    options = [
        (F(5, 2) if n == 0 else F(3, 2), 1),
        (1, 2),
        (F(1, 2), F(3, 2)),
        (1, 1),
        (1, 1),
        (1, 1),
        (2, 2),
        (F(5, 2), 1),
        (1, 1),
        (1, 5),
        (F(1, 2), F(13, 2)),
    ]
    table = []
    for i, (x, y) in enumerate(options):
        a, b = powers[i]
        pair = [moment(x + a + j, y + b) for j in range(int(shape[i]) + 2)]
        d = lcm(*(u.denominator for u in pair))
        table.append((np.array([int(u * d) for u in pair], dtype=object), d))
    return table


def contract(A, B, n, powers):
    """Pair the two sparse coefficient lists one beta variable at a time."""
    order = [0, 1, 2, 8, 9, 10, 4, 7, 5, 3, 6]
    tab = expand((A.max(0) + B.max(0))[order], n, powers)
    left = A[:, order] @ (1 << (4 * np.arange(11)))
    Q = B[:, order] @ (1 << (4 * np.arange(11)))
    assert min(A.min(0)[:-1]) >= 0 and min(B.min(0)[:-1]) >= 0
    assert max(A.max(0)[:-1]) < 16 and max(B.max(0)[:-1]) < 16
    perm = np.argsort(left)
    left = left[perm]
    assert np.all(left[1:] > left[:-1])
    right = np.array([0], dtype=np.int64)
    a = A[perm, -1].astype(object).reshape((1, -1))
    den = 1

    def step(a, d):
        y = np.zeros((len(rr), len(ll)), dtype=object)
        for k in range(int((left % 16).max()) + 1):
            g = np.flatnonzero(left % 16 == k)
            y[:, ix[g]] += a[j[:, None], g] * m[k + z + d, None]
        return y

    for i in range(11):
        m, d0 = tab[i]
        den *= d0
        ll, ix = np.unique(left // 16, return_inverse=True)
        rr = np.unique(Q % (1 << (4 * (i + 1))))
        j = np.searchsorted(right, rr % (1 << (4 * i)))
        z = rr >> (4 * i)
        y = step(a, 0)
        if i == 0:
            alt = step(a, 1)
        if i == 1:
            y -= step(alt, 1)
            del alt
        if i == 9:
            aux = y - step(a, 1)
        if i == 10:
            n1 = step(aux, 1)
            del aux
        a = y
        left = ll
        right = rr
    assert np.array_equal(right[np.argsort(np.argsort(Q))], Q)
    return [
        F(
            int((t[:, 0][np.searchsorted(right, Q)] * B[:, -1].astype(object)).sum()),
            den,
        )
        for t in (a, n1)
    ]


def test():
    for sector in range(2):
        for j in range(35):
            p, R, Z, b, l, w, h, s, u, v, z = [
                Q0(1 + (j * j * 7 + 13 * i + 11 * i * j) % 41, 43) for i in range(11)
            ]
            T, Q = (p, Q0(1)) if sector == 0 else (Q0(1), p)
            (E, D, M, B), JF, coords, den = numer(T, Q, R, Z, b, l, w, h, s, u, v, z)
            t = R * T
            q = R * Q
            x = Z * (1 - q) / E
            a = b * Q / (b * Q + (1 - b) * T)
            y = h / (1 - h)
            p0 = a * (1 + y) / (1 + a * y)
            q0 = b * (1 + y) / (1 + b * y)
            args = [h, s, l, u, v, z, l * w * (1 - Z), x, t, p0, q0]
            n, sq, f, *_ = witness(*args)
            pos = beta(*args)[2].tolist()
            assert all(
                tuple(map(lambda i: i / d, Nc)) == tuple(y0)
                for Nc, d, y0 in zip(coords[3:], den[3:], pos, strict=True)
            )
            jac = (
                R
                * (1 - b)
                * b
                * t
                / (b * q + (1 - b) * t) ** 2
                * (1 - q)
                * (1 - t)
                / E**2
                * l
                * (1 - Z)
                / (1 - h) ** 2
            )
            old = n * f * jac / ((1 + y) * (1 + a * y) * (1 + b * y)) ** 3
            new = (
                JF
                * l
                * (1 - l)
                * (1 - b) ** 4
                * (1 - t)
                * (1 - q)
                * T
                / (2 * E**5 * D**4 * M**3 * B**3)
            )
            assert (old > 0) == (new > 0)
            assert old**2 * sq / y == new**2 * T * Q * (1 - Z) / Z * (
                1 - h
            ) ** 11 / h / (E * D)
    return 70


def tensor(A):
    data = np.fromiter(
        ((*map(int, k), int(c)) for k, c in A.terms()),
        dtype=np.dtype((np.int64, 12)),
        count=len(A),
    )
    return data, dict(
        terms=len(A),
        degrees=list(map(int, A.degrees())),
        hash=sha256(data.astype("<i8", copy=False).tobytes()).hexdigest(),
    )


def formal(sector, indices=(0,) * 9):
    p, *args = N.gens()
    T, Q = (p, 1) if sector == 0 else (1, p)
    (E, D, M, B), J, coords, den = numer(T, Q, *args)
    g = E * D * M * B
    total = N.constant(0)
    for i, j, k in disk:
        num = (
            det(coords[i], coords[j]) * den[k]
            + det(coords[j], coords[k]) * den[i]
            + det(coords[k], coords[i]) * den[j]
        )
        A = (num * g) // (den[i] * den[j] * den[k])
        assert A * den[i] * den[j] * den[k] == num * g
        total += A * A
    a, raw = tensor(J)
    del J
    b, sq = tensor(total)
    del total

    def row(mat, k):
        powers, mult = factors(sector, k, indices)
        lead, extra = contract(a, mat, sector, powers)
        return [
            str(mult * lead),
            str(mult * F(3 + 2 * k + indices[-1], indices[-1] + 1) * extra),
        ]

    return dict(
        raw=raw,
        square=sq,
        bare=row(np.array([[0] * 11 + [1]], dtype=np.int64), 0),
        S2=row(b, 1),
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        sector, *ix = map(int, sys.argv[1:])
        print(json.dumps(formal(sector, tuple(ix)), indent=2))
        sys.exit()
    print(
        json.dumps(dict(tests=test(), t_less_q=formal(0), q_less_t=formal(1)), indent=2)
    )
