"""Certified sign after all integrations on the two changing disks in class 1095."""

from collections import defaultdict


from math import prod, factorial
from pathlib import Path
import json, sys
from tempfile import TemporaryDirectory

from flint import arb, ctx
import numpy as np
import mass1095 as mass
import trials1095

ctx.prec = 112
DEN = 1 << 16
B = 1 << 43
EDGE = [(0, 1), (2, 3)]
ROWS = [(0, 3), (1, 5), (2, 4, 6)]
K = trials1095.K.astype(np.int64)
q = arb(15) / 2
pi = arb.pi()


def holder(a, p, order):
    # Verify the law after correction to the exact marginals.
    w = list(map(int, np.rint(p * (15 * B))))
    w[w.index(max(w))] += 15 * B - sum(w)
    for i in range(8):
        delta = int(a[i]) * (2 * B // DEN) - sum(y for y, x in zip(w, K[:, i]) if x)
        f, g = max(exchange[i], key=lambda t: w[t[1 if delta > 0 else 0]])
        w[f] += delta
        w[g] -= delta
    assert sum(w) == 15 * B and min(w) > 0
    assert list(np.array(w) @ K) == [int(x) * (2 * B // DEN) for x in a]
    assert sorted(order) == list(range(9))
    # Use the exact prefix beta factors, before the Stirling relaxation.
    S = arb(0)
    suffix = K[:, order]
    for i in range(8):
        rows = defaultdict(lambda: [0, 0])
        for y, x in zip(w, suffix):
            rows[tuple(x[:i])][x[i]] += y
        pairs = [(u, v) for u, v in rows.values() if u * v]
        z = [arb(u * v) / (u + v) for u, v in pairs]
        tot = sum(z)
        assert tot > 0
        for t, (u, v) in zip(z, pairs):
            r = t / tot
            S += r * log_beta(arb(u) / (2 * B * r), arb(v) / (2 * B * r))
    return S


def transfers():
    out = []
    for i in range(8):
        d = np.eye(9, dtype=int)[i] - np.eye(9, dtype=int)[8]
        out.append(
            list(
                (m, n)
                for m in range(75)
                for n in range(75)
                if np.array_equal(K[m] - K[n], d)
            )
        )
    return out


exchange = transfers()


def log_beta(*args):
    return sum(x.lgamma() for x in args) - sum(args).lgamma()


def F(x, j):
    t = x.sqrt()
    w = (1 / t).atan() / 4 + t * (1 - x) / (4 * (1 + x) ** 2)
    return w if not j else 3 * w + 2 * t**3 / (1 + x) ** 2


def angular(nu, j, target):
    # Bracket the single stationary point for z^nu times the incomplete beta tail.
    m = round(float(target) * 2**44)
    d = 1 + m // 10**6
    a = arb(m - d) / 2**44
    b = arb(m + d) / 2**44
    assert a > 0
    y, z = F(a, j), F(b, j)
    assert a.sqrt() ** (3 + 2 * j) / (1 + a) ** 3 < nu * y
    assert b.sqrt() ** (3 + 2 * j) / (1 + b) ** 3 > nu * z
    return y.log() + nu * b.log()


def high(e, j, u, t, p, order, exact_R=False):
    # m, P, h exponents, with powers one added for logarithmic measures.
    s = [3 * DEN // 2, (3 - 2 * j) * DEN // 2]
    t0 = [(e[i] + 1) * DEN for i in range(7)]
    nu = []
    for l, (r, k) in enumerate(EDGE):
        nu.append(s[l] - u[r] - u[k])
        t0[r + 3] += u[r] - s[l]
        t0[k + 3] += u[k] - s[l]
    assert min(u) > 0 and min(t0) > 0
    if exact_R:
        assert j == 1 and nu[0] > 0 and -3 * DEN // 2 < nu[1] < DEN // 2
    else:
        assert min(nu) > 0
    a = (
        [sum(t0[k] for k in row) for row in ROWS]
        + [(e[7 + l] + 1) * DEN + nu[l] for l in range(2)]
        + [(x + 1) * DEN for x in e[9:]]
    )
    assert min(a) > 0
    value = holder(a, p, order)
    if exact_R:
        # The factor z^nu 2 z^(3/2)/(1+z)^2 reaches its maximum at A/D.
        A = arb(3) / 2 + arb(nu[1]) / DEN
        D = 2 - A
        value += (
            angular(arb(nu[0]) / DEN, 0, t[0])
            + A * A.log()
            + D * D.log()
            - arb(2).log()
        )
    else:
        value += sum(
            angular(arb(z) / DEN, int(j and l == 1), t[l]) for l, z in enumerate(nu)
        )
    # Two independent bounds on the angular integral.
    logs = [arb(n) / DEN for n in t0]
    base = arb(0)
    op = arb(0)
    norm = [None] * 4
    for l, row in enumerate(ROWS):
        x, *other = [logs[k] for k in row]
        base += log_beta(x, *other)
        op += log_beta(2 * x - 1, *[2 * t for t in other]) / 2
        for k in row[1:]:
            v = logs[k]
            w = x + sum(other) - v
            norm[k - 3] = log_beta(2 * v, 2 * w - 1) / 2 - log_beta(v, w)
    for r, k in EDGE:
        x = arb(u[k]) / DEN
        y = arb(u[r]) / DEN
        op += log_beta(x, y)
        m = x * (x / (x + y)).log() + y * (y / (x + y)).log()
        n = (log_beta(2 * x, 2 * y) + norm[r] + norm[k]) / 2
        base += n if n < m else m
    return (value + (op if op < base else base)).exp()


def read(path, m, j):
    return np.memmap(path / f"later{m}{j}.bin", mode="r", dtype="<i8").reshape(-1, 2)


def unpack(v):
    return (v[:, None] >> (4 * np.arange(13))) & 15


def upper(path, m, j, exact_R=False):
    rows = read(path, m, j)
    pos = rows[rows[:, 1] > 0]
    total = arb(0)
    for n in range(0, len(pos), 720):
        v = pos[n : n + 720]
        E = unpack(v[:, 0])
        u, t, p, order = trials1095.upper(E, j, DEN, path, exact_R)
        partial = arb(0)
        for l, r in enumerate(E):
            partial += high(
                list(map(int, r)),
                j,
                list(map(int, u[l])),
                t[l],
                p[l],
                order[l],
                exact_R,
            ) * int(v[l, 1])
        total += partial
        if n % 14400 == 0:
            print(
                "progress",
                m,
                j,
                n,
                total / (8 * pi**3 * mass.L**3),
                file=sys.stderr,
                flush=True,
            )
    return total / (8 * pi**3 * mass.L**3)


def groups(path, m, index):
    # Aggregate exact raw weights multiplied by the seven within-row factorials.
    out = defaultdict(lambda: [0] * 7)
    rows = read(path, m, index)
    fact = [factorial(n) for n in range(16)]
    # For R, gamma(n+5/2) with n=u-1 or w-1, scaled by 4^18/sqrt(pi).
    alt = (
        [factorial(2 * n + 4) * 4 ** (16 - n) // factorial(n + 2) for n in range(16)]
        if index
        else fact
    )
    for code, v in rows:
        if v >= 0:
            continue
        e = int(code)
        m0, m1, m2, x, y, u, w = [1 + ((e >> (4 * i)) & 15) for i in range(7)]
        z = (
            -int(v)
            * fact[m0 - 1]
            * fact[m1 - 1]
            * fact[m2 - 1]
            * fact[x - 1]
            * fact[y - 1]
            * alt[u - 1]
            * alt[w - 1]
        )
        i, j, k = m0 + x, m1 + u, m2 + y + w
        flags = (5 * x >= i) + 2 * (5 * y >= k) + 4 * (5 * u >= j) + 8 * (5 * w >= k)
        if index:
            u, w = 2 * u + 3, 2 * w + 3
            flags = 0
        key = (e >> 28) << 19 | i << 14 | j << 9 | k << 4 | flags
        assert max(i, j, k) < 32
        t = out[key]
        t[0] += z
        t[1] += z * x
        t[2] += z * y
        t[3] += z * x * y
        t[4] += z * u
        t[5] += z * w
        t[6] += z * u * w

    def decode(key):
        return tuple(key >> i & 31 for i in (14, 9, 4)) + tuple(
            1 + (key >> (19 + 4 * i) & 15) for i in range(6)
        )

    return [(decode(key), t) for key, t in out.items()]


def means(a, t, index):
    factors = []
    for i, (r, k) in enumerate(trials1095.H):
        p, s, u = t[1 + 3 * i : 4 + 3 * i]
        if index and i:
            left, right = (2 * a[r] + 3), (2 * a[k] + 3)
            factors.append(
                (
                    arb(p) / (t[0] * left),
                    arb(s) / (t[0] * right),
                    arb(u) / (t[0] * left * right),
                )
            )
            continue
        if index:
            right = 2 * a[k] + 3
            factors.append(
                (
                    arb(p) / (t[0] * a[r]),
                    arb(2 * s) / (t[0] * right),
                    arb(36 * u) / (25 * t[0] * a[r] * right),
                )
            )
            continue
        factors.append(
            (
                arb(p) / (t[0] * a[r]),
                arb(s) / (t[0] * a[k]),
                arb(18 * u) / (25 * t[0] * a[r] * a[k]),
            )
        )
    return factors


def polynomials():
    W = [K[:, :8]]
    for i, (r, k) in enumerate(trials1095.H):
        b = np.eye(9, dtype=np.int64)[[r, k]]
        W.append(np.vstack((b, b.sum(0) - np.eye(9, dtype=np.int64)[3 + i]))[:, :8])
    return W


def gaussian(a, t, W, x, B0, d0, index):
    # Means, a lower triangular factor of the covariance and three arbitrary tilts.
    scale = 1 << 14
    z = np.rint(x * scale).astype(np.int64)
    b = np.rint(B0 * scale).astype(np.int64)
    d = np.rint(d0 * scale).astype(np.int64)
    assert max(abs(b).max(), abs(d).max(), abs(z).max()) <= 64 * scale
    diag = list(map(int, b.diagonal()))
    assert min(diag) > 0 and np.all(b == np.tril(b))
    result = arb(sum(n * int(v) for n, v in zip(a, z))) / scale
    if index:
        result += arb(3 * int(z[1] + z[2] - z[4])) / (2 * scale)
    for i, (F, c) in enumerate(zip(W, [[1] * 75] + means(a, t, index))):
        # Products are signed 64-bit. Square norms are computed in Python integers.
        y = (F * scale - d[i]) @ b
        h = arb(0)
        for row, w, g in zip(F, c, y):
            q0 = arb(sum(int(u) ** 2 for u in g)) / (2 * scale**4)
            h += w * (q0 + arb(int(row @ z)) / scale).exp()
        result -= (q if not i else (2 if index and i == 2 else arb(3) / 2)) * h.log()
    if index:
        den = factorial(a[0] - 1)
        for n in a[1:3]:
            den *= arb(factorial(2 * n + 2)) / (4 ** (n + 1) * factorial(n + 1))
        return result.exp() * t[0] * prod(diag) / (scale**8 * den * 4**36)
    return (
        result.exp()
        * t[0]
        * prod(diag)
        / (scale**8 * prod(factorial(n - 1) for n in a[:3]))
    )


def lower(path, m, index):
    grp = groups(path, m, index)
    W = polynomials()
    total = arb(0)
    scale = (2 * pi * arb(1).exp()) ** 4 / (
        (32 * pi**2 if index else 512 * pi) * mass.L**3
    )
    for k in range(0, len(grp), 500):
        batch = grp[k : k + 500]
        V = np.array([means(a, t, index) for a, t in batch], dtype=float)
        coeff = [
            (7.5, W[0], np.ones((len(batch), 75))),
            (1.5, W[1], V[:, 0]),
            (2 if index else 1.5, W[2], V[:, 1]),
        ]
        args = np.array([a for a, t in batch], dtype=float)
        if index:
            args[:, 1:3] += 1.5
            args[:, 4] -= 1.5
        x, b, d = trials1095.lower(args, coeff)
        for i, (a, t) in enumerate(batch):
            total += gaussian(a, t, W, x[i], b[i], d[i], index)
        if k % 20000 == 0:
            print(
                "lower progress",
                m,
                index,
                k,
                total * scale,
                file=sys.stderr,
                flush=True,
            )
    return total * scale, len(grp)


def verify(path):
    assert mass.main(path) == json.loads((mass.rp.here / "mass1095.json").read_text())
    assert 3 * pi / 16 < (arb(18) / 25).sqrt() ** 3
    out = {}
    for m, disk in [(1, 1333), (2, 1783)]:
        results = []
        margin = 0
        for j in (0, 1):
            u = upper(path, m, j)
            l, n = lower(path, m, j)
            hi = int((u * 10**13).upper().ceil().unique_fmpz())
            lo = int((l * 10**13).lower().floor().unique_fmpz())
            results.append(
                dict(index=j, groups=n, positive_upper=hi, negative_magnitude_lower=lo)
            )
            margin += lo - hi
        assert margin > 0
        out[str(disk)] = dict(units="1e-13", bounds=results, strict_margin=margin)
    return out


if __name__ == "__main__":
    with TemporaryDirectory() as d:
        print(
            json.dumps(
                verify(Path(sys.argv[1] if len(sys.argv) > 1 else d).resolve()),
                indent=2,
            )
        )
