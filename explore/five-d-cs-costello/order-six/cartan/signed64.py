"""Certified sign after all integrations on the symmetric disk 1153."""

from collections import defaultdict


from math import prod, factorial
from pathlib import Path
import json, sys
from tempfile import TemporaryDirectory

from flint import arb, ctx
import numpy as np
import mass64 as mass
import trials64

ctx.prec = 112
DEN = 1 << 16
B = 1 << 34
EDGE = [(0, 2), (3, 5), (1, 4)]
K = trials64.K.astype(np.int64)
q = arb(15) / 2
pi = arb.pi()


def holder(a, p, order):
    # Verify the law after correction to the exact marginals.
    w = list(map(int, np.rint(p * (15 * B))))
    w[w.index(max(w))] += 15 * B - sum(w)
    for i in range(5):
        delta = int(a[i]) * (2 * B // DEN) - sum(y for y, x in zip(w, K[:, i]) if x)
        f, g = exchange[i]
        w[f] += delta
        w[g] -= delta
    assert sum(w) == 15 * B and min(w) > 0
    assert list(np.array(w) @ K) == [int(x) * (2 * B // DEN) for x in a]
    assert sorted(order) == list(range(6))
    # Use the exact prefix beta factors, before the Stirling relaxation.
    S = arb(0)
    suffix = K[:, order]
    for i in range(5):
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
    for i in range(5):
        d = np.eye(6, dtype=int)[i] - np.eye(6, dtype=int)[5]
        out.append(
            next(
                (m, n)
                for m in range(16)
                for n in range(16)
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


def high(e, j, u, t, p, order):
    # m, P, h exponents, with powers one added for logarithmic measures.
    s = [3 * DEN // 2, (3 - 2 * j) * DEN // 2, 3 * DEN // 2]
    t0 = [(e[i] + 1) * DEN for i in range(9)]
    nu = []
    for l, (r, k) in enumerate(EDGE):
        nu.append(s[l] - u[r] - u[k])
        t0[r + 3] += u[r] - s[l]
        t0[k + 3] += u[k] - s[l]
    assert min(u) > 0 and min(t0) > 0 and min(nu) > 0
    a = [sum(t0[k] for k in row) for row in mass.rows] + [
        (e[9 + l] + 1) * DEN + nu[l] for l in range(3)
    ]
    value = holder(a, p, order)
    value += sum(
        angular(arb(z) / DEN, int(j and l == 1), t[l]) for l, z in enumerate(nu)
    )
    # Two independent bounds on the angular integral.
    logs = [arb(n) / DEN for n in t0]
    base = arb(0)
    op = arb(0)
    norm = [None] * 6
    for l, row in enumerate(mass.rows):
        x, y, z = (logs[k] for k in row)
        base += log_beta(x, y, z)
        op += log_beta(2 * x - 1, 2 * y, 2 * z) / 2
        for k in row[1:]:
            v = logs[k]
            w = x + y + z - v
            norm[k - 3] = log_beta(2 * v, 2 * w - 1) / 2 - log_beta(v, w)
    for r, k in EDGE:
        x = arb(u[k]) / DEN
        y = arb(u[r]) / DEN
        op += log_beta(x, y)
        m = x * (x / (x + y)).log() + y * (y / (x + y)).log()
        n = (log_beta(2 * x, 2 * y) + norm[r] + norm[k]) / 2
        base += n if n < m else m
    return (value + (op if op < base else base)).exp()


def upper(E, M, j):
    X = E[M > 0]
    w = M[M > 0]
    scale = mass.mult(X)
    total = arb(0)
    for idx in np.array_split(np.arange(len(X)), len(X) // 700 + 1):
        u, t, p, order = trials64.upper(X[idx], j, DEN)
        for l, k in enumerate(idx):
            v = high(
                list(map(int, X[k])), j, list(map(int, u[l])), t[l], p[l], order[l]
            )
            total += v * w[k] / int(scale[k])
    return total / (8 * pi**3 * mass.L**3)


def groups(A, M):
    out = defaultdict(lambda: [0] * 10)
    for e, w in zip(A, M):
        if w >= 0:
            continue
        vals = [int(v) + 1 for v in e]
        r = vals[3:9]
        a = tuple(sum(vals[i] for i in row) for row in mass.rows) + tuple(vals[9:])
        key = (a, tuple(5 * v >= a[i // 2] for i, v in enumerate(r)))
        t = out[key]
        t[0] -= w
        for i, (f, k) in enumerate(EDGE):
            t[1 + 3 * i] -= w * r[f]
            t[2 + 3 * i] -= w * r[k]
            t[3 + 3 * i] -= w * r[f] * r[k]
    return sorted((a, z) for (a, _), z in out.items())


def means(a, t):
    factors = []
    for i, (r, k) in enumerate(mass.H):
        p, s, u = t[1 + 3 * i : 4 + 3 * i]
        factors.append(
            (
                arb(p) / (t[0] * a[r]),
                arb(s) / (t[0] * a[k]),
                arb(18 * u) / (25 * t[0] * a[r] * a[k]),
            )
        )
    return factors


def polynomials():
    W = [K[:, :5]]
    for i, (r, k) in enumerate(mass.H):
        b = np.eye(6, dtype=np.int64)[[r, k]]
        W.append(np.vstack((b, b.sum(0) - np.eye(6, dtype=np.int64)[3 + i]))[:, :5])
    return W


def gaussian(a, t, W, x, B0, d0):
    # Means, a lower triangular factor of the covariance and four arbitrary tilts.
    scale = 1 << 14
    z = np.rint(x * scale).astype(np.int64)
    b = np.rint(B0 * scale).astype(np.int64)
    d = np.rint(d0 * scale).astype(np.int64)
    assert max(abs(b).max(), abs(d).max(), abs(z).max()) <= 64 * scale
    diag = list(map(int, b.diagonal()))
    assert min(diag) > 0 and np.all(b == np.tril(b))
    result = arb(sum(n * int(v) for n, v in zip(a, z))) / scale
    for i, (F, c) in enumerate(zip(W, [[1] * 16] + means(a, t))):
        # Products are signed 64-bit. Square norms are computed in Python integers.
        y = (F * scale - d[i]) @ b
        h = arb(0)
        for row, w, g in zip(F, c, y):
            q0 = arb(sum(int(u) ** 2 for u in g)) / (2 * scale**4)
            h += w * (q0 + arb(int(row @ z)) / scale).exp()
        result -= (q if not i else arb(3) / 2) * h.log()
    return (
        result.exp()
        * t[0]
        * prod(diag)
        / (scale**5 * prod(factorial(n - 1) for n in a))
    )


def lower(A, M):
    grp = groups(A, M)
    W = polynomials()
    total = arb(0)
    for k in range(0, len(grp), 500):
        batch = grp[k : k + 500]
        V = np.array([means(a, t) for a, t in batch], dtype=float)
        coeff = [(7.5, W[0], np.ones((len(batch), 16)))]
        coeff.extend((1.5, W[i + 1], V[:, i]) for i in range(3))
        x, b, d = trials64.lower(np.array([a for a, t in batch], dtype=float), coeff)
        for i, (a, t) in enumerate(batch):
            total += gaussian(a, t, W, x[i], b[i], d[i])
    return total * (2 * pi * arb(1).exp()).sqrt() ** 5 / (4096 * mass.L**3), len(grp)


def verify(path):
    # A supplied directory may contain the raw prime grid and exact exchange files.
    base = json.loads((mass.lift64.here / "mass64.json").read_text())
    assert mass.main(path) == base
    assert 3 * pi / 16 < (arb(18) / 25).sqrt() ** 3
    data = {}
    highsum = 0
    for j in (0, 1):
        A, G, M, _ = mass.recover(path, j)
        val = upper(A, M, j)
        top = int((val * 10**13).upper().ceil().unique_fmpz())
        highsum += top
        data[f"positive_{j}"] = top
        if not j:
            lo, n = lower(A, M)
            low = int((lo * 10**13).lower().floor().unique_fmpz())
            data.update(groups=n, negative_0=low)
        del A, G, M
    assert low - highsum > 0
    data.update(units="1e-13", strict_margin=low - highsum)
    return data


if __name__ == "__main__":
    with TemporaryDirectory() as d:
        print(
            json.dumps(
                verify(Path(sys.argv[1] if len(sys.argv) > 1 else d).resolve()),
                indent=2,
            )
        )
