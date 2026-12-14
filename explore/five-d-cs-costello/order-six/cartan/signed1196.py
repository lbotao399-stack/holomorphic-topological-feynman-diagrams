"""Two pentagon periods. Dirichlet changes of density and a quadratic Gaussian tilt."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import ceil, factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import sys, json
import numpy as np
from flint import arb
import signed1095 as a
import mass1196 as mass

S = 1 << 22
W = 1 << 36


def scalar(q):
    return arb(q.numerator) / q.denominator


@cache
def proposal(r, x, y):
    # Positive original shapes r,x/2,y/2, omitting the last slot for y=0.
    t = [Q(r), Q(x, 2)]
    if y:
        t.append(Q(y, 2))
    v = [Q(r)] + [b - 2 * b / (2 * b + 3) for b in t[1:]]
    log = a.log_beta(*map(scalar, v)) - a.log_beta(*map(scalar, t))
    log += sum(
        scalar(b - c) * (scalar(c).digamma() - scalar(sum(v)).digamma())
        for b, c in zip(t, v)
    )
    # Strict positivity is only needed for downward rounding of the weight.
    w = int((log.exp() * W).lower().floor().unique_fmpz())
    assert 0 < w <= W
    d = S * sum(t) / sum(v)
    # Upper bounds for the normalized means, scaled by the original row sums.
    return w, ceil(v[1] * d), ceil(2 * v[1] * d), ceil(2 * v[-1] * d)


def groups(path, m, j):
    out = defaultdict(lambda: [0] * 7)
    fact = [factorial(k) for k in range(16)]
    alt = (
        [factorial(2 * k + 4) * 4 ** (16 - k) // factorial(k + 2) for k in range(16)]
        if j
        else fact
    )
    for code, c in a.read(path, m, j):
        if c >= 0:
            continue
        e = int(code)
        r, s, t, x, y, u, v = [1 + ((e >> (4 * i)) & 15) for i in range(7)]
        i, k, l = r + x, s + u, t + y + v
        assert max(i, k, l) < 32
        # Refine the common nine exponents by the sizes of the slot fractions.
        flags = (5 * x >= i) + 2 * (5 * y >= l) + 4 * (5 * u >= k) + 8 * (5 * v >= l)
        key = (e >> 28) << 19 | i << 14 | k << 9 | l << 4 | flags
        z0, X, _, _ = proposal(r, 2 * x, 0)
        z1, U, U2, _ = proposal(s, 2 * u + 3 * j, 0)
        z2, Y, _, V2 = proposal(t, 2 * y, 2 * v + 3 * j)
        if j:
            U, V = U2, V2
        else:
            V = (V2 + 1) // 2
        z = (
            -int(c)
            * fact[r - 1]
            * fact[s - 1]
            * fact[t - 1]
            * fact[x - 1]
            * fact[y - 1]
            * alt[u - 1]
            * alt[v - 1]
            * z0
            * z1
            * z2
        )
        result = out[key]
        result[0] += z * S * S
        result[1] += z * S * X
        result[2] += z * S * Y
        result[3] += z * X * Y
        result[4] += z * S * U
        result[5] += z * S * V
        result[6] += z * U * V

    def decode(key):
        return tuple(key >> i & 31 for i in (14, 9, 4)) + tuple(
            1 + (key >> (19 + 4 * i) & 15) for i in range(6)
        )

    return [(decode(key), t) for key, t in out.items()]


def fit(args, coeff):
    # Improve the trial location while keeping the saddle-point covariance.
    x, b, d = a.trials1095.lower(args, coeff)
    h = b @ b.transpose(0, 2, 1)
    for _ in range(4):
        grad = args[:, :8].copy()
        for i, (power, r, c) in enumerate(coeff):
            delta = r[None, :, :] - d[:, i : i + 1, :]
            w = c * np.exp(x @ r.T + np.sum((delta @ b) ** 2, axis=2) * 0.5)
            w /= w.sum(1)[:, None]
            m = w @ r
            grad -= power * m
            d[:, i, :] = 0.5 * (d[:, i, :] + m)
        x += 0.6 * (h @ grad[:, :, None])[:, :, 0]
    return x, b, d


def lower(path, m, j):
    data = groups(path, m, j)
    polys = a.polynomials()
    total = arb(0)
    scale = (2 * a.pi) ** 4 / (
        (32 * a.pi**2 if j else 512 * a.pi) * a.mass.L**3 * W**3 * S**2
    )
    scale *= (1 + arb(2) / (21 + j)) ** (46 + 2 * j)
    for k in range(0, len(data), 500):
        batch = data[k : k + 500]
        values = np.array([a.means(q, t, j) for q, t in batch], dtype=float)
        coeff = [
            (7.5, polys[0], np.ones((len(batch), 75))),
            (1.5, polys[1], values[:, 0]),
            (2 if j else 1.5, polys[2], values[:, 1]),
        ]
        args = np.array([q for q, t in batch], dtype=float)
        if j:
            args[:, 1:3] += 1.5
            args[:, 4] -= 1.5
        x, b, d = fit(args, coeff)
        for i, (q, t) in enumerate(batch):
            total += a.gaussian(q, t, polys, x[i], b[i], d[i], j)
        if k % 20000 == 0:
            print(
                "tilted", m, j, k, len(data), total * scale, file=sys.stderr, flush=True
            )
    return total * scale, len(data)


def verify(path):
    assert mass.main(path) == json.loads((mass.p.here / "mass1196.json").read_text())
    assert 3 * a.pi / 16 < (arb(18) / 25).sqrt() ** 3
    out = {}
    for m, disk in enumerate([1151, 1213], 1):
        results = []
        margin = 0
        for j in (0, 1):
            u = a.upper(path, m, j, exact_R=bool(j))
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
