"""Simultaneous interval estimates of bare and squared-area affine combinations."""

import elementary_four as ef
import inside_three as ins
import numpy as np
import json
import sys
from itertools import islice
from hashlib import sha256
from flint import arb
from pathlib import Path
from fractions import Fraction as F
from math import floor, ceil
from functools import cache
import tempfile

N = ef.N
BITS = 130
S = 1 << 11


@cache
def loge():
    u = int((arb(N) / arb(2).log()).floor().unique_fmpz())
    assert u + 1 < 100000
    return u


def log2(value, up):
    assert value.min() > 0 and value.max() < 1 << 62
    t = np.searchsorted(1 << np.arange(63), value, side="right") - 1
    m = ((value >> np.maximum(0, t - 16)) << np.maximum(0, 16 - t)) - N
    return t * N + ef.constants()[1][m, int(up)]


def gaussian(a, x, L, mus, models, harmonic):
    # Allow arbitrary shifts after the Cholesky transformation.
    def grid(X):
        assert np.isfinite(X).all() and np.abs(X).max() < 32
        return np.rint(X * S).astype(np.int64)

    shifts = [grid((mu[:, None, :] @ L)[:, 0, :]) for mu in mus]
    x, L = grid(x), grid(L)
    assert not np.triu(L, 1).any()
    assert (a.sum(1) <= 64).all()
    q = arb(int(sum(2 * r for r, _ in models))) / 2 + int(harmonic)
    base = (
        (2 * arb.pi()) ** 4
        * (1 + 1 / q) ** int(4 * (1 + int(harmonic) + sum(r for r, _ in models)))
        / S**8
    )
    h = int((base.log() / arb(2).log() * N).floor().unique_fmpz())
    val = (x * a[:, :8]).sum(1)
    price = (
        h
        + ((val * loge() + np.minimum(0, val)) // S)
        + log2(np.diagonal(L, axis1=1, axis2=2), False).sum(1)
    )
    powers = ef.constants()[1][:, 2]
    for shift, (r, T) in zip(shifts, models):
        z = T[:, :8]
        distance = z @ L - shift[:, None]
        w = 2 * S * (x @ z.T) + (distance**2).sum(2)
        cost = -((-w * loge() - np.maximum(0, w)) // (2 * S * S))
        k, j = np.divmod(cost, N)
        assert len(z) < 4096
        top = k.max(1)
        # Round every relative term up in units of 2^-48.
        f = top[:, None] - k
        num = (((powers[j] - 1) >> np.minimum(f, 49)) + 1).sum(1)
        pr = (top - 48) * N + log2(num, True)
        price += (-int(2 * r) * pr) // 2
    return price


def compressed(C):
    if C is None:
        return None
    a, j = np.nonzero(C.reshape(2 * C.shape[1], -1))
    starts = np.nonzero(np.r_[True, a[1:] != a[:-1]])[0]
    assert np.array_equal(a[starts], np.arange(2 * C.shape[1]))
    assert not np.any((C != 0) & (C != 1))
    return j, starts


def holder(laws, orders):
    stir = ef.constants()[0]
    s = 0
    for w in laws:
        q = w.sum(1)
        s += (w * ef.log2(w, True)).sum(1) - q * ef.log2(q, False)
    entropy = -((-s) // ef.SCALE)
    prices = []
    for order in orders:
        price = entropy.copy()
        for steps in order:
            h = 0
            for w, C in zip(laws, steps):
                if C is not None:
                    j, starts = C
                    u, v = np.add.reduceat(w[:, j], starts, axis=1).T.reshape(
                        2, -1, len(w)
                    )
                    h += ((u * v) // (u + v)).sum(0)
            assert np.all(h > 0)
            price += (173779 + 28 * N - ef.log2(h, False) + 1) // 2 + (
                stir * ef.SCALE + h - 1
            ) // h
        prices.append(price)
    return np.min(prices, axis=0)


PLANS = [
    [
        "843267105",
        "501726348",
        "358471206",
        "510627438",
        "517483602",
        "348725601",
        "560127438",
        "571062348",
        "348650217",
        "658710234",
        "847510236",
        "501786234",
    ],
    [
        "150247638",
        "638472105",
        "210567834",
        "510638427",
        "715062348",
        "051632748",
        "687501234",
        "650172438",
        "683547201",
        "105867234",
        "438602715",
        "015768324",
    ],
    [
        "842367501",
        "501762348",
        "438105726",
        "748362015",
        "150236748",
        "638472105",
        "501742638",
        "015786234",
        "483576201",
        "751483206",
        "784326015",
        "306512748",
    ],
    [
        "207145638",
        "836520417",
        "028354617",
        "024176538",
        "024538617",
        "671420538",
        "205417638",
        "178365402",
        "207835614",
        "871642035",
        "467120538",
        "853671204",
    ],
    [
        "718365402",
        "710245638",
        "835671402",
        "176402538",
        "871463502",
        "520417638",
        "174683502",
        "387164502",
        "025387614",
        "172046538",
        "563871402",
        "207813645",
    ],
]


def estimate(models, rows, controls, plan, trials=12, harmonic=None, beta=(1, 17)):
    assert N == 65536 and ef.holder.B == (1 << 48) and ef.SCALE == (1 << 28)
    assert (2 * arb.pi()).log() * N < 173779 * arb(2).log()
    assert sum(q for q, _ in models) < 16
    z = models[0][1]
    pairs = []
    for i in range(8):
        E = np.eye(9, dtype=np.int64)
        f, g = np.where((z[:, None] - z[None] == E[i] - E[-1]).all(2))
        assert len(f) > 0
        pairs.append((f, g))
    orders = [
        [
            [compressed(C) for C in step]
            for step in ef.conditional(np.array(list(map(int, row))), models)
        ]
        for row in PLANS[plan][:trials]
    ]
    table = ef.constants()[1][:, 2]
    denom = sum(int(2 * q) * int(v[0].sum()) for q, v in models)
    sums = [[0, 0] for _ in controls]
    digest = sha256()
    n = 0

    def times(c, k, up):
        b, r = divmod(k, N)
        if up:
            return (
                -((-c * int(table[r])) >> (48 - BITS - b))
                if 48 - BITS - b >= 0
                else (c * int(table[r])) << (b + BITS - 48)
            )
        t = (1 << 97) // int(table[N - r]) if r else 1 << 48
        return (
            (c * t) >> (48 - BITS - b)
            if 48 - BITS - b >= 0
            else (c * t) << (b + BITS - 48)
        )

    while batch := list(islice(rows, 512)):
        a = np.array([r for r, _ in batch], dtype=np.int64) + 1
        assert a.min() > 0 and np.all(2 * a.sum(1) == denom)
        x, inv, p, mu = ef.laws(a, models)
        hi = holder(ef.balance(a, p, models, pairs), orders)
        xf, lf, mu = ef.fit(a, x, inv, mu, models)
        use = harmonic is not None
        lo = gaussian(a, xf, lf, mu, models, use)
        if use:
            # Use exactly matching dyadic parameters for both bounds.
            for j in range(len(lo)):
                b, L = [np.rint(u[j] * S) / S for u in (xf, lf)]
                cost = ins.correction(b, L, models, harmonic)
                lo[j] -= int(
                    ((1 + cost * beta[0] / beta[1]).log() / arb(2).log() * N)
                    .ceil()
                    .unique_fmpz()
                )
        assert (lo < hi).all()
        for (k, values), l, h in zip(batch, lo, hi):
            digest.update(f"{k}:{values}\n".encode())
            assert len(values) == len(sums)
            for c, entry in zip(values, sums):
                if c > 0:
                    entry[0] += times(c, int(l), False)
                    entry[1] += times(c, int(h), True)
                elif c < 0:
                    entry[0] -= times(-c, int(h), True)
                    entry[1] -= times(-c, int(l), False)
        n += len(batch)
        if n % 32768 == 0:
            print(plan, n, file=sys.stderr, flush=True)
    out = []
    for (l, h), d in zip(sums, controls):
        p = arb(10**12) / (d * (1 << BITS))
        out.append(
            [int((l * p).floor().unique_fmpz()), int((h * p).ceil().unique_fmpz())]
        )
    return dict(rows=n, sha256=digest.hexdigest(), intervals=out)


CUTS = (
    50,
    72,
    78,
    84,
    87,
    90,
    93,
    96,
    99,
    102,
    105,
    108,
    120,
    132,
    138,
    141,
    144,
    147,
    150,
    153,
    156,
    168,
    174,
    180,
    186,
    192,
    204,
    216,
    240,
    300,
    621,
)


def stream(H):
    for i in range(len(H)):
        yield H.monomial(i), H.coefficient(i)


def splitcost(P, Q, reflect):
    w = stream(Q)
    nextentry = next(w, None)
    last = None
    for k, v in stream(P):
        k = tuple(map(int, k))
        x = int(v)
        assert x > 0 and (last is None or last > k)
        last = k
        y = 0
        if nextentry and tuple(map(int, nextentry[0])) == k:
            y = int(nextentry[1])
            nextentry = next(w, None)
        assert 0 <= y <= x
        if reflect:
            k2 = tuple(k[t] for t in ef.FLIP)
            if k > k2:
                continue
            if k < k2:
                x *= 2
                y *= 2
        yield k, [600 * x] + [600 * y - c * x for c in CUTS]
    assert not nextentry


def elementary(path):
    receipt, grid = ef.mf.data(path)
    assert receipt == json.loads((ef.mf.HERE / "marked_four.json").read_text())["grids"]
    V = next(ef.mf.polys(grid)).context().gens()
    F = list(V[:12]) + [
        V[12 + i] + sum(V[k] for k in S)
        for i, S in enumerate([[7, 8], [7, 9, 10], [8, 9, 11], [10, 11]])
    ]
    U, D = ef.determinants()
    unit = [((0,) * 7, ef.C.constant(1))]
    sq = ef.separate(ef.areas(V))
    den = 2 * arb.pi() ** 2 * 60**3 * 8 * 600
    out = []
    for i, p in enumerate(ef.mf.polys(grid)):
        if i == 3:
            break
        P = ef.separate(p.compose(*F) * (-1 if i == 1 else 1))
        bare = ef.angular(P, unit, 24**3) * U**2 * 125
        w = ef.angular(P, sq, 60**3) * 8
        assert all(w.coefficient(j) > 0 for j in range(len(w)))
        if i:
            assert all(
                q.compose(*[ef.W[t] for t in ef.FLIP]) == q for q in (w, bare, D[i], U)
            )
        rows = splitcost(bare, w, i != 0)
        models = [(7.5, ef.matrix(U)), (2, ef.matrix(D[i]))]
        out.append(estimate(models, rows, [den] * (1 + len(CUTS)), i))
        print("elementary", i, out[-1], file=sys.stderr, flush=True)
        del P, bare, w
    return out


def signedcost(P, Q):
    terms = [stream(H) for H in (P, Q)]
    k = [next(t, None) for t in terms]
    while any(k):
        e = max(tuple(map(int, w[0])) for w in k if w is not None)
        a = [0, 0]
        for i in range(2):
            if k[i] and tuple(map(int, k[i][0])) == e:
                a[i] = int(k[i][1])
                k[i] = next(terms[i], None)
        yield e, [600 * (2 * a[0] + 10 * a[1]) - 21 * c * a[0] for c in IN_CUTS]


IN_CUTS = (
    50,
    60,
    66,
    69,
    72,
    75,
    78,
    81,
    84,
    87,
    90,
    96,
    97,
    210,
    219,
    228,
    237,
    246,
    255,
    264,
    273,
    282,
    291,
    300,
    309,
    318,
    330,
    621,
)


def inside():
    T = [tuple(2 if j == 6 else j for j in face) for face in ins.T if 2 not in face]
    sides = [ins.det([ins.Y[j] for j in face]) for face in T]
    U = ins.U
    parts = [r // (U**2) for r in sides]
    assert all(q * U**2 == r and min(q.coeffs()) > 0 for q, r in zip(parts, sides))
    assert sum(parts) == U
    V = sum(r * r for r in parts)
    P = ins.interpolate()
    out = []
    for j in range(2):
        p = ins.Y[j + 3][2]
        D = ins.R[j][j]
        w = (P[j + 3] * D + 2 * P[j] * U) * p
        A, B = w * U**2, w * V
        models = [(7, ef.matrix(U)), (2, ef.matrix(D)), (0.5, ef.matrix(sum(ins.g)))]
        rows = signedcost(A, B)
        den = arb(40) * 693 * arb.pi() ** 2 / 512
        out.append(
            estimate(
                models, rows, [12600 * den] * len(IN_CUTS), j + 3, harmonic=ef.matrix(p)
            )
        )
        print("inside", j, out[-1], file=sys.stderr, flush=True)
    return out


def units(path):
    # Direct low-degree estimates for three elementary marks.
    receipt, grid = ef.mf.data(path)
    assert receipt == json.loads((ef.mf.HERE / "marked_four.json").read_text())["grids"]
    V = next(ef.mf.polys(grid)).context().gens()
    F = list(V[:12]) + [
        V[12 + i] + sum(V[k] for k in S)
        for i, S in enumerate([[7, 8], [7, 9, 10], [8, 9, 11], [10, 11]])
    ]
    U, D = ef.determinants()
    un = [((0,) * 7, ef.C.constant(1))]
    den = 2 * arb.pi() ** 2 * 24**3
    out = []
    for i, p in enumerate(ef.mf.polys(grid)):
        if i == 3:
            break
        P = ef.separate(p.compose(*F) * (-1 if i == 1 else 1))
        bare = ef.angular(P, un, 24**3)
        models = [(5.5, ef.matrix(U)), (2, ef.matrix(D[i]))]
        rows = ((tuple(map(int, k)), [int(c)]) for k, c in stream(bare))
        out.append(estimate(models, rows, [den], i))
    return out


def beta_prices():
    U = ins.U
    P = ins.interpolate()
    out = []
    for j in range(2):
        p = ins.Y[j + 3][2]
        D = ins.R[j][j]
        w = (P[j + 3] * D + 2 * P[j] * U) * p
        a, b = [
            ins.C.from_dict({k: s * c for k, c in w.terms() if s * c > 0})
            for s in (1, -1)
        ]
        c = P[j + 3] * D * p
        r = c - w
        assert all(min(poly.coeffs()) > 0 for poly in (a, b, c, r, c - a))
        models = [(5, ef.matrix(U)), (2, ef.matrix(D)), (0.5, ef.matrix(sum(ins.g)))]
        d = arb(40) * 693 * arb.pi() ** 2 / 512

        def get(poly, shift):
            rows = ((tuple(map(int, k)), [int(v)]) for k, v in stream(poly))
            if shift is None:
                return estimate(models, rows, [d], j + 3)
            return estimate(models, rows, [d], j + 3, harmonic=ef.matrix(p), beta=shift)

        out.append(
            [get(a, shift) for shift in ((1, 13), (3, 17), (5, 17))]
            + [get(z, None) for z in (b, c, r)]
        )
    return out


def envelopes(lower, upper, l, h):
    assert 0 < l <= h

    def shift(A, c, lo):
        return (
            max(value + (t - c) * (l if t >= c else h) for t, value in A)
            if lo
            else min(value + (t - c) * (h if t >= c else l) for t, value in A)
        )

    L = F(1, 12)
    R = F(207, 200)

    def homogeneous(rows, lo):
        def force(t, v):
            return t + v / (h if (v >= 0) == lo else l)

        candidate = [force(t, v) for t, v in rows]
        candidate += [
            (v * x - y * t) / (v - y) for t, v in rows for x, y in rows if v > 0 > y
        ]
        return (max if lo else min)(candidate)

    u, v = homogeneous(lower, True), homogeneous(upper, False)
    assert 0 < u < v < 1
    return dict(
        bare=[l, h],
        lower_1of12=floor(shift(lower, L, True)),
        upper_207of200=ceil(shift(upper, R, False)),
        ratio_10000=[floor(10000 * u), ceil(10000 * v)],
    )


def ins_summary(price, beta):
    u = [t["intervals"][0] for t in beta]
    a, x, y = [w[0] for w in u[:3]]
    b, v, r = [w[1] for w in u[3:]]
    assert min(a, x, y, b, v, r) > 0
    lower, upper = [], []
    for index, (l, h) in zip(IN_CUTS, price["intervals"], strict=True):
        c = F(index, 600)
        if c <= F(8, 49):
            margin = (
                56 * l
                + 4 * (F(1, 3) - 2 * c) * (x - b)
                + (F(1, 2) - c) * y
                - (1 - c) * b
            )
            lower.append((c, margin / 65))
        else:
            assert 2 * c > F(1, 3)
            margin = -56 * h + 4 * (2 * c - F(1, 3)) * (x - b)
            margin += max(c - 1, 0) * y - max(1 - c, 0) * v - max(c - F(1, 2), 0) * b
            margin -= (56 * max(F(4, 7) - c, 0) + max(1 - c, 0)) * r / 4
            upper.append((c, -margin / 65))
    l, h = a - b, v
    lower.append((F(8, 49), -(F(103, 195) - F(8, 49)) * b))
    upper.append((F(4, 7), (F(4, 7) - F(8, 49)) * b))
    return envelopes(lower, upper, l, h)


def elem_summary(prices, units):
    rows = []
    for m, unit in zip(prices, units, strict=True):
        v = m["intervals"]
        L, H = unit["intervals"][0]
        l, h = max(L, v[0][0]), min(H, v[0][1])
        lower = [(F(k, 600), t[0]) for k, t in zip(CUTS, v[1:], strict=True)] + [
            (F(1, 9), 0)
        ]
        upper = [(F(k, 600), t[1]) for k, t in zip(CUTS, v[1:], strict=True)] + [
            (F(1), 0)
        ]
        rows.append((l, h, lower, upper))
    lower, upper = [], []
    for k in CUTS:
        c = F(k, 600)
        lo, hi = 0, 0
        for (l, h, low, high), sign in zip(rows, [2, -1, 1], strict=True):
            a = max(v + (t - c) * (l if t >= c else h) for t, v in low)
            b = min(v + (t - c) * (h if t >= c else l) for t, v in high)
            lo += min(a * sign, b * sign)
            hi += max(a * sign, b * sign)
        lower.append((c, lo))
        upper.append((c, hi))
    l = 2 * rows[0][0] + rows[2][0] - rows[1][1]
    h = 2 * rows[0][1] + rows[2][1] - rows[1][0]
    return envelopes(lower, upper, l, h)


def summarize(p, q, u, b):
    a = elem_summary(p, u)
    d, e = [ins_summary(x, y) for x, y in zip(q, b, strict=True)]

    def combine(k):
        return a[k] + d[k] + 2 * e[k]

    return dict(
        units="10^-12",
        elementary=a,
        inside_3=d,
        inside_4_or_5=e,
        corrections_per_copy=[combine("lower_1of12"), combine("upper_207of200")],
        elementary_slopes_600=list(CUTS),
        inside_slopes_600=list(IN_CUTS),
        elementary_prices=p,
        inside_prices=q,
        elementary_units=u,
        inside_auxiliaries=b,
    )


def verify(path):
    return summarize(elementary(path), inside(), units(path), beta_prices())


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(sys.argv[1] if len(sys.argv) > 1 else tmp)
        path.mkdir(parents=True, exist_ok=True)
        print(json.dumps(verify(path), indent=2))
