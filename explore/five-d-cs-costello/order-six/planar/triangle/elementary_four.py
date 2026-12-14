"""Certified integrated signs of the four-vertex elementary disks."""

from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import permutations
from math import factorial, prod
from pathlib import Path
import json
import sys
import tempfile

import numpy as np
from flint import arb, ctx, fmpz_mpoly_ctx
import marked_four as mf

sys.path.insert(0, str(mf.HERE.parent.parent / "cartan"))
import holder

ctx.prec = 128
GROUPS = ((0, 2), (1, 5), (3,), (4, 6))
FLIP = [3, 4, 2, 0, 1, 8, 6, 7, 5]
C = fmpz_mpoly_ctx.get(tuple("abcdefghi"))
W = C.gens()


def det(M):
    return sum(
        mf.tri.sign(p) * prod(M[i][j] for i, j in enumerate(p))
        for p in permutations(range(len(M)))
    )


def determinants():
    x, y, z, p, q, g, h, j, s = W
    M = [
        [x + y + g, -x, -y, 0],
        [-x, h + x + z + p, -z, -p],
        [-y, -z, j + y + z + q, -q],
        [0, -p, -q, s + p + q],
    ]
    return det(M), [
        det([[M[i][j] for i in range(4) if i != k] for j in range(4) if j != k])
        for k in range(4)
    ]


def areas(V):
    # Schur complements with three incident position rows.
    T = mf.tri.tri(4)[25]
    E = mf.tri.diags(T)
    A = [[0] * 7 for _ in range(4)]
    for t, (i, j) in zip(V, E):
        A[j - 3][j] += t
        A[j - 3][i] -= t
        if i >= 3:
            A[i - 3][i] += t
            A[i - 3][j] -= t
    I = [[int(i == j) for j in range(7)] for i in range(7)]
    a = [det(A + [I[i] for i in F]) for F in T]
    assert all(min(v.coeffs()) > 0 for v in a)
    assert sum(a) == det([r[3:] for r in A])
    return sum(v * v for v in a)


def separate(P):
    rows = defaultdict(dict)
    for k, v in P.terms():
        key = tuple(map(int, k))
        rows[key[:7]][key[7:]] = int(v)
    return [(k, C.from_dict(d)) for k, d in rows.items()]


def angular(R, S, den):
    # Keep the seven spoke powers outside the polynomial product.
    out = C.constant(0)
    for i, p in R:
        a = C.constant(0)
        for j, v in S:
            ex = [x + y for x, y in zip(i, j)]
            k = [sum(ex[l] for l in g) for g in GROUPS]
            n, d = den * prod(map(factorial, ex)), prod(
                factorial(u + len(g) - 1) for u, g in zip(k, GROUPS)
            )
            assert not n % d
            a += (
                v
                * (n // d)
                * prod(x ** (u + len(g) - 1) for x, u, g in zip(W[5:], k, GROUPS))
            )
        out += a * p
    return out


def factors(path):
    receipts, grid = mf.data(path)
    assert receipts == json.loads((mf.HERE / "marked_four.json").read_text())["grids"]
    A = list(mf.polys(grid))
    V = A[0].context().gens()
    F = list(V[:12]) + [
        V[12 + i] + sum(V[k] for k in S)
        for i, S in enumerate([[7, 8], [7, 9, 10], [8, 9, 11], [10, 11]])
    ]
    P = [separate(v.compose(*F)) for v in A]
    unit = [((0,) * 7, C.constant(1))]
    bare = [angular(x, unit, 24**3) for x in P]
    U, D = determinants()

    def flip(v):
        return v.compose(*[W[i] for i in FLIP])

    assert flip(U) == U and all(
        flip(D[i]) == D[j] and flip(bare[i]) == bare[j]
        for i, j in enumerate((3, 1, 2, 0))
    )
    assert [len(v) for v in bare] == [19782, 8423, 19881, 19782]
    for i, v in enumerate(bare):
        assert min((v * (-1 if i == 1 else 1)).coeffs()) > 0

    # Interior witnesses of both signs even after integrating three angles.
    def clear(X):
        d = [int(v(*X)) for v in D]
        return sum(
            int(u(*X)) * prod(v * v for i, v in enumerate(d) if i != j)
            for j, u in enumerate(bare)
        )

    signs = [clear([1] * 9), clear([4096, 16384, 1, 8, 16384, 256, 4, 128, 2048])]
    assert signs[1] < 0 < signs[0]
    weighted = -angular(P[1], separate(areas(V)), 60**3)
    assert min(weighted.coeffs()) > 0 and flip(weighted) == weighted
    return bare, weighted, U, D, signs


# Floating-point proposals. Only their independently checked rational roundings enter a bound.
def laws(a, trees):
    x = np.zeros((len(a), 8))
    for it in range(26):
        grad = -a[:, :8].astype(float)
        H = np.zeros((len(a), 8, 8))
        probs, centers = [], []
        for q, z in trees:
            z = z[:, :8]
            p = np.exp(x @ z.T)
            p /= p.sum(1)[:, None]
            mu = p @ z
            grad += q * mu
            H += q * (
                (p @ (z[:, :, None] * z[:, None, :]).reshape(-1, 64)).reshape(-1, 8, 8)
                - mu[:, :, None] * mu[:, None, :]
            )
            probs.append(p)
            centers.append(mu)
        inv = np.linalg.inv(H)
        if abs(grad).max() < 1e-10:
            break
        dx = (inv @ grad[:, :, None])[:, :, 0]
        x -= dx / np.maximum(1, np.abs(dx).max(1)[:, None])
    return x, inv, probs, centers


def fit(a, x, inv, centers, trees):
    for _ in range(6):
        grad = -a[:, :8].astype(float)
        H = np.zeros_like(inv)
        for i, ((q, z), mu) in enumerate(zip(trees, centers)):
            z = z[:, :8]
            b = z[None] - mu[:, None]
            p = np.exp(x @ z.T + ((b @ inv) * b).sum(2) * 0.5)
            p /= p.sum(1)[:, None]
            w = p @ z
            centers[i] = 0.75 * w + 0.25 * mu
            H += q * (
                (p @ (z[:, :, None] * z[:, None, :]).reshape(-1, 64)).reshape(-1, 8, 8)
                - w[:, :, None] * w[:, None, :]
            )
            grad += q * w
        x -= 0.6 * (np.linalg.inv(H) @ grad[:, :, None])[:, :, 0]
    return x, np.linalg.cholesky(inv), centers


def gaussian(a, coeff, x, B, mus, trees):
    scale = 1 << 14

    def dyadic(X):
        assert np.isfinite(X).all() and np.abs(X).max() < 64
        return np.rint(X * scale).astype(np.int64)

    x, B = dyadic(x), dyadic(B)
    assert np.all(np.diagonal(B, axis1=1, axis2=2) > 0) and not np.triu(B, 1).any()
    total = arb(0)
    common = (2 * arb.pi() * arb(1).exp()) ** 4
    mus = list(map(dyadic, mus))
    for j, k in enumerate(a):
        low = (
            common
            * prod(map(int, B[j].diagonal()))
            / scale**8
            * (arb(int(k[:8] @ x[j])) / scale).exp()
        )
        for (q, z), mu in zip(trees, mus):
            u = (z[:, :8] * scale - mu[j]) @ B[j]
            v = z[:, :8] @ x[j]
            # Square with unbounded integers.
            factor = sum(
                (
                    arb(int(r) * (2 * scale**3) + sum(int(y) ** 2 for y in w))
                    / (2 * scale**4)
                ).exp()
                for w, r in zip(u, v)
            )
            low /= (factor ** int(2 * q)).sqrt()
        total += low * int(coeff[j])
    return total


SCALE = 1 << 28
N = holder.N


@cache
def constants():
    stir, *rows = holder.constants()
    return stir, np.array(rows, dtype=np.int64).reshape(-1, 3)


def log2(v, up):
    # Outward integer bounds in units of 1/N.
    assert v.min() > 0 and v.max() < (1 << 32)
    t = np.searchsorted(1 << np.arange(33), v, side="right") - 1
    m = ((v * N) >> t) - N
    return t * N + constants()[1][m, int(up)]


def balance(a, probs, trees, pairs):
    laws = []
    rows = np.arange(len(a))
    for p, (q, z) in zip(probs, trees):
        total = int(q * SCALE)
        assert np.isfinite(p).all() and p.max() <= 1 and p.min() >= 0
        w = np.maximum(1, np.rint(p * total).astype(np.int64))
        w[rows, w.argmax(1)] += total - w.sum(1)
        assert w.min() > 0
        laws.append(w)
    fix = SCALE * a - sum(w @ z for w, (_, z) in zip(laws, trees))
    w = laws[0]
    for i, (f, g) in enumerate(pairs):
        d = fix[:, i]
        assert np.abs(d).max() < 1000
        index = np.where(d[:, None] > 0, w[:, g], w[:, f]).argmax(1)
        w[rows, f[index]] += d
        w[rows, g[index]] -= d
    for w, (q, z) in zip(laws, trees):
        assert w.min() > 0 and np.all(w.sum(1) == int(q * SCALE))
    assert np.array_equal(sum(w @ z for w, (_, z) in zip(laws, trees)), a * SCALE)
    return laws


# Prefix masks record left/right child rows in each denominator.
def conditional(order, trees):
    assert sorted(order) == list(range(9))
    out = []
    for i in range(8):
        step = []
        for _, z in trees:
            labels = z[:, order[:i]] @ (1 << np.arange(i))
            a, b = [], []
            for l in np.unique(labels):
                members = labels == l
                u = members & (z[:, order[i]] == 0)
                v = members & (z[:, order[i]] == 1)
                if u.any() and v.any():
                    a.append(u)
                    b.append(v)
            if a:
                step.append(np.array([a, b], dtype=np.int64))
            else:
                step.append(None)
        out.append(step)
    return out


def holder_bound(laws, coeff, orders):
    stir, table = constants()
    s = 0
    for w in laws:
        q = w.sum(1)
        s += (w * log2(w, True)).sum(1) - q * log2(q, False)
    entropy = -((-s) // SCALE)
    prices = []
    for order in orders:
        price = entropy.copy()
        for steps in order:
            h = 0
            for w, C0 in zip(laws, steps):
                if C0 is None:
                    continue
                u, v = C0 @ w.T
                h += ((u * v) // (u + v)).sum(0)
            assert np.all(h > 0)
            # log2(2*pi) < 173779/65536, certified with Arb below.
            price += (173779 + 28 * N - log2(h, False) + 1) // 2 + (
                stir * SCALE + h - 1
            ) // h
        prices.append(price)
    cents = np.min(prices, axis=0)
    k, r = np.divmod(cents, N)

    def up(c, b, d):
        num = int(c) * int(b)
        return num << d if d >= 0 else -((-num) >> (-d))

    return sum(up(c, b, 100 - 48 + int(d)) for c, b, d in zip(coeff, table[r, 2], k))


def matrix(P):
    assert min(P.coeffs()) == max(P.coeffs()) == 1
    t = np.array([list(map(int, v)) for v, _ in P.terms()], dtype=np.int64)
    assert t.min() == 0 and t.max() == 1
    return t


def report(P, D, U, den, weighted=False, reflect=False):
    rows = []
    digest = sha256()
    for e, c in P.terms():
        e = tuple(map(int, e))
        k = int(c)
        if reflect:
            y = tuple(e[t] for t in FLIP)
            if e > y:
                continue
            if e < y:
                k *= 2
        assert k > 0 and sum(e) == (27 if weighted else 19)
        rows.append((*e, k))
        digest.update(f"{e}:{k}\n".encode())
    table = np.array(rows, dtype=np.int64)
    del rows
    trees = [(7.5 if weighted else 5.5, matrix(U)), (2, matrix(D))]
    z = trees[0][1]
    pairs = []
    for i in range(8):
        E = np.eye(9, dtype=np.int64)
        f, g = np.where((z[:, None] - z[None] == E[i] - E[-1]).all(2))
        assert len(f) > 0
        pairs.append((f, g))
    rng = np.random.default_rng(83)
    orders = [conditional(rng.permutation(9), trees) for _ in range(8)]
    low = arb(0)
    up = 0
    for r in range(0, len(table), 512):
        t = table[r : r + 512]
        a = t[:, :9] + 1
        c = t[:, 9]
        x, inv, p, mu = laws(a, trees)
        weights = balance(a, p, trees, pairs)
        up += holder_bound(weights, c, orders)
        if not weighted:
            low += gaussian(a, c, *fit(a, x, inv, mu, trees), trees)
    den = 2 * arb.pi() ** 2 * den
    high = arb(up) / 2**100 / den
    low = low / den
    assert 0 < high and 0 <= low < high
    return dict(
        terms=len(P),
        priced=len(table),
        digest=digest.hexdigest(),
        lower=int((low * 10**12).floor().unique_fmpz()),
        upper=int((high * 10**12).ceil().unique_fmpz()),
    )


def verify(path):
    assert (
        (2 * arb.pi()).log() * N < 173779 * arb(2).log()
        and holder.B == 2**48
        and N == 65536
    )
    bare, weighted, U, D, signs = factors(path)
    numbers = []
    for j in (0, 1, 2, 4):
        w = j == 4
        i = 1 if w else j
        P = weighted if w else bare[j] * (-1 if j == 1 else 1)
        numbers.append(report(P, D[i], U, (60 if w else 24) ** 3, w, i in (1, 2)))
        print(j, numbers[-1], file=sys.stderr, flush=True)
    a, b, c, d = numbers
    pos = 2 * a["lower"] + c["lower"]
    hi = 2 * a["upper"] + c["upper"]
    bounds = [
        [pos - b["upper"], hi - b["lower"]],
        [pos // 9 - d["upper"], hi - b["lower"] // 9],
    ]
    assert min(x[0] for x in bounds) > 0
    return dict(
        disk=25,
        unit_and_negative=signs,
        units="10^-12",
        bare_absolute_345_and_weighted_negative=numbers,
        per_disk=bounds,
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(sys.argv[1] if len(sys.argv) > 1 else tmp)
        path.mkdir(parents=True, exist_ok=True)
        print(json.dumps(verify(path), indent=2))
