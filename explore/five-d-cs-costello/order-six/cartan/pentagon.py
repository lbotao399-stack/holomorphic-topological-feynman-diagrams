"""Two moving disks with a five-sided centre, class 1196."""

import repeat as rp
from flint import nmod_poly as poly
from flint import fmpz_mpoly_ctx
from fractions import Fraction as Q
from math import lcm
from math import prod, comb
from hashlib import sha256
from pathlib import Path
import subprocess, json, sys
from functools import cache
from itertools import product
import numpy as np
from sympy import primitive_root, isprime, prevprime

here = rp.here
edges = rp.lf.dm.tri.diags(rp.disks[1151])
assert rp.lf.dm.tri.orientation(rp.disks[1151]) == -1
bases = [
    None,
    [(2, 4, 3), (3, 3, 3), (2, 2, 3), (2, 3, 2), (2, 3, 4)],
    [(2, 3, 4), (2, 3, 2), (2, 2, 3), (2, 4, 3)],
]
maxn = [0, 359773, 438285]
radix = np.array([7, 6, 7, 4, 4, 5, 5, 5, 5, 7, 3])
step = np.cumprod(np.r_[1, radix[:-1]])
assert (step @ (radix - 1)) < 10**9
primes = [p for p in rp.lf.primes if p != 1073739817]
while len(primes) < 9:
    primes.append(int(prevprime(primes[-1] - 1000)))
assert len(set(primes)) == len(primes) and all(isprime(p) for p in primes)


def kernel(path, p):
    code = (here / "../color-spans/values.cpp").read_text().split("int main(")[0]
    code = code.replace("prime = 1000000007;", f"prime = {p};")
    code = code.replace(
        "scale=(F(-8)*U*U*t[18]).inverse();", "scale=U*U*U*U*U*t[18].inverse();"
    )
    code = code.replace(
        "F factor=scale;",
        """for(int i=0;i<6;i++){
    hol[i][0]=0;
    hol[i+6][0]=0;
    for(int e=1;e<=18;e++)hol[i][0]+=cycle[i][e]*t[e]*flow[0][e];
}
F factor=scale;""",
    )
    (path / "kernel.h").write_text(code)


def sample(path, p, m):
    file = path / f"p{p}-{m}.bin"
    if not file.exists() or file.stat().st_size != maxn[m] * (6 - m) * 4:
        kernel(path, p)
        exe = path / "pentagon"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-I",
                str(path),
                str(here / "pentagon.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        g = int(primitive_root(p))
        data = [
            m,
            *(i for e in edges for i in e),
            maxn[m],
            *(pow(g, int(k), p) for k in step),
        ]
        tmp = path / "open"
        with tmp.open("wb") as f:
            subprocess.run(
                [str(exe)],
                input=(" ".join(map(str, data))).encode(),
                stdout=f,
                check=True,
            )
        tmp.replace(file)
    v = np.fromfile(file, dtype="<i4").reshape(maxn[m], 6 - m)
    assert 0 <= v.min() <= v.max() < p
    return v


@cache
def split(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n - i + 1)]


@cache
def H(a, b, c, v, m):
    o = []
    for x in range(0, min(a, b) + 1):
        for y in range(0, min(b - x, c) + 1):
            for i in range((a - x) // 2 + 1):
                for k in range((c - y) // 2 + 1):
                    t = a - x - 2 * i - c + y + 2 * k + v
                    for j in range(max((b - x - y - 2) // 2, 0), (b - x - y) // 2 + 1):
                        r = b - x - y - 2 * j
                        if r <= 2 and -1 - (r == 1) - 2 * (m - 1) <= t <= 1 + (r == 1):
                            o.append(
                                (i, j, k, t, r, x, y, a - x - 2 * i, c - y - 2 * k)
                            )
    return np.array(o).reshape(-1, 9).astype(np.int16)


def support(m, j):
    B = bases[m][j]
    columns = []
    for (u, v, r), (x, z, y), (s, t, q) in product(*map(split, B)):
        a, b, c = 12 - u - x, 10 - v - y - s, 12 - z - t
        out = H(a, b, c, r - q, m)
        d0, d1, d2, w, l, i, k, U, V = out.T
        # Lifted monomial in d, B00 B10 B01 B21 B12 B22, h01 h12, R0 R2 X Y Z.
        cols = [d0, d1, d2, u, v, x, z, s, t, i, k, r, q, U, l, V]
        columns.append(
            np.column_stack([np.broadcast_to(g, (len(out),)) for g in cols]).astype(
                np.int16
            )
        )
    return np.concatenate(columns, axis=0)


def powers(x):
    w = x[:, 11] - x[:, 12] + x[:, 13] - x[:, 15]
    b = np.column_stack((x[:, :9], w + 4, x[:, 14]))
    assert np.all(b >= 0) and np.all(b < radix)
    indices = b @ step
    assert len(np.unique(indices)) == len(indices)
    return indices - 4 * step[9]


def modpow(x, k, p):
    y = np.ones(len(k), np.int64)
    k = k.copy() % (p - 1)
    while k.max():
        y = np.where(k & 1, y * x % p, y)
        x = x * x % p
        k //= 2
    return y


def invert(p, z, y):
    n = len(z)
    k = 64
    groups = [z[i : i + k] for i in range(0, n, k)]

    def combine(q):
        while len(q) > 1:
            q = [u * v for u, v in zip(q[::2], q[1::2])] + q[(len(q) // 2) * 2 :]
        return q[0]

    tree = [[combine([poly([-int(v), 1], p) for v in g]) for g in groups]]
    while len(tree[-1]) > 1:
        q = tree[-1]
        tree.append([a * b for a, b in zip(q[::2], q[1::2])] + q[(len(q) // 2) * 2 :])
    d = tree[-1][0]
    N = (poly(list(map(int, y)), p).mul_low(d.reverse(n), n)).reverse(n - 1)
    der = d.derivative()

    def evaluate(f):
        v = [f]
        for row in tree[-2::-1]:
            v = [v[i // 2] % u for i, u in enumerate(row)]
        return np.array(
            [int(a(int(t))) for a, g in zip(v, groups) for t in g], np.int64
        )

    l = evaluate(N)
    r = evaluate(der) * z % p
    assert r.min() > 0
    inv = np.ones(n, np.int64)
    x = r.copy()
    k = p - 2
    while k:
        if k & 1:
            inv = inv * x % p
        x = x * x % p
        k //= 2
    return l * inv % p


ctx = fmpz_mpoly_ctx.get(
    (
        "d0",
        "d1",
        "d2",
        "B00",
        "B10",
        "B01",
        "B21",
        "B12",
        "B22",
        "h01",
        "h12",
        "R0",
        "R2",
        "X",
        "Y",
        "Z",
    )
)
d0, d1, d2 = ctx.gens()[:3]
a, b, R0, R2, X, Y, Z = ctx.gens()[9:]
delta = d0 * d1 * d2 - d2 * a * a - d0 * b * b - d1 * X**2 * Z**2 - 2 * a * b * X * Z


def recover(p, m, j, y):
    E = support(m, j)
    k = powers(E)
    t = modpow(int(primitive_root(p)), k, p)
    n = len(E)
    assert n <= len(y)
    c = invert(p, t, y[:n])
    c[c > p // 2] -= p
    assert abs(c).max() < 10**6
    W = ctx.from_dict({tuple(map(int, E[i])): int(c[i]) for i in np.flatnonzero(c)})
    H, r = divmod(W, delta**2)
    assert not r
    return H


def target(m, t):
    if m == 1:
        return rp.lf.moving_sign.cleared(rp.disks[1151], t)
    f = (0, 2, 1, 6, 4, 8, 3, 5, 7)
    z = rp.disks[1213]
    e = [tuple(sorted((f[i], f[j]))) for i, j in rp.lf.dm.tri.diags(z)]
    I = [edges.index(i) for i in e]
    assert (
        sorted(e) == edges
        and rp.lf.dm.tri.sign(I)
        * rp.lf.dm.tri.sign(f[3:])
        * rp.lf.dm.tri.orientation(z)
        == -1
    )
    return rp.lf.moving_sign.cleared(z, [t[i] for i in I])


def evaluate(m, W, t):
    def read(i, j):
        return t[edges.index(tuple(sorted((i, j))))]

    a, b, c, d, e = [read(6, i) for i in (0, 2, 4, 5, 8)]
    L = a + b + c + d + e
    A = [read(3, i) for i in (1, 0, 4, 5)]
    B = [read(7, i) for i in ((1, 2, 8, 5) if m == 1 else (2, 1, 5, 8))]
    U = sum(A)
    V = sum(B)

    def x(i, j):
        return Q(A[i] * A[j], U)

    def y(i, j):
        return Q(B[i] * B[j], V)

    bb = B if m == 1 else [B[1], B[0], B[3], B[2]]

    def r(i, j):
        return Q(bb[i] * bb[j], V)

    B00 = read(0, 4) + x(1, 2) + Q(a * c, L)
    B01 = x(0, 2)
    B10 = x(1, 3) + Q(a * d, L)
    B11 = read(1, 5) + x(0, 3) + r(0, 3)
    B12 = r(1, 3) + Q(b * d, L)
    B21 = r(0, 2)
    B22 = read(2, 8) + r(1, 2) + Q(b * e, L)
    h01 = read(4, 5) + x(2, 3) + Q(c * d, L)
    h12 = read(5, 8) + r(2, 3) + Q(d * e, L)
    d0 = B00 + B01 + h01 + Q(c * (b + e), L)
    d1 = B10 + B11 + B12 + h01 + h12
    d2 = B21 + B22 + h12 + Q(e * (a + c), L)
    args = [d0, d1, d2, B00, B10, B01, B21, B12, B22, h01, h12]
    # B11 is the fixed exterior degree pivot and is restored in the physical evaluation.
    scale = lcm(*(z.denominator for z in args + [B11]))
    vec = [int(z * L * scale**2) for z in args] + [w * scale for w in (a, b, c, d, e)]
    factors = [1]
    if m == 1:
        factors += [Q(A[0], A[1])]
    factors += [y(0, 0) * L * scale**2, y(0, 1) * L * scale**2, Q(B[0], B[1])]
    num = sum(f * int(w(*vec, int(B11 * L * scale**2))) for f, w in zip(factors, W))
    value = Q(num * (U * V) ** 4, L**12 * scale**31)
    assert value.denominator == 1
    return int(value)


full = fmpz_mpoly_ctx.get((*ctx.names(), "B11"))


def restore(m, j, w):
    return full.from_dict(
        {
            tuple(map(int, u)) + (bases[m][j][1] - int(u[5]) - int(u[6]),): int(c)
            for u, c in w.terms()
        }
    )


def check(p, m, j, poly0, v):
    # Evaluate the quotient by a power-sum series and restore the sampled determinant.
    x = np.array(list(poly0.monoms()), dtype=np.int16)
    g = int(primitive_root(p))
    z = modpow(g, powers(x), p)
    pairs = [
        (poly([int(c) * int(t) % p], p), poly([1, -int(t)], p))
        for t, c in zip(z, poly0.coeffs())
    ]
    while len(pairs) > 1:
        pairs = [
            (a * d + b * c, b * d) for (a, b), (c, d) in zip(pairs[::2], pairs[1::2])
        ] + pairs[len(pairs) // 2 * 2 :]
    A, B = pairs[0]
    n = len(v)
    y = A.mul_low(B.inverse_series_trunc(n), n)
    u = np.zeros(n, dtype=np.int64)
    u[: len(y)] = list(map(int, y.coeffs()))
    t = np.arange(1, n + 1)
    a, b, c = [modpow(g, t * s, p) for s in step[:3]]
    D = (a * b % p * c - a - b - c - 2) % p
    assert D.min() > 0 and np.array_equal(u * D % p * D % p, v[:, j])


def bounded(m, j, H):
    s = H * delta**2
    E = support(m, j)
    words = set(map(tuple, np.array(list(s.monoms()), np.int16).tolist()))
    for v in E:
        words.discard(tuple(map(int, v)))
    assert not words
    return max(map(lambda v: abs(int(v)), s.coeffs()))


def height():
    return 2 * comb(17, 6) * 15 * 6**3 * 32**11 * 3072 * 66**21 * 32**7 * 3 * 50


def proposal(path, m):
    v = sample(path, primes[0], m)
    return [recover(primes[0], m, j, v[:, j]) for j in range(6 - m)]


def report(path, m, C):
    H = [restore(m, j, w) for j, w in enumerate(C)]
    result = dict(motion=m, grids=maxn[m], coefficients=[], controls=[], sha256=[])
    for j, w in enumerate(C):
        bound = bounded(m, j, w)
        assert height() + bound < prod(primes)
        result["coefficients"].append(
            dict(
                ambient=len(support(m, j)),
                lifted_abs_max=bound,
                stats=rp.lf.report(w),
                sha256=rp.lf.digest(w),
            )
        )
    for t in [[1] * 18, list(range(1, 19)), [v * v + 1 for v in range(18)]]:
        z = evaluate(m, H, t)
        assert z == target(m, t)
        result["controls"].append(z)
    for p in primes:
        v = sample(path, p, m)
        result["sha256"].append(sha256(v.tobytes()).hexdigest())
        for j, w in enumerate(C):
            check(p, m, j, w, v)
    return result


def verify(path, coeff=None):
    if coeff is None:
        coeff = [proposal(path, m) for m in [1, 2]]
    return dict(
        primes=primes,
        edges=edges,
        bound=height(),
        disks={
            str(j): report(path, m, w)
            for m, (j, w) in enumerate(zip([1151, 1213], coeff), 1)
        },
        relations=[
            [i, j]
            for i, v in enumerate(coeff[0])
            for j, w in enumerate(coeff[1])
            if v == w and bases[1][i] == bases[2][j]
        ],
    )


if __name__ == "__main__":
    from tempfile import TemporaryDirectory

    with TemporaryDirectory() as d:
        print(
            json.dumps(
                verify(Path(sys.argv[1] if len(sys.argv) > 1 else d).resolve()),
                indent=2,
            )
        )
