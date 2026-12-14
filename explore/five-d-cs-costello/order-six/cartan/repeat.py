"""Two moving orientations on the three-centre core with a repeated diagonal."""

from pathlib import Path
from functools import cache
from hashlib import sha256
from math import factorial, prod, comb, lcm
from tempfile import TemporaryDirectory
import subprocess, json, sys

import numpy as np
from flint import fmpq_mat, fmpz_mpoly_ctx
import lift64 as lf

here = lf.here
disks = lf.dm.tri.tri(6)
T = disks[1333]
edges = lf.dm.tri.diags(T)
assert lf.dm.tri.orientation(T) == 1


def shape(m):
    return (6, 7, 6, 4, 20 if m == 1 else 10, 10 if m == 1 else 15, 7 if m == 1 else 5)


def samples(path, p, m):
    out = path / f"repeat-{p}-{m}.bin"
    if not out.exists() or out.stat().st_size != 4 * prod(shape(m)):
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
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-I",
                str(path),
                str(here / "repeat.cpp"),
                "-o",
                str(path / "run"),
            ],
            check=True,
        )
        with out.open("wb") as f:
            subprocess.run(
                [str(path / "run")],
                input=(
                    str(m) + " " + " ".join(str(x) for e in edges for x in e)
                ).encode(),
                stdout=f,
                check=True,
            )
    v = np.fromfile(out, dtype="<i4").astype(np.int64)
    assert 0 <= v.min() <= v.max() < p
    return v.reshape(shape(m))


ctx = fmpz_mpoly_ctx.get(
    (
        "B00",
        "B01",
        "B02",
        "B11",
        "B12",
        "B20",
        "B21a",
        "B21b",
        "B22",
        "h01",
        "h12",
        "h02",
        "d0",
        "d1",
        "d2",
    )
)
h, g, k, x, y, z = ctx.gens()[9:]
delta = x * y * z - z * h * h - x * g * g - y * k * k - 2 * h * g * k


def signs(m):
    if m == 1:
        return [(), (1, 1), (1, 4), (1, 3), (1, 1), (1, 2), (1, 4)]
    return [(), (2, 5), (2, 2), (2, 1), (2, 5)]


def weights(m, j):
    a = signs(m)[j]
    return tuple(v - a.count(i) for i, v in enumerate([3, 4 - m, 2 + m, 7, 8, 6]))


@cache
def split(n, k):
    if k == 1:
        return [(i,) for i in range(n + 1)]
    return [(i,) + t for i in range(n + 1) for t in split(n - i, k - 1)]


@cache
def matrix(n, k, b):
    ex = split(n, k)
    V = fmpq_mat([[prod((x + b) ** i for x, i in zip(w, g)) for g in ex] for w in ex])
    W = factorial(n) * V.inv()
    assert all(v.denominator == 1 and abs(v) < 10**7 for v in W.entries())
    return np.array(W.tolist(), dtype=np.int64)


def invert(a, p, m):
    for n, k, b in [
        (5, 1, 3),
        (6, 1, 3),
        (5, 1, 3),
        (3, 1, 1),
        (4 - m, 3, 1),
        (2 + m, 2, 1),
    ]:
        w = matrix(n, k, b)
        u = w @ a.reshape(len(w), -1) % p
        a = np.moveaxis((u * pow(factorial(n), -1, p) % p).reshape(a.shape), 0, 5)
    a[a > p // 2] -= p
    return a


def poly(a, m, j):
    out = {}
    b0, b1, b2, *w = weights(m, j)
    for i, l, n, a0, a1, a2 in zip(*np.nonzero(a)):
        d = tuple(map(int, (i, l, n)))
        c = int(a[i, l, n, a0, a1, a2])
        P, Q, R = split(4 - m, 3)[a1]
        U, V = split(2 + m, 2)[a2]
        B = (int(a0), P, U, Q, V, b0 - int(a0), b1 - P - Q - R, R, b2 - U - V)
        S = [v + 4 - 2 * di - sum(t) for v, di, t in zip(w, d, (B[:3], B[3:5], B[5:]))]
        assert sum(S) % 2 == 0
        ex = B + tuple(sum(S) // 2 - S[t] for t in (2, 0, 1)) + d
        assert min(ex) >= 0, (j, c, ex)
        out[ex] = c
    return ctx.from_dict(out)


def proposal(path, m):
    p = lf.primes[0]
    a = invert(samples(path, p, m), p, m)
    W = []
    for j in range(a.shape[-1]):
        z = poly(a[..., j], m, j)
        y, r = divmod(z, delta**2)
        assert not r
        W.append(y)
    return W


def target(m, t):
    if m == 1:
        return lf.moving_sign.cleared(T, t)
    z = disks[1783]
    f = [0, 2, 1, 4, 3, 6, 8, 5, 7]
    ee = [tuple(sorted((f[i], f[j]))) for i, j in lf.dm.tri.diags(z)]
    ind = [edges.index(e) for e in ee]
    assert sorted(ee) == edges
    assert lf.dm.tri.sign(ind) * lf.dm.tri.orientation(z) * lf.dm.tri.sign(f[3:]) == 1
    return lf.moving_sign.cleared(z, [t[i] for i in ind])


def evaluate(W, t, m):
    from fractions import Fraction as Q

    def read(i, j):
        return t[edges.index(tuple(sorted((i, j))))]

    data = {
        (0, 3): read(0, 3),
        (1, 3): read(1, 3),
        (1, 7): read(1, 7),
        (2, 6): read(2, 6),
        (3, 6): read(3, 6),
        (6, 7): read(6, 7),
    }
    scale = 1
    basis = [1]

    def star(c, z):
        nonlocal scale
        r = [read(c, i) for i in z]
        S = sum(r)
        scale *= S**4
        for i in range(4):
            e = tuple(sorted((z[i], z[(i + 1) % 4])))
            if e in data:
                data[e] += Q(r[i] * r[(i + 1) % 4], S)
        return (
            Q(r[0] * r[2], S),
            Q(r[1] * r[3], S),
            [Q(r[0] * r[i], S) for i in (0, 1, 3)],
        )

    p, v, x = star(4, [2, 0, 3, 6])
    q, h, y = star(5, [1, 7, 6, 3])
    if m == 1:
        a, b, z = star(8, [1, 2, 6, 7])
        basis += y + z
    else:
        b, a, z = star(8, [2, 1, 7, 6])
        basis += [x[-1]] + z
    B = [data[0, 3], data[1, 3], p, data[1, 7], b, v, a, q, data[2, 6]]
    H = [h, data[6, 7], data[3, 6]]
    d = [sum(r) + H[i] + H[(i + 2) % 3] for i, r in enumerate((B[:3], B[3:5], B[5:]))]
    args = B + H + d
    den = lcm(*(q.denominator for q in args))
    a = [int(q * den) for q in args]
    value = (
        sum(v * Q(int(w(*a)), den ** int(w.total_degree())) for w, v in zip(W, basis))
        * scale
    )
    assert value.denominator == 1
    return int(value)


def verify(path):
    reset = (
        7 * comb(17, 6) * 15 * 82**3 * 2**11 * 160000 * 729**7 * 226**6 * 13**9 * 200
    )
    out = dict(edges=edges, primes=lf.primes, original_bound=reset)
    coeff = []
    for m in (2, 1):
        W = proposal(path, m)
        coeff.append(W)
        stream = []
        for p in lf.primes:
            v = samples(path, p, m)
            stream.append(sha256(v.astype("<i4").tobytes()).hexdigest())
            a = invert(v, p, m)
            if p == lf.primes[0]:
                a0 = a
            else:
                assert np.array_equal(a, a0)
        bound = max(lf.report(w)[-1] * 9 ** int(w.total_degree()) for w in W) * 729**2
        assert reset + bound < prod(lf.primes)
        controls = []
        for t in [[1] * 18, list(range(1, 19)), [i * i + 1 for i in range(18)]]:
            z = evaluate(W, t, m)
            assert z == target(m, t)
            controls.append(dict(t=t, cleared=z))
        out[str([1333, 1783][m - 1])] = dict(
            motion=m,
            grid=prod(shape(m)[:-1]),
            candidate_bound=bound,
            stream_sha256=stream,
            coefficients=[dict(stats=lf.report(w), sha256=lf.digest(w)) for w in W],
            controls=controls,
        )
    out["relations"] = [
        [i, j, s]
        for i, v in enumerate(coeff[1])
        for j, w in enumerate(coeff[0])
        for s in [1, -1]
        if v == s * w
    ]
    return out


if __name__ == "__main__":
    with TemporaryDirectory() as d:
        print(
            json.dumps(
                verify(Path(sys.argv[1] if len(sys.argv) > 1 else d).resolve()),
                indent=2,
            )
        )
