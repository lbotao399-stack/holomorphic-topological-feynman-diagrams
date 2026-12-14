"""Triple degree-four elimination and projective lift on disk 1153."""

from pathlib import Path
from functools import cache
from hashlib import sha256
from math import prod, lcm, factorial, comb
import subprocess, json, sys
from tempfile import TemporaryDirectory
import numpy as np
from flint import fmpq_mat, fmpz_mpoly_ctx
import sympy as sy
import disk_map as dm
import moving_sign

here = Path(__file__).resolve().parent
T = dm.tri.tri(6)[1153]
edges = dm.tri.diags(T)
assert dm.tri.orientation(T) == 1
primes = [int(sy.prevprime(2**30 - 1000 * i)) for i in range(8)]


def samples(path, prime):
    out = path / f"lift64-{prime}.bin"
    if not out.exists() or out.stat().st_size != 3888000:
        code = (here / "../color-spans/values.cpp").read_text().split("int main(")[0]
        code = code.replace("prime = 1000000007;", f"prime = {prime};")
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
                str(here / "lift64.cpp"),
                "-o",
                str(path / "run"),
            ],
            check=True,
        )
        with out.open("wb") as f:
            subprocess.run(
                [str(path / "run")],
                input=" ".join(str(x) for e in edges for x in e).encode(),
                stdout=f,
                check=True,
            )
    values = np.fromfile(out, dtype="<i4").astype(np.int64)
    assert 0 <= values.min() <= values.max() < prime
    return values.reshape(6, 6, 6, 6, 15, 10, 5)


beta = [(2, 4, 3), (2, 3, 3), (2, 2, 3), (2, 3, 2), (2, 3, 3)]
weights = [(7, 7, 7), (7, 6, 7), (7, 7, 7), (7, 7, 7), (7, 6, 7)]
ctx = fmpz_mpoly_ctx.get(
    tuple(f"B{i}{j}" for i in range(3) for j in range(3))
    + ("h01", "h12", "h02", "d0", "d1", "d2")
)
h, g, k, x, y, z = ctx.gens()[9:]
delta = x * y * z - z * h * h - x * g * g - y * k * k - 2 * h * g * k


@cache
def split(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]


@cache
def matrix(n):
    ex = [(i,) for i in range(6)] if n == 5 else [u[:2] for u in split(n)]
    V = fmpq_mat(
        [
            [prod((x + (3 if n == 5 else 1)) ** k for x, k in zip(w, g)) for g in ex]
            for w in ex
        ]
    )
    d = factorial(n)
    W = d * V.inv()
    assert all(v.denominator == 1 and abs(v) < 10**6 for v in W.entries())
    return np.array(W.tolist(), dtype=np.int64)


def invert(v, p):
    a = v
    for j, n in enumerate([5, 5, 5, 2, 4, 3]):
        w = matrix(n)
        u = w @ a.reshape(len(w), -1) % p
        v1 = u * pow(factorial(n), -1, p) % p
        a = v1.reshape(a.shape)
        a = np.moveaxis(a, 0, 5)
    a[a > p // 2] -= p
    return a


def poly(a, j):
    out = {}
    for i, l, m, b0, b1, b2 in zip(*np.nonzero(a)):
        d = tuple(map(int, (i, l, m)))
        c = int(a[i, l, m, b0, b1, b2])
        C = [split(n)[b] for n, b in zip((2, 4, 3), (b0, b1, b2))]
        rows = list(zip(*[(u, v, n - u - v) for (u, v, _), n in zip(C, beta[j])]))
        R = [w + 4 - 2 * q - sum(t) for w, q, t in zip(weights[j], d, rows)]
        assert sum(R) % 2 == 0
        ex = sum(rows, ()) + tuple(sum(R) // 2 - R[t] for t in (2, 0, 1)) + d
        assert min(ex) >= 0, (j, c, ex)
        out[ex] = c
    return ctx.from_dict(out)


def report(a):
    return [
        len(a),
        int(min(a.coeffs())),
        int(max(a.coeffs())),
        int(sum(map(abs, a.coeffs()))),
    ]


def proposal(path):
    a = invert(samples(path, primes[0]), primes[0])
    W = []
    for j in range(5):
        v, r = divmod(poly(a[..., j], j), delta**2)
        assert not r
        W.append(v)
    return W


def evaluate(W, t):
    from fractions import Fraction as Q

    def value(i, j):
        return t[edges.index(tuple(sorted((i, j))))]

    core = (4, 5, 8)
    B = [[Q(value(i, core[j])) if i == j else Q(0) for j in range(3)] for i in range(3)]
    h = []
    basis = [1]
    scale = 1
    for i, j, s in [(1, 0, 3), (1, 2, 7), (0, 2, 6)]:
        x, y, u, v = [value(s, n) for n in (i, j, core[i], core[j])]
        a = x + y + u + v
        scale *= a**4
        B[i][i] += Q(x * u, a)
        B[j][j] += Q(y * v, a)
        B[i][j] = Q(y * u, a)
        B[j][i] = Q(x * v, a)
        h.append(value(core[i], core[j]) + Q(u * v, a))
        if s == 3:
            basis.append(Q(x * u, a))
        if s == 7:
            basis.extend([Q(x * x, a), Q(x * y, a), Q(x * u, a)])
    d = [sum(B[i]) + h[i] + h[(i + 2) % 3] for i in range(3)]
    args = sum(B, []) + h + d
    den = lcm(*(q.denominator for q in args))
    assert all((q * den).denominator == 1 for q in args)
    p = [int(q * den) for q in args]
    value = (
        sum(v * Q(int(w(*p)), den ** int(w.total_degree())) for w, v in zip(W, basis))
        * scale
    )
    assert value.denominator == 1
    return int(value)


def digest(w):
    return sha256(
        json.dumps(
            sorted([list(map(int, u)), int(v)] for u, v in w.terms()),
            separators=(",", ":"),
        ).encode()
    ).hexdigest()


def verify(path):
    W = proposal(path)
    streams = []
    for i, p in enumerate(primes):
        v = samples(path, p)
        streams.append(sha256(v.astype("<i4").tobytes()).hexdigest())
        a = invert(v, p)
        if not i:
            a0 = a
        else:
            assert np.array_equal(a, a0)
    original = (
        3 * comb(17, 6) * 15 * 30**3 * 2**11 * 24000 * 512**7 * 126**6 * 12**9 * 50
    )
    candidate = (
        max(
            report(w)[-1] * 8 ** (int(w.total_degree()) - sum(b)) * 5 ** sum(b)
            for w, b in zip(W, beta)
        )
        * 512**2
    )
    assert original + candidate < prod(primes)
    controls = []
    for t in [
        [1] * 18,
        list(range(1, 19)),
        [(i**3 + 7 * i + 1) % 17 + 1 for i in range(18)],
    ]:
        u = evaluate(W, t)
        assert u == moving_sign.cleared(T, t)
        controls.append(dict(t=t, cleared=u))
    return dict(
        disk=1153,
        sectors=special(W),
        edges=edges,
        primes=primes,
        grid=194400,
        stream_sha256=streams,
        trial_bound=original,
        proposal_bound=candidate,
        coefficients=[dict(stats=report(w), sha256=digest(w)) for w in W],
        controls=controls,
    )


def special(W):
    ctx2 = fmpz_mpoly_ctx.get(("u", "v"))
    u, v = ctx2.gens()
    one = ctx2.constant(1)
    args = (
        [u if i == j else one for i in range(3) for j in range(3)]
        + [v] * 3
        + [u + 2 + 2 * v] * 3
    )
    Q = (
        -(u * u + 2 * u + 3)
        * (u - 1)
        * (u + 3 * v + 2) ** 2
        * (v + 1) ** 4
        * (u + 2) ** 4
    )
    assert [w.compose(*args) for w in W] == [
        Q * (u - 1),
        0,
        Q * (u + 3 * v + 2),
        Q * (u + 3 * v + 2),
        Q * (u - 1),
    ]
    B = [5, 2, 2, 1, 6, 4, 1, 4, 6]
    h = [1, 2, 1]
    d = [sum(B[3 * i : 3 * i + 3]) + h[i] + h[(i + 2) % 3] for i in range(3)]
    ans = [int(w(*(B + h + d))) for w in W]
    c, a, r, s, b = ans
    assert a < 0 and min(c + a * B[4], r, s, b) > 0
    assert all(2 * B[4 * i] > sum(B[3 * i : 3 * i + 3]) for i in range(3))
    return dict(symmetric=True, B=B, h=h, d=d, positive=ans, strict=c + a * B[4])


if __name__ == "__main__":
    with TemporaryDirectory() as d:
        print(
            json.dumps(
                verify(Path(sys.argv[1] if len(sys.argv) > 1 else d).resolve()),
                indent=2,
            )
        )
