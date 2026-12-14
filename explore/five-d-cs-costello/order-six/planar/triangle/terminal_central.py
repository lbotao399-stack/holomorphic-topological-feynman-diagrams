"""Exact lift and coefficient tests on the central terminal placement."""

from marked_four import Q, Poly, PrimeMatrix, PRIMES, values
import tri
import numpy as np
from pathlib import Path
from flint import fmpz
from hashlib import sha256
import tempfile, subprocess, sys, json
from itertools import permutations
from math import prod, comb

C = Poly.get(tuple("abcdefghijklmnop"))
V = C.gens()


def calc(stream, p):
    z = (
        np.fromfile(stream, dtype="<i4")
        .reshape(4, 4, 4, 3, 6, 6, 3, 3, 3)
        .astype(np.int64)
    )
    for i, n in enumerate(z.shape):
        u = 12 if i < 3 else (16 if i == 3 else 1)
        A = [[pow(x, k, p) for k in range(n)] for x in range(u, u + n)]
        B = np.array(PrimeMatrix(A, p).inv().tolist(), dtype=np.int64)
        z = np.moveaxis(z, i, 0)
        y = np.zeros_like(z)
        for j in range(n):
            y = (y + B[:, j, None, None, None, None, None, None, None, None] * z[j]) % p
        z = np.moveaxis(y, 0, i)
    z[z > p // 2] -= p
    return z


def tensor(z):
    out = {}
    for ix in zip(*np.nonzero(z)):
        d0, d1, d2, d3, e, f, a, b, c = map(int, ix)
        g = 5 - e - f - 2 * d3
        A = 7 - a - b - e - 2 * d0
        B = 7 - (2 - a) - c - f - 2 * d1
        D = 7 - (2 - b) - (2 - c) - g - 2 * d2
        tt = A + B + D
        assert not tt % 2
        vals = (
            a,
            2 - a,
            b,
            2 - b,
            c,
            2 - c,
            tt // 2 - D,
            tt // 2 - B,
            e,
            tt // 2 - A,
            f,
            g,
            d0,
            d1,
            d2,
            d3,
        )
        assert min(vals) >= 0 and sum(vals) == 16, (ix, z[ix], vals)
        out[vals] = int(z[ix])
    assert len(out) == np.count_nonzero(z)
    return C.from_dict(out)


def chart(V):
    d3, d4, d5 = [
        sum(V[i] for i in S) for S in [[0, 2, 6, 7], [1, 4, 6, 9], [3, 5, 7, 9]]
    ]
    M = [[d3, -V[6], -V[7]], [-V[6], d4, -V[9]], [-V[7], -V[9], d5]]
    D = sum(
        tri.sign(p) * prod(M[i][p[i]] for i in range(3)) for p in permutations(range(3))
    )
    R = [
        [
            sum(
                tri.sign(p) * prod(M[i][p[i]] for i in range(3) if i != j)
                for p in permutations(range(3))
                if p[j] == k
            )
            for k in range(3)
        ]
        for j in range(3)
    ]
    b = [V[i] for i in [8, 10, 11]]
    w = [sum(x * y for x, y in zip(row, b)) for row in R]
    return (d3, d4, d5), D, b, w, sum(x * y for x, y in zip(w, b))


def verify_grid(path):
    E = tri.diags(tri.tri(4)[47])
    assert E == [
        (0, 3),
        (0, 4),
        (1, 3),
        (1, 5),
        (2, 4),
        (2, 5),
        (3, 4),
        (3, 5),
        (3, 6),
        (4, 5),
        (4, 6),
        (5, 6),
    ]
    assert tri.orientation(tri.tri(4)[47]) == 1
    assert len(set(PRIMES)) == len(PRIMES) and all(fmpz(p).is_prime() for p in PRIMES)
    grids = []
    base = None
    for p in PRIMES:
        cache = path / f"terminal_central-{p}.bin"
        if not cache.exists():
            with tempfile.TemporaryDirectory() as d:
                binary = Path(d) / "test"
                subprocess.run(
                    [
                        "g++",
                        "-O3",
                        "-std=c++17",
                        f"-DPRIME={p}",
                        str(Path(__file__).with_suffix(".cpp")),
                        "-o",
                        str(binary),
                    ],
                    check=True,
                )
                raw = subprocess.check_output([str(binary)])
                assert len(raw) == 4 * 186624
                cache.write_bytes(raw)
        grids.append(sha256(cache.read_bytes()).hexdigest())
        x = calc(cache, p)
        if base is None:
            base = x
        else:
            assert np.array_equal(x, base)
    Z = tensor(base)
    assert len(Z) == 2961
    upper = comb(11, 3) * 2**8 * 5 * 45**6 * 18**20 * 2**12
    size = sum(map(abs, Z.coeffs())) * 18**16
    assert upper + size < prod(PRIMES)
    controls = []
    for j in range(4):
        t = [1 + ((j * k**3 + j**2 * k + 3 * j) % 13) for k in range(12)]
        weights = t + [
            sum(t[i] for i in S)
            for S in [[0, 2, 6, 7, 8], [1, 4, 6, 9, 10], [3, 5, 7, 9, 11], [8, 10, 11]]
        ]
        direct = values(tri.tri(4)[47], list(map(Q, t)))[-1]
        assert direct == Z(*weights)
        controls.append(direct)
    return Z, dict(
        grids=grids, terms=len(Z), controls=controls, bound=int(upper + size)
    )


def report(path):
    Z, out = verify_grid(path)
    D, d, b, w, B = chart(V)
    z = []
    for j in [2, 1, 0]:
        P = sum(
            (
                v * prod(V[i] ** int(k[i]) for i in range(15))
                for k, v in Z.terms()
                if k[-1] == j
            ),
            C.constant(0),
        )
        z.append(P.compose(*(V[:12] + D + (0 * V[0],))))
    X, Y, T = z

    def row(v):
        coeff = v.coeffs()
        return [len(v), int(min(coeff)), int(max(coeff)), int(sum(coeff))]

    out["unshifted"] = [row(v) for v in z]
    out["middle"] = row(d * Y + 2 * B * X)
    out["positive"] = [
        row(X),
        row(d * Y + 3 * B * X),
        row(d * d * T + B * (d * Y + B * X)),
    ]
    assert all(x[1] > 0 for x in out["positive"])
    return out


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(sys.argv[1] if len(sys.argv) > 1 else tmp)
        path.mkdir(parents=True, exist_ok=True)
        print(json.dumps(report(path), indent=2))
