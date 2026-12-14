"""Exact marked signs at four vertices. Requires NumPy, python-flint and a C++17 compiler."""

from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations
from math import comb, prod
from pathlib import Path
import json
import subprocess
import sys
import tempfile

import numpy as np
from flint import (
    fmpq as Q,
    fmpq_mat as M,
    fmpz_mat as Z,
    fmpz,
    fmpz_mpoly_ctx as Poly,
    nmod_mat as PrimeMatrix,
)
import tri
from static import structure

HERE = Path(__file__).resolve().parent


@cache
def frame(T):
    E = tri.diags(T)
    C = Z([[int(a == i) - int(b == i) for i in range(7)] for a, b in E])
    d = Z([r[3:] for r in C.tolist()])
    out = []
    for I in combinations(range(11), 3):
        J = tuple(i for i in range(11) if i not in I)
        sig = -tri.orientation(T) * tri.sign(I + J)
        rows = [list(d.tolist()[j]) for j in I]
        a = [
            sig * (-1) ** s * int(Z([r[:s] + r[s + 1 :] for r in rows]).det())
            for s in range(4)
        ]
        if any(a):
            out.append((I, J, a))
    return C, d, out


def values(T, t):
    C, d, out = frame(T)
    L = C.transpose() * M([[u * v for v in r] for r, u in zip(C.tolist(), t)])
    N = M([r[3:] for r in L.tolist()[3:]])
    U = N.det()
    V = N.inv()
    Y = V * M([[-r[1], -r[2]] for r in L.tolist()[3:]])
    x = C * M([[0, 0], [1, 0], [0, 1]] + Y.tolist())
    H = [[int(d[i, r]) * x[i, j] for i in range(11)] for j in [0, 1] for r in range(4)]
    A = d * V
    R = A * d.transpose()
    O = [0] * 4
    for (a, b, c), J, sg in out:
        m = M([[r[j] for j in J] for r in H]).det()
        if not m:
            continue
        for r, s in enumerate(sg):
            if not s:
                continue
            y, z, w = [A[i, r] for i in [a, b, c]]
            O[r] += (
                s
                * m
                * (2 * y * z * w - V[r, r] * (y * R[b, c] + z * R[c, a] + w * R[a, b]))
            )
    vals = [O[i] * U**5 / t[-1] for i in range(4)]
    assert all(v.q == 1 for v in vals)
    return [int(v) for v in vals]


def calc(stream, p):
    z = (
        np.fromfile(stream, dtype="<i4")
        .reshape(5, 4, 5, 5, 8, 3, 3, 3, 4)
        .astype(np.int64)
    )
    for i, n in enumerate(z.shape[:-1]):
        u = 11 if i < 4 else 1
        V = (
            [[pow(x, k, p) for k in range(n)] for x in range(u, u + n)]
            if i < 7
            else [[1, 1, 1], [1, 2, 1], [1, 1, 2]]
        )
        W = np.array(PrimeMatrix(V, p).inv().tolist(), dtype=np.int64)
        z = np.moveaxis(z, i, 0)
        y = np.zeros(z.shape, dtype=np.int64)
        for j in range(n):
            y = (y + W[:, j, None, None, None, None, None, None, None, None] * z[j]) % p
        z = np.moveaxis(y, 0, i)
    z[z > p // 2] -= p
    return z


def polys(z):
    ctx = Poly.get(tuple(f"x{i}" for i in range(16)))
    for j in range(4):
        q = z[..., j]
        out = {}
        for ix in zip(*np.nonzero(q)):
            d = list(map(int, ix[:4]))
            e, a, b, c = map(int, ix[4:])
            beta = [a, 2 - a, int(c == 1), int(c == 2), int(c == 0), b, 2 - b]
            r = [
                8 - int(i == 1) - 4 * int(i == j) - 2 * d[i] - u
                for i, u in enumerate(
                    [a + beta[2], 2 - a + b, beta[3], 2 - b + beta[4]]
                )
            ]
            l = r[3] - e
            k = r[2] - l
            t = r[1] - e + r[0] + k
            assert not t % 2
            index = tuple(
                beta + [t // 2 - k, t // 2 - r[1] + e, t // 2 - r[0], e, l] + d
            )
            assert min(index) >= 0, (j, ix, q[ix], index)
            out[index] = int(q[ix])
        yield ctx.from_dict(out)


PRIMES = (1073741789, 1073740819, 1073739817, 1073738821, 1073737771, 1073736817)
WITNESSES = {
    (9, 3): [1, 27, 20, 3, 27, 10, 8, 4, 11, 11, 26, 10],
    (9, 4): [31, 3, 12, 28, 8, 28, 9, 17, 23, 8, 2, 31],
    (9, 5): [8, 13, 13, 27, 11, 20, 30, 15, 1, 5, 18, 2],
    (13, 3): [2, 1, 8192, 4, 2, 16384, 1, 8192, 8192, 4, 16, 4096],
    (22, 5): [16, 4096, 128, 2, 4096, 2048, 512, 4, 1024, 8, 4096, 16],
    (47, 6): [8, 8192, 16384, 2, 16384, 2, 64, 1, 8, 1, 1024, 32768],
}


def maps(S, T):
    edges = tri.diags(T)
    for a in permutations(range(3)):
        for b in permutations(range(3, 7)):
            f = a + b
            e = [tuple(sorted((f[u], f[v]))) for u, v in tri.diags(S)]
            if sorted(e) == edges:
                yield f, [e.index(k) for k in edges]


def data(path):
    assert len(set(PRIMES)) == len(PRIMES) and all(fmpz(p).is_prime() for p in PRIMES)
    receipts = []
    for j, p in enumerate(PRIMES):
        sample = path / f"marked_four-{p}.bin"
        if not sample.exists():
            with tempfile.TemporaryDirectory() as d:
                binary = Path(d) / "run"
                subprocess.run(
                    [
                        "g++",
                        "-O3",
                        "-std=c++17",
                        f"-DPRIME={p}",
                        str(HERE / "marked_four.cpp"),
                        "-o",
                        str(binary),
                    ],
                    check=True,
                )
                b = subprocess.check_output([str(binary)])
                assert len(b) == 108000 * 16
                sample.write_bytes(b)
        receipts.append(sha256(sample.read_bytes()).hexdigest())
        grid = calc(sample, p)
        if j:
            assert np.array_equal(grid, coeff)
        else:
            coeff = grid
    return receipts, coeff


def quotient(A):
    v = A.context().gens()
    q = list(v[:12]) + [
        sum(v[j] for j in I)
        for I in [[0, 2, 7, 8], [1, 5, 7, 9, 10], [3, 8, 9, 11], [4, 6, 10, 11]]
    ]
    return A.compose(*q)


def report(P):
    return [len(P), int(min(P.coeffs())), int(max(P.coeffs())), int(sum(P.coeffs()))]


def verify(path):
    receipts, grid = data(path)
    bound = comb(11, 3) * 2**8 * 5 * 900**3 * 15**20 * 5**13
    estimates = []
    table = []
    polys0 = []
    for j, A in enumerate(polys(grid)):
        assert all(sum(map(int, v)) == 16 for v, _ in A.terms())
        estimates.append(int(sum(map(abs, A.coeffs()))) * 15**16)
        P = quotient(A)
        table.append(dict(mark=j + 3, lift=report(A), physical=report(P)))
        assert table[-1]["physical"][2] < 0 if j == 1 else table[-1]["physical"][1] > 0
        polys0.append(P)
    assert max(estimates) + bound < prod(PRIMES)
    disks = tri.tri(4)
    base = disks[25]
    assert (
        tri.diags(base)
        == [
            (0, 3),
            (0, 4),
            (1, 3),
            (1, 5),
            (1, 6),
            (2, 4),
            (2, 6),
            (3, 4),
            (3, 5),
            (4, 5),
            (4, 6),
            (5, 6),
        ]
        and tri.orientation(base) == -1
    )
    controls = []
    for k in range(4):
        t = [1 + ((r + 5) ** 3 * k + r * k * k) % 13 for r in range(12)]
        direct = values(base, list(map(Q, t)))
        assert direct == [int(P(*(t + [0] * 4))) for P in polys0]
        controls.append(direct)
    changes = []
    signs = []
    for i, T in enumerate(disks):
        sizes, marks = structure(T)
        if not marks:
            continue
        at_one = values(T, [Q(1)] * 12)
        if len(sizes) == 1:
            p, idx = next(maps(base, T))
            assert all(controls[0][j] == at_one[p[j + 3] - 3] for j in range(4))
            signs.extend("+" if x > 0 else "-" for x in at_one)
            continue
        for j in marks:
            assert at_one[j - 3] > 0
            if sizes == (1, 1, 1, 1):
                signs.append("+")
                continue
            trial = next(
                (
                    [a[k] for k in idx]
                    for (g, l), a in WITNESSES.items()
                    for f, idx in maps(disks[g], T)
                    if f[l] == j
                ),
                None,
            )
            assert trial
            other = values(T, list(map(Q, trial)))[j - 3]
            assert other < 0
            changes.append(
                dict(disk=i, mark=j, unit=at_one[j - 3], t=trial, negative=other)
            )
            signs.append("both")
    assert Counter(signs) == {"+": 36, "-": 3, "both": 16}
    return dict(
        grids=receipts,
        bound=bound,
        proposed=max(estimates),
        prime_product=prod(PRIMES),
        table=table,
        controls=controls,
        signs=dict(Counter(signs)),
        changes=changes,
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        path = Path(sys.argv[1] if len(sys.argv) > 1 else d)
        path.mkdir(parents=True, exist_ok=True)
        print(json.dumps(verify(path), indent=2))
