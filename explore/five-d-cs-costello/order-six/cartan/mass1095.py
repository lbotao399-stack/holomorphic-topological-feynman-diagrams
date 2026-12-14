"""Three angular integrations and resistance transfers in class 1095."""

from struct import Struct
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import json, sys, subprocess

import repeat as rp
from flint import fmpz_mpoly_ctx as C
from collections import defaultdict
from itertools import product
from functools import cache
from math import comb

L = 2520


@cache
def split(n):
    return [
        (x, y, n - x - y, comb(n, x) * comb(n - x, y))
        for x in range(n + 1)
        for y in range(n + 1 - x)
    ]


@cache
def pair(n):
    return [(x, n - x, comb(n, x)) for x in range(n + 1)]


# t=[m0,m1,m2,P02,P20,P12,P21,h02,h12,r0,r1,r2,r*,d0,d1,d2]
V = C.get(tuple(f"t{i}" for i in range(16)))
X = V.gens()


def polys(path, m):
    W = rp.proposal(path, m)
    out = [defaultdict(int), defaultdict(int)]
    for j, w in enumerate(W):
        D = out[int(j in ([4, 5] if m == 1 else [2, 3]))]
        for u, c in w.terms():
            u = list(map(int, u))
            c = int(c)
            R = [0] * 4
            # Powers of theta02, 1-theta02, theta12, 1-theta12.
            f = [u[5], u[2], u[6], u[4]]
            p = [u[2], u[5], u[4], u[6]]
            if m == 1:
                if j in (1, 2, 3):
                    R[3] += 1
                    R[[0, 3, 1, 0][j]] += 1
                if j == 4:
                    f[2] += 2
                if j == 5:
                    f[2] += 1
                    f[3] += 1
                if j == 6:
                    p[2] += 1
                    f[2] += 1
            else:
                if j == 1:
                    p[1] += 1
                    f[1] += 1  # 2→0, w20=P20(1-theta02)
                if j == 2:
                    f[3] += 2
                if j == 3:
                    f[2] += 1
                    f[3] += 1
                if j == 4:
                    p[3] += 1
                    f[3] += 1
            for (s, t, a), (q, v, b), (m1, l, h, d), (m2, g, i, e) in product(
                pair(u[0]), pair(u[1]), split(u[3]), split(u[8])
            ):
                wt = c * a * b * d * e
                for x, y in ((s, q), (f[0] + t, f[1] + g), (f[2] + l, f[3] + i)):
                    k = (x + y + 1) * comb(x + y, x)
                    assert L % k == 0
                    wt *= L // k
                r0 = R[0] + u[9] + v
                r1 = R[1] + u[9] + h
                r2 = R[2] + u[7]
                r3 = R[3] + u[7] + h + v
                D[
                    tuple(
                        [
                            s + q + 1,
                            m1,
                            m2,
                            p[0] + t,
                            p[1] + g,
                            p[2] + l,
                            p[3] + i,
                            u[11],
                            u[10],
                            r0,
                            r1,
                            r2,
                            r3,
                        ]
                        + u[12:]
                    )
                ] += wt
    return [V.from_dict(q) for q in out]


def chord(a):
    args = list(X)
    args[7] += X[9] * X[11]
    args[8] += X[10] * X[11]
    args[13] = X[0] + X[3] + args[7] + X[9] * (X[10] + X[12])
    args[14] = X[1] + X[5] + args[8] + X[10] * (X[9] + X[12])
    args[15] = X[2] + X[4] + X[6] + args[7] + args[8] + X[11] * X[12]
    return a.compose(*args)


Z = C.get(("a", "b", "c", "d"))
M = sum(Z.gens())
entry = Struct("<13Bq")


def reduce(b, j, f):
    def stream():
        for i in range(len(b)):
            v = tuple(map(int, b.monomial(i)[:13]))
            yield v[:9], v[9:], int(b.coefficient(i))

    # Restore the centre-5 sum L to power 4 and replace r_i by c_i/sqrt(L).
    for k, g in groupby(stream(), lambda t: t[0]):
        deg = 20 - j - sum(k)
        data = {x: c for _, x, c in g}
        assert all(sum(x) == 2 * (deg - 4) for x in data)
        y = Z.from_dict(data)
        if deg <= 8:
            y *= M ** (8 - deg)
        else:
            y, a = divmod(y, M ** (deg - 8))
            assert not a
        for u, c in y.terms():
            f.write(entry.pack(*k, *map(int, u), int(c)))


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for v in iter(lambda: f.read(1 << 20), b""):
            h.update(v)
    return h.hexdigest()


def records(path, m):
    data = []
    for j in (0, 1):
        stream = path / f"chord{m}{j}.bin"
        result = path / f"later{m}{j}.bin"
        n = stream.stat().st_size
        assert n % entry.size == 0
        stats = list(map(int, (path / f"statistics{m}{j}").read_text().split()))
        assert len(stats) == 8 and result.stat().st_size % 16 == 0
        data.append(
            dict(
                index=j,
                angular_terms=n // entry.size,
                angular_sha256=digest(stream),
                initial_positive=stats[0],
                first_positive=stats[1],
                first_negative=stats[2],
                first_moves=stats[3],
                second_moves=stats[4],
                final_positive=stats[5],
                final_negative=result.stat().st_size // 16 - stats[5],
                positive_weight=stats[6],
                negative_weight=stats[7],
                final_sha256=digest(result),
            )
        )
    return data


def build(path, m, old):
    # Only reuse full streams whose digests agree with the published receipt.
    if old:
        try:
            if records(path, m) == old:
                return old
        except (OSError, AssertionError):
            pass
    for j, a in enumerate(polys(path, m)):
        b = chord(a)
        with (path / f"chord{m}{j}.bin").open("wb") as f:
            reduce(b, j, f)
        del b
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            str(rp.here / "mass1095.cpp"),
            "-o",
            str(path / "exchange"),
        ],
        check=True,
    )
    for j in (0, 1):
        with (path / f"statistics{m}{j}").open("w") as f:
            subprocess.run(
                [str(path / "exchange"), str(m), str(j)], cwd=path, stdout=f, check=True
            )
    return records(path, m)


def main(path):
    assert json.loads(json.dumps(rp.verify(path))) == json.loads(
        (rp.here / "repeat.json").read_text()
    )
    file = rp.here / "mass1095.json"
    old = json.loads(file.read_text()) if file.exists() else {}
    return {str(m): build(path, m, old.get(str(m))) for m in (1, 2)}


if __name__ == "__main__":
    with TemporaryDirectory() as d:
        print(
            json.dumps(
                main(Path(sys.argv[1] if len(sys.argv) > 1 else d).resolve()), indent=2
            )
        )
