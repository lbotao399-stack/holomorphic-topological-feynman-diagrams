"""A separating set for the rank-four response, and an exact identity test."""

import json
import subprocess
import sys
import tempfile
from fractions import Fraction
from io import StringIO
from itertools import combinations, permutations
from math import lcm
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import eleventh as e

r = e.r


def shift(a, j, s):
    b = np.roll(a, s, axis=j)
    ix = [slice(None)] * 4
    ix[j] = slice(0, s)
    b[tuple(ix)] = 0
    return b


def letters(a, r, lower):
    b = a.copy()
    for j in range(4):
        for k in range(r, a.shape[j]):
            first = [slice(None)] * 4
            last = first.copy()
            first[j] = k - r
            last[j] = k
            b[tuple(last)] += b[tuple(first)]
    b -= a
    if lower == 2:
        for j in range(4):
            b -= shift(a, j, r)
    return b


def mult(a, m):
    for j in range(4):
        a = a - shift(a, j, 1)
    d = 0
    for p in permutations(range(4)):
        v = tuple(m[i] - i + p[i] for i in range(4))
        d += (-1) ** sum(x > y for h, x in enumerate(p) for y in p[h + 1 :]) * a[v]
    return d


def dimensions():
    H = [np.zeros((13,) * 4, dtype=object)]
    H[0][0, 0, 0, 0] = 1
    for n in range(1, 13):
        a = sum(letters(H[n - r], r, 2) for r in range(1, n + 1))
        assert not np.any(a % n)
        H.append(a // n)
    A = mult(letters(H[11], 1, 2), (9, 8, 8, 8))
    B = mult(letters(H[11], 1, 1), (8, 8, 8, 8))
    C = mult(H[12], (9, 8, 8, 8))
    print("all", A, "lines", B, "common", C, "quotient", A - B - C, flush=True)
    assert (A, B, C, A - B - C) == (5406, 1033, 544, 3829)


def project(p, D):
    # D is 12 x 4 x columns int32
    a, b = next(
        (i, j)
        for i, j in combinations(range(4), 2)
        if (p[0][i] * p[1][j] - p[1][i] * p[0][j]) % 127
    )
    q = D[0] - D[1]
    h = (
        (q[a] * p[1][b] - q[b] * p[1][a])
        * pow(p[0][a] * p[1][b] - p[1][a] * p[0][b], -1, 127)
        % 127
    )
    c = D[0] - np.asarray(p[0], dtype=np.int32)[:, None] * h
    cols = []
    for i in range(1, 12):
        q = D[i] - c
        k = (
            next(j for j in range(4) if p[i][j] % 127)
            if i > 1
            else (a if p[1][a] else b)
        )
        for j in range(4):
            if j == k or (i == 1 and j in [a, b]):
                continue
            cols.append((q[j] * p[i][k] - q[k] * p[i][j]) % 127)
    assert len(cols) == 32
    return np.asarray(cols, dtype="uint8")


def reduce(ps, t, raw):
    raw = np.frombuffer(raw, dtype="uint8")
    A = []
    for start in range(0, len(ps), 16):
        n = min(len(ps) - start, 16)
        block = raw[start * 48 * t : (start + n) * 48 * t].reshape(12, n, 4, t)
        for h, p in enumerate(ps[start : start + n]):
            A.append(project(p, block[:, h].astype("int32")))
    return np.vstack(A)


E = sorted(combinations(range(12), 4), key=lambda x: sum(1 << i for i in x))


def prepare(A, B, C, ps):
    buf = StringIO()

    def emit(*xs):
        print(*xs, file=buf)

    for book in (A, B, C):
        emit(len(book))
        for row in book:
            emit(*row)
    emit(len(ps))
    for off in range(0, len(ps), 16):
        for p in ps[off : off + 16]:
            emit(*(x for z in p for x in z))
        for i in range(12):
            for p in ps[off : off + 16]:
                v = (p[i],) + p[:i] + p[i + 1 :]
                emit(*(r.det(tuple(v[k] for k in edge)) for edge in E))
    return buf.getvalue().encode()


def exact(exe, ps):
    den = lcm(*(c.denominator for c in e.coefficients))
    num = [int(c * den) for c in e.coefficients]
    for start in range(0, len(ps), 8):
        group = ps[start : start + 8]
        vals = e.read_values(exe, group)
        for k, p in enumerate(group):
            args = [x for i, j, x in r.merges(p)]
            rep = dict(
                zip(
                    args,
                    [Fraction(r.dot(num, v), den) for v in vals[k * 66 : (k + 1) * 66]],
                )
            )
            result = r.derivative(p, rep.__getitem__)
            one, two = r.diagnose(p)
            assert all(
                x == -y + z / 2
                for x, y, z in zip(
                    r.modulo(p, result), r.modulo(p, one), r.modulo(p, two)
                )
            )
        print("verified through", start + len(group), flush=True)


def masks():
    dat = json.loads((HERE / "separate.json").read_text())
    A, B, C, rows = map(dat.__getitem__, ("left", "right", "pairs", "rows"))
    assert len(rows) == len(set(rows)) == len(C) == 3829
    assert min(rows) >= 0 and max(rows) // 32 == 120
    for left, right in C:
        powers = [0, 1] + [0] * 10
        for marks, labels in [
            (A[left], (0, 1, 2, 3, 4, 5, 6)),
            (B[right], (0, 1, 2, 7, 8, 9, 10, 11)),
        ]:
            assert len(marks) == 4
            for m in marks:
                assert 0 < m < (1 << len(labels)) and m.bit_count() == 4
                for h, i in enumerate(labels):
                    powers[i] += (m >> h) & 1
        assert sum(powers) == 33 and min(powers) >= 2
    return A, B, C, rows


def separate(exe, ps):
    A, B, C, rows = masks()
    raw = subprocess.check_output([exe], input=prepare(A, B, C, ps))
    assert len(raw) == 48 * len(C) * len(ps)
    matrix = reduce(ps, len(C), raw)[rows, :]
    minor = int(subprocess.check_output([exe, "minor"], input=matrix.tobytes()))
    print(
        "profiles",
        len(ps),
        "minor order",
        len(C),
        "determinant mod 127",
        minor,
        flush=True,
    )
    assert minor == 30


def compile_cpp(src, build):
    target = Path(build) / src.stem
    subprocess.run(["clang++", "-std=c++17", "-O3", src, "-o", target], check=True)
    return target


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact assertions")
    e.check_masks()
    ps = [e.points(1112 + k) for k in range(160)]
    with tempfile.TemporaryDirectory() as build:
        dimensions()
        separate(compile_cpp(HERE / "separate.cpp", build), ps[:121])
        r.executable = compile_cpp(HERE / "ninth.cpp", build)
        exact(compile_cpp(HERE / "eleventh.cpp", build), ps)
