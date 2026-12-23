"""Cubic residue test on three polarized slots, including the lower derivatives."""

import array
import ctypes
import subprocess
import sys
from collections import defaultdict
from contextlib import ExitStack
from functools import cache, lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
symbol = run_path(str(HERE / "mixed-symbol.py"))
P, beta, inv, mass, power, lj, bj, pair_col, basis = (
    symbol[key]
    for key in ("P", "beta", "inv", "mass", "power", "lj", "bj", "pair_col", "basis")
)
assert P == 1009 and array.array("I").itemsize == 4


def build(tmp):
    global library
    path = Path(tmp) / "jets.so"
    option = "-dynamiclib" if sys.platform == "darwin" else "-shared"
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++20",
            "-Wall",
            "-Wextra",
            "-fPIC",
            option,
            str(HERE / "mixed-cubic-slots.cpp"),
            "-o",
            str(path),
        ],
        check=True,
    )
    library = ctypes.CDLL(str(path))
    library.jetdensity.argtypes = (
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int),
    )
    library.jetdensity.restype = None
    library.start_rank.argtypes = (ctypes.c_int,)
    library.start_rank.restype = None
    library.reduce_block.argtypes = (
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint32),
        ctypes.c_uint64,
    )
    library.reduce_block.restype = ctypes.c_int
    count = 0
    for w in (7, 17, 27, 37, 47, 57):
        for i in range(3):
            slots = ((0, 2), (i, 11 - 3 * i), (1, w - 2))
            for vs in (slots[-1:], slots[-2:], slots):
                assert symbol["density"](vs) == density(vs)
                count += 1
    print("Jacobian jet comparisons", count, flush=True)
    # Keep the original pair equations and Gaussian elimination.
    # Replace only the inverse Jacobian evaluator by the same recursions in C++.
    pair_col.__globals__["density"] = density


def density(vs):
    a = (ctypes.c_int * 6)(*(i for v in vs for i in v))
    out = (ctypes.c_int * 128)()
    library.jetdensity(len(vs), a, out)
    w = sum(map(mass, vs))
    return {(i, (w - 2 * i) // 3): x for i, x in enumerate(out) if x}


def shift(v, k):
    return v[0], v[1] + k


class Lower:
    def __init__(self, w, d0):
        self.w, self.d0 = w, d0
        self.linear, self.quadratic = symbol["terms"](w)
        self.pivots, self.n = symbol["pairs"](w, d0 + 1, True)
        self.pair = lru_cache(4800)(self.pair)

    def pair(self, a, b):
        assert mass(a) + mass(b) == self.w and min(power(a), power(b)) >= 0
        return pair_col(a, b, self.linear, self.quadratic, self.d0)

    def col(self, vs):
        linear, quadratic = self.linear, self.quadratic
        assert sum(map(mass, vs)) == self.w
        x = [0] * self.n
        for q, d in enumerate(vs):
            e, f = vs[(q + 1) % 3], vs[(q + 2) % 3]
            A, B = lj(d), bj(e, f)
            for h, (i, k) in enumerate(quadratic):
                x[h] += A.get(i, 0) * B.get(k, 0) + A.get(k, 0) * B.get(i, 0)
            # Exactly one derivative of the denominator.
            p = self.d0 + 2 - e[0] - f[0]
            if d[0] or d[1] > p:
                continue
            if power(e) < power(f):
                e, f = f, e
            h = d[1] - 1
            scale = comb(p, d[1]) * inv(beta) % P
            # Expansion of (X+Y)^(-h) in Y, valid modulo the pair conditions.
            for t in range(power(f) + 1):
                y = self.pair(shift(e, h + t), shift(f, -t))
                factor = scale * comb(h + t - 1, t) * (-1) ** t % P
                for i, v in enumerate(y):
                    if v:
                        x[i] += v * factor
        # Exactly two derivatives of the denominator.
        for l, r in combinations(range(3), 2):
            d, e, f = vs[l], vs[r], vs[3 - l - r]
            p = self.d0 + 1 - f[0]
            if d[0] or e[0] or d[1] + e[1] > p + 1:
                continue
            coef = comb(p + 1, d[1]) * comb(p + 1 - d[1], e[1]) * inv(beta**2) % P
            A = lj(shift(f, d[1] + e[1] - 2))
            for i, k in enumerate(linear, len(quadratic)):
                x[i] -= coef * A.get(k, 0)
        A = density(vs)
        for i, k in enumerate(linear, len(quadratic)):
            x[i] += A.get(k, 0)
        return {t: u % P for t, u in enumerate(x) if u % P}


@cache
def directions(t, i):
    v = i, t + 1 - 3 * i
    if power(v) < 0:
        return {}
    return {(t, *u): v for u, v in lj(v).items()}


def cubics(w, m):
    for r in range(m, (w - m) // 2 + 1):
        for a, b, c in product(basis(m), basis(r), basis(w - m - r)):
            v = (m, *a), (r, *b), (w - m - r, *c)
            if tuple(sorted(v)) == v:
                yield v


def write_row(f, entries):
    nums = [a for k, v in entries if v % P for a in (k, v % P)]
    if nums:
        array.array("I", [len(nums) // 2, *nums]).tofile(f)


def reduce_rows(f, size):
    f.seek(0)
    rank = 0
    while block := f.read(4):
        n = int.from_bytes(block, sys.byteorder)
        raw = f.read(8 * n)
        assert len(raw) == 8 * n
        buf = (ctypes.c_uint32 * (1 + 2 * n)).from_buffer_copy(block + raw)
        rank = library.reduce_block(size, buf, len(buf))
    return rank


def test(w, D, cutoff, lower=None):
    # Columns are ordered by least cubic weight. The coefficient at each
    # successive order in the first frequency uses only the preceding columns.
    start = 1 if lower else 2
    n = lower.n if lower else 0
    cols = {}
    upto = {1: n}
    for m in range(2, cutoff + 1):
        for v in cubics(w, m):
            cols[v] = n + len(cols)
        upto[m] = n + len(cols)
    library.start_rank(n + len(cols))
    if lower:
        with TemporaryFile() as f:
            for row in lower.pivots.values():
                write_row(f, row)
            rank = reduce_rows(f, n)
        assert rank == len(lower.pivots)
    with ExitStack() as opened:
        files = {
            m: opened.enter_context(TemporaryFile()) for m in range(start, cutoff + 1)
        }
        for i in range((cutoff + 1) // 3 + 1):
            for j in range((D - i + 1) // 2):
                for l in range(j, D - i - j):
                    d = D - i - j - l
                    rows = {m: [defaultdict(int) for _ in range(d)] for m in files}
                    for a in range(start, cutoff + 1):
                        va = i, a + 1 - 3 * i
                        if power(va) < 0:
                            continue
                        A = directions(a, i)
                        if not lower and not A:
                            continue
                        for b in range(start, w - a - start + 1):
                            c = w - a - b
                            vb, vc = (j, b + 1 - 3 * j), (l, c + 1 - 3 * l)
                            v = power(vc)
                            if power(vb) < 0 or v < 0:
                                continue
                            block = lower.col((va, vb, vc)) if lower else {}
                            B, C = directions(b, j), directions(c, l)
                            for (x, u), (y, r), (z, t) in product(
                                A.items(), B.items(), C.items()
                            ):
                                k = cols[tuple(sorted((x, y, z)))]
                                block[k] = block.get(k, 0) + u * r * t % P
                            # Extract the coefficient at (X,1,-1-X+Z).
                            for m in range(a, min(cutoff, a + v) + 1):
                                shift = m - a
                                for k in range(min(d, v - shift + 1)):
                                    scalar = (
                                        (-1) ** (v - k)
                                        * comb(v, k)
                                        * comb(v - k, shift)
                                        % P
                                    )
                                    row = rows[m][k]
                                    for idx, val in block.items():
                                        row[idx] += val * scalar
                    for m, block in rows.items():
                        for row in block:
                            write_row(files[m], row.items())
        for m, f in files.items():
            rank = reduce_rows(f, upto[m])
            if lower or m == cutoff:
                print(
                    "joint" if lower else "leading",
                    w,
                    D,
                    m,
                    upto[m],
                    rank,
                    upto[m] - rank,
                    flush=True,
                )
    if lower:
        lower.pair.cache_clear()
    return upto[cutoff] - rank


def main():
    for v in range(6, 49):
        assert test(v, (v + 21 + 5) // 6, v // 3) == 0
    for v in range(4, 57):
        c = 40 if v <= 48 else (47 if v <= 51 else 48)
        pivots, n = symbol["pairs"](v, (v + c + 5) // 6)
        assert len(pivots) == n
    for w in (55, 60):
        assert test(w, w // 5 + 5, w - 49) == 0
    for w, d0, m, remaining in [
        (45, 8, 15, 1),
        (50, 9, 16, 1),
        (50, 13, 1, 0),
        (55, 14, 4, 0),
        (60, 15, 5, 0),
    ]:
        assert test(w, d0 + 2, m, Lower(w, d0)) == remaining


def positive_frames():
    for v in range(57, 69):
        c = 54 if v <= 58 else (55 if v <= 63 else 68)
        pivots, n = symbol["pairs"](v, (v + c + 5) // 6)
        assert len(pivots) == n
    for w, d0 in [(60, 17), (65, 20), (65, 18), (70, 21)]:
        lower = Lower(w, d0)
        if len(lower.pivots) < lower.n:
            assert test(w, d0 + 2, 1, lower) == 0


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        build(tmp)
        main()
        positive_frames()
