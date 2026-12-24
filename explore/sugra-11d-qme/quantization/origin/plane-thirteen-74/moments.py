"""Split restrictions in degrees 1, 2, 4 and order-five compatibility."""

import os
import shlex
import subprocess
from functools import cache
from itertools import combinations_with_replacement, product
from math import factorial
from pathlib import Path
from random import Random
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np

p = 251
here = Path(__file__).resolve().parent


def parts(n, k=1):
    if n == 0:
        yield ()
    for a in range(k, n + 1):
        for v in parts(n - a, a):
            yield (a, *v)


@cache
def coeff(d, cyc):
    if d < 0:
        return 0
    v = [1] + [0] * d
    for t in cyc:
        for i in range(t, d + 1):
            v[i] += v[i - t]
    return v[d]


@cache
def dim(m, d, e):
    from collections import Counter

    v = 0
    counts = {}
    for u in range(1 << m):
        t = (u.bit_count(), sum(i for i in range(m) if u >> i & 1))
        if t[1] <= d:
            counts[t] = counts.get(t, 0) + (-1) ** t[0]
    for p in parts(m):
        k = factorial(m)
        for v0, n in Counter(p).items():
            k //= v0**n * factorial(n)
        v += k * sum(
            g * (coeff(d - s, p) - coeff(d - s - 1, p)) * coeff(e - r, p)
            for (r, s), g in counts.items()
        )
    assert v % factorial(m) == 0
    return v // factorial(m)


def mons(total, lo=2):
    if total == 0:
        yield ()
    for i in range(lo, min(total, 7) + 1):
        for t in mons(total - i, i):
            yield (i,) + t


@cache
def basis(d):
    return tuple(combinations_with_replacement(range(4), d))


@cache
def matrix(i, j):
    v = np.zeros((len(basis(i)), len(basis(j)), len(basis(i + j))), dtype=np.int64)
    for left, a in enumerate(basis(i)):
        for r, b in enumerate(basis(j)):
            v[left, r, basis(i + j).index(tuple(sorted(a + b)))] = 1
    return v


def check(exe, D, e, nseries, per, extra=0):
    target = dim(7, D, e)
    nrows = sum(per) * nseries + 90 * extra
    rng = Random(0)

    def tags():
        for v in parts(D):
            for k in product(range(7), repeat=len(v)):
                if any(
                    b == 1 or a == 1 and b == 0 for a, b in zip(v, k, strict=True)
                ) or any(
                    a == b and c > f
                    for a, b, c, f in zip(v, v[1:], k, k[1:], strict=False)
                ):
                    continue
                yield tuple(zip(v, k, strict=True))

    T = sorted(tags(), key=lambda t: sum(x[1] for x in t))
    buckets = {}
    for j, v in enumerate(T):
        d = e - sum(t[1] for t in v)
        buckets.setdefault(d, []).append(j)
    M = {
        d: np.array([[row.count(i) for i in range(2, 8)] for row in mons(d)])
        for d in buckets
    }

    def qform(a):
        """Apply two moment relations systems after eliminating both linear moments."""
        A = list(range(a))
        B = list(range(a, 7))
        while True:
            u = [rng.randrange(1, p) for i in range(7)]
            for part in (A, B):
                u[part[0]] = -sum(u[i] for i in part[1:]) % p
            if (u[0] or a == 1) and u[a]:
                break
        u = np.array(u, dtype=np.int64)
        X = np.zeros((7, 4), dtype=np.int64)
        k = 0
        for part in (A, B):
            for j in part[1:]:
                if j == 6:
                    continue
                X[j, k] = 1
                X[part[0], k] = -pow(int(u[part[0]]), -1, p) * int(u[j]) % p
                k += 1
        assert k == 4
        X = (X - X.sum(0) * pow(7, -1, p)) % p
        assert all(not np.any((u[t] @ X[t]) % p) for t in (A, B))
        powers = [np.ones((7, 1), dtype=np.int64), X]
        for i in range(2, D + 1):
            powers.append(
                np.einsum("ij,ik,jkl->il", powers[-1], X, matrix(i - 1, 1)) % p
            )
        Q = []
        for t in (A, B):
            for j in range(2, min(D + 1, len(t))):
                h = u[t] @ powers[j][t] % p
                Q.extend(np.einsum("i,ijk->jk", h, matrix(j, D - j)) % p)
        uk = np.array([u**i % p for i in range(8)])
        sk = uk.sum(1) % p
        gen = [uk @ f % p for f in powers]

        @cache
        def val(t):
            i, j = t[-1]
            if len(t) == 1:
                return gen[i][j]
            d = sum(x[0] for x in t[:-1])
            return np.einsum("i,j,ijk->k", val(t[:-1]), gen[i][j], matrix(d, i)) % p

        forms = np.array([val(t) for t in T])
        val.cache_clear()
        keep = set(range(len(basis(D))))
        for h, q in enumerate(Q):
            if not np.any(q):
                continue
            k = np.nonzero(q)[0][0]
            keep.remove(k)
            q = q * pow(int(q[k]), -1, p) % p
            forms = (forms - forms[:, k, None] * q) % p
            for j in range(h + 1, len(Q)):
                Q[j] = (Q[j] - Q[j][k] * q) % p
        if len(keep) != per[a - 1]:
            return qform(a)
        return sk, forms[:, sorted(keep)].T

    ncols = sum(len(M[d]) * len(v) for d, v in buckets.items())
    blocks = []
    if extra:
        assert (D, e) == (4, 41)
        delta = run_path(str(here / "obstruction.py"))["delta"]
        blocks = list(delta(extra, T, buckets, M, mons))
    with subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        proc.stdin.write(f"{nrows} {ncols} {target + 800} {target}\n".encode("ascii"))
        batch = 8
        for t in range(0, nseries, batch):
            seq = [qform(a) for j in range(min(batch, nseries - t)) for a in (1, 2, 3)]
            w = np.array([x for x, _ in seq])
            f = np.concatenate([h for _, h in seq], axis=0).astype(np.uint16)
            ids = np.repeat(np.arange(len(w)), [len(h) for _, h in seq])
            allrows = np.empty((len(f), ncols), dtype=np.uint8)
            offset = 0
            powers = {}
            for i in range(2, 8):
                z = np.ones((len(w), 1 + e // i), dtype=np.int64)
                for j in range(1, z.shape[1]):
                    z[:, j] = (z[:, j - 1] * w[:, i]) % p
                powers[i] = z
            for d, tags0 in buckets.items():
                vals = np.ones((len(w), len(M[d])), dtype=np.int64)
                for i in range(2, 8):
                    vals = vals * powers[i][:, M[d][:, i - 2]] % p
                q = f[:, tags0, None] * vals[ids, None, :].astype(np.uint16) % p
                q = q.reshape((len(f), -1))
                allrows[:, offset : offset + q.shape[1]] = q
                offset += q.shape[1]
            assert offset == ncols
            proc.stdin.write(allrows.tobytes())

        for v in blocks:
            assert v.shape == (90, ncols)
            proc.stdin.write(v.tobytes())
        proc.stdin.close()
        result = int(proc.stdout.read())
        assert proc.wait() == 0
    print("m=7", D, e, target, nrows, ncols, 90 * extra, result, flush=True)
    assert target == result


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "rank"
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++20",
                "-O3",
                str(here / "rank.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        print("m d e dimension rows columns compatibility-rows rank")
        check(exe, 1, 40, 251, (4, 4, 4))
        check(exe, 2, 40, 244, (9, 9, 8))
        check(exe, 4, 41, 420, (20, 20, 12), 5)


if __name__ == "__main__":
    main()
