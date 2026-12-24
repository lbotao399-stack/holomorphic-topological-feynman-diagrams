"""Joint rank of split restrictions and collision compatibility at weight 74."""

import os
import shlex
import subprocess
from collections import Counter
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
from random import Random
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np
from flint import nmod_mat

here = Path(__file__).resolve().parent
src = here.parent
jet = run_path(str(here / "jet.py"))
ss = run_path(str(src / "plane-thirteen-five" / "split.py"))
dim = run_path(str(src / "plane-thirteen-74" / "moments.py"))["dim"]
p = jet["p"]
inv = jet["inv"]


@cache
def factors(d):
    return tuple(factor(d))


def factor(d):
    for t in ss["tags"](6, d):
        b = sum(x[1] for x in t)
        yield t, tuple(ss["mons"](41 - b, 6))


@cache
def powers(d):
    return tuple(sorted((x for k in range(d + 1) for x in ss["parts"](k)), key=sum))


@cache
def grid(d, n=3):
    return tuple(
        t for k in range(d + 1) for t in product(range(k + 1), repeat=n) if sum(t) == k
    )


@cache
def mon(d):
    a = np.array(grid(d), dtype=np.int64)
    return np.prod((a[:, None, :] ** a[None, :, :]) % p, axis=2) % p


def coord(rng, d):
    """Dual coordinates on the complete intersection of orders 2,3,4,5."""

    while True:
        u = rng.sample(range(1, p), 6)
        u[0] = -sum(u[1:]) % p
        if all(sum(u[i] for i in range(6) if j >> i & 1) % p for j in range(1, 63)):
            break
    x = np.zeros((6, 4), dtype=np.int64)
    x[1:5] = np.eye(4, dtype=np.int64)
    x[0] = -inv(u[0]) * np.array(u[1:5]) % p
    x = (x - x.sum(axis=0) * inv(6)) % p
    P = np.column_stack((np.ones(len(grid(d)), dtype=np.int64), np.array(grid(d))))
    xx = P @ x.T % p
    u = np.array(u, dtype=np.int64)
    assert not np.any(xx @ u % p) and not np.any(xx.sum(axis=1) % p)
    V = np.empty((d + 1, 7, len(xx)), dtype=np.int64)
    power = np.ones_like(xx)
    U = np.array([u**k % p for k in range(7)])
    for k in range(d + 1):
        V[k] = U @ power.T % p
        power = power * xx % p
    M = mon(d)
    Q = []
    for j in range(2, 6):
        Q.append(M[:, : len(grid(d - j))].T * V[j, 1] % p)
    B = np.concatenate(Q, axis=0)
    R, n = nmod_mat(B.tolist(), p).nullspace()
    assert n == ss["size"](6, 0, d)
    Z = np.array(R.tolist(), dtype=np.int64)[:, :n].T
    assert not np.any(B @ Z.T % p)
    return V, Z


@cache
def pair(w):
    """Leibniz multiplicities for ordered subsequences of w."""
    a = Counter()
    for v in product((0, 1), repeat=len(w)):
        a[
            tuple(t for t, i in zip(w, v) if i), tuple(t for t, i in zip(w, v) if not i)
        ] += 1
    return list(a.items())


def simple(V):
    """Evaluate centered derivatives of the power sums before specializing the moments."""

    @cache
    def f(a, b, w):
        if not w:
            return V[a, b]
        j = w[-1]
        h = (a + (j + 1) * b) * f(a + j, b, w[:-1])
        if a:
            h = h - a * inv(6) * sum(
                k * f(j + 1, 0, u) * f(a - 1, b, v) for (u, v), k in pair(w[:-1])
            )
        return h % p

    return f


def evalterms(d, rows, V):
    """Apply each row to the tagged invariant columns, reusing all pure moment products."""
    f = simple(V)

    @cache
    def tag(t, w):
        if len(t) == 1:
            return f(*t[0], w)
        return sum(k * tag(t[:-1], u) * f(*t[-1], v) for (u, v), k in pair(w)) % p

    A = np.zeros(
        (
            len(rows),
            len(V[0, 0]),
            sum(len(g) for h in range(1, 5) for _, g in factors(h)),
        ),
        dtype=np.int32,
    )
    offset = 0
    for h in range(1, 5):
        P = powers(d - h)
        r = {w: i for i, w in enumerate(P)}
        K = np.zeros((len(rows), len(P), len(P), len(V[0, 0])), dtype=np.int32)
        for c, row in enumerate(rows):
            for w, cc in row.items():
                if not cc[h - 1]:
                    continue
                m = [-j for j in w if j < 0]
                assert len(m) <= 4 and all(j > 1 for j in m)
                w = tuple(j for j in w if j > 0)
                z = prod(V[j, 0] for j in m) % p
                for (u, v), k in pair(w):
                    K[c, r[u], r[v]] += (
                        (int(cc[h - 1]) * k * z % p).astype(np.int32)
                        if m
                        else int(cc[h - 1]) * k
                    )
        K %= p
        G = set(g for _, u in factors(h) for g in u)
        for g in list(G):
            for i in range(1, len(g)):
                G.add(g[i:])
        G = sorted(G, key=lambda g: (len(g), g))
        D = np.zeros((len(P), len(V[0, 0]), len(G)), dtype=np.uint8)
        ids = {w: i for i, w in enumerate(G)}
        for t in range(1, len(G[-1]) + 1):
            for j in range(2, 7):
                uu = [g for g in G if len(g) == t and g[0] == j]
                if not uu:
                    continue
                ia = [ids[g] for g in uu]
                if t == 1:
                    for i, w in enumerate(P):
                        D[i, :, ia[0]] = f(0, j, w)
                    continue
                ib = [ids[g[1:]] for g in uu]
                X = D[:, :, ib]
                for i, w in enumerate(P):
                    val = (
                        sum(
                            (k * f(0, j, v).astype(np.int32)[:, None]) * X[r[u]]
                            for (u, v), k in pair(w)
                        )
                        % p
                    )
                    D[i][:, ia] = val
        for t, g in factors(h):
            X = np.array([tag(t, w) for w in P], dtype=np.int32)
            F = np.einsum("cuvp,up->cvp", K, X) % p
            Q = D[:, :, [ids[t] for t in g]]
            A[:, :, offset : offset + len(g)] = np.einsum("cvp,vpg->cpg", F, Q) % p
            offset += len(g)
        del D
    assert offset == A.shape[2]
    tag.cache_clear()
    f.cache_clear()
    return A


def split(d):
    """Two-block restrictions in the same column order as the differential."""
    rng = Random(0)
    m = 6
    split = [a for a, n in enumerate((340, 260, 210), 1) for _ in range(n)]
    terms = factors(d)
    for i in range(0, len(split), 8):
        S = [ss["sample"](rng, m, a, d) for a in split[i : i + 8]]
        W = np.array([u for u, _ in S])
        F = np.concatenate([v for _, v in S], axis=0)
        matched = np.repeat(np.arange(len(W)), [len(v) for _, v in S])

        @cache
        def pure(g, W=W):
            if not g:
                return np.ones(len(W), dtype=np.int64)
            return W[:, g[0]] * pure(g[1:]) % p

        @cache
        def group(h, matched=matched, pure=pure):
            return np.column_stack([pure(w) for w in ss["mons"](41 - h, m)])[matched]

        H = np.column_stack(
            [
                F[:, i, None] * group(sum(v for _, v in t)) % p
                for i, (t, g) in enumerate(terms)
            ]
        )
        group.cache_clear()
        pure.cache_clear()
        yield H.astype(np.uint8)


counts = {7: 120, 8: 102, 9: 90}
widths = [sum(len(g) for t, g in factors(d)) for d in range(1, 5)]
target = sum(dim(6, d, 41) for d in range(1, 5))


def data(equations, handle):
    nrows = 0
    for d, n in counts.items():
        rng = Random(18)
        for _ in range(n):
            V, R = coord(rng, d)
            B = evalterms(d, equations[d], V)
            A = (R.astype(np.int32) @ B % p).astype(np.uint8)
            nrows += len(R) * len(equations[d])
            handle.write(A.tobytes())
            del A, B
        print(
            "sampled",
            d,
            n,
            "equations per sample",
            len(R) * len(equations[d]),
            flush=True,
        )
    return nrows


def rank(exe, extra, handle):
    M = 24670 + extra
    ncols = sum(widths)
    r = 0
    with subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        proc.stdin.write(f"{M} {ncols} {target + 602} {target}\n".encode())
        off = 0
        for d, w in enumerate(widths, 1):
            count = 0
            for A in split(d):
                assert A.shape[1] == w
                X = np.zeros((len(A), ncols), dtype=np.uint8)
                X[:, off : off + w] = A
                proc.stdin.write(X.tobytes())
                count += len(A)
            off += w
            r += count
            print("split", d, count, w, flush=True)
        assert off == ncols and r == 24670
        assert handle.tell() == extra * ncols
        handle.seek(0)
        while b := handle.read(1 << 20):
            proc.stdin.write(b)
        proc.stdin.close()
        result = int(proc.stdout.read())
        assert proc.wait() == 0
    print("joint rows columns rank", M, ncols, result)
    print("coefficient dimension upper", target, target - result)
    print("plane upper", 6903 - 2644 + target - result)
    return result


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert widths == [1159, 3405, 7930, 17143] and target == 12898
    jet["comp"]()
    equations = jet["solve"]()
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "rank"
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++20",
                "-O3",
                str(src / "plane-thirteen-74" / "rank.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with (Path(tmp) / "rows").open("w+b") as handle:
            extra = data(equations, handle)
            result = rank(exe, extra, handle)
            assert result == target


if __name__ == "__main__":
    main()
