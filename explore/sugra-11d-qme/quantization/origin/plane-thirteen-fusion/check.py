"""Transverse fusion onto the split with five labels and a pair."""

import os
import shlex
import subprocess
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np

src = Path(__file__).resolve().parents[1]
loc = run_path(str(src / "plane-thirteen-local" / "check.py"))
seeds = loc["glue"]["seeds"]
basis = seeds["basis"]
kernel = seeds["ker"]
inv = seeds["inv"]
p = seeds["p"]
cells = seeds["jet"]["cells"]
values = range(11, 40, 2)


@cache
def shifts(h):
    """Relative power, pair determinant and the four minimum tails."""
    q = 3 - h
    out = []
    for d in range(-4, min(h, 1)):
        omitted = tuple(i for i in range(5) if i != -d)
        t = cells(d, -1).index((0, (), 0, omitted))
        V = np.array(
            [
                (-1) ** i * comb(h - d + i - 1, i) * pow(inv(4), i, p) % p
                for i in range(q + 1)
            ]
        )
        V = np.convolve(V, [1, -2, 1]) % p
        for _ in range(-d):
            V = np.convolve(V, [inv(3), -7 * inv(6)]) % p
        out.append((d, t, V[q]))
    return out


def maps(v):
    H, R = seeds["solve"](v, laurent=True)
    width = R[-4].shape[2]
    out = []
    for h in range(4):
        U = sum(k * R[d][j, H == h] for d, j, k in shifts(h)) % p
        out.append(basis(v, h)[0] @ U % p)
    return width, out


def target(u):
    """Dual coordinates of the quintet in internal degree five."""
    grid = [(1, i, j) for i in range(6) for j in range(6 - i)]
    X = np.zeros((len(grid), 5), dtype=np.int64)
    X[:, 1:4] = grid
    X[:, 0] = -np.sum(X * u, axis=1) * inv(int(u[0])) % p
    X = (X - X.sum(axis=1)[:, None] * inv(5)) % p
    assert not np.any(X @ u % p)
    C = []
    for k in range(2, 5):
        q = X**k % p @ u % p
        for i in range(6 - k):
            for j in range(6 - k - i):
                C.append(q * np.array([y**i * z**j for _, y, z in grid]) % p)
    N = kernel(np.array(C))
    assert N.shape == (21, 3)
    return X, N.T


def sample(u, ms):
    X, N = target(u)
    ans = {v: np.zeros((len(X), k), dtype=np.int64) for v, (k, _) in ms.items()}
    for i, j in combinations(range(5), 2):
        ids = [r for r in range(5) if r not in (i, j)]
        s, t = int(u[i]), int(u[j])
        U = (s + t) % p
        y = (s * X[:, i] + t * X[:, j]) * inv(U) % p
        z = (t * X[:, i] + s * X[:, j]) * inv(U) % p
        Y = (np.column_stack([X[:, ids], y]) + inv(4) * z[:, None]) % p
        assert not np.any(Y.sum(axis=1) % p)
        uu = np.array([*u[ids], U], dtype=np.int64)
        x1 = X[:, i]
        x2 = X[:, j]
        x3 = X[:, ids]
        # Divided difference of the cubic on the three unfused labels.
        B = (
            x1 * x1
            + x1 * x2
            + x2 * x2
            - (x1 + x2) * x3.sum(axis=1)
            + sum(x3[:, a] * x3[:, b] for a, b in combinations(range(3), 2))
        ) % p
        B = B * U * U * inv(s * t) % p * (np.prod(uu) % p) % p
        P = np.array(
            [Y**h % p @ np.array([uu**k % p for k in range(5)]).T % p for h in range(4)]
        )

        @cache
        def val(word, P=P):
            if not word:
                return np.ones(len(X), dtype=np.int64)
            return val(word[:-1]) * P[word[-1][0], :, word[-1][1]] % p

        for v, (_, C) in ms.items():
            for h in range(4):
                F = np.column_stack([val(w) for w in seeds["columns"](h, v - 4)])
                A = F * (B * (z ** (3 - h) % p) % p)[:, None] % p
                ans[v] += A @ C[h] % p
        val.cache_clear()
    return {v: N @ g % p for v, g in ans.items()}


def fusion():
    ms = {v: maps(v) for v in values}
    rows = {v: [] for v in ms}
    for u in seeds["traces"](5, 20):
        for v, A in sample(u, ms).items():
            rows[v].append(A)
    ans = []
    for v, rr in rows.items():
        A = np.vstack(rr)
        r = seeds["rank"](A)
        print("quartet degree rows columns rank", v, *A.shape, r, flush=True)
        assert r == A.shape[1] - int(v == 11)
        ans.append(A)
    assert sum(A.shape[1] for A in ans) == 294
    return ans


def rank(exe, handle, extra, blocks):
    size = loc["size"]
    target = loc["target"]
    n = 20430
    m = sum(len(A) for A in blocks)
    assert handle.tell() == size * extra
    with subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        proc.stdin.write(
            f"{n + extra + m} {size + 534} {target + 600} {target}\n".encode()
        )
        assert loc["split"](proc) == n
        handle.seek(0)
        while buf := handle.read(32 * size):
            A = np.frombuffer(buf, dtype=np.uint8).reshape(-1, size)
            X = np.zeros((len(A), size + 534), dtype=np.uint8)
            X[:, :size] = A
            proc.stdin.write(X.tobytes())
        off = size
        for A in blocks:
            Z = np.zeros((len(A), size + 534), dtype=np.uint8)
            Z[:, off : off + A.shape[1]] = A
            proc.stdin.write(Z.tobytes())
            off += A.shape[1]
        assert off == size + 294
        proc.stdin.close()
        result = int(proc.stdout.read())
        assert proc.wait() == 0
    print("joint rows columns rank", n + extra + m, size + 534, result)
    print("coefficient dimension upper", target, target - result)
    print("plane upper", 3986 - 534 + target - result)
    assert result == target == 13432


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    blocks = fusion()
    equations = loc["col"]["jet"]["solve"](loc["selected"])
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
            extra = loc["data"](equations, handle)
            rank(exe, handle, extra, blocks)


if __name__ == "__main__":
    main()
