"""The two-transverse bracket on the five-tail complex at seven labels."""

import os
import shlex
import subprocess
from collections import defaultdict
from itertools import combinations
from math import factorial
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np
from flint import nmod_mat

here = Path(__file__).resolve().parent
active = run_path(str(here / "active.py"))
mon = active["mon"]
matrix = active["matrix"]
p = 251
t = run_path(str(here.parent / "plane-thirteen-jet" / "jet.py"))
exps = t["exps"]
inserted = t["inserted"]


def inv(a):
    return pow(a, -1, p)


def basis7():
    A = exps(7, 36)
    B = exps(7, 35)
    L = np.zeros((len(B), len(A)), dtype=np.int64)
    for j, v in enumerate(A):
        for i, k in enumerate(v):
            if k and (not i or k - 1 > v[i - 1]):
                y = v[:i] + (k - 1,) + v[i + 1 :]
                L[B.index(y), j] = k
    F, r = nmod_mat(L.tolist(), p).nullspace()
    F = np.array(F.tolist(), dtype=np.int64)[:, :r]
    assert r == 26 and not np.any(L @ F % p)
    return dict(zip(A, F, strict=True))


def add(z, w, v, c):
    if c % p:
        if w in z:
            z[w] += v * (c % p)
        else:
            z[w] = v * (c % p)


def combine(rows):
    out = {}
    for z, c in rows:
        if c % p:
            for w, v in z.items():
                add(out, w, v, c)
    return {w: v % p for w, v in out.items() if np.any(v % p)}


def act(z, dy, dx, c):
    """Apply the sum of one-slot operations, using the code 8*y+x in each slot."""
    out = {}
    for w, v in z.items():
        for i, b in enumerate(w):
            a, ell = divmod(b, 8)
            if a + dy < 0 or ell + dx < 0:
                continue
            r = c(ell, a)
            if not r:
                continue
            assert ell + dx <= 4
            d = b + 8 * dy + dx
            if d in w:
                continue
            others = w[:i] + w[i + 1 :]
            j = sum(h < d for h in others)
            y = others[:j] + (d,) + others[j:]
            add(out, y, v, r * (-1) ** (i + j))
    return {w: v % p for w, v in out.items() if np.any(v % p)}


def dy(z):
    return act(z, -1, 0, lambda x, y: y)


def powers(z, r):
    return act(z, 0, r, lambda x, y: 1)


def fuse(ell, source):
    """Differentiate one tail before identifying the two transverse positions."""
    out = {}
    for w, v in source.items():
        for i, j in combinations(range(7), 2):
            c, d = w[i], w[j]
            F = (
                (c + d + 2)
                * (c + d + 3)
                * inv((c + 1) * (d + 1))
                * (inv(c + 2) - inv(d + 2))
            )
            y = tuple(8 * a for k, a in enumerate(w) if k not in (i, j))
            u, s = inserted(8 * (c + d + 1) + ell, y)
            add(out, u, v, F * s * (-1) ** (i + j))
    return combine([(out, 1)])


def translated(z):
    """Sum the translations to the six possible vertical anchor positions."""
    rows = [(z, 6)]
    for j in range(1, 38):
        z = dy(z)
        if not z:
            break
        rows.append((act(z, j, 0, lambda x, y: 1), (-1) ** j * inv(factorial(j))))
    out = combine(rows)
    assert not dy(out)
    return out


def mainterm(T, j):
    out = defaultdict(int)
    for i, t in enumerate(T):
        w, s = inserted(t + j, T[:i] + T[i + 1 :])
        if s:
            out[w] += s * (-1) ** i * (t + j + 7)
    return out


def remainder(T, j, z):
    # z is a polynomial in x_i, y_i alternating. x_i are centered, y_i translation-invariant as a group.
    dx = act(z, 0, -1, lambda x, y: x)
    if dx:
        yield T, powers(dx, j + 1), -inv(6)
    a = act(z, 0, j, lambda x, y: x - (j + 1) * (y + 2) + len(T))
    b = act(z, -1, j, lambda x, y: y)
    c = act(b, 1, 0, lambda x, y: 1)
    yield T, combine([(a, 1), (c, (j + 1) * inv(6))]), 1
    for h in range(1, j + 2):
        if h == j:
            continue
        op = None
        for i, r in enumerate(T):
            if h > j and not r:
                continue
            u, s = inserted(r + j - h, T[:i] + T[i + 1 :])
            if not s:
                continue
            if op is None:
                op = powers(z, h)
            yield u, op, s * (-1) ** i * (1 if h < j else -r * inv(6))


def reduce():
    fo = basis7()
    Z = {}
    for r in range(5):
        ell = 4 - r
        q = translated(fuse(ell, fo))
        tail = tuple(i + int(i >= 5 - r) for i in range(5))
        Z[tail] = [(q, (-1) ** ell * (5 - r))]
        print("input", r, len(q), flush=True)
    for r in range(4, 0, -1):
        cols = exps(5, 10 + r)
        rows = [(j, T) for j in (1, 2) for T in exps(5, 10 + r - j)]
        assert len(cols) == len(rows)
        P = np.array([[mainterm(T, j)[v] for v in cols] for j, T in rows])
        A = np.array(nmod_mat(P.tolist(), p).inv().tolist(), dtype=np.int64)
        assert not np.any((A @ P - np.eye(len(cols))) % p)
        q = [combine(Z.pop(v, [])) for v in cols]
        print("divide", r, [len(x) for x in q], flush=True)
        for i, (j, T) in enumerate(rows):
            f = combine([(v, -a) for v, a in zip(q, A[:, i], strict=True)])
            assert not dy(f)
            for b, F, c in remainder(T, j, f):
                assert sum(b) < sum(cols[0])
                Z.setdefault(b, []).append((F, c))
            del f
        del q
    assert len(Z) == 1
    R = combine(Z.pop((0, 1, 2, 3, 4)))
    print("rem", len(R), flush=True)
    assert not dy(R)
    return R


def convert(R):
    """Pair against the alternating active cochain basis at normal order four."""
    sol = []
    for t in mon(6, 37, 4):
        k = tuple(8 * a + b for a, b in t)
        fac = 1
        for a, b in t:
            fac = fac * (factorial(a) * factorial(b)) % p
        sol.append(R[k] * fac % p if k in R else np.zeros(26, dtype=np.int64))
    return np.array(sol, dtype=np.uint8).T


def replay(exe, x, extra=None):
    A = matrix(6, 37, x)
    n, m = A.shape
    addrows = 0 if extra is None else len(extra)
    with subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        proc.stdin.write(f"{n + addrows} {m} {m + 400} {m}\n".encode())
        for k in range(0, n, 500):
            proc.stdin.write(A[k : k + 500].tobytes())
        if extra is not None:
            assert extra.shape == (26, m)
            proc.stdin.write(extra.tobytes())
        proc.stdin.close()
        value = int(proc.stdout.read())
        assert proc.wait() == 0
    print("active+extra", x, n, m, addrows, value, m + addrows - value, flush=True)
    return m + addrows - value


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    Z = convert(reduce())
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "rank"
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-O3",
                "-std=c++20",
                str(here.parent / "plane-thirteen-74" / "rank.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for x, want in enumerate((357, 909, 1569, 2085), 1):
            assert replay(exe, x, Z if x == 4 else None) == want


if __name__ == "__main__":
    main()
