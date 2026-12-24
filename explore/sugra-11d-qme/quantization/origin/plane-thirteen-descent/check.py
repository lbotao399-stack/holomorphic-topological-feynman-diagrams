"""Coupled equations from two tail counts and two transverse degrees."""

import os
import shlex
import subprocess
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np

here = Path(__file__).resolve().parent
prev = here.parent / "plane-thirteen-bound"
ranker = here.parent / "plane-thirteen-74" / "rank.cpp"
ac = run_path(str(prev / "active.py"))
tt = run_path(str(prev / "bracket.py"))
t = tt["t"]
exps = t["exps"]
inserted = t["inserted"]
p = 251


def kernel(A, exe):
    n, m = A.shape
    with subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        proc.stdin.write(f"{n} {m}\n".encode())
        for i in range(0, n, 256):
            proc.stdin.write(A[i : i + 256].tobytes())
        proc.stdin.close()
        k = int(proc.stdout.readline())
        perm = np.frombuffer(proc.stdout.read(m * 4), dtype=np.int32)
        N = np.frombuffer(proc.stdout.read(), dtype=np.uint8).reshape(m, k)
        assert proc.wait() == 0
    U = N[np.argsort(perm)]
    assert np.all(U[perm[m - k :]] == np.eye(k))
    return U, perm[m - k :]


def verify(A, K):
    for i in range(0, len(A), 128):
        rows = A[i : i + 128]
        x, y = np.nonzero(rows)
        V = np.zeros((len(rows), K.shape[1]), dtype=np.int64)
        for r, s in zip(x, y, strict=True):
            V[r] += K[s].astype(np.int64) * rows[r, s]
        assert not np.any(V % p)


bases = {}


def prepare(exe):
    for m, dimensions in [
        (5, [53, 208, 348, 411, 324, 152, 50]),
        (6, [60, 357, 909, 1569, 2085]),
    ]:
        for ell, count in enumerate(dimensions):
            A = (
                ac["matrix"](m, 37, ell)
                if ell
                else np.zeros((1, len(mon(m, 37, 0))), dtype=np.uint8)
            )
            U, cols = kernel(A, exe)
            print("kernel", m, ell, U.shape, flush=True)
            assert U.shape[1] == count
            verify(A, U)
            bases[m, ell] = U, cols
            del A
            red.cache_clear()
            mon.cache_clear()


mon = ac["mon"]
red = ac["red"]
change = ac["change"]


def inv(a):
    return pow(int(a), -1, p)


def mat(A, B):
    """Integer products in binary64. Inputs are residues and all sums are below 2**53."""
    assert A.shape[1] * 250**2 < 2**53
    return ((A.astype(np.float64) @ B.astype(np.float64)).astype(np.int64) % p).astype(
        np.uint8
    )


@cache
def K(m, ell):
    return bases[m, ell]


def falling(n, k):
    return factorial(n) // factorial(n - k) if n >= k else 0


def op(t, kind, j):
    """P is a power sum, L the centered action with five tail terms, S the singleton restriction."""
    m = len(t)
    if kind == "S":
        assert m == 6
        for i, (u, x) in enumerate(t):
            if u or x < j:
                continue
            out = {t[:i] + t[i + 1 :]: 1}
            for _ in range(x - j):
                step = defaultdict(int)
                for w, b in out.items():
                    for a in range(5):
                        y, z = change(w, a, 0, 1)
                        if z:
                            step[y] += z * b
                out = step
            for w, b in out.items():
                yield w, b * (-1) ** (5 - i) * falling(x, j) * 6**j * pow(5, -x, p)
        return
    assert j > 0
    for i, (u, x) in enumerate(t):
        if x < j:
            continue
        w, g = change(t, i, 0, -j)
        if kind == "P":
            if g:
                yield w, g * falling(x, j)
            continue
        if g:
            yield w, g * falling(x, j) * (x - j - (j + 1) * (u + 2) + 5)
        if x > j:
            r, g = change(t, i, 0, -j - 1)
            if g:
                for a in range(m):
                    w, z = change(r, a, 0, 1)
                    if z:
                        yield w, -z * g * falling(x, j + 1) * inv(m)
    # Derivative in total u first. Do not reduce the intermediate expression modulo the trace.
    if kind == "P":
        return
    for i, (u, _) in enumerate(t):
        if not u:
            continue
        r, g = change(t, i, -1, 0)
        if not g:
            continue
        for a, (_, x0) in enumerate(r):
            if x0 < j:
                continue
            w, z = change(r, a, 1, -j)
            if z:
                yield w, z * g * u * falling(x0, j) * (j + 1) * inv(m)


@cache
def get(m, ell, kind, j):
    n = 5 if kind == "S" else m
    r = ell - j
    A, cols = K(m, ell)
    B, J = K(n, r)
    Y = mon(n, 37, r)
    ids = dict(zip(Y, range(len(Y))))
    assert A.shape[0] * 250**2 < 2**31
    U = np.zeros((len(Y), A.shape[1]), dtype=np.int32)
    for c, t in enumerate(mon(m, 37, ell)):
        tmp = defaultdict(int)
        for w, k in op(t, kind, j):
            for v, z in red(w).items():
                tmp[ids[v]] += z * k
        for a, k in tmp.items():
            if k % p:
                U[a] += A[c].astype(np.int32) * (k % p)
    U = (U % p).astype(np.uint8)
    H = U[J]
    for j0 in range(0, len(U), 128):
        assert np.array_equal(U[j0 : j0 + 128], mat(B[j0 : j0 + 128], H))
    return H


def n(m, ell):
    return len(K(m, ell)[1])


def states(m, ell):
    D = 14 + int(m == 5) - ell
    s = 5 if m == 6 else 4

    def terms(j):
        return [
            (a, T)
            for a in (range(D - j + 1) if m == 5 else [0])
            for T in exps(s, D - j - a)
        ]

    return terms(0), [(j, a, T) for j in (1, 2) for a, T in terms(j)]


def rule(m, j, a, T):
    """Action of fields one and two on the six-label or 5+1 system."""

    def shift(h):
        for i, t in enumerate(T):
            if t + h < 0:
                continue
            u, g = inserted(t + h, T[:i] + T[i + 1 :])
            if g:
                yield t, u, g * (-1) ** i

    for t, u, g in shift(j):
        yield (a, u), g * (t + j + 7), None, 0
    yield (a, T), 1, "L", j
    for t, u, g in shift(-1):
        yield (a, u), -t * g * inv(m), "P", j + 1
    if m == 5:
        yield (a + j, T), a + 8 - j, None, 0
        if j == 2:
            for _, u, g in shift(1):
                yield (a + 1, u), g, None, 0
        if a:
            yield (a - 1, T), -a * inv(5), "P", j + 1


def first(m, ell):
    cols, rows = states(m, ell)
    M = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for i, (j, a, T) in enumerate(rows):
        for c, k, _, h in rule(m, j, a, T):
            if not h:
                M[i, cols.index(c)] += k
    return M % p


def minor(A):
    cols = t["piv"](A)
    J = t["piv"](A[:, cols].T)
    B = t["inverse"](A[J, :][:, cols])
    return cols, J, B


def lin(M, X):
    n, a, b = X.shape
    return mat(M, X.reshape(n, -1)).reshape(len(M), a, b)


def tailmove(m, ell, sol, N):
    C, R = states(m, ell)
    out = np.zeros((len(R), n(m, ell), N), dtype=np.int32)
    for i, (j, a, T) in enumerate(R):
        for c, k, op, h in rule(m, j, a, T):
            if not h or ell + h > 6:
                continue
            M = get(m, ell + h, op, h)
            out[i] += mat(M, sol[ell + h][c]).astype(np.int32) * (k % p)
    return (out % p).astype(np.uint8)


def source(Y):
    """Recover all five-tail tuples from the minimum tuple."""
    U = {4: {(0, (0, 1, 2, 3, 4)): Y}}
    N = Y.shape[1]
    for ell in range(3, -1, -1):
        cols, R = states(6, ell)
        A = first(6, ell)
        assert A.shape[0] == A.shape[1]
        B = tailmove(6, ell, U, N)
        H = lin((-t["inverse"](A)) % p, B)
        assert not np.any((lin(A, H).astype(np.int32) + B) % p)
        U[ell] = dict(zip(cols, H, strict=True))
    return U


@cache
def move(T):
    """Shift the five tail arguments from the parent center to the six-label center."""
    R = defaultdict(int)
    for v in product(*(range(i + 1) for i in T)):
        if len(set(v)) < 5:
            continue
        c = 1
        for j, t in enumerate(v):
            c *= comb(T[j], t) * (-1) ** sum(i > t for i in v[:j])
        R[tuple(sorted(v))] += c
    return {u: (c * pow(6, sum(u) - sum(T), p)) % p for u, c in R.items() if c % p}


def rhs(ell, S, N):
    """Insert 7 or 8(v+x) into the four original tail arguments."""
    C, R = states(5, ell)
    out = np.zeros((len(R), n(5, ell), N), dtype=np.int64)
    for i, (j, a, T) in enumerate(R):
        for z, b, f in [(0, 0, 7)] if j == 1 else [(1, 0, 8), (0, 1, 8)]:
            for V, c in move((z,) + T).items():
                h = a + b + z + sum(T) - sum(V)
                if ell + h > 4:
                    raise AssertionError((j, a, T, ell, h, V))
                out[i] += S[ell + h, h, V].astype(np.int64) * ((c * f) % p)
    return (out % p).astype(np.uint8)


def solve(Y, free=True):
    """Eliminate the 5+1 primitive, keeping every residual equation."""
    width = Y.shape[1]
    U = source(Y)
    S = {
        (ell, h, T): mat(get(6, ell, "S", h), M)
        for ell, H in U.items()
        for h in range(ell + 1)
        for (a, T), M in H.items()
    }
    del U
    N = width + (202 if free else 0)
    off = width
    V = {}
    Z = []
    for ell in range(6, -1, -1):
        C, R = states(5, ell)
        A = first(5, ell)
        cols, J, B = minor(A)
        F = np.setdiff1d(np.arange(len(C)), cols)
        assert len(F) == int(ell >= 5)
        H = np.zeros((len(C), n(5, ell), N), dtype=np.uint8)
        if len(F) and free:
            H[F[0], :, off : off + n(5, ell)] = np.eye(n(5, ell), dtype=np.uint8)
            off += n(5, ell)
        E = tailmove(5, ell, V, N)
        if ell <= 4:
            E[:, :, :width] = (
                E[:, :, :width].astype(np.int32) + rhs(ell, S, width)
            ) % p
        if len(F) and free:
            E = ((E.astype(np.int32) + lin(A, H)) % p).astype(np.uint8)
        H[cols] = lin((-B) % p, E[J])
        rest = np.setdiff1d(np.arange(len(R)), J)
        if len(rest):
            Z.append(
                ((E[rest].astype(np.int32) + lin(A[rest, :][:, cols], H[cols])) % p)
                .astype(np.uint8)
                .reshape(-1, N)
            )
        V[ell] = dict(zip(C, H, strict=True))
        if free:
            print("step", ell, n(5, ell), A.shape, len(F), len(rest), flush=True)
        if ell + 3 in V:
            del V[ell + 3]
    assert off == N
    return np.vstack(Z)


@cache
def ts(ell, q):
    D = 23 - ell
    return [(W, T) for w in range(D + 1) for W in exps(q, w, 1) for T in exps(4, D - w)]


def tc(W, T):
    """Full Witt differential on the five-label collision, including the change of origin."""
    for i, j in combinations(range(len(W)), 2):
        w, g = inserted(W[i] + W[j], W[:i] + W[i + 1 : j] + W[j + 1 :])
        if g:
            yield (w, T), g * (W[j] - W[i]) * (-1) ** (i + j + 1), 0
    for i, j in enumerate(W):
        y = W[:i] + W[i + 1 :]
        f = (-1) ** i
        yield (y, T), f, j
        yield (y, T), -f, -j  # L_j has +5P_j, reduce to four tails
        for k, a in enumerate(y):
            if a == 1:
                continue
            b, g = inserted(a - 1, y[:k] + y[k + 1 :])
            if g:
                yield (b, T), -(a + 1) * f * g * (-1) ** k * inv(5), -j - 1
        for k, a in enumerate(T):
            for h in range(j + 2):
                if h == j or h == 1:
                    continue
                if h == j + 1 and a == 0:
                    continue
                b, g = inserted(a + j - h, T[:k] + T[k + 1 :])
                if g:
                    yield (
                        (y, b),
                        f
                        * g
                        * (-1) ** k
                        * ((a + j + 6) if h == 0 else 1 if h < j else -a * inv(5)),
                        -h,
                    )


@cache
def TC(ell, q):
    rows = ts(ell, q + 1)
    ids = [dict(zip(ts(k, q), range(len(ts(k, q))))) for k in range(7)]
    A = {}
    for i, (W, T) in enumerate(rows):
        for c, v, w in tc(W, T):
            k = ell + abs(w)
            if k > 6 or w == -1:
                continue
            if w not in A:
                A[w] = np.zeros((len(rows), len(ids[k])), dtype=np.int64)
            A[w][i, ids[k][c]] += v
    return {w: a % p for w, a in A.items()}


@cache
def elem(r):
    if not r:
        return {(): 1}
    out = Counter()
    for k in range(2, r + 1):
        for w, v in elem(r - k).items():
            out[(-k,) + w] -= inv(r) * v
    return {w: c % p for w, c in out.items()}


@cache
def Alpha(ell):
    """Insert the field carrying the five-root polynomial and the four tail factors."""
    rows = states(5, ell)[1]
    A = {}
    for i, (j, a, T) in enumerate(rows):
        for r in range(6 - ell + 1):
            if r > 5:
                continue
            ids = {b: h for h, b in enumerate(ts(ell + r, 2))}
            for mask in range(16):
                q = a + 4 + mask.bit_count() - r
                if q < 1:
                    continue
                W, g = inserted(q, (j,))
                if not g:
                    continue
                u = tuple(t + 1 - ((mask >> s) & 1) for s, t in enumerate(T))
                if len(set(u)) < 4:
                    continue
                for w, c in elem(r).items():
                    if w not in A:
                        A[w] = np.zeros((len(rows), len(ids)), dtype=np.int64)
                    A[w][i, ids[W, u]] += g * c * (-1) ** mask.bit_count()
    return {w: v % p for w, v in A.items()}


@cache
def VC(ell):
    C, R = states(5, ell)
    A = {}
    for i, (j, a, T) in enumerate(R):
        for c, g, op, h in rule(5, j, a, T):
            if ell + h > 6:
                continue
            c2 = states(5, ell + h)[0]
            w = h if op == "L" else -h
            if w not in A:
                A[w] = np.zeros((len(R), len(c2)), dtype=np.int64)
            A[w][i, c2.index(c)] += g
    return {w: v % p for w, v in A.items()}


@cache
def operator(ell, w):
    if not w:
        return np.eye(n(5, ell), dtype=np.uint8)
    j = w[0]
    d = ell + abs(j)
    A = get(5, d, "P" if j < 0 else "L", abs(j))
    if len(w) == 1:
        return A
    return mat(A, operator(d, w[1:]))


def compose(mats, others, ell):
    out = {}
    for w, E in mats.items():
        h = sum(map(abs, w))
        for v, F in others[ell + h].items():
            X = E @ F
            if not np.any(X % p):
                continue
            out[w + v] = (out.get(w + v, 0) + X) % p
    return out


def addto(A, B):
    for w, V in B.items():
        A[w] = (A.get(w, 0) + V) % p


def lift(C):
    return {(k,): v for k, v in C.items() if k}


def ttcheck():
    """Check a probe of d squared at every order reached by the cocycle."""
    for ell in range(4, -1, -1):
        Z = np.random.default_rng(31 + ell)
        Y = {
            k: Z.integers(0, p, (len(ts(k, 1)), n(5, k)), dtype=np.int64)
            for k in range(ell, 5)
        }
        V = {}
        for k in range(ell, 5):
            A = []
            for w, M in TC(k, 1).items():
                h = k + abs(w)
                if h > 4:
                    continue
                A.append(M @ Y[h] @ operator(k, (w,) if w else ()).astype(np.int64).T)
            V[k] = sum(A) % p
        A = []
        for w, M in TC(ell, 2).items():
            h = ell + abs(w)
            if h > 4:
                continue
            A.append(M @ V[h] @ operator(ell, (w,) if w else ()).astype(np.int64).T)
        P = sum(A) % p
        print("d2", ell, np.count_nonzero(P), flush=True)
        assert not np.any(P)


def setup():
    """Eliminate the five-label cocycle and 5+1 primitive as operator words."""
    U = {}
    V = {}
    R = {}
    free = {}
    for ell in reversed(range(7)):
        E = TC(ell, 2)[0]
        B = TC(ell, 1)[0]
        assert not np.any(E @ B % p)
        a = t["piv"](B.T)
        ids = np.setdiff1d(np.arange(E.shape[1]), a)
        cols = ids[t["piv"](E[:, ids])]
        J = t["piv"](E[:, cols].T)
        W = t["inverse"](E[J, :][:, cols])
        F = np.setdiff1d(ids, cols)
        free[ell] = len(F)
        H = compose(lift(TC(ell, 2)), U, ell)
        S = np.zeros((E.shape[1], len(F)), dtype=np.int64)
        if len(F):
            S[F] = np.eye(len(F), dtype=np.int64)
            H[()] = E @ S % p
        U[ell] = {}
        for w, Y in H.items():
            X = np.zeros((E.shape[1], Y.shape[1]), dtype=np.int64)
            if not w:
                X += S
            X[cols] = -W @ Y[J] % p
            U[ell][w] = X
        H = compose(lift(VC(ell)), V, ell)
        addto(H, compose(Alpha(ell), U, ell))
        A = VC(ell)[0]
        cols, J, W = minor(A)
        rest = np.setdiff1d(np.arange(A.shape[0]), J)
        Z = np.setdiff1d(np.arange(A.shape[1]), cols)
        if len(Z):
            assert ell >= 5 and not len(F)
            free[ell] = 1
            H[()] = A[:, Z]
        V[ell] = {}
        R[ell] = {}
        for w, Y in H.items():
            X = np.zeros((A.shape[1], Y.shape[1]), dtype=np.int64)
            if not w and len(Z):
                X[Z] = 1
            X[cols] = -W @ Y[J] % p
            V[ell][w] = X
            res = (A[:, cols] @ X[cols] + Y) % p
            if np.any(res[rest]):
                R[ell][w] = res[rest]
        print(
            "setup",
            ell,
            len(F),
            len(Z),
            len(U[ell]),
            len(V[ell]),
            len(R[ell]),
            flush=True,
        )
    return U, V, R, free


def evaluate(R, free):
    """Evaluate operator words on all active coordinates."""
    pos = {}
    b = 0
    for ell in reversed(range(7)):
        pos[ell] = b
        b += n(5, ell) * free[ell]
    print("total", b)
    res = []
    for ell in reversed(range(5)):
        A = VC(ell)[0]
        cols, J, W = minor(A)
        nr = A.shape[0] - len(J)
        B = np.zeros((nr, n(5, ell), b), dtype=np.int32)
        for w, T in R[ell].items():
            h = ell + sum(map(abs, w))
            opmat = operator(ell, w).astype(np.int32)
            for i, j in zip(*np.nonzero(T), strict=True):
                off = pos[h] + j * n(5, h)
                B[i, :, off : off + n(5, h)] += int(T[i, j]) * opmat
        B = (B.reshape(-1, b) % p).astype(np.uint8)
        print("res", ell, B.shape, np.count_nonzero(B), flush=True)
        res.append(B)
    return np.vstack(res)


def rank(M, exe):
    n, m = M.shape
    with subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        proc.stdin.write(f"{n} {m} {m + 400} {m}\n".encode())
        for k in range(0, n, 500):
            proc.stdin.write(M[k : k + 500].tobytes())
        proc.stdin.close()
        v = int(proc.stdout.read())
        assert proc.wait() == 0
    return v


def check(exe):
    ttcheck()
    _, _, R, F = setup()
    B = evaluate(R, F)
    assert B.shape == (7549, 2208)
    print("residual ranks from singleton primitive and five-label collision")
    assert rank(B[:, :202], exe) == 202
    r = rank(B, exe)
    print("ordinary", 202, r, flush=True)
    assert r == 1682
    Y = np.eye(2085, dtype=np.uint8)
    Z = np.column_stack(
        [solve(Y[:, i : i + 128], i + 128 >= 2085) for i in range(0, 2085, 128)]
    )
    assert Z.shape == (7549, 2287)
    assert np.array_equal(Z[:, 2085:], B[:, :202])
    r = rank(Z, exe)
    print("primitive and tail differential", r, r - 202, flush=True)
    assert r == 1265
    M = np.column_stack([B, Z[:, :2085]])
    r = rank(M, exe)
    print("joint before two-transverse bracket", r, flush=True)
    assert r == 1943
    TT = mat(tt["convert"](tt["reduce"]()), K(6, 4)[0])
    Y = np.column_stack([np.zeros((26, 2208), dtype=np.uint8), TT])
    n = rank(np.vstack([M, Y]), exe)
    print("joint", M.shape[0] + 26, M.shape[1], n, M.shape[1] - n)
    print("upper bound", 7338 - (n - 1682 - 26))
    assert n == 1969


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        cpp = path / "kernel.cpp"
        prefix = ranker.read_text().split("int solve(Mat &M)")[0]
        cpp.write_text(prefix + (here / "kernel.cpp").read_text())

        def build(src, exe):
            subprocess.run(
                [
                    *shlex.split(os.environ.get("CXX", "c++")),
                    "-std=c++20",
                    "-O3",
                    str(src),
                    "-o",
                    str(exe),
                ],
                check=True,
            )

        build(cpp, path / "kernel")
        prepare(path / "kernel")
        build(ranker, path / "rank")
        check(path / "rank")


if __name__ == "__main__":
    main()
