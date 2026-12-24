"""Laurent coefficients on the 4+2 and 3+3 two-center systems."""

from functools import cache
from itertools import product
from math import comb
from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np
from flint import nmod_mat

src = Path(__file__).resolve().parents[1]
ss = run_path(str(src / "plane-thirteen-five" / "split.py"))
chars = run_path(str(src / "plane-witt-blocks.py"))
ker = run_path(str(src / "plane-thirteen-three" / "check.py"))["kernel"]
jet = run_path(str(src / "plane-thirteen-collision" / "jet.py"))
matrix = jet["matrix"]
inv = jet["inv"]
inverse = jet["inverse"]
piv = jet["piv"]
p = jet["p"]


@cache
def crit(d):
    """Ordinary boundary coordinates and the one retained coefficient when d is positive."""
    B = matrix(d, 0, -1)[()]
    rm = piv(B.T)
    ids = np.setdiff1d(np.arange(B.shape[0]), rm)
    if d >= 0:
        A = matrix(d, 0)[()]
        matched = ids[piv(A[:, ids])]
        V = np.setdiff1d(ids, matched)
        assert len(V) == int(d > 0)
    else:
        V = []
    assert len(rm) == B.shape[1]
    return B, rm, V, inverse(B[rm])


def rank(M):
    return nmod_mat((M % p).tolist(), p).rank()


def traces(n, m, split=False):
    rng = Random(36 + int(split))
    out = []
    while len(out) < m:
        k = n - int(split)
        u = rng.sample(range(1, p), k)
        u[0] = -sum(u[1:]) % p
        if all(
            sum(u[j] for j in range(k) if mask >> j & 1) % p
            for mask in range(1, (1 << k) - 1)
        ):
            if split:
                u.append(0)
            out.append(u)
    return np.array(out, dtype=np.int64)


def coords(u, split=False):
    """Dual coordinates on the generic quartic collision or its 3+1 split."""
    n = len(u)
    ps = np.arange(4, dtype=np.int64)
    x = np.zeros((n, 4, 4), dtype=np.int64)
    if split:
        x[:, 3] = 1
        x[:, :3] = (u[:, [1, 2, 0]] - u[:, [2, 0, 1]])[:, :, None] * ps
    else:
        x[:, 1] = 1
        x[:, 2] = ps
        x[:, 0] = (
            -np.array([inv(int(k)) for k in u[:, 0]])[:, None]
            * (u[:, 1, None] + u[:, 2, None] * ps)
            % p
        )
    x = (x - x.sum(axis=1, keepdims=True) * inv(4)) % p
    assert not np.any((x * u[:, :, None]).sum(axis=1) % p)
    S = np.array(
        [
            np.einsum("ni,nij->nj", u**k % p, x**d % p) % p
            for d in range(4)
            for k in range(5)
        ]
    ).reshape(4, 5, n, 4)
    rows = []
    for d in range(4):
        A = np.array([ps**k % p for k in range(d + 1)])
        B = np.zeros(
            (n, (1 + int(bool(d))) if split else (1, 2, 2, 1)[d], 4), dtype=np.int64
        )
        if split or d <= 1:
            B[:, :, : d + 1] = inverse(A[:, : d + 1].T)[: B.shape[1]]
        else:
            for i in range(n):
                M = [S[2, 1, i, : d + 1]]
                if d == 3:
                    M.extend([ps * S[2, 1, i], S[3, 1, i]])
                R = ker(np.array(M) % p)
                assert R.shape[1] == 4 - d
                B[i, :, : d + 1] = R.T
        rows.append(B)
    return S, rows


@cache
def columns(d, e):
    return tuple(
        t + tuple((0, k) for k in g)
        for t in ss["tags"](4, d)
        for g in ss["mons"](e - sum(k for _, k in t), 4)
    )


def evalmat(S, rows):
    @cache
    def val(t):
        if not t:
            return np.ones_like(S[0, 0])
        return val(t[:-1]) * S[t[-1]] % p

    def evaluate(d, e, op="I", j=0):
        terms = columns(d, e)

        def act(t):
            if op == "I":
                return val(t)
            if op == "P":
                return S[j, 0] * val(t) % p
            U = (j + 1) * S[j, 0] * val(t)
            for i, (a, b) in enumerate(t):
                v = (a + (j + 1) * b) * S[a + j, b]
                if a:
                    v -= a * inv(4) * S[j + 1, 0] * S[a - 1, b]
                U += val(t[:i] + t[i + 1 :]) * (v % p)
            return U % p

        V = np.array([act(t) for t in terms])
        return np.einsum("nwi,kni->nwk", rows[d + j], V).reshape(-1, len(terms)) % p

    return evaluate


u0 = traces(4, 80)
F = evalmat(*coords(u0))
S = evalmat(*coords(traces(4, 25, True), True))


@cache
def basis(v, d):
    """Choose quartic collision polynomials before multiplying by the four weights."""
    e = v - 4
    A = S(d, e)
    B = F(d, e)
    U = ker(A)
    count = chars["one"](4, d, e)
    assert A.shape[1] - U.shape[1] == chars["fixed"](4, d, e) - count
    idx = piv(B @ U % p) if U.shape[1] else np.array([], dtype=int)
    assert len(idx) == count
    U = U[:, idx]
    vals = B @ U % p
    J = piv(vals.T) if count else np.array([], dtype=int)
    return U, vals, J, inverse(vals[J]) if len(J) else np.zeros((0, 0), dtype=np.int64)


def pmaps(v):
    """Powers and centered derivatives including the product of the four weights."""
    C = [basis(v, d) for d in range(4)]
    counts = np.array([x[0].shape[1] for x in C])
    idx = np.cumsum([0, *counts])

    def index(d):
        return slice(idx[d], idx[d + 1])

    H = np.repeat(np.arange(4), counts)
    N = len(H)
    P = [4 * np.eye(N, dtype=np.int64)]
    D = [np.diag(H + v)]
    for j in (1, 2, 3):
        for op, A in [("P", P), ("D", D)]:
            M = np.zeros((N, N), dtype=np.int64)
            for d in range(4 - j):
                U = C[d][0]
                _, val, J, T = C[d + j]
                V = F(d, v - 4, op, j) @ U % p
                R = T @ V[J] % p
                assert not np.any((val @ R - V) % p)
                M[index(d + j), index(d)] = R
            A.append(M)
    return H, P, D


def recurrence(H, powr, act, last, *, laurent=False):
    """Start at d=-4 and eliminate the boundary coordinates through the chosen degree."""
    N = len(H)
    E = np.eye(N, dtype=np.int64)

    @cache
    def val(w, d):
        if len(w) == 1:
            j = w[0]
            return powr(-j) if j < 0 else act(j, d)
        return val(w[:1], d + sum(map(abs, w[1:]))) @ val(w[1:], d) % p

    sol = {-4: E[None]}
    out = {}
    for d in range(-3, last + 1):
        B, rm, V, T = crit(d)
        Z = np.zeros((B.shape[0], N, N), dtype=np.int64)
        for h in range(1, d + 5):
            for w, Q in matrix(d, h, -1).items():
                Y = (Q @ sol[d - h].reshape(len(sol[d - h]), -1) % p).reshape(
                    len(Q), N, N
                )
                for k in np.unique(np.nonzero(Q)[0]):
                    Z[k] += val(w, d - h) @ Y[k]
        sol[d] = (-T @ (Z[rm].reshape(len(rm), -1) % p) % p).reshape(len(rm), N, N)
        R = (Z.reshape(len(B), -1) + B @ sol[d].reshape(len(rm), -1)) % p
        if d <= 0:
            assert not np.any(R)
        else:
            out[d] = R[V].reshape(N, N)
    C = np.vstack([out[d][H > d] for d in (1, 2)])
    K = ker(C) if C.shape[0] else E
    if laurent:
        return {d: sol[d] @ K % p for d in range(-4, 1)}
    return {d: out[d] @ K % p for d in out}


def solve(v, last=3, *, laurent=False):
    """Split of degrees v and 41-v on the quartet and pair."""
    H, P, D = pmaps(v)
    N = len(H)
    E = np.eye(N, dtype=np.int64)
    a = -inv(3) % p
    b = 2 * inv(3) % p

    @cache
    def powr(j):
        return (
            sum(comb(j, i) * pow(a, j - i, p) * P[i] for i in range(min(j, 3) + 1))
            + 2 * pow(b, j, p) * E
        ) % p

    @cache
    def act(j, d):
        c = (
            pow(b, j + 1, p) * E - (powr(j + 1) - 2 * pow(b, j + 1, p) * E) * inv(4)
        ) % p
        return (
            sum(
                comb(j + 1, i + 1) * pow(a, j - i, p) * D[i]
                for i in range(min(j, 3) + 1)
            )
            + (j + 1) * pow(b, j, p) * (41 - v) * E
            + c * (d - H)[None, :]
        ) % p

    return H, recurrence(H, powr, act, last, laurent=laurent)


def tri(q):
    return [
        (d, a, (q - 2 * a - 3 - 2 * d) // 3)
        for d in range(2)
        for a in range(q // 2 + 1)
        if q >= 2 * a + 3 + 2 * d and (q - 2 * a - 3 - 2 * d) % 3 == 0
    ]


def tris(v, last=3):
    """The first triple has even degree v. The other has an extra elementary cubic."""
    L = list(product(tri(v), tri(38 - v)))
    H = np.array([left[0] + r[0] for left, r in L])
    N = len(L)
    E = np.eye(N, dtype=np.int64)
    A0 = np.diag([v + left[0] for left, r in L])
    B0 = np.diag([41 - v + r[0] for left, r in L])
    A1 = E * 0
    B1 = E * 0
    for i, ((ld, a, b), (rd, c, d)) in enumerate(L):
        if a and not ld:
            A1[L.index(((1, a - 1, b), (rd, c, d))), i] = -2 * a
        if c and not rd:
            B1[L.index(((ld, a, b), (1, c - 1, d))), i] = -2 * c
    a = -inv(2) % p
    b = inv(2) % p

    @cache
    def powr(j):
        return 3 * (pow(a, j, p) + pow(b, j, p)) * E % p

    @cache
    def act(j, d):
        return (
            (pow(b, j + 1, p) - pow(a, j + 1, p)) * (d - H)[None, :] * E
            + (j + 1) * (pow(a, j, p) * A0 + pow(b, j, p) * B0)
            + comb(j + 1, 2) * (pow(a, j - 1, p) * A1 + pow(b, j - 1, p) * B1)
        ) % p

    return L, recurrence(H, powr, act, last)
