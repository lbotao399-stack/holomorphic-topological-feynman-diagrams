"""Highest intertwiners for one labelled adjoint wave and their composition."""

from collections import defaultdict
from functools import lru_cache as cache
from itertools import product
from math import prod, comb
import os, sys
from pathlib import Path
from runpy import run_path
import flint as ft

P = 1009
F = run_path(str(Path(__file__).resolve().parents[3] / "normal/five.py"))
prodL = F["prodL"]
ring = ft.nmod_mpoly_ctx.get(tuple("bcdpqrtuv"), P)
b, c, d, x, y, z, U, V, W = ring.gens()
zero = ring.constant(0)


def term(coeff):
    return sum((int(v) * g for g, v in coeff), zero)


def chart(a, h):
    # P=(1,b,c), U=(-bd-c,d,1). The dual flags are (1,A,C),(-C-AB,B,1).
    # Sparsity at weight (r,s): b^{r-j} d^{s-j} c^j for j=0..min(r,s).
    return (1 + b * x + c * y) ** a * (1 + d * z + (y + x * z) * (b * d + c)) ** h


def solve(M, N):
    """Small split linear solve of M D=N, allowing dependent columns."""
    if not M:
        assert not N
        return []
    n = len(M[0])
    C = [a + b for a, b in zip(M, N, strict=True)]
    D = [[0] * len(N[0]) for i in range(n)]
    pos = []
    for j in range(n):
        q = len(pos)
        i = next((i for i in range(q, len(C)) if C[i][j] % P), None)
        if i is None:
            continue
        C[q], C[i] = C[i], C[q]
        mult = pow(C[q][j], -1, P)
        C[q] = [v * mult % P for v in C[q]]
        for i in range(len(C)):
            if i != q and (k := C[i][j] % P):
                C[i] = [(v - k * u) % P for v, u in zip(C[i], C[q], strict=True)]
        pos.append(j)
    assert all(not any(a) for a in C[len(pos) :]), (C, len(pos))
    for i, j in enumerate(pos):
        D[j] = C[i][n:]
    return D


@cache(None)
def transition(a, h, r, s):
    # exact chart change in characteristic P for the lowering coefficients
    n = min(r, s) + 1
    M = [[0] * n for _ in range(n)]
    # (1+bx+cy)^a(1+dz+(y+xz)(bd+c))^h
    for ib in range(min(a, r) + 1):
        for ic in range(min(a - ib, r - ib, s) + 1):
            k = r - ib - ic
            iz = s - (ic + k)
            if iz < 0 or iz + k > h:
                continue
            f = comb(a, ib) * comb(a - ib, ic) * comb(h, k) * comb(h - k, iz)
            for j in range(k + 1):
                for l in range(k + 1):
                    M[ic + j][ic + l] += f * comb(k, j) * comb(k, l)
    return [[q % P for q in row] for row in M]


@cache(None)
def choices(mu, m, lam):
    # Each projection at P=e1,U=e3 is p^n u_l. The sole possible
    # relation between the three choices is p.u=0.
    if m < 0:
        return ()
    a, h = mu[0] - mu[1], mu[1] - mu[2]
    rows = []
    for l in range(3):
        n = tuple(y - x + (i == l) for i, (x, y) in enumerate(zip(mu, lam)))
        if min(n) < 0 or sum(n) != m:
            continue
        if n[1] + (l == 0) <= a and n[2] + (l == 1) <= h:
            rows.append((*n, l))
    if len(rows) == 3:
        rows.pop(1)
    assert len(rows) == prodL(mu, m).get(lam, 0), (mu, m, lam, rows, prodL(mu, m))
    return tuple(rows)


@cache(12000)
def lift(A, B, j, k, l, cap):
    # Omit the overall x power; this is independent of the longitudinal order.
    # Return terms in [alpha^i gamma^j beta^k] times a labelled polynomial.
    poly = (
        (y - b * x) ** j
        * (z + d * y - (b * d + c) * x) ** k
        * (U + b * V + c * W, V - d * W, W)[l]
    )
    by = defaultdict(lambda: defaultdict(dict))
    for m, coef in poly.terms():
        mb, mc, md, *rest = map(int, m)
        r, t = mb + mc, md + mc
        if max(r, t) > cap:
            continue
        by[r, t][tuple(rest[:3]) + (rest[3:].index(1),)][mc] = int(coef)
    out = []
    for (r, s), rhs in by.items():
        n = min(r, s) + 1
        M = transition(A, B, r, s)
        R = [[item.get(i, 0) for item in rhs.values()] for i in range(n)]
        coef = solve(M, R)
        for t, entry in enumerate(coef):
            for key, val in zip(rhs, entry, strict=True):
                if val:
                    out.append(((r - t, t, s - t), key, val))
    return tuple(out)


def components(mu, label, cap):
    i, j, k, l = label
    a, h = mu[0] - mu[1], mu[1] - mu[2]
    return [
        (alpha, (i + x, y, z, v), c)
        for alpha, (x, y, z, v), c in lift(a, h, j, k, l, cap)
    ]


@cache(10000)
def transformed(label):
    # (q,V) transforms by g, g^{-T}; g rows (1,b,c),(0,1,-d),(0,0,1).
    i, j, k, l = label
    T = (
        (x + b * y + c * z) ** i
        * (y - d * z) ** j
        * z**k
        * (U, V - b * U, W + d * V - (c + b * d) * U)[l]
    )
    Z = defaultdict(list)
    for e, coef in T.terms():
        ib, ic, id, *m = map(int, e)
        Z[ib, ic, id].append((tuple(m[:3]) + (m[3:].index(1),), int(coef)))
    return dict(Z)


@cache(2000)
def reduce(key):
    i, j, k, l = key
    if l != 1 or not j:
        return ((key, 1),)
    return (((i + 1, j - 1, k, 0), -1), ((i, j - 1, k + 1, 2), -1))


def add(M, a, b, v):
    for i, sa in reduce(a):
        for j, sb in reduce(b):
            M[i, j] = (M.get((i, j), 0) + sa * sb * v) % P


@cache(2000)
def action(label, order):
    # [x_0,x_P] applied on the last labelled wave, projected at the preceding top.
    power = label[:3]
    v = label[-1]
    out = {}
    for i in range(3):
        for n in range(order + 1):
            for m in range(order + 1 - n):
                for shift in (0, 1):
                    a = (n, m, order - n - m - shift)
                    if min(a) < 0 or any(k < t for k, t in zip(power, a)):
                        continue
                    f = prod(comb(k, t) for k, t in zip(power, a))
                    b = list(k - t for k, t in zip(power, a))
                    if shift:
                        new = list(a)
                        new[i] += 1
                        add(out, tuple(new) + (v,), tuple(b) + (i,), -f)
                    else:
                        b[i] += 1
                        add(out, a + (i,), tuple(b) + (v,), f)
    return out


@cache(50000)
def recouple(mu, m, lam, order=2):
    # Decompose the order-th action on the final label into highest preceding maps.
    L = choices(mu, m, lam)
    assert L
    keys = []
    cols = []
    for nu in sorted(prodL(mu, order)):
        for i, x in enumerate(choices(mu, order, nu)):
            for j, y in enumerate(choices(nu, m + 1 - order, lam)):
                out = {}
                tr = transformed(x)
                for alpha, q, c in components(nu, y, order + 1):
                    for zz, z in tr.get(alpha, ()):
                        add(out, zz, q, c * z)
                keys.append((nu, i, j))
                cols.append(out)
    ref = [action(l, order) for l in L]
    s = sorted(set().union(*cols, *ref))
    if not cols:
        assert all(not any(c.values()) for c in ref)
        return {}
    M = [[x.get(k, 0) for x in cols] for k in s]
    R = [[x.get(k, 0) for x in ref] for k in s]
    D = solve(M, R)
    assert ft.nmod_mat(M, P).rank() == len(cols)
    return {k: tuple(x) for k, x in zip(keys, D, strict=True) if any(x)}


if __name__ == "__main__":
    for a in range(6):
        for h in range(6):
            for m, cc in chart(a, h).terms():
                ib, ic, id, i, j, k = map(int, m[:6])
                assert ib + ic == i + j and id + ic == k + j
                assert transition(a, h, ib + ic, id + ic)[ic][j] == int(cc)
    count = 0
    for mu in ((4, 2, 0), (10, -2, -3), (6, 2, -1), (3, 3, 2), (5, 2, 1)):
        for m in range(16):
            for lam in prodL(mu, m):
                if 6 <= lam[0] <= 12:
                    for order in [2, 3, 4]:
                        recouple(mu, m, lam, order)
                        count += 1
    print("tested", count)
