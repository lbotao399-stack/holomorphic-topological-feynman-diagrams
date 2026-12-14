"""Numerical projective integrals int_{RP^{N-1}_{>0}} prod t^{alpha-1} prod_k P_k^{-a_k} iota_E vol, P_k Kirchhoff
polynomials given by their monomials (edge sets). Two independent quadratures:
  dexp : numpy product rule in s = log t, s = pi/2 sinh v, chart t_{N-1} = 1 (log-sum-exp evaluation);
  mpq  : mpmath.quad (tanh-sinh) in t directly, chart t_{N-1} = 1 (for N-1 <= 2)."""
import itertools
import math

import mpmath as mp
import numpy as np


def comp_matrix(monomials, N):
    A = np.zeros((len(monomials), N))
    for k, m in enumerate(monomials):
        for e in m:
            A[k, e] += 1.0
    return A


def dexp(N, alpha, factors, h=0.1, vmax=4.0, chunk=250000, shift=0.0):
    """factors: list of (monomials, power). Returns the integral. shift: offset of the v-grid (in units of h)."""
    alpha = np.asarray(alpha, dtype=float)
    mats = [(comp_matrix(m, N), float(a)) for m, a in factors]
    v = np.arange(-vmax, vmax + h / 2, h) + shift * h
    s = np.pi / 2 * np.sinh(v)
    w = h * np.pi / 2 * np.cosh(v)
    m = len(v)
    d = N - 1
    tot = m ** d
    acc = 0.0
    for start in range(0, tot, chunk):
        idx = np.arange(start, min(tot, start + chunk))
        S = np.zeros((len(idx), N))
        W = np.ones(len(idx))
        x = idx
        for j in range(d):
            k = x % m
            x = x // m
            S[:, j] = s[k]
            W *= w[k]
        ex = S @ alpha
        for A, a in mats:
            L = S @ A.T
            mx = L.max(axis=1)
            ex -= a * (mx + np.log(np.exp(L - mx[:, None]).sum(axis=1)))
        acc += float(np.sum(np.exp(ex) * W))
    return acc


def poly_mp(monomials, t):
    s = mp.mpf(0)
    for mo in monomials:
        p = mp.mpf(1)
        for e in mo:
            p *= t[e]
        s += p
    return s


def mpq(N, alpha, factors, dps=20, splits=(0, 1, mp.inf)):
    mp.mp.dps = dps
    al = [mp.mpf(a) for a in alpha]

    def f(*x):
        t = list(x) + [mp.mpf(1)]
        val = mp.mpf(1)
        for e in range(N - 1):
            val *= t[e] ** (al[e] - 1)
        for mo, a in factors:
            val *= poly_mp(mo, t) ** (-mp.mpf(a))
        return val
    return mp.quad(f, *([list(splits)] * (N - 1)))


def h_of(edges, nv, S):
    """loop number of the edge subset S."""
    par = list(range(nv))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    loops = 0
    for e in S:
        a, b = edges[e]
        ra, rb = f(a), f(b)
        if ra == rb:
            loops += 1
        else:
            par[ra] = rb
    return loops


def convergence_margin(edges, nv, alpha, q):
    """min over proper nonempty S of sum_S alpha - q h(S) (positive = convergent by the power-counting criterion)."""
    N = len(edges)
    best = math.inf
    for k in range(1, N):
        for S in itertools.combinations(range(N), k):
            best = min(best, sum(alpha[e] for e in S) - q * h_of(edges, nv, S))
    return best
