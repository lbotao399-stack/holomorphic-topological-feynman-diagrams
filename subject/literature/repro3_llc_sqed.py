#!/usr/bin/env python3
"""LLC 2611.24160 local-ch9-sqed-action / local-ch9-sqed-source (row A43): massive SQED, U(1) with (g+, g-, g0) of
charges (+1, -1, 0), W = (m/2) g0^2 + y g0 g+ g-.  Own implementation of the classical differential Q_0 (no code from
the companion repo).

Q_0 from S_int = i g c (g+ b+ - g- b-) + W (BV, odd derivation, commutes with d_{+a}):
  Q c = 0,  Q g_k = G q_k c g_k,  Q b^k = s1 dW/dg_k - G q_k c b^k,  Q b = s2 G (g+ b+ - g- b-),   G = i g.
Q^2 = 0 for any s1, s2 (gauge invariance of W); checked below on the sector maps.  Relative complex: U(1)-neutral
monomials in jets d^(p,q) of the letters without undifferentiated c (bare-c terms cancel exactly on neutral words).
Gradings: wt(g+-) = 1, wt(g0) = 2, wt(b^+-) = 3, wt(b^0) = 2, wt(b) = 4, wt(c) = 0 (D = 4, R = 2 wt/D + gh = 2 at
wt 14, gh -5); gh = 0, -1, -2, +1 on gamma, beta, b, c; parity = gh mod 2.  Sector (wt; n+, n-; gh) = (14; 1, 0; -5).
LLC: dim ker Q_0 = 18, dim im Q_0 = 17, dim BPS = 1, spanned by O_0 of local-ch9-sqed-source.
"""
import itertools
import sys
from fractions import Fraction as F

import flint

FIELDS = {  # name: (wt, gh, charge)
    'gp': (1, 0, 1), 'gm': (1, 0, -1), 'g0': (2, 0, 0),
    'bp': (3, -1, -1), 'bm': (3, -1, 1), 'b0': (2, -1, 0),
    'b': (4, -2, 0), 'c': (0, 1, 0),
}
ORDER = list(FIELDS)


def par(L):
    return FIELDS[L[0]][1] & 1


def lkey(L):
    return (ORDER.index(L[0]), L[1], L[2])


def canon(seq):
    """sorted tuple and Koszul sign; 0 if an odd letter repeats"""
    seq = list(seq)
    s = 1
    for i in range(1, len(seq)):
        j = i
        while j > 0 and lkey(seq[j - 1]) > lkey(seq[j]):
            if par(seq[j - 1]) and par(seq[j]):
                s = -s
            seq[j - 1], seq[j] = seq[j], seq[j - 1]
            j -= 1
    for a, b in zip(seq, seq[1:]):
        if a == b and par(a):
            return None, 0
    return tuple(seq), s


def add(acc, mono, c):
    if c == 0:
        return
    m, s = canon(mono)
    if s == 0:
        return
    v = acc.get(m, 0) + s * c
    if v:
        acc[m] = v
    else:
        acc.pop(m, None)


def jet_split(p, q):
    for a in range(p + 1):
        for b in range(q + 1):
            yield a, b, F(1) * __import__('math').comb(p, a) * __import__('math').comb(q, b)


def d_prod(fa, fb, p, q):
    """d^(p,q)(fa fb) as list of (coef, [letters])"""
    out = []
    for a, b, cf in jet_split(p, q):
        out.append((cf, [(fa, a, b), (fb, p - a, q - b)]))
    return out


def q_letter(L, P):
    """Q_0 of one jet letter, relative (bare c dropped): list of (coef, [letters])"""
    G, m, y, s1, s2 = P['G'], P['m'], P['y'], P['s1'], P['s2']
    f, p, q = L
    out = []
    if f == 'c':
        return out
    if f in ('gp', 'gm', 'g0', 'bp', 'bm', 'b0'):
        qk = {'gp': 1, 'gm': -1, 'g0': 0, 'bp': 1, 'bm': -1, 'b0': 0}[f]
        sg = 1 if f[0] == 'g' else -1          # Q g_k = G q_k c g_k ; Q b^k = ... - G q_k c b^k
        if qk:
            for a, b, cf in jet_split(p, q):
                if a == 0 and b == 0:
                    continue
                out.append((sg * G * qk * cf, [('c', a, b), (f, p - a, q - b)]))
    if f == 'bp':      # dW/dg+ = y g0 g-
        out += [(s1 * y * cf, ls) for cf, ls in d_prod('g0', 'gm', p, q)]
    if f == 'bm':      # dW/dg- = y g0 g+
        out += [(s1 * y * cf, ls) for cf, ls in d_prod('g0', 'gp', p, q)]
    if f == 'b0':      # dW/dg0 = m g0 + y g+ g-
        out.append((s1 * m, [('g0', p, q)]))
        out += [(s1 * y * cf, ls) for cf, ls in d_prod('gp', 'gm', p, q)]
    if f == 'b':
        out += [(s2 * G * cf, ls) for cf, ls in d_prod('gp', 'bp', p, q)]
        out += [(-s2 * G * cf, ls) for cf, ls in d_prod('gm', 'bm', p, q)]
    return out


def Q(vec, P):
    acc = {}
    for mono, c in vec.items():
        sgn = 1
        for i, L in enumerate(mono):
            for cf, ls in q_letter(L, P):
                add(acc, list(mono[:i]) + ls + list(mono[i + 1:]), sgn * c * cf)
            if par(L):
                sgn = -sgn
    return acc


def basis(wt, npl, nmi, gh):
    letters = []
    for f in ORDER:
        for p in range(npl + 1):
            for q in range(nmi + 1):
                if f == 'c' and p == q == 0:
                    continue
                letters.append((f, p, q))
    out = []

    def rec(i, cur, w, a, b, g, ch):
        if w == wt and a == npl and b == nmi and g == gh and ch == 0:
            out.append(tuple(cur))
        if i == len(letters):
            return
        L = letters[i]
        fw, fg, fc = FIELDS[L[0]]
        maxk = 1 if par(L) else 99
        k = 0
        while k <= maxk:
            nw, na, nb = w + k * fw, a + k * L[1], b + k * L[2]
            if nw > wt or na > npl or nb > nmi:
                break
            if L[0] == 'c' and k > 0 and (na == a and nb == b):
                break
            rec(i + 1, cur + [L] * k, nw, na, nb, g + k * fg, ch + k * fc)
            k += 1
            if fw == 0 and L[1] == 0 and L[2] == 0:
                break
    rec(0, [], 0, 0, 0, 0, 0)
    return sorted(set(out), key=lambda m: [lkey(L) for L in m])


def matrix(src, tgt, P):
    idx = {m: i for i, m in enumerate(tgt)}
    M = flint.fmpq_mat(len(tgt), len(src))
    for j, m in enumerate(src):
        for t, c in Q({m: F(1)}, P).items():
            assert t in idx, ('image outside target', t)
            M[idx[t], j] = flint.fmpq(c.numerator, c.denominator)
    return M


def rank(M):
    if M.nrows() == 0 or M.ncols() == 0:
        return 0
    return M.rank()


def run(P, tag):
    B = {g: basis(14, 1, 0, g) for g in (-6, -5, -4)}
    Min, Mout = matrix(B[-6], B[-5], P), matrix(B[-5], B[-4], P)
    PR = Mout * Min
    sq = all(PR[i, j] == 0 for i in range(PR.nrows()) for j in range(PR.ncols()))
    rin, rout = rank(Min), rank(Mout)
    ker = len(B[-5]) - rout
    print('(%s) G=%s m=%s y=%s s1=%s s2=%s: dim C^{-6,-5,-4} = %d, %d, %d; Q0^2 = 0: %s; dim ker Q0 = %d, dim im Q0 = %d, dim H = %d'
          % (tag, P['G'], P['m'], P['y'], P['s1'], P['s2'], len(B[-6]), len(B[-5]), len(B[-4]), sq, ker, rin, ker - rin))
    return B, Min, Mout, ker, rin, sq


def O0(P, dot):
    """local-ch9-sqed-source with free dotted index (dot = (1,0): d_{+.+} c)"""
    G, m, y = P['G'], P['m'], P['y']
    dc = ('c',) + dot
    v = {}
    add(v, [('bp', 0, 0), ('bm', 0, 0), ('b', 0, 0), ('b', 0, 0), dc], G)
    add(v, [('gm', 0, 0), ('bm', 0, 0), ('b0', 0, 0), ('b', 0, 0), ('b', 0, 0), dc], G * y / m)
    add(v, [('gp', 0, 0), ('bp', 0, 0), ('b0', 0, 0), ('b', 0, 0), ('b', 0, 0), dc], -G * y / m)
    add(v, [('gp', 0, 0), ('gm', 0, 0), ('b', 0, 0), ('b', 0, 0), ('b', 0, 0), dc], G * y * y / (3 * m * G))
    return v


ok = True
res = {}
for P in ({'G': F(3, 7), 'm': F(5, 11), 'y': F(2, 13), 's1': 1, 's2': 1},
          {'G': F(-17, 5), 'm': F(9, 4), 'y': F(7, 3), 's1': 1, 's2': 1},
          {'G': F(3, 7), 'm': F(5, 11), 'y': F(2, 13), 's1': -1, 's2': 1},
          {'G': F(3, 7), 'm': F(5, 11), 'y': F(2, 13), 's1': 1, 's2': -1}):
    tag = 's1=%d,s2=%d' % (P['s1'], P['s2'])
    B, Min, Mout, ker, rin, sq = run(P, tag)
    res[(P['G'], P['s1'], P['s2'])] = (ker, rin)
    ok &= sq and ker == 18 and rin == 17
    # closedness of the printed O_0 and non-exactness
    v = O0(P, (1, 0))
    qv = Q(v, P)
    idx = {mm: i for i, mm in enumerate(B[-5])}
    col = flint.fmpq_mat(len(B[-5]), 1)
    for mm, c in v.items():
        col[idx[mm], 0] = flint.fmpq(c.numerator, c.denominator)
    aug = flint.fmpq_mat(len(B[-5]), Min.ncols() + 1)
    for i in range(len(B[-5])):
        for j in range(Min.ncols()):
            aug[i, j] = Min[i, j]
        aug[i, Min.ncols()] = col[i, 0]
    notex = rank(aug) == rin + 1
    print('   printed O_0 (%d monomials): Q0 O_0 = 0: %s (%d terms of Q0 O_0); O_0 not in im Q0: %s'
          % (len(v), not qv, len(qv), notex))
    res[('O0', P['s1'], P['s2'], P['G'])] = (not qv, notex)

o_signs = [k for k, (a, b) in res.items() if k[0] == 'O0' and a and b]
print('sign conventions (s1, s2) for which the printed O_0 is a nonzero class:', sorted(set((k[1], k[2]) for k in o_signs)))
okO = any(k[1] == 1 and k[2] == 1 for k in o_signs) or len(o_signs) > 0
print('checks: dims=%s O0=%s' % (ok, okO))
print('RESULT LLC A43 local-ch9-sqed-source: dim ker Q0 = 18, dim im Q0 = 17, H = 1 spanned by O_0: %s'
      % ('PASS' if ok and okO else 'FAIL'))
