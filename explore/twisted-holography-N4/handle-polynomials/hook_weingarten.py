"""Step-by-step check of the proof chain of the closed formula (handles.tex, Theorem).

 (1) a_m(N) = (1/m) sum_{k,i} (-1)^(m-k) C(m,k) [trDEF] [w_{k,i}],
     [w] = m * sum_{sigma in C_m} (word trace)  computed by Schur-Weyl:
     Gram system  sum_rho N^kappa(pi rho) c_rho = Et(mu_pi),
     Et(mu) = sum_r A_r chihat_r(mu),  A_r = N^(m-r rising) (N-1)^(r falling),
     chihat_r(mu) = [y^r] prod_j (1-y^mu_j)/(1-y).
 (2) word families A, A', B, C, C' with the Weingarten combinations c_id, c_(123), c2_id
     and the counting functions S1, S2  ->  Psi_{m,r}(N)  (direct sums over k, j, l).
 (3) closed form of Psi_{m,r}:  odd m : (N^2+(m-1-2r)N - m b1) / (m N (N^2-1))
                                even m: (N^3+(m-1-2r-2b1)N^2+(2b2-2m-(m-2r)b1)N+2m b1)
                                         / (m (N^2-1)(N^2-4)),
     b1=(-1)^r C(m-1,r), b2=(-1)^r C(m-2,r).
 (4) sum_r A_r Psi_{m,r} = closed form (rising/falling factorials).
All identities are checked exactly (Fractions) at integer N = 3 .. m+15 (enough points for
numerators of degree <= m+10 after clearing denominators), for m <= MMAX.
usage: python3 hook_weingarten.py MMAX_word MMAX_formula
"""
import sys
from fractions import Fraction as Fr
from itertools import permutations
from math import comb, factorial


def rising(x, k):
    out = 1
    for j in range(k):
        out *= x + j
    return out


def falling(x, k):
    out = 1
    for j in range(k):
        out *= x - j
    return out


def chihat(mu, r):
    poly = [1]
    for a in mu:
        new = [0] * (len(poly) + a)
        for i, c in enumerate(poly):
            new[i] += c
            new[i + a] -= c
        poly = new
    return sum(poly[: r + 1])          # division by (1-y): partial sums


def Et(mu, Nv):
    m = sum(mu)
    return sum(rising(Nv, m - r) * falling(Nv - 1, r) * chihat(mu, r) for r in range(m))


def cyc(p):
    seen, out = set(), []
    for i in range(len(p)):
        if i in seen:
            continue
        c, j = [], i
        while j not in seen:
            seen.add(j)
            c.append(j)
            j = p[j]
        out.append(c)
    return out


def solve(M, b):
    n = len(b)
    A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


def word_DEF(word, Nv):
    """[tr DEF] of m * sum_{sigma in C_m} word trace, word = cyclic list over {'R','D','E','F'}."""
    n = len(word)
    s = next(i for i in range(n) if word[i] != 'R' and word[i - 1] == 'R')
    w = word[s:] + word[:s]
    Ys, es, i = [], [], 0
    while i < n:
        y = ''
        while i < n and w[i] != 'R':
            y += w[i]; i += 1
        e = 0
        while i < n and w[i] == 'R':
            e += 1; i += 1
        Ys.append(y); es.append(e)
    g = len(Ys)
    perms = list(permutations(range(g)))
    M = [[Fr(Nv) ** len(cyc([p[q[x]] for x in range(g)])) for q in perms] for p in perms]
    t = [Fr(Et([sum(es[a] for a in c) for c in cyc(p)], Nv)) for p in perms]
    c = solve(M, t)
    tot = Fr(0)
    for a, rho in enumerate(perms):
        succ = [(rho[x] + 1) % g for x in range(g)]
        cs = cyc(succ)
        if len(cs) == 1 and ''.join(Ys[x] for x in cs[0]) in ('DEF', 'EFD', 'FDE'):
            tot += c[a]
    return tot


def a_word(m, Nv):
    tot = Fr(0)
    for k in range(0, m + 1):
        for i in range(1, m + 1):
            O = [[] for _ in range(m + 1)]
            if 1 <= k <= m - 1:
                O[k] = ['D']; O[m] = ['E']
            elif k == m:
                O[m] = ['D', 'E']
            else:
                O[m] = ['E', 'D']
            word = []
            for j in range(1, m + 1):
                if j == i:
                    word.append('F')
                word.append('R'); word += O[j]
            tot += (-1) ** (m - k) * comb(m, k) * word_DEF(word, Nv)
    return tot / m


def weingarten(Nv):
    N = Fr(Nv)
    den = N * (N * N - 1) * (N * N - 4)
    return (N * N - 2) / den, -N / den, 2 / den       # Wg(1^3), Wg(2,1), Wg(3)


def Psi_families(m, r, Nv):
    """Step (2): explicit sums over the word families; returns Psi_{m,r}."""
    N = Fr(Nv)
    W1, W2, W3 = weingarten(Nv)
    V1, V2 = 1 / (N * N - 1), -1 / (N * (N * N - 1))
    ge = lambda c: 1 if r >= c else 0
    s = lambda k: (-1) ** (m - k) * comb(m, k)
    c3id = lambda S1, S2: W1 * (1 - S1 + S2) + W2 * (3 - S1 - S2) + 2 * W3
    c3cy = lambda S1, S2: W3 * (1 - S1 + S2) + W2 * (3 - S1 - S2) + W1 + W3
    c2 = lambda a, b: V1 * (1 - ge(a) - ge(b)) + V2
    tot = Fr(0)
    for k in range(1, m):
        for j in range(1, k):                     # A: (F,D,E) runs (k-j, m-k, j)
            e = (k - j, m - k, j)
            tot += s(k) * c3id(sum(ge(x) for x in e), sum(ge(m - x) for x in e))
        tot += s(k) * c2(m - k, k)                 # A': (D,EF) runs (m-k, k)
        for l in range(1, m - k):                 # B: (D,F,E) runs (l, m-k-l, k)
            e = (l, m - k - l, k)
            tot += s(k) * c3cy(sum(ge(x) for x in e), sum(ge(m - x) for x in e))
    for j in range(1, m):                         # C: (F,DE) runs (m-j, j), k = m
        tot += c2(m - j, j)
    tot += 1 / N                                  # C': DEF adjacent, k = m, i = 1
    return tot / m


def Psi_closed(m, r, Nv):
    N = Fr(Nv)
    b1 = (-1) ** r * comb(m - 1, r)
    b2 = (-1) ** r * comb(m - 2, r) if m >= 2 else 0
    if m % 2:
        return (N * N + (m - 1 - 2 * r) * N - m * b1) / (m * N * (N * N - 1))
    return (N ** 3 + (m - 1 - 2 * r - 2 * b1) * N * N + (2 * b2 - 2 * m - (m - 2 * r) * b1) * N
            + 2 * m * b1) / (m * (N * N - 1) * (N * N - 4))


def Delta(k, Nv):
    return Fr(rising(Nv, k) - falling(Nv, k), factorial(k))


def P_closed(m, Nv):
    N = Fr(Nv)
    if m % 2:
        return factorial(m) * (Delta(m + 2, Nv) - 1) / (N * N - 1)
    return factorial(m) * (N * N * Delta(m + 2, Nv) - 2 * N * Delta(m + 1, Nv) - N * (N * N - 2)) \
        / ((N * N - 1) * (N * N - 4))


def check_r_sums(m, Nv):
    """Step (4) identities: sums over r of A_r against 1, r, b1, r b1, b2."""
    A = [rising(Nv, m - r) * falling(Nv - 1, r) for r in range(m)]
    b1 = [(-1) ** r * comb(m - 1, r) for r in range(m)]
    b2 = [(-1) ** r * comb(m - 2, r) if m >= 2 else 0 for r in range(m)]
    R = lambda k: rising(Nv, k)
    F = lambda k: falling(Nv, k)
    ok = sum(A) * (m + 1) == R(m + 1) - F(m + 1)
    ok &= Fr(sum(r * A[r] for r in range(m))) == Fr(Fr(R(m + 2) - F(m + 2), m + 2) - R(m + 1) - m * F(m + 1), m + 1)
    ok &= sum(A[r] * b1[r] for r in range(m)) == Nv * factorial(m)
    ok &= 2 * sum(r * A[r] * b1[r] for r in range(m)) == (m - 1) * Nv * (1 - Nv) * factorial(m)
    ok &= 2 * sum(A[r] * b2[r] for r in range(m)) == Nv * (Nv + 1) * factorial(m)
    return ok


if __name__ == '__main__':
    mw, mf = int(sys.argv[1]), int(sys.argv[2])
    for m in range(2, mw + 1):
        pts = range(3, m + 16)
        ok1 = all(a_word(m, Nv) == P_closed(m, Nv) for Nv in pts)
        print('m=%d (n=%d) step(1) word/Gram/hook sum = closed form at N=3..%d: %s'
              % (m, m - 1, m + 15, ok1), flush=True)
        assert ok1
    for m in range(2, mf + 1):
        pts = range(3, m + 16)
        ok2 = all(Psi_families(m, r, Nv) == Psi_closed(m, r, Nv) for r in range(m) for Nv in pts)
        ok3 = all(sum(rising(Nv, m - r) * falling(Nv - 1, r) * Psi_closed(m, r, Nv) for r in range(m))
                  == P_closed(m, Nv) for Nv in pts)
        ok4 = all(check_r_sums(m, Nv) for Nv in pts)
        print('m=%d (n=%d) step(2)=(3) Psi families = Psi closed: %s ; step(4) r-sums: %s ; sum_r A_r Psi = P: %s'
              % (m, m - 1, ok2, ok4, ok3), flush=True)
        assert ok2 and ok3 and ok4
    print('ALL_OK')
