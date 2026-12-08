"""Lemma 2 (moved-gap reduction) of handles.tex, evaluated for h <= HMAX.

Reduced data at size M (all M gaps moved, m - #cyc(pi) = 2h, marked gap M-1):
  K_{M,h}   = #{pi : pi c^-1 an M-cycle, no fixed point, M - #cyc(pi) = 2h}
  X_{M,h}   = sum (L-1)                       (L = length of the pi-cycle of M-1)
  delta_j   = sum of d over gaps pi^d(M-1) = M-2-j, d = 1..L-1
  B_{n,h} = sum_{M=2h+1}^{4h} [ K C(m,M) + X C(m-1,M-1)
            - sum_j delta_j ((-1)^j C(m-1,M-2-j) + (-1)^(m+M-j) C(m-1,j)) ],  m = n+1 >= 4h-1.
pi is enumerated directly (fixed-point-free permutations with M-2h cycles), independent of
the sigma-enumeration in fan_trace_handles.py and fan_enum.c.
Output: reduced data, the quasi-polynomials B_{n,h} (each parity), and comparison with
 (i) fan_enum logs (n <= 13), (ii) the closed form (Stirling formula) for n <= NMAX.
usage: python3 reduce_handles.py HMAX NMAX
"""
import sys
import glob
import os
from math import comb
from sympy import symbols, Rational, expand, factor, binomial as sbin

HERE = os.path.dirname(os.path.abspath(__file__))


def perms_with_cycles(M, ncyc):
    """Fixed-point-free permutations of range(M) with exactly ncyc cycles (as lists)."""
    out = []
    perm = [None] * M

    def rec(remaining, left):
        if not remaining:
            if left == 0:
                out.append(perm[:])
            return
        if left <= 0 or len(remaining) < 2 * left:
            return
        first = remaining[0]
        rest = remaining[1:]

        def build(cycle, pool):
            if len(cycle) >= 2:
                # close the cycle
                for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                    perm[a] = b
                rec(sorted(pool), left - 1)
            for x in list(pool):
                if len(pool) - 1 < 2 * (left - 1):
                    break
                pool2 = [y for y in pool if y != x]
                build(cycle + [x], pool2)

        build([first], rest)

    rec(list(range(M)), ncyc)
    return out


def is_long_cycle(p):
    M, x, steps = len(p), 0, 0
    while True:
        x = p[x]
        steps += 1
        if x == 0:
            return steps == M


def reduced_data(M, h):
    K = X = 0
    delta = [0] * (M - 1)
    for pi in perms_with_cycles(M, M - 2 * h):
        sigma = [pi[(i - 1) % M] for i in range(M)]        # sigma = pi o c^-1
        if not is_long_cycle(sigma):
            continue
        K += 1
        g, d = pi[M - 1], 1
        while g != M - 1:
            delta[M - 2 - g] += d
            X += 1
            g, d = pi[g], d + 1
    return K, X, delta


def B_reduced(m, h, data):
    tot = 0
    for M, (K, X, delta) in data.items():
        tot += K * comb(m, M) + X * comb(m - 1, M - 1)
        for j, dj in enumerate(delta):
            o = M - 2 - j
            tot -= dj * ((-1) ** j * comb(m - 1, o) + (-1) ** (m + o) * comb(m - 1, j))
    return tot


def stirling1_table(K):
    c = [[0] * (K + 1) for _ in range(K + 1)]
    c[0][0] = 1
    for k in range(1, K + 1):
        for j in range(1, k + 1):
            c[k][j] = c[k - 1][j - 1] + (k - 1) * c[k - 1][j]
    return c


def B_closed(n, h, c):
    """Corollary: Stirling-number form of B_{n,h} derived from the closed formula."""
    if n % 2 == 0:
        return Rational(2, (n + 2) * (n + 3)) * sum(c[n + 3][n + 2 - 2 * h + 2 * t] for t in range(h + 1))
    return sum(Rational(4 ** (t + 1) - 1, 3) * (Rational(2, (n + 2) * (n + 3)) * c[n + 3][n + 2 - 2 * h + 2 * t]
                                                - Rational(4, n + 2) * c[n + 2][n + 3 - 2 * h + 2 * t])
               for t in range(h + 1))


if __name__ == '__main__':
    HMAX, NMAX = int(sys.argv[1]), int(sys.argv[2])
    enum = {}
    for f in glob.glob(os.path.join(HERE, 'logs', 'fan_enum_*.log')):
        for line in open(f):
            if line.startswith('n='):
                n = int(line.split()[0][2:])
                enum[n] = list(map(int, line.split('B:')[1].split('counts')[0].split()))
    c = stirling1_table(NMAX + 4)
    nn = symbols('n')
    for h in range(1, HMAX + 1):
        data = {M: reduced_data(M, h) for M in range(2 * h + 1, 4 * h + 1)}
        for M, (K, X, delta) in data.items():
            print('h=%d M=%d  K=%d  X=%d  delta=%s' % (h, M, K, X, delta), flush=True)
        # quasi-polynomials in n, per parity, from the reduction formula with m = n+1
        for par in (0, 1):
            expr = 0
            for M, (K, X, delta) in data.items():
                expr += K * sbin(nn + 1, M) + X * sbin(nn, M - 1)
                for j, dj in enumerate(delta):
                    o = M - 2 - j
                    expr -= dj * ((-1) ** j * sbin(nn, o) + (-1) ** (par + 1 + o) * sbin(nn, j))
            expr = factor(expand(expr.expand(func=True)))
            print('h=%d  n %s:  B_{n,%d} = %s' % (h, 'even' if par == 0 else 'odd', h, expr), flush=True)
        lo = 4 * h - 2
        bad = []
        for n in range(max(lo, 2 * h), NMAX + 1):
            br = B_reduced(n + 1, h, data)
            bc = B_closed(n, h, c)
            if br != bc or (n in enum and enum[n][h] != br):
                bad.append(n)
        print('h=%d: reduction == Stirling closed form for %d<=n<=%d: %s ; == fan_enum (n<=13): %s'
              % (h, max(lo, 2 * h), NMAX, not bad, all(enum[n][h] == B_reduced(n + 1, h, data)
                                                      for n in enum if n >= lo and h <= n // 2)), flush=True)
        assert not bad
    print('ALL_OK')
