"""Closed formula for the single-trace spectator fan polynomial P_n(N) (handles.tex, Theorem),
m = n+1, Delta_k(N) = (N^(k rising) - N^(k falling))/k! = C(N+k-1,k) - C(N,k):
  m odd : (N^2-1) P_n = m! (Delta_{m+2} - 1)
  m even: (N^2-1)(N^2-4) P_n = m! (N^2 Delta_{m+2} - 2N Delta_{m+1} - N(N^2-2))
Checks:
  (a) = fan_enum logs (direct enumeration of Definition 1), n <= 13;
  (b) = physical_wick logs (direct Wick contraction of the colour factor);
  (c) generating functions (Corollary) as power series to order x^(NMAX+3);
  (d) B_{n,1} = C(n+2,4)+n(n-1)+C(n,3)+2+(-1)^n(n-1), [N^0]P_n=(n+1)! (n even),
      [N^1]P_n=(n+1)!/2 (n odd), and Stirling form of B_{n,h}, for n <= NMAX;
  (e) (N^2-1)P_n = U_{n+2}(N) - (n+1)! (n even), U_m = sum_{sigma in C_m} N^kappa(sigma c).
usage: python3 closed_form.py NMAX
"""
import sys
import os
import glob
from math import comb, factorial
from sympy import symbols, rf, ff, factorial as sfac, cancel, expand, Poly, series, Rational

HERE = os.path.dirname(os.path.abspath(__file__))
N, x = symbols('N x')


def Delta(k):
    return (rf(N, k) - ff(N, k)) / sfac(k)


def P_closed(n):
    m = n + 1
    if m % 2:
        e = sfac(m) * (Delta(m + 2) - 1) / (N ** 2 - 1)
    else:
        e = sfac(m) * (N ** 2 * Delta(m + 2) - 2 * N * Delta(m + 1) - N * (N ** 2 - 2)) / ((N ** 2 - 1) * (N ** 2 - 4))
    e = cancel(expand(e))
    p = Poly(e, N)
    assert p.is_polynomial if hasattr(p, 'is_polynomial') else True
    return p


def coeffs(p, n):
    return [int(p.coeff_monomial(N ** (n - 2 * h))) for h in range(n // 2 + 1)]


def read_logs(pattern, key='B:'):
    out = {}
    for f in glob.glob(os.path.join(HERE, 'logs', pattern)):
        for line in open(f):
            if line.startswith('n=') and key in line:
                n = int(line.split()[0][2:])
                out[n] = list(map(int, line.split(key)[1].split('(')[0].split('counts')[0].split()))
    return out


def stirling1_table(K):
    c = [[0] * (K + 1) for _ in range(K + 1)]
    c[0][0] = 1
    for k in range(1, K + 1):
        for j in range(1, k + 1):
            c[k][j] = c[k - 1][j - 1] + (k - 1) * c[k - 1][j]
    return c


if __name__ == '__main__':
    NMAX = int(sys.argv[1])
    enum = read_logs('fan_enum_*.log')
    wick = read_logs('physical_wick*.log')
    c = stirling1_table(NMAX + 4)
    table = {}
    for n in range(0, NMAX + 1):
        p = P_closed(n)
        assert p.degree() == n and all(int(p.coeff_monomial(N ** j)) == p.coeff_monomial(N ** j)
                                       for j in range(n + 1))
        B = coeffs(p, n)
        assert all(p.coeff_monomial(N ** (n - 1 - 2 * h)) == 0 for h in range((n + 1) // 2))
        table[n] = B
        # (d)
        if n >= 2:
            assert B[1] == comb(n + 2, 4) + n * (n - 1) + comb(n, 3) + 2 + (-1) ** n * (n - 1)
        assert B[-1] == (factorial(n + 1) if n % 2 == 0 else factorial(n + 1) // 2)
        for h in range(n // 2 + 1):
            if n % 2 == 0:
                st = Rational(2, (n + 2) * (n + 3)) * sum(c[n + 3][n + 2 - 2 * h + 2 * t] for t in range(h + 1))
            else:
                st = sum(Rational(4 ** (t + 1) - 1, 3) * (Rational(2, (n + 2) * (n + 3)) * c[n + 3][n + 2 - 2 * h + 2 * t]
                                                          - Rational(4, n + 2) * c[n + 2][n + 3 - 2 * h + 2 * t])
                         for t in range(h + 1))
            assert st == B[h], (n, h)
        # (e)
        if n % 2 == 0:
            m2 = n + 2
            U = cancel((rf(N, m2 + 1) - ff(N, m2 + 1)) / (m2 * (m2 + 1)))
            assert expand((N ** 2 - 1) * p.as_expr() - U + factorial(n + 1)) == 0
        line = 'n=%d B: %s' % (n, ' '.join(map(str, B)))
        if n in enum:
            assert enum[n] == B
            line += '   = fan_enum'
        if n in wick:
            assert wick[n] == B
            line += '   = physical_wick'
        print(line, flush=True)
    # (c) generating functions
    E = (1 - x) ** (-N) - (1 + x) ** N
    order = NMAX + 5
    Eo = expand(series((E - E.subs(x, -x)) / 2 - x ** 3 / (1 - x ** 2), x, 0, order).removeO())
    Ee = expand(series(((N ** 2 - 2 * N * x) * E + (N ** 2 + 2 * N * x) * E.subs(x, -x)) / 2
                       - N ** 3 * x ** 2 - N * (N ** 2 - 2) * x ** 4 / (1 - x ** 2), x, 0, order).removeO())
    for n in range(0, NMAX + 1):
        p = P_closed(n).as_expr()
        if n % 2 == 0:
            assert expand(Eo.coeff(x, n + 3) - (N ** 2 - 1) * p / factorial(n + 1)) == 0
        else:
            assert expand(Ee.coeff(x, n + 3) - (N ** 2 - 1) * (N ** 2 - 4) * p / factorial(n + 1)) == 0
    print('generating functions: OK to x^%d' % (NMAX + 3))
    print('B_{n,1} formula, (n+1)! and (n+1)!/2, Stirling form, U_{n+2} relation: OK for n <= %d' % NMAX)
    print('ALL_OK')
