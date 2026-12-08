"""[chk] closed form of Phi(a,b) at q=3 against the independent residue evaluator cores/wheel.py.
Also: generating-function identity for F_{a,b}(s), Lagrange coefficients vs direct sqrt series,
1/sigma = sum (-1)^{i+k} C(i+k,i)^2 x^i y^k, the asymptotic constant binom(2N-2,N-1), and the
s-independent IBP relation
  a Phi(a+1,b) - b Phi(a,b+1) = (a-b) Phi(a,b) - a Phi(a+1,b-1) + b Phi(a-1,b+1).
Exact rational arithmetic throughout."""
import os, sys, time
from fractions import Fraction as F
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'cores'))
import wheel                      # independent evaluator (paper eq. periods:wheel-residue-sum)
from phi import Phi, Phi_radial, sig_coeff, T

AMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 14
t0 = time.time()

# 1. sigma coefficients: Lagrange formula vs direct square-root recursion
D = 16
Dp = {(0, 0): 1, (1, 0): 2, (0, 1): 2, (2, 0): 1, (1, 1): -2, (0, 2): 1}
s = {(0, 0): F(1)}
for d in range(1, D + 1):
    for i in range(d + 1):
        j = d - i
        acc = F(Dp.get((i, j), 0))
        for (k, l), x in list(s.items()):
            if (k, l) != (0, 0) and k <= i and l <= j and (i - k, j - l) != (0, 0):
                acc -= x * s.get((i - k, j - l), 0)
        s[i, j] = acc / 2
ok1 = all(s[i, j] == sig_coeff(1, i, j) for (i, j) in s)
ok2 = all(sig_coeff(-1, i, j) == (-1) ** (i + j) * comb(i + j, i) ** 2 for i in range(13) for j in range(13))
print('[1] sigma series: Lagrange == sqrt recursion (deg<=%d):' % D, ok1, '| 1/sigma = sum (-1)^(i+j)C(i+j,i)^2 x^i y^j:', ok2)

# 2. F_{a,b}(s): left residues vs (-1)^N [mu^(a-1) nu^(b-1)] (s+mu)^-a (s+nu)^-b [1/(s-1+mu+nu)+1/(s+1+mu+nu)]
def series_inv_pow(c, k, M):      # (c+t)^-k = sum_m C(-k,m) c^(-k-m) t^m
    return [F(comb(k + m - 1, m) * (-1) ** m) / F(c) ** (k + m) for m in range(M)]
def F_left_residues(a, b, sv):
    # Res_{w=0}: [w^(a-1)] (w-1)^-b (sv-w)^-a (sv+1-w)^-b ; Res_{w=1}: [e^(b-1)] (1+e)^-a (e-1+... )
    def coef(polys, deg):
        r = [F(1)] + [F(0)] * deg
        for p in polys:
            r = [sum(r[i] * p[k - i] for i in range(k + 1)) for k in range(deg + 1)]
        return r[deg]
    M = a + b + 2
    # around w=0: (w-1)^-b = (-1)^b (1-w)^-b ; (sv-w)^-a ; (sv+1-w)^-a
    p1 = [F((-1) ** b) * comb(b + m - 1, m) for m in range(M)]
    p2 = [F(comb(a + m - 1, m)) / F(sv) ** (a + m) for m in range(M)]
    p3 = [F(comb(b + m - 1, m)) / F(sv + 1) ** (b + m) for m in range(M)]
    r0 = coef([p1, p2, p3], a - 1)
    # around w=1, e=w-1: w^-a=(1+e)^-a ; (s-w)^-a=(sv-1-e)^-a ; (s+1-w)^-b=(sv-e)^-b
    q1 = series_inv_pow(1, a, M)
    q2 = [F(comb(a + m - 1, m)) / F(sv - 1) ** (a + m) for m in range(M)]
    q3 = [F(comb(b + m - 1, m)) / F(sv) ** (b + m) for m in range(M)]
    r1 = coef([q1, q2, q3], b - 1)
    return r0 + r1
def F_gf(a, b, sv):
    tot = F(0)
    for i in range(a):
        for j in range(b):
            m = a + b - 1 - i - j
            tot += comb(a - 1 + i, i) * comb(b - 1 + j, j) * comb(a + b - 2 - i - j, a - 1 - i) * \
                (F(1, (sv - 1) ** m) + F(1, (sv + 1) ** m)) / F(sv) ** (a + b + i + j)
    return tot
bad = 0; cnt = 0
for a in range(1, 7):
    for b in range(1, 7):
        for sv in range(2, 8):
            cnt += 1
            if F_left_residues(a, b, sv) != F_gf(a, b, sv):
                bad += 1
print('[2] F_{a,b}(s): left residues == finite triple-binomial form, %d cases, failures %d' % (cnt, bad))

# 3. asymptotic constant kappa_{a,b} = lim s^(2N-1) F_{a,b}(s) = binom(2N-2,N-1)
bad = 0
for a in range(1, 12):
    for b in range(1, 12):
        N = a + b
        kap = sum(comb(a - 1 + i, i) * comb(b - 1 + j, j) * comb(N - 2 - i - j, a - 1 - i) * 2
                  for i in range(a) for j in range(b))
        bad += kap != comb(2 * N - 2, N - 1)
print('[3] kappa_{a,b} = binom(2N-2,N-1) for 1<=a,b<=11, failures', bad)

# 4. closed form vs wheel.period (all weights, including the zeta(2N-5) correction)
bad = 0; cnt = 0
for a in range(1, AMAX + 1):
    for b in range(1, a + 1):
        if a + b < 4:
            continue
        true = {w: F(v) for w, v in wheel.period(3, (a, b))}
        cnt += 1
        if true != Phi(a, b):
            bad += 1
            print('MISMATCH', a, b, true, Phi(a, b))
for N in range(4, 2 * AMAX + 1):
    cnt += 1
    if {w: F(v) for w, v in wheel.period(3, (N,))} != Phi_radial(N):
        bad += 1
        print('MISMATCH radial', N)
print('[4] closed form == wheel.period for 1<=b<=a<=%d and radial N<=%d: %d cases, failures %d' % (AMAX, 2 * AMAX, cnt, bad))

# 5. IBP relation (*) on the full lattice a,b>=1 (all terms convergent)
def P(a, b):
    if b == 0:
        return Phi_radial(a)
    if a == 0:
        return Phi_radial(b)
    return Phi(max(a, b), min(a, b))
def lin(terms):
    out = {}
    for c, v in terms:
        for k, x in v.items():
            out[k] = out.get(k, 0) + c * x
    return {k: x for k, x in out.items() if x}
bad = 0; cnt = 0
for a in range(1, 12):
    for b in range(1, 12):
        if a + b - 0 < 4 or (a - 1 + b + 1) < 4:
            continue
        if min(a + 1 + b - 1, a + b) < 4:
            continue
        cnt += 1
        lhs = lin([(a, P(a + 1, b)), (-b, P(a, b + 1))])
        rhs = lin([(a - b, P(a, b)), (-a, P(a + 1, b - 1)), (b, P(a - 1, b + 1))])
        bad += lhs != rhs
print('[5] IBP relation (*) for 1<=a,b<=11, a+b>=4: %d cases, failures %d' % (cnt, bad))

# 6. small values used in the text
print('[6] Phi(2,2) =', P(2, 2), ' Phi(3,3) =', P(3, 3), ' Phi(3,1) =', P(3, 1), ' Phi(3,2) =', P(3, 2))
print('    K4 at q=3, spokes (2,1,1) rims (1,2,2):', wheel.integrate([2, 1, 1], [1, 2, 2], 3))
print('total time %.1f s' % (time.time() - t0))
