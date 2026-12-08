"""[chk] uniform-proof ingredients and formal span of P_3(W_n).
(a) formal rank of {Phi(h): h in T_n} (+ radial) = n-1, by wheel.period (n<=NW) and closed form (n<=NC);
(b) Lemma: f in Q[sigma], deg f <= 2n-2, all [x^a' y^b'] f(sigma) = 0 for a',b'<=n-1, a'+b'>=n-1
    <=> f in span{sigma^(2i): 2i<=n-2}   (kernel computed exactly with python-flint);
(c) odd-part pivots of g_w: [sigma^w] g_w = (w-1)(w-2)/12, no odd power above w; odd part of g_0 = -sigma/12;
(d) P_2(W_n) = Q binom(2n-2,n-1) zeta(2n-3), and its lift to q=3 by the complete Kirchhoff polynomial
    (sum over spanning trees T of I_3(1+1_{E\\T})) for n<=NT."""
import os, sys, time, itertools
from fractions import Fraction as F
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'cores'))
import wheel
from phi import Phi, Phi_radial, sig_coeff, g_poly, T
import flint

NW, NC, NL, NT = [int(v) for v in (sys.argv[1:5] if len(sys.argv) > 4 else (12, 24, 24, 8))]
t0 = time.time()

def fq(x):
    x = F(x)
    return flint.fmpq(x.numerator, x.denominator)
def weights(n):
    return [0] + list(range(3, 2 * n - 2, 2))
def rank(vecs, n):
    ws = weights(n)
    M = flint.fmpq_mat([[fq(v.get(w, 0)) for w in ws] for v in vecs])
    return M.rank()

# (a)
for n in range(3, NC + 1):
    hs = T(n)
    cf = [Phi(x, y) for x, y in hs]
    rad = [Phi_radial(n)] if n >= 4 else []
    out = 'n=%2d |T_n|=%3d  rank(T_n)=%2d  rank(T_n+radial)=%2d  target %2d' % (n, len(hs), rank(cf, n), rank(cf + rad, n), n - 1)
    if n <= NW:
        wp = [{w: F(c) for w, c in wheel.period(3, h)} for h in hs]
        same = all(a == b for a, b in zip(wp, cf))
        out += '  wheel.period==closed form: %s' % same
    # correction-free vectors (subtract binom(2n,n)/12 zeta(2n-3) at level n+1) together with zeta(2n-3)
    cfree = []
    for (x, y), v in zip(hs, cf):
        v = dict(v)
        if x + y == n + 1:
            v[2 * n - 3] = v.get(2 * n - 3, 0) - F(comb(2 * n, n), 12)
        cfree.append(v)
    out += '  rank(corr-free + zeta(2n-3))=%2d' % rank(cfree + [{2 * n - 3: F(1)}], n)
    print(out, ' (%.1fs)' % (time.time() - t0), flush=True)

# (b) Lemma
for n in range(3, NL + 1):
    rows = [[sig_coeff(j, a1, b1) for j in range(2 * n - 1)]
            for a1 in range(n) for b1 in range(n) if a1 + b1 >= n - 1]
    M = flint.fmpq_mat([[fq(c) for c in r] for r in rows])
    r = M.rank()
    kdim = (2 * n - 1) - r
    expect = (n - 2) // 2 + 1
    evens_in = all(sig_coeff(2 * i, a1, b1) == 0 for i in range(0, (n - 2) // 2 + 1)
                   for a1 in range(n) for b1 in range(n) if a1 + b1 >= n - 1)
    print('Lemma n=%2d: box functionals on Q[sigma]_{<=%d}: kernel dim %d, floor((n-2)/2)+1 = %d, evens sigma^0..sigma^%d in kernel: %s'
          % (n, 2 * n - 2, kdim, expect, 2 * ((n - 2) // 2), evens_in), flush=True)

# (c) pivots
ok = all(g_poly(w)[w] == F((w - 1) * (w - 2), 12) and all(g_poly(w)[j] == 0 for j in range(w + 1, len(g_poly(w))) if j % 2)
         and len(g_poly(w)) == w + 2 and g_poly(w)[w + 1] == F(-(w - 1), 6) for w in range(3, 60, 2))
print('(c) [s^w]g_w=(w-1)(w-2)/12, deg g_w=w+1, lead -(w-1)/6, no odd power above w (w<=59):', ok,
      '| g_0 =', [str(c) for c in g_poly(0)])

# (d) q=2 and its lift
def spanning_trees(n):
    E = [(0, i) for i in range(1, n + 1)] + [(i, i % n + 1) for i in range(1, n + 1)]
    out = []
    for S in itertools.combinations(range(2 * n), n):
        par = list(range(n + 1))
        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        okk = True
        for e in S:
            u, v = E[e]; ru, rv = f(u), f(v)
            if ru == rv:
                okk = False; break
            par[ru] = rv
        if okk:
            out.append(set(S))
    return out
for n in range(3, 16):
    v = wheel.integrate([1] * n, [1] * n, 2)
    assert v == {2 * n - 3: comb(2 * n - 2, n - 1)}, (n, v)
print('(d) P_2(W_n) = Q binom(2n-2,n-1) zeta(2n-3), n=3..15: ok')
for n in range(3, NT + 1):
    trees = spanning_trees(n)
    tot = {}
    for Tr in trees:
        al = [1 + (e not in Tr) for e in range(2 * n)]
        for w, c in wheel.integrate(al[:n], al[n:], 3).items():
            tot[w] = tot.get(w, 0) + c
    tot = {w: c for w, c in tot.items() if c}
    print('    n=%d: %d spanning trees, sum_T I_3(1+1_(E\\T)) =' % (n, len(trees)), {w: str(c) for w, c in tot.items()},
          '== binom*zeta(2n-3):', tot == {2 * n - 3: comb(2 * n - 2, n - 1)}, flush=True)
print('total %.1f s' % (time.time() - t0))
