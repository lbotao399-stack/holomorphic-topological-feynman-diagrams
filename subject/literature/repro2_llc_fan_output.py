#!/usr/bin/env python3
"""LLC 2611.24160 eq-fan-output-translation, eq-fan-output-points (l.2606, 2612) = eq-sum-N4-points (l.231) (A106).

(a) symbolic: with lambda_2 = .. = lambda_n = 0, the spoke currents of eq-1-38/eq-1-39 give
    sum_j y_{j,n+2} . z_j = lambda_1 . x_1(r,z) + lambda_{n+1} . x_{n+1}(r,z) with the printed x_1, x_{n+1}, n = 1..7;
(b) independent: moments of eq-1-41 with exponent lambda_1.x_1 + lambda_{n+1}.x_{n+1} (all words of length <= 2 in the
    spoke displacements z_j = -z_{j,n+2}) against subject/evaluator evaluate() on the fan (lexicographic edge order,
    root n+2), n = 1, 2, 3; LLC I_Gamma = (-1)^{n(n+1)/2} K_htk.
"""
import sys
sys.dont_write_bytecode = True
import itertools
from fractions import Fraction as Fr
import sympy as sp
from evaluate import evaluate

CHK = {}


def fan_symbols(n):
    r = sp.symbols('r1:%d' % (2*n + 1))
    return r


def prod(xs):
    out = sp.Integer(1)
    for x in xs:
        out *= x
    return out


def currents(n, r, lam):
    """eq-1-38, eq-1-39; lam[j] (j = 1..n+1) 2-vectors; returns path y[(i,i+1)] and spokes y[(i,n+2)]"""
    R = lambda j: r[j - 1]
    red = lambda i: sum((prod(R(2*k - 1) for k in range(j, i))*lam[j] for j in range(1, i + 1)), sp.zeros(2, 1))
    y = {}
    y[(n, n + 1)] = R(2*n - 1)*red(n) - R(2*n)*lam[n + 1]
    for i in range(n - 1, 0, -1):
        y[(i, i + 1)] = R(2*i - 1)*R(2*i)*red(i) - (1 - R(2*i))*lam[i + 1] + (1 - R(2*i))*y[(i + 1, i + 2)]
    y[(1, n + 2)] = lam[1] - (y[(1, 2)] if n >= 1 else 0)
    for i in range(2, n + 1):
        y[(i, n + 2)] = lam[i] + y[(i - 1, i)] - y[(i, i + 1)]
    y[(n + 1, n + 2)] = lam[n + 1] + y[(n, n + 1)]
    return y


def points(n, r, z):
    R = lambda j: r[j - 1]
    x1 = sp.zeros(2, 1)
    for j in range(1, n + 1):
        inner = prod(1 - R(2*k) for k in range(1, j))*z[1]
        for i in range(2, j + 1):
            inner += R(2*i - 2)*prod(1 - R(2*k) for k in range(i, j))*z[i]
        x1 += (1 - R(2*j - 1))*prod(R(2*k - 1) for k in range(1, j))*inner
    x1 += prod(R(2*k - 1) for k in range(1, n + 1))*z[n + 1]
    inner = prod(1 - R(2*k) for k in range(1, n))*z[1]
    for i in range(2, n + 1):
        inner += R(2*i - 2)*prod(1 - R(2*k) for k in range(i, n))*z[i]
    xN = R(2*n)*inner + (1 - R(2*n))*z[n + 1]
    return x1, xN


l1 = sp.Matrix(sp.symbols('l1p l1m'))
lN = sp.Matrix(sp.symbols('lNp lNm'))
sym_ok = True
for n in range(1, 8):
    r = fan_symbols(n)
    lam = {j: sp.zeros(2, 1) for j in range(1, n + 2)}
    lam[1], lam[n + 1] = l1, lN
    z = {j: sp.Matrix(sp.symbols('z%dp z%dm' % (j, j))) for j in range(1, n + 2)}
    y = currents(n, r, lam)
    lhs = sum(((y[(j, n + 2)].T*z[j])[0] for j in range(1, n + 2)), sp.Integer(0))
    x1, xN = points(n, r, z)
    rhs = (l1.T*x1)[0] + (lN.T*xN)[0]
    ok = sp.expand(lhs - rhs) == 0
    sym_ok &= ok
    print("(a) n = %d: sum_j y_{j,n+2}.z_j - lambda_1.x_1 - lambda_{n+1}.x_{n+1} = 0: %s" % (n, ok))
CHK['symbolic n<=7'] = sym_ok


def eq_1_41_density(n, r):
    R = lambda j: r[j - 1]
    return prod(R(2*j - 1)**(n - j)*R(2*j)*(1 - R(2*j))**(j - 1) for j in range(1, n))*R(2*n)**(n - 1)


def integ(expr, r, n):
    P = sp.Poly(sp.expand(expr), *r)
    tot = sp.Rational(0)
    for mon, c in P.terms():
        val = sp.Rational(c)
        for i in range(2*n - 2):
            val *= sp.Rational(1, mon[i] + 1)
        a, b = mon[2*n - 2], mon[2*n - 1]
        val *= sp.factorial(a)*sp.factorial(b)/sp.factorial(a + b + 2)
        tot += val
    return tot


L1, LN = (Fr(2), Fr(-3)), (Fr(5), Fr(1))
mom_ok = True
for n in (1, 2, 3):
    r = fan_symbols(n)
    zsym = {j: sp.Matrix(sp.symbols('w%dp w%dm' % (j, j))) for j in range(1, n + 2)}
    x1, xN = points(n, r, zsym)
    expo = (sp.Matrix(L1).T*x1)[0] + (sp.Matrix(LN).T*xN)[0]
    ang = L1[0]*LN[1] - L1[1]*LN[0]
    dens = ang**n*eq_1_41_density(n, r)
    edges = sorted([(i, i + 1) for i in range(1, n + 1)] + [(i, n + 2) for i in range(1, n + 2)])
    G = [(u - 1, v - 1) for (u, v) in edges]
    lam_rows = [L1] + [(Fr(0), Fr(0))]*(n - 1) + [LN]
    spoke = {j: edges.index((j, n + 2)) for j in range(1, n + 2)}
    slots = [(j, i) for j in range(1, n + 2) for i in range(2)]
    sign = (-1)**(n*(n + 1)//2)
    bad = 0
    words = [()] + [(s,) for s in slots] + list(itertools.combinations_with_replacement(slots, 2))
    for w in words:
        # d/dz_{j,n+2}^i = -d/dz_j^i ; K-word = prod(-d/dz_e) K = prod(+d/dz_j) of exponent e^{lambda.x}
        integrand = dens
        for (j, i) in w:
            integrand *= sp.diff(expo, zsym[j][i])
        chart = integ(integrand, r, n)
        ew = tuple((spoke[j], i) for (j, i) in w)
        rv = evaluate(G, 2, 0, lam_rows, word=ew if ew else None)
        q = rv.value.get('1', Fr(0)) if rv.value else Fr(0)
        if chart != sign*sp.Rational(q.numerator, q.denominator):
            bad += 1
    print("(b) n = %d: %d words of length <= 2 in the spoke displacements: eq-1-41 with eq-fan-output-points = "
          "(-1)^{n(n+1)/2} evaluate() on %d/%d (lambda_1 = (2,-3), lambda_{n+1} = (5,1))" % (n, len(words), len(words) - bad, len(words)))
    mom_ok &= bad == 0
CHK['moments n<=3'] = mom_ok
print("checks: " + " ".join("%s=%s" % kv for kv in CHK.items()))
allok = all(CHK.values())
print("RESULT LLC eq-fan-output-translation, eq-fan-output-points (A106): %s" % ('PASS' if allok else 'FAIL'))
sys.exit(0 if allok else 1)
