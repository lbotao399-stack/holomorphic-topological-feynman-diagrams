"""Exact flint-free comparison of the repository wheel periods with the classical
phi^4 wheel and zigzag periods.

  P(W_n) = binom(2n-2, n-1) zeta(2n-3)                       (Broadhurst 1985)
  P(Z_n) = 4 (2n-2)!/(n!(n-1)!) (1-(1-(-1)^n)/2^(2n-3)) zeta(2n-3)  (Brown-Schnetz)

Repository convention (paper eq. periods:scalar):
  I_q(G;a) = int prod t^(a-1) / U^q Omega,   sum a = q h,  D = 2q.
P(G) = I_2(G;1,...,1).

A. Spectral wheel formula of the paper (eqs. periods:radial-drift ...
   periods:wheel-residue-sum) implemented with Fractions only.
B. Entry-by-entry comparison with the independent graphical-function table
   explore/circuit-general/graphical/tables/W5_q3.json.
C. Dimension shift I_{q-1}(a) = sum_{cotrees C} I_q(a + 1_C), applied to
   (i) the repository tables W5_q3, Z5_q3 (graphical-function engine),
   (ii) the spectral formula at q=3 (n=3..7) and q=4 (two shifts, n=3..5),
   yields the classical q=2 values exactly.
D. mpmath 50-digit numerical control of A at a non-trivial point.
Usage (repository root): python3 notes/methods-paper/checks/classical_wheels.py
"""
import itertools
import json
import sys
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

import mpmath

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[3]
TABLES = ROOT / 'explore/circuit-general/graphical/tables'


# ---------------------------------------------------------------- A: spectral formula
def series_inv_power(a, N, order):
    """Coefficients of (a + x)^(-N) up to x^order, a != 0 rational."""
    return [F((-1) ** m * comb(N + m - 1, m)) / F(a) ** (N + m)
            for m in range(order + 1)]


def mul_trunc(p, r, order):
    out = [F(0)] * (order + 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(r[:order + 1 - i]):
                out[i + j] += x * y
    return out


def principal_coefficients(Nmult):
    """A[j][k] of prod_j (w-j)^(-N_j) = sum A_{j,k}/(w-j)^k  (eq. periods:principal-coefficients)."""
    A = {}
    for j, Nj in Nmult.items():
        ser = [F(1)] + [F(0)] * (Nj - 1)
        for l, Nl in Nmult.items():
            if l != j:
                ser = mul_trunc(ser, series_inv_power(j - l, Nl, Nj - 1), Nj - 1)
        A[j] = {k: ser[Nj - k] for k in range(1, Nj + 1)}
    return A


def poly_mul(p, r):
    out = [F(0)] * (len(p) + len(r) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(r):
            out[i + j] += x * y
    return out


def taylor_shift(p, h):
    """Coefficients of p(h + x) in x."""
    out = [F(0)] * len(p)
    for i, c in enumerate(p):
        for k in range(i + 1):
            out[k] += c * comb(i, k) * F(h) ** (i - k)
    return out


def H(a, u):
    return sum((F(1, k ** u) for k in range(1, a + 1)), F(0))


def wheel_period(a, rho, q, raw=False):
    """I_q(W_n; spokes a, cyclic rim rho) in the basis {0: rational, u: zeta(u)}."""
    n = len(a)
    assert sum(a) + sum(rho) == n * q and all(0 < x < q for x in a + rho)
    b = [q - x for x in a]
    beta = [q - x for x in rho]
    d = [x - 1 for x in rho]
    c = [0]
    for i in range(n):           # vertex i has rim edges i-1, i
        c.append(c[-1] + 2 * q - 2 * b[i] - beta[i - 1] - beta[i])
    assert c[-1] == 0
    c = c[1:]                    # link i carries c_i
    nodes = [c[i] - d[i] + 2 * k for i in range(n) for k in range(d[i] + 1)]
    m = min(nodes)
    assert all((x - m) % 2 == 0 for x in nodes)
    Nmult = {}
    for x in nodes:
        Nmult[(x - m) // 2] = Nmult.get((x - m) // 2, 0) + 1
    assert max(Nmult) <= q - 2 or q == 2
    Ntot = sum(Nmult.values())
    A = principal_coefficients(Nmult)
    # F(s) = sum f[h][u] / (s - h)^u
    Fs = {}
    for j in A:
        for k in A[j]:
            for l in A:
                for t in A[l]:
                    h, u = j - l, k + t - 1
                    v = (-1) ** (Ntot + t) * comb(k + t - 2, k - 1) * A[j][k] * A[l][t]
                    Fs.setdefault(h, {})
                    Fs[h][u] = Fs[h].get(u, F(0)) + v
    # M_q(s) = 2 s^2 prod_{j=1}^{q-2}(s^2-j^2)/(2q-2)!
    M = [F(0), F(0), F(2, factorial(2 * q - 2))]
    for jj in range(1, q - 1):
        M = poly_mul(M, [F(-jj * jj), F(0), F(1)])
    # Laurent part of M*F at each pole, and the polynomial remainder
    B, poly = {}, [F(0)] * len(M)
    for h, terms in Fs.items():
        Mh = taylor_shift(M, h)                       # M(h+x)
        for u0, f in terms.items():
            for kk, mk in enumerate(Mh):
                e = kk - u0
                if e < 0:
                    B[(h, -e)] = B.get((h, -e), F(0)) + mk * f
                else:                                 # f*mk*(s-h)^e, re-expand in s
                    for i in range(e + 1):
                        poly[i] += f * mk * comb(e, i) * F(-h) ** (e - i)
    if raw:
        return pref_of(b, d), Fs, M
    assert all(x == 0 for x in poly), 'polynomial part'
    assert sum(v for (h, u), v in B.items() if u == 1) == 0, 'simple poles'
    pref = pref_of(b, d)
    out = {}
    for (h, u), v in B.items():
        if v == 0:
            continue
        assert q - 2 - h >= 0
        if u >= 2:
            out[u] = out.get(u, F(0)) + pref * v
        out[0] = out.get(0, F(0)) - pref * v * H(q - 2 - h, u)
    return {k: v for k, v in out.items() if v != 0}


def pref_of(b, d):
    pref = 1
    for i in range(len(b)):
        pref *= factorial(b[i] - 1) * factorial(d[i])
    return pref


def radial_master(n, qp):
    """Paper eq. periods:radial-master, as {u: coefficient of zeta(u)}."""
    poly = [F(0), F(0), F(2, factorial(2 * qp - 2))]
    for jj in range(1, qp - 1):
        poly = poly_mul(poly, [F(-jj * jj), F(0), F(1)])
    return {2 * n - 1 - e: comb(2 * n - 2, n - 1) * cf for e, cf in enumerate(poly) if cf}


# ---------------------------------------------------------------- graphs
def wheel_edges(n):
    return [(0, i) for i in range(1, n + 1)] + [(i, i % n + 1) for i in range(1, n + 1)]


def spanning_trees(V, E):
    h = len(E) - len(V) + 1
    out = []
    for T in itertools.combinations(range(len(E)), len(V) - 1):
        parent = {v: v for v in V}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        ok = True
        for e in T:
            x, y = find(E[e][0]), find(E[e][1])
            if x == y:
                ok = False
                break
            parent[x] = y
        if ok:
            out.append(T)
    return out, h


def edge_perms(V, E):
    key = {frozenset(e): i for i, e in enumerate(E)}
    perms = []
    for p in itertools.permutations(V):
        m = dict(zip(V, p))
        img = [key.get(frozenset((m[x], m[y]))) for x, y in E]
        if None not in img:
            perms.append(img)
    return perms


def canon(alpha, perms):
    best = None
    for img in perms:
        new = [0] * len(alpha)
        for i, j in enumerate(img):
            new[j] = alpha[i]
        t = tuple(new)
        best = t if best is None or t < best else best
    return best


def isomorphic(V, E1, E2):
    s2 = {frozenset(e) for e in E2}
    return any({frozenset((dict(zip(V, p))[x], dict(zip(V, p))[y])) for x, y in E1} == s2
               for p in itertools.permutations(V))


def add(acc, val):
    for k, v in val.items():
        acc[k] = acc.get(k, F(0)) + v
    return {k: v for k, v in acc.items() if v != 0}


def table(name):
    d = json.loads((TABLES / (name + '.json')).read_text())
    E = [tuple(e) for e in d['edges']]
    V = sorted({x for e in E for x in e})
    perms = edge_perms(V, E)
    vals = {canon(list(a), perms): {k: F(v) for k, v in val.items()} for a, val in d['values']}
    return V, E, perms, vals, d['q']


def cyclic_from_table(E, alpha):
    """Spokes/rim in cyclic order for a wheel with hub 0."""
    rim = {frozenset(e): alpha[i] for i, e in enumerate(E) if 0 not in e}
    spoke = {(e[1] if e[0] == 0 else e[0]): alpha[i] for i, e in enumerate(E) if 0 in e}
    nb = {}
    for e in rim:
        x, y = tuple(e)
        nb.setdefault(x, []).append(y)
        nb.setdefault(y, []).append(x)
    cyc = [1, nb[1][0]]
    while len(cyc) < len(spoke):
        cyc.append([y for y in nb[cyc[-1]] if y != cyc[-2]][0])
    n = len(cyc)
    return [spoke[v] for v in cyc], [rim[frozenset((cyc[i], cyc[(i + 1) % n]))] for i in range(n)]


def zeta_label(val):
    out = {}
    for k, v in val.items():
        key = 0 if k == '1' else (int(k[1:]) if k.startswith('z') and '*' not in k else k)
        out[key] = v
    return out


def fmt(v):
    return ' + '.join(f'{c}' if k == 0 else f'({c})*{k if isinstance(k, str) else "z" + str(k)}'
                      for k, c in sorted(v.items(), key=lambda kv: str(kv[0]))) or '0'


def classical_wheel(n):
    return {2 * n - 3: F(comb(2 * n - 2, n - 1))}


def classical_zigzag(n):
    return {2 * n - 3: F(4 * factorial(2 * n - 2), factorial(n) * factorial(n - 1))
            * (1 - F(1 - (-1) ** n, 2 ** (2 * n - 3)))}


def main():
    log = []

    def say(*a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        log.append(s)

    say('== A. q=2, unit weights: spectral formula vs binom(2n-2,n-1) zeta(2n-3)')
    for n in range(3, 16):
        v = wheel_period([1] * n, [1] * n, 2)
        assert v == classical_wheel(n), (n, v)
        say(f'  W{n}: I_2 = {fmt(v)}  == binom({2*n-2},{n-1}) z{2*n-3}')

    say('== A2. radial master (spokes q\'-1, rim 1) vs spectral formula, 3<=n<=9, 2<=q\'<n')
    cnt = 0
    for n in range(3, 10):
        for qp in range(2, n):
            v = wheel_period([qp - 1] * n, [1] * n, qp)
            r = radial_master(n, qp)
            # spectral value includes the finite rational lower-limit corrections (zero here)
            assert v == r, (n, qp, v, r)
            cnt += 1
    say(f'  {cnt} (n,q\') pairs agree exactly; q\'=2 row is P(W_n)')

    say('== B. W5_q3 table (graphical-function engine) vs spectral formula, entry by entry')
    V, E, perms, vals, q = table('W5_q3')
    for alpha, val in vals.items():
        a, rho = cyclic_from_table(E, list(alpha))
        assert wheel_period(a, rho, q) == zeta_label(val), alpha
    say(f'  {len(vals)}/{len(vals)} convergent orbits at q=3 agree exactly')

    say('== C1. dimension shift on repository tables: sum_C I_3(1+1_C) = P(G)')
    for name, classical, nz in (('W5_q3', classical_wheel(5), 5), ('Z5_q3', classical_zigzag(5), 5)):
        V, E, perms, vals, q = table(name)
        trees, h = spanning_trees(V, E)
        acc = {}
        for T in trees:
            alpha = [1 if i in T else 2 for i in range(len(E))]
            acc = add(acc, zeta_label(vals[canon(alpha, perms)]))
        assert acc == classical, (name, acc)
        say(f'  {name}: {len(trees)} cotrees, sum = {fmt(acc)}  == classical P({name[:2]})')

    say('== C2. dimension shift on the spectral formula')
    for n in range(3, 8):
        E = wheel_edges(n)
        V = list(range(n + 1))
        trees, h = spanning_trees(V, E)
        acc = {}
        for T in trees:
            al = [1 if i in T else 2 for i in range(2 * n)]
            acc = add(acc, wheel_period(al[:n], al[n:], 3))
        assert acc == classical_wheel(n), (n, acc)
        say(f'  W{n}: q=3, {len(trees)} cotrees, sum = {fmt(acc)}')
    for n in range(3, 6):
        E = wheel_edges(n)
        V = list(range(n + 1))
        trees, h = spanning_trees(V, E)
        acc, cache = {}, {}
        for T1 in trees:
            for T2 in trees:
                al = tuple(1 + (i not in T1) + (i not in T2) for i in range(2 * n))
                if al not in cache:
                    cache[al] = wheel_period(list(al[:n]), list(al[n:]), 4)
                acc = add(acc, cache[al])
        assert acc == classical_wheel(n), (n, acc)
        say(f'  W{n}: q=4, {len(trees)**2} cotree pairs ({len(cache)} distinct), sum = {fmt(acc)}')

    say('== E. zigzag identifications and Brown-Schnetz values')
    for n in (3, 4):
        Z = [(i, (i + 1) % (n + 2)) for i in range(n + 2)] + [(i, (i + 2) % (n + 2)) for i in range(n + 2)]
        Z = [e for e in Z if n + 1 not in e]          # C_{n+2}(1,2) minus a vertex
        Z = [(x, y) for x, y in Z]
        Vz = sorted({x for e in Z for x in e})
        # relabel to a wheel test via brute-force isomorphism
        W = wheel_edges(n)
        assert len(Vz) == n + 1 and isomorphic(list(range(n + 1)), [(Vz.index(x), Vz.index(y)) for x, y in Z], W)
        assert classical_zigzag(n) == classical_wheel(n)
        say(f'  Z{n} = W{n}; P = {fmt(classical_zigzag(n))}')
    say(f'  P(Z5) = {fmt(classical_zigzag(5))}, P(Z6) = {fmt(classical_zigzag(6))}')

    say('== D. mpmath 50 digits: direct sum_{s>=q-1} M_q(s)F(s) vs exact closed form')
    mpmath.mp.dps = 50
    V, E, perms, vals, q = table('W5_q3')
    worst = mpmath.mpf(0)
    for alpha, val in vals.items():
        a, rho = cyclic_from_table(E, list(alpha))
        pref, Fs, M = wheel_period(a, rho, q, raw=True)
        Mm = [mpmath.mpf(x.numerator) / x.denominator for x in M]
        Fm = {h: {u: mpmath.mpf(f.numerator) / f.denominator for u, f in t.items()} for h, t in Fs.items()}

        def term(s):
            Ms = sum(c * s ** i for i, c in enumerate(Mm))
            return Ms * sum(f / (s - h) ** u for h, t in Fm.items() for u, f in t.items())
        direct = pref * mpmath.nsum(term, [q - 1, mpmath.inf])
        ex = sum(mpmath.mpf(v.numerator) / v.denominator * (1 if k == 0 else mpmath.zeta(k))
                 for k, v in zeta_label(val).items())
        worst = max(worst, abs(direct - ex))
    assert worst < mpmath.mpf(10) ** -35, worst
    say(f'  16 W5 q=3 orbits: max |direct sum - table value| = {mpmath.nstr(worst, 3)}')
    for n in range(3, 8):
        say(f'  P(W{n}) = {comb(2*n-2, n-1)} z{2*n-3} = {mpmath.nstr(comb(2*n-2, n-1)*mpmath.zeta(2*n-3), 30)}')
    say(f'  P(Z5) = 441/8 z7 = {mpmath.nstr(mpmath.mpf(441)/8*mpmath.zeta(7), 30)}')
    say('ALL CHECKS PASSED')
    return log


if __name__ == '__main__':
    main()
