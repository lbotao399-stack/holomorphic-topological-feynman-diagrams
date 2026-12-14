#!/usr/bin/env python3
"""LLC 2611.24160 (sources/LLC_main.tex) three-loop product forests: tab-ch7-three-loop-forests |Aut F| column (B54),
star-triangle Jacobians l.3895 (B61), eq-ch7-alt-chain-kernel (B62), spoke currents l.3906 (B63), eq-ch7-fork-kernel (B65).

Vertices 1,2,3 (depth-first), A=4, B=5; lexicographic edge order; graph for subject/evaluator: vertex v -> v-1, root B.
LLC I_Gamma = (-1)^{n(n+1)/2} K_htk = K_htk at n = 3 (MAP.md normalizations).  <u,v> = u_{+.a} v_+^{.a} = det(u, v).
Chart moments int rho prod y_e^i (Dirichlet, eq-Dirichlet) are compared with evaluate(edges, 2, 0, lam, word)
= int Omega prod y_e^i = prod(-d/dz) K at z = 0, for all words of length <= 2.
"""
import sys
sys.dont_write_bytecode = True
import itertools
from fractions import Fraction as Fr
import sympy as sp
from evaluate import evaluate

CHK = {}
A, B = 4, 5

# ---------- (1) forests from the 'Trees' column, |Aut F| fixing A, B
TREES = {
    '3.1': ['(A,B)', '(A,B)', '(A,B)'],
    '3.2': ['(A,B)', '(A,(A,B))'],
    '3.3': ['(A,B)', '(B,(A,B))'],
    '3.4': ['(A,(A,(A,B)))'],
    '3.5': ['(A,(B,(A,B)))'],
    '3.6': ['(B,(A,(A,B)))'],
    '3.7': ['(B,(B,(A,B)))'],
    '3.8': ['((A,B),(A,B))'],
}
AUT_PRINTED = {'3.1': 6, '3.2': 1, '3.3': 1, '3.4': 1, '3.5': 1, '3.6': 1, '3.7': 1, '3.8': 2}


def parse(s, i=0):
    if s[i] == '(':
        left, i = parse(s, i + 1)
        assert s[i] == ','
        right, i = parse(s, i + 1)
        assert s[i] == ')'
        return (left, right), i + 1
    return s[i], i + 1


def forest_edges(trees):
    edges, counter = [], [0]

    def build(node):
        counter[0] += 1
        v = counter[0]
        for ch in node:
            if ch == 'A':
                edges.append((v, A))
            elif ch == 'B':
                edges.append((v, B))
            else:
                w = build(ch)
                edges.append((v, w))
        return v
    for t in trees:
        build(parse(t)[0])
    edges.append((A, B))
    return sorted(tuple(sorted(e)) for e in edges)


def aut_fixing_AB(edges):
    inner = sorted({v for e in edges for v in e} - {A, B})
    target = sorted(edges)
    cnt = 0
    for p in itertools.permutations(inner):
        m = dict(zip(inner, p)); m[A] = A; m[B] = B
        if sorted(tuple(sorted((m[u], m[v]))) for u, v in edges) == target:
            cnt += 1
    return cnt


FOREST = {}
aut_ok = True
for F, trees in TREES.items():
    E = forest_edges(trees)
    FOREST[F] = E
    a = aut_fixing_AB(E)
    ok = (a == AUT_PRINTED[F]) and len(E) == 7 and len({v for e in E for v in e}) == 5
    aut_ok &= ok
    print("(1) F%s trees %s edges %s |Aut F| fixing A,B = %d (printed %d): %s" % (F, ' '.join(trees), E, a, AUT_PRINTED[F], ok))
CHK['B54'] = aut_ok
CHK['edge lists'] = FOREST['3.5'] == [(1, 2), (1, 4), (2, 3), (2, 5), (3, 4), (3, 5), (4, 5)] and \
    FOREST['3.8'] == [(1, 2), (1, 3), (2, 4), (2, 5), (3, 4), (3, 5), (4, 5)]
print("(1) F3.5, F3.8 edge lists = (12,1A,23,2B,3A,3B,AB), (12,13,2A,2B,3A,3B,AB) of the text: %s" % CHK['edge lists'])

# ---------- symbolic currents
r = sp.symbols('r1:7')
r1, r2, r3, r4, r5, r6 = r
l1 = sp.Matrix(sp.symbols('l1p l1m'))
lA = sp.Matrix(sp.symbols('lAp lAm'))


def br(u, v):
    return sp.expand(u[0]*v[1] - u[1]*v[0])


ang = br(l1, lA)
# reduced triangle (1A,1B,AB), simplex coordinates (r5,r6) (text after eq-ch7-alt-chain-kernel statement)
y1A2 = r5*l1 - r6*lA
y1B2 = (1 - r5)*l1 + r6*lA
yAB2 = r5*l1 + (1 - r6)*lA
tri_ok = sp.simplify(y1A2 + y1B2 - l1) == sp.zeros(2, 1) and sp.simplify(yAB2 - y1A2 - lA) == sp.zeros(2, 1)
tri_area = sp.simplify(br(y1A2, yAB2) - r5*ang) == 0 and sp.simplify(br(y1B2, yAB2) - (1 - r5 - r6)*ang) == 0
CHK['triangle'] = tri_ok and tri_area
print("(2) triangle currents satisfy KCL; <y1A,yAB> = r5<l1,lA>, <y1B,yAB> = (1-r5-r6)<l1,lA>: %s" % CHK['triangle'])


def star_triangle(yred, v, u, w, x, ra, rb):
    """b-01166: reverse current map; yred[(p,q)] = current p -> q (antisymmetric)."""
    def Y(p, q):
        return yred[(p, q)] if (p, q) in yred else -yred[(q, p)]
    out = {}
    out[(v, u)] = -Y(u, w) - (1 - ra)*Y(u, x)
    out[(v, w)] = Y(u, w) - (1 - rb)*Y(w, x)
    out[(v, x)] = (1 - ra)*Y(u, x) + (1 - rb)*Y(w, x)
    out[(u, x)] = ra*Y(u, x)
    out[(w, x)] = rb*Y(w, x)
    return out


# ---------- (3) alternating chain 3.5: leaf 3 (u=2,w=A,x=B; r1,r2), then vertex 2 (u=1,w=B,x=A; r3,r4)
y2 = {(1, A): y1A2, (1, B): y1B2, (A, B): yAB2}
m2 = star_triangle(y2, 2, 1, B, A, r3, r4)          # graph (12,1A,2A,2B,AB); edges at 2: (v,u),(v,w),(v,x) = (2,1),(2,B),(2,A)
y1 ={(1, 2): -m2[(2, 1)], (2, B): m2[(2, B)], (2, A): m2[(2, A)], (1, A): m2[(1, A)], (A, B): -m2[(B, A)]}
m1 = star_triangle(y1, 3, 2, A, B, r1, r2)           # original graph
yalt = {(1, 2): y1[(1, 2)], (1, A): y1[(1, A)], (2, 3): -m1[(3, 2)], (2, B): m1[(2, B)],
        (3, A): m1[(3, A)], (3, B): m1[(3, B)], (A, B): m1[(A, B)]}
printed = {(1, A): r3*y1A2, (2, B): r1*(y1B2 + (1 - r4)*yAB2), (3, A): (1 - r3)*y1A2 - (1 - r2*r4)*yAB2,
           (3, B): (1 - r1)*y1B2 + (1 - r1 - (1 - r1 - r2)*r4)*yAB2}
per_edge = {e: sp.simplify(yalt[e] - printed[e]) == sp.zeros(2, 1) for e in printed}
lamv = {1: l1, 2: sp.zeros(2, 1), 3: sp.zeros(2, 1), A: lA}


def kcl_ok(cur, verts):
    return all(sp.simplify(sum((cur[e] for e in cur if e[0] == v), sp.zeros(2, 1))
                           - sum((cur[e] for e in cur if e[1] == v), sp.zeros(2, 1)) - lamv[v]) == sp.zeros(2, 1)
               for v in verts)


kcl = kcl_ok(yalt, (1, 2, 3, A))
# printed spokes: internal currents from KCL at 3 and 2, then test KCL at 1 and A
pr = dict(printed)
pr[(2, 3)] = pr[(3, A)] + pr[(3, B)]
pr[(1, 2)] = pr[(2, 3)] + pr[(2, B)]
pr[(A, B)] = lA + pr[(1, A)] + pr[(3, A)]
kcl_pr = kcl_ok(pr, (1,))
defect = sp.factor(sp.expand((pr[(1, 2)] + pr[(1, A)] - l1)[0]).coeff(l1[0]) / r5)
coef3B = sp.factor(sp.simplify(sp.expand(yalt[(3, B)] - (1 - r1)*y1B2)[0] / yAB2[0]))
CHK['B63 composition'] = kcl and all(per_edge[e] for e in [(1, A), (2, B), (3, A)])
B63_printed = all(per_edge.values()) and kcl_pr
print("(3) B63: two b-01166 moves (leaf 3: u=2,w=A,x=B,(r1,r2); vertex 2: u=1,w=B,x=A,(r3,r4)) give currents satisfying KCL: %s ; "
      "printed y_1A, y_2B, y_3A equal them: %s, %s, %s ; printed y_3B: %s, composed y_3B = (1-r1) y1B^(2) + (%s) yAB^(2) "
      "(printed 1-r1-(1-r1-r2)r4) ; printed four spokes with internal currents from KCL at 3, 2, A violate KCL at 1 by (%s) yAB^(2): %s ; "
      "B63 printed: %s" % (kcl, per_edge[(1, A)], per_edge[(2, B)], per_edge[(3, A)], per_edge[(3, B)], sp.expand(coef3B),
                          defect, not kcl_pr, 'PASS' if B63_printed else 'FAIL'))
J1 = sp.factor(r1*r2*br(y1[(2, B)], y1[(A, B)]))
J2 = sp.factor(r3*r4*br(y2[(1, A)], -y2[(A, B)]))
j_ok = sp.simplify(J1 - r1*r2*r4*(1 - r5 - r6)*ang) == 0 and sp.simplify(J2 + r3*r4*r5*ang) == 0
dens_alt = -r1*r2*r3*r4**2*r5*(1 - r5 - r6)
prod_ok = sp.simplify(J1*J2*ang - dens_alt*ang**3) == 0
CHK['B61'] = j_ok and prod_ok
print("(3) B61: r1 r2 <y2B,yAB>^(1) = %s, r3 r4 <y1A,yBA>^(2) = %s (printed r1r2r4(1-r5-r6)<>, -r3r4r5<>): %s ; "
      "product x triangle area <> = eq-ch7-alt-chain-kernel density: %s" % (J1, J2, j_ok, prod_ok))

# ---------- (4) fork 3.8: b-01180 at (v1,v2,u) = (2,3,1)
yred = {(1, A): y1A2, (1, B): y1B2, (A, B): yAB2}
yfork = {(2, A): r1*y1A2 - r3*yAB2, (2, B): r2*y1B2 + r3*yAB2, (3, A): (1 - r1)*y1A2 - r4*yAB2,
         (3, B): (1 - r2)*y1B2 + r4*yAB2, (A, B): (1 - r3 - r4)*yAB2,
         (1, 2): r1*y1A2 + r2*y1B2, (1, 3): (1 - r1)*y1A2 + (1 - r2)*y1B2}
kclf = all(sp.simplify(sum((yfork[e] for e in yfork if e[0] == v), sp.zeros(2, 1))
                       - sum((yfork[e] for e in yfork if e[1] == v), sp.zeros(2, 1)) - lamv[v]) == sp.zeros(2, 1)
           for v in (1, 2, 3, A))
fac = sp.simplify(br(y1A2, yAB2)*br(y1B2, yAB2) - r5*(1 - r5 - r6)*ang**2) == 0
CHK['B65 currents'] = kclf and fac
print("(4) fork: printed spoke currents with y^red = triangle currents satisfy KCL: %s ; <y1A,yAB><y1B,yAB> = r5(1-r5-r6)<>^2: %s" % (kclf, fac))
dens_fork = (r1 - r2)*(1 - r3 - r4)*r5*(1 - r5 - r6)

# ---------- (5) moments vs evaluator
def integ(expr, cube, simplices):
    """exact integral of polynomial expr over prod_{cube} (0,1) x prod_{simplices} Delta^2"""
    P = sp.Poly(sp.expand(expr), *r)
    tot = sp.Rational(0)
    for mon, c in P.terms():
        val = sp.Rational(c)
        for i in cube:
            val *= sp.Rational(1, mon[i] + 1)
        for (i, j) in simplices:
            val *= sp.factorial(mon[i])*sp.factorial(mon[j])/sp.factorial(mon[i] + mon[j] + 2)
        tot += val
    return tot


LAM = {l1[0]: 3, l1[1]: -2, lA[0]: 1, lA[1]: 4}
angv = int(ang.subs(LAM))


def compare(name, edges, curr, dens, cube, simplices):
    G = [(u - 1, v - 1) for (u, v) in edges]
    lam_rows = [(Fr(3), Fr(-2)), (Fr(0), Fr(0)), (Fr(0), Fr(0)), (Fr(1), Fr(4))]
    ys = [curr[e].subs(LAM) for e in edges]
    slots = [(k, i) for k in range(len(edges)) for i in range(2)]
    words = [()] + [(s,) for s in slots] + list(itertools.combinations_with_replacement(slots, 2))
    bad, worst = 0, None
    for w in words:
        integrand = dens*angv**3
        for (k, i) in w:
            integrand = integrand*ys[k][i]
        chart = integ(integrand, cube, simplices)
        rv = evaluate(G, 2, 0, lam_rows, word=w if w else None)
        ev = sp.Rational(rv.value.get('1', 0).numerator, rv.value.get('1', 0).denominator) if rv.value else 0
        if chart != ev:
            bad += 1
            worst = (w, chart, ev)
    print("(5) %s: %d words (length <= 2, lambda_1 = (3,-2), lambda_A = (1,4), <l1,lA> = %d): chart moment = evaluate() on %d/%d%s"
          % (name, len(words), angv, len(words) - bad, len(words), '' if not bad else ' first mismatch %s' % (worst,)))
    return bad == 0, len(words)


CHK['B62'], nw = compare('eq-ch7-alt-chain-kernel F3.5', FOREST['3.5'], yalt, dens_alt, [0, 1, 2, 3], [(4, 5)])
CHK['B65'], _ = compare('eq-ch7-fork-kernel F3.8', FOREST['3.8'], yfork, dens_fork, [0, 1], [(2, 3), (4, 5)])
z0 = integ(dens_alt, [0, 1, 2, 3], [(4, 5)])
CHK['z0'] = z0 == sp.Rational(-1, 576)
print("(5) alt-chain density at z = 0: %s (eq-product-four-loop-evaluated -1/576): %s" % (z0, CHK['z0']))

VERDICT = {'B54': CHK['B54'] and CHK['edge lists'], 'B61': CHK['B61'] and CHK['B62'],
           'B62': CHK['B62'] and CHK['z0'] and CHK['triangle'], 'B63': B63_printed,
           'B65': CHK['B65'] and CHK['B65 currents']}
print("checks: " + " ".join("%s=%s" % kv for kv in CHK.items()))
allok = all(CHK.values()) and not B63_printed
print("RESULT LLC three-loop forests: " + ", ".join("%s %s" % (k, 'PASS' if v else 'FAIL') for k, v in VERDICT.items())
      + " (B63 FAIL: printed y_3B violates KCL; composed currents give 120/120 evaluator moments); replay %s"
      % ('PASS' if allok else 'FAIL'))
sys.exit(0 if allok else 1)
