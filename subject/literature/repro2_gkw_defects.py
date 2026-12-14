#!/usr/bin/env python3
"""GKW arXiv:2403.13049: defect Schwinger forms (167) Gamma_B (row 47), (185) Gamma_E (row 52), (187)-(188) Gamma_F (row 53),
Gamma_A degree count of Sec. 5.1.1 (row 60), closedness and degree of alpha_Gamma, rho_Gamma (row 25, instances),
bi-segment (row 58).

Direct pushforward: schwinger_form() of explore/taxonomy/higher-order-completion/gkw-eq109/check_bitriangle.py (imported
read-only; GKW (48)-(49), (59)-(60) conventions; the same code gives direct/printed = -1 for (163) and (176), MAP rows 45, 49).
Printed forms are compared as 4-forms (resp. 2-forms) on t-space at rational t-points; dVol_t = (168).
"""
import os
import sys
sys.dont_write_bytecode = True
import itertools
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'explore', 'taxonomy', 'higher-order-completion', 'gkw-eq109'))
from check_bitriangle import schwinger_form, wedge, form_from_terms  # noqa: E402

PI = sp.pi
CHK = {}


def fratio(direct, printed):
    keys = set(direct) | set(printed)
    rs = set()
    for k in keys:
        a, b = direct.get(k, 0), printed.get(k, 0)
        if b == 0:
            rs.add('support' if a != 0 else 1)
            continue
        rs.add(sp.nsimplify(sp.simplify(sp.radsimp(a/b))))
    return rs


def dvol_t(t):
    """(168): edge order (t12, t13, t10, t23, t30) = indices 0..4"""
    terms = [(-1, [0, 1, 2, 3]), (1, [0, 1, 2, 4]), (-1, [0, 1, 3, 4]), (1, [0, 2, 3, 4]), (-1, [1, 2, 3, 4])]
    return form_from_terms([(c/sp.Mul(*[t[i] for i in es]), es) for c, es in terms], t)


TPTS = [(1, 2, 3, 5, 7), (sp.Rational(1, 3), 4, sp.Rational(5, 2), 1, sp.Rational(2, 7)), (2, sp.Rational(1, 5), 1, 3, sp.Rational(3, 4))]
EDGES5 = [(1, 2), (1, 3), (1, 0), (2, 3), (3, 0)]

# ---------------- row 47: Gamma_B (H,T) = (0,2), line defect along direction 0
rs47 = set()
for tv in TPTS:
    t, f = schwinger_form(4, [(), (0, 1), (0,), (0,)], EDGES5, ['T', 'T'],
                          edge_dirs=[(0, 1), (0, 1), (0, 1), (0,), (0,)], tvals=tv)
    t12, t13, t10, t23, t30 = t
    UA = t13*t10 + t12*(t13 + t10)
    UB = t23*(t10 + t30) + t12*(t13 + t10 + t30) + t13*(t10 + t23 + t30)
    coef = t12*t13**2*t10*t23*t30/(64*PI**2*(UA*UB)**sp.Rational(3, 2))
    printed = {k: coef*c for k, c in dvol_t(t).items()}
    rs47 |= fratio(f, printed)
CHK['47'] = rs47 == {-1}
print("(47) Gamma_B (167) with dVol_t (168): direct/printed at 3 rational t-points = %s (same overall sign as (163), row 45): %s" % (rs47, CHK['47']))

# ---------------- row 52: Gamma_E (H,T) = (1,1), holomorphic surface defect x^R = 0; dirs (T, H)
l1, l2, l3 = sp.symbols('lambda1 lambda2 lambda3')
t, fE = schwinger_form(4, [(), (0, 1), (1,), (1,)], [(1, 2), (1, 3), (1, 0)], ['T', 'H'], lam=[0, l1, l2, l3])
U3 = t[0]*t[1] + t[0]*t[2] + t[1]*t[2]
P3 = t[0]*t[1]*t[2]
pr163 = form_from_terms([(-1/(t[0]*t[1]), [0, 1]), (1/(t[0]*t[2]), [0, 2]), (-1/(t[1]*t[2]), [1, 2])], t)
printedE = {k: -P3/(8*PI*U3**sp.Rational(3, 2))*c for k, c in pr163.items()}
rs52 = fratio(fE, printedE)
t, fA = schwinger_form(4, [(), (0, 1), (0,), (0,)], [(1, 2), (1, 3), (1, 0)], ['T', 'T'])
rsEA = fratio(fE, fA)
CHK['52'] = len(rs52) == 1 and rs52 <= {1, -1} and len(rsEA) == 1 and rsEA <= {1, -1}
print("(52) Gamma_E (185), symbolic t and lambda: direct/printed = %s ; direct omega_E / direct omega_A = %s (text: coincides "
      "with (163); the relative sign depends on the fibre orientations of R x C^3 and R^2 x R^2): %s" % (rs52, rsEA, CHK['52']))

# ---------------- row 60: Gamma_A degree count (Sec. 5.1.1)
n = 2
deg_prop, n_prop = n - 1, 3
form_deg = deg_prop*n_prop + 1
n_int = 2*1 + 1*2
sch_deg = {bin(k).count('1') for k in fA}
CHK['60'] = form_deg == 4 and n_int == 4 and sch_deg == {2}
print("(60) Gamma_A, (H,T) = (0,2), T^d = 1: propagator degree n-1 = %d, three propagators with the differential: %d-form; "
      "integrals: bulk v1 (2) + defect v2, v3 (1 each), v0 fixed = %d ; Schwinger form degree %s = dim RP^2_>: %s"
      % (deg_prop, form_deg, n_int, sch_deg, CHK['60']))

# ---------------- row 53: Gamma_F, (187)-(188)
rs53, rs188, rsfix, degs = set(), set(), set(), set()
for tv in TPTS:
    t, fF = schwinger_form(4, [(), (0, 1), (1,), (1,)], EDGES5, ['T', 'H'], lam=[0, l1, l2, l3],
                           edge_dirs=[(0, 1), (0, 1), (0, 1), (1,), (1,)], tvals=tv)

    def printed187(tt, L1, L2, L3, power_t, power_UB):
        t12, t13, t10, t23, t30 = tt
        UA = t13*t10 + t12*(t13 + t10)
        UB = t23*(t10 + t30) + t12*(t13 + t10 + t30) + t13*(t10 + t23 + t30)
        N1 = 2*t12*(t10 + t30)*L2 + t13*(2*t12*L2 + t10*(L1 + 2*L2) - 2*t30*L3)
        N2 = (t10*(t13 + t23)*(L1 + 2*L2) + 2*(t10*t23 + t13*(t10 + t23))*L3
              + t12*(2*t13*(L2 + L3) + t10*(L1 + 2*(L2 + L3))))
        return -(t12*t13*t10*t23*t30)**power_t*N1*N2/(8*PI)*UA**sp.Rational(-3, 2)*UB**(-power_UB)
    coef = printed187(t, l1, l2, l3, sp.Rational(1, 2), sp.Rational(5, 2))
    rs53 |= fratio(fF, {k: coef*c for k, c in dvol_t(t).items()})
    # homogeneity of the printed coefficient of dVol_t (dVol_t itself has degree 0)
    degs.add(sp.nsimplify(sp.simplify(sp.log(printed187([2*x for x in t], l1, l2, l3, sp.Rational(1, 2), sp.Rational(5, 2))
                                              / coef)/sp.log(2))))
    # direct = -(1/8pi) N1 N2 (lambda_2, lambda_3 -> lambda_2/2, lambda_3/2) (prod t) U_A^{-3/2} U_B^{-3} dVol_t
    coefx = printed187(t, l1, l2/2, l3/2, 1, 3)
    rsfix |= fratio(fF, {k: coefx*c for k, c in dvol_t(t).items()})
    # (188): H-part (fibre over x^C) wedge T-part (fibre over x_1^R) = full
    _, fH = schwinger_form(4, [(), (0,), (0,), (0,)], EDGES5, ['H'], lam=[0, l1, l2, l3], tvals=tv)
    _, fT = schwinger_form(4, [(), (0,), (), ()], [(1, 2), (1, 3), (1, 0)], ['T'], tvals=tv[:3])
    prodHT = wedge(fH, fT)
    rs188 |= fratio(fF, {k: sp.expand(c) for k, c in prodHT.items()}) if prodHT else {'empty'}
CHK['53 printed (187) fails'] = len(rs53) > 1 and degs == {sp.Rational(-3, 2)}
CHK['53 direct form'] = rsfix == {1}
CHK['188'] = len(rs188) == 1 and list(rs188)[0] in (1, -1)
print("(53) Gamma_F (187) with dVol_t (168), symbolic lambda: direct/printed at 3 rational t-points is not constant (%d "
      "distinct lambda-dependent ratios); printed coefficient of dVol_t has degree %s under t -> c t (a form on RP^4_> needs 0) ; "
      "direct = -(1/8pi) N1 N2|_{lambda_2,3 -> lambda_2,3/2} (t12 t13 t10 t23 t30) U_A^{-3/2} U_B^{-3} dVol_t: ratio %s ; "
      "(188) direct = (H-part on 12,13,10,23,30) ^ (T-part on 12,13,10, = +-omega_A) times %s: %s"
      % (len(rs53), degs, rsfix, rs188, CHK['188']))
VERDICT53 = 'FAIL'

# ---------------- row 25: alpha_Gamma (T=1), rho_Gamma (H=1): closed, degree |E|-|V|+1
def dform(form, t):
    out = {}
    for mask, c in form.items():
        for e in range(len(t)):
            if mask >> e & 1:
                continue
            dc = sp.diff(c, t[e])
            if dc == 0:
                continue
            for k, v in wedge({1 << e: dc}, {mask: 1}).items():
                out[k] = out.get(k, 0) + v
    return {k: sp.simplify(v) for k, v in out.items() if sp.simplify(v) != 0}


GRAPHS = {'triangle': (3, [(0, 1), (1, 2), (2, 0)]),
          'bitriangle': (4, [(0, 1), (1, 2), (1, 3), (2, 0), (3, 2)]),
          'theta(1,2,2)': (4, [(0, 1), (0, 2), (2, 1), (0, 3), (3, 1)])}
ok25 = True
for name, (nv, E) in GRAPHS.items():
    rf = [(0,)]*(nv - 1) + [()]
    t, al = schwinger_form(nv, rf, E, ['T'])
    lam = list(sp.symbols('m0:%d' % (nv - 1))) + [0]
    t, rh = schwinger_form(nv, rf, E, ['H'], lam=lam)
    L = len(E) - nv + 1
    da, dr = dform(al, t), dform(rh, t)
    dega = {bin(k).count('1') for k in al}
    degr = {bin(k).count('1') for k in rh}
    ok = not da and not dr and degr == {L} and (dega == {L} or (L % 2 == 1 and not al))
    ok25 &= ok
    print("(25) %s |E| = %d, |V| = %d: alpha (T=1) degree %s, d alpha = 0: %s ; rho (H=1) degree %s, d rho = 0: %s ; "
          "|E|-|V|+1 = %d (alpha = 0 for odd L, row 29): %s" % (name, len(E), nv, dega, not da, degr, not dr, L, ok))
CHK['25'] = ok25

# ---------------- row 58: bi-segment
def almost_laman_tau(nv, E, n):
    tau = n*nv - (n - 1)*len(E) - n - 1
    for k in range(2, nv + 1):
        for S in itertools.combinations(range(nv), k):
            eS = sum(1 for (a, b) in E if a in S and b in S)
            if n*k < (n - 1)*eS + n + 1:
                return None
    return tau


def graphs_upto_iso(nv, ne):
    pairs = list(itertools.combinations(range(nv), 2))
    seen, out = set(), []
    for E in itertools.combinations(pairs, ne):
        key = min(tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in E)) for p in itertools.permutations(range(nv)))
        if key not in seen:
            seen.add(key)
            out.append(list(key))
    return out


found = {}
for nv in (3, 4, 5):
    ne = 2*nv - 4
    found[nv] = [E for E in graphs_upto_iso(nv, ne) if almost_laman_tau(nv, E, 2) == 1]
t, fbi = schwinger_form(3, [(0, 1), (0, 1), ()], [(0, 1), (1, 2)], ['H', 'H'], lam=[[l1, l2], [l3, l1], [0, 0]])
bideg = {bin(k).count('1') for k in fbi}
only3 = found[3] == [[(0, 1), (1, 2)]] or (len(found[3]) == 1 and len(found[3][0]) == 2)
CHK['58'] = only3 and bideg == {0}
print("(58) tau = 1 almost 2-Laman graphs (simple, (56) for all S): 3 vertices %s (the bi-segment only: %s); 4 vertices %s; "
      "5 vertices %d graphs ; bi-segment (H,T) = (2,0) Schwinger form has degree %s < 1 = dim RP^1_>, so its integral "
      "vanishes identically: %s" % (found[3], only3, found[4], len(found[5]), bideg, CHK['58']))

print("checks: " + " ".join("%s=%s" % kv for kv in CHK.items()))
allok = all(CHK.values())
print("RESULT GKW row 47 (167) PASS (direct/printed = -1 as (163)); row 52 (185) PASS (direct/printed = %s); row 53 (187) FAIL "
      "(not projective; direct form printed above), (188) holds; row 60 PASS; row 25 PASS (3 graphs); row 58 PASS on 3 vertices "
      "(C4 and the paw are tau = 1 on 4 vertices); replay %s" % (rs52, 'PASS' if allok else 'FAIL'))
sys.exit(0 if allok else 1)
