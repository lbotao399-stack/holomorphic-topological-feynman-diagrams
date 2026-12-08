"""Weight/character bookkeeping for locality.tex and charge-conjugation checks for the C-breaking statement.

Part A (characters, exact integer enumeration):
  Gamma_0 = {(r, r u1, r u2)}; monomial of V with weight vector w=(w_tau,w_1b,w_2b) and bidegree (a,b)
  (Supp. eq. (supp:eq-weights)) has character r^{w_tau+w_1b+w_2b+a+b-2} u1^{a-1-w_1b} u2^{b-1-w_2b}.
  defect delta := (dilation exponent) - (u1 exponent) - (u2 exponent) = w_tau + 2 w_1b + 2 w_2b.
  psi_S(phi) has w = -1_{U \\ S}.
Part B (charge conjugation C: X -> -X^T on formal gl_N / sl_N trace cochains, repo engine ce.py):
  C(tr(X_{i1}..X_{ik})) = (-1)^k tr(X_{ik}..X_{i1}).
"""
import sys, json, itertools, pickle
from pathlib import Path
from fractions import Fraction as Fr
import sympy as sp

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "deepen/deform/code"))
import ce  # noqa: E402

OUT = Path(__file__).resolve().parent
R = {}

# ---------------- Part A
U = ('tau', '1b', '2b')
subsets = [frozenset(s) for r in range(4) for s in itertools.combinations(U, r)]


def w_of(S):
    return tuple(0 if v in S else -1 for v in U)


def char(w, a, b):
    wt, w1, w2 = w
    return (wt + w1 + w2 + a + b - 2, a - 1 - w1, b - 1 - w2)   # (dilation, u1, u2)


def delta(w):
    return w[0] + 2 * w[1] + 2 * w[2]


def det_pow(n):           # det^n = r^{2n} u1^n u2^n
    return (2 * n, n, n)


def mul(*cs):
    return tuple(sum(x) for x in zip(*cs))


BID = [(a, b) for a in range(7) for b in range(7)]
# L0: delta(psi_S) = 0 iff S = U
R['L0 delta(psi_S)=0 iff S=U'] = all((delta(w_of(S)) == 0) == (S == frozenset(U)) for S in subsets)
R['L0 delta(psi_S) values'] = {''.join(sorted(S)) or '0': delta(w_of(S)) for S in subsets}
# L1: one-loop graph, one J-vertex psi_S(phi_{a,b}), other vertices s_0 (det^-1); family char = chi_J det^1.
#     lands in the bare two-loop sector det^1 iff S=U and (a,b)=(1,1)
ok = True
for S in subsets:
    for (a, b) in BID:
        fam = mul(char(w_of(S), a, b), det_pow(1))
        hit = fam == det_pow(1)
        if hit != (S == frozenset(U) and (a, b) == (1, 1)):
            ok = False
R['L1 one-loop with one psi_S vertex in det^1 iff S=U,(1,1)'] = ok
# L2: tree bracket of psi_S(phi_{a,b}), psi_S'(phi'_{a',b'}): char = chi chi' det; in det^1 iff S=S'=U, a+a'=2, b+b'=2
ok = True
for S, S2 in itertools.product(subsets, subsets):
    for (a, b), (a2, b2) in itertools.product(BID, BID):
        fam = mul(char(w_of(S), a, b), char(w_of(S2), a2, b2), det_pow(1))
        hit = fam == det_pow(1)
        if hit != (S == S2 == frozenset(U) and a + a2 == 2 and b + b2 == 2):
            ok = False
R['L2 tree bracket in det^1 iff S=S2=U,(a+a2,b+b2)=(2,2)'] = ok
# L3: bare L-loop graph of s_0 vertices: char det^{L-1}; graph char = prod chi_v det^E
ok = all(mul(*([char((0, 0, 0), 0, 0)] * V + [det_pow(1)] * E)) == det_pow(E - V)
         for V in range(1, 12) for E in range(0, 16))
R['L3 graph of s0 vertices has char det^{E-V}=det^{L-1}'] = ok
# L4: weight vectors with all components >= -1 and delta = 0 meeting {0,-1}^3 only at 0
cands = [w for w in itertools.product(range(-1, 6), repeat=3) if delta(w) == 0]
R['L4 {w>=-1, delta=0} cap {0,-1}^3 = {0}'] = [w for w in cands if all(x in (0, -1) for x in w)] == [(0, 0, 0)]
R['L4 smallest delta=0 weights'] = [w for w in cands if max(w) <= 2]
# L5: sector det^{n-1} = (+) V_{w,(n+w_1b, n+w_2b)} with delta(w)=0
ok = True
for n in range(1, 6):
    for w in itertools.product(range(-1, 4), repeat=3):
        for (a, b) in BID:
            if char(w, a, b) == det_pow(n - 1):
                if not (delta(w) == 0 and a == n + w[1] and b == n + w[2]):
                    ok = False
R['L5 det^{n-1} sector description'] = ok
# L6: characters of G_eps components and T_lambda (Supp. Prop. outside): G_eps = psi_{tau,2b}(phi_2) (+) psi_{tau,1b}(phi_1)
R['L6 G_eps char'] = [char(w_of(frozenset({'tau', '2b'})), 0, 1), char(w_of(frozenset({'tau', '1b'})), 1, 0)]
R['L6 T_lambda char'] = char(w_of(frozenset({'tau'})), 0, 0)
R['L6 I_1 (V_ht, (1,1)) char'] = char((0, 0, 0), 1, 1)

# ---------------- Part B


def cubic(degree, tensor):
    traces = {'f': {((0, 1, 2),): 1, ((0, 2, 1),): -1}, 'd': {((0, 1, 2),): 1, ((0, 2, 1),): 1},
              's1': {((0,), (1, 2)): 1, ((0, 2), (1,)): 1, ((0, 1), (2,)): 1}, 's0': {((0,), (1,), (2,)): 1}}
    br = ce.bracket_poly(0, 1, 3)
    poly = {(0,) * 6: Fr(1)}
    for _ in range(degree):
        poly = ce.poly_mul(poly, br)
    colour = {w: {0: Fr(s)} for w, s in traces[tensor].items()}
    return ce.canon_raw(ce.raw_from(poly, colour), 3)


def Cmap(c, k):
    out = {}
    for (tau, m), npl in c.items():
        t2 = ce.canon_tau([tuple(reversed(cy)) for cy in tau])
        ce.add_term(out, (t2, m), npl, (-1) ** k)
    return out


def parity(c, k):
    if not ce.clean(ce.lin((1, Cmap(c, k)), (-1, c))):
        return +1
    if not ce.clean(ce.lin((1, Cmap(c, k)), (1, c))):
        return -1
    return 0


cub = {f'{t}_{n}': cubic(n, t) for n in range(0, 4) for t in ('f', 'd', 's1', 's0')}
R['C parities of cubic cochains [p0p1]^n T'] = {k: parity(v, 3) for k, v in cub.items() if v}
data = pickle.load(open(REPO / "deepen/o3/code/data/theta.pkl", "rb"))
R["C parity of bare two-loop o'"] = parity(data['op'], 4)
R["C parity of marked theta'(d)"] = parity(data['th']['d'], 4)
# C commutes with d and with the bracket (spot checks)
x, y = cub['d_1'], cub['f_2']
R['C d = d C on D, [p0p1]^2 f'] = all(
    not ce.clean(ce.lin((1, Cmap(ce.d_ce(z, 3), 4)), (-1, ce.d_ce(Cmap(z, 3), 3)))) for z in (x, y, cub['s1_1']))
R['C{a,b} = {Ca,Cb} (D,D),(D,S1),(D,f2)'] = all(
    not ce.clean(ce.lin((1, Cmap(ce.bracket(p, 3, q, 3), 4)), (-1, ce.bracket(Cmap(p, 3), 3, Cmap(q, 3), 3))))
    for p, q in ((x, x), (x, cub['s1_1']), (x, y)))

# C-even invariant cubic cochains are multiples of f; H^3 of the C-even part (formal gl_N, evaluated at N=7):
# span of alternated cubic trace monomials at bidegree (a,b), C-even projection, closedness, exactness.


def alt_space(k, deg, Nval, sign=None):
    fulls = []
    for tau in ce.all_taus(k):
        # raw monomials over all k slots of bidegree deg
        for e1 in ce.compositions(deg[0], k):
            for e2 in ce.compositions(deg[1], k):
                fm = []
                for i in range(k):
                    fm += [e1[i], e2[i]]
                raw = {(tau, tuple(fm)): {0: Fr(1)}}
                c = ce.alt_raw(raw, k)
                if sign is not None:
                    c = ce.scale(ce.lin((1, c), (sign, Cmap(c, k))), Fr(1, 2))
                c = ce.at_N(c, Nval)
                if c:
                    fulls.append(c)
    return fulls


def rank_of(vecs):
    keys = sorted({k for v in vecs for k in v}, key=str)
    if not keys:
        return 0, []
    M = sp.Matrix([[v.get(k, 0) for k in keys] for v in vecs])
    return M.rank(), keys


def basis(vecs):
    keys = sorted({k for v in vecs for k in v}, key=str)
    if not keys:
        return []
    M = sp.Matrix([[v.get(k, 0) for k in keys] for v in vecs])
    rref, piv = M.T.rref()
    return [vecs[i] for i in piv]


def at_N_d(c, k, Nval):
    # d on numerically evaluated cochain: wrap values back as Npoly constants
    cc = {kk: {0: Fr(v)} for kk, v in c.items()}
    return ce.at_N(ce.d_ce(cc, k), Nval)


Nval = 7
H3even = {}
for deg in [(0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2), (3, 0), (3, 1)]:
    C3 = basis(alt_space(3, deg, Nval, sign=+1))
    C2 = basis(alt_space(2, deg, Nval, sign=+1))
    dC3 = [at_N_d(v, 3, Nval) for v in C3]
    dC2 = [at_N_d(v, 2, Nval) for v in C2]
    r3, _ = rank_of(dC3) if any(dC3) else (0, [])
    r2, _ = rank_of(dC2) if any(dC2) else (0, [])
    H3even[str(deg)] = {'dim C3+': len(C3), 'rank d3': r3, 'dim C2+': len(C2), 'rank d2': r2,
                        'dim H3+': len(C3) - r3 - r2}
R['C-even H^3 of formal gl_N (N=7 evaluation) by bidegree'] = H3even
R['C-even H^3 = C s0 at (0,0), 0 elsewhere (checked bidegrees)'] = all(
    v['dim H3+'] == (1 if k == '(0, 0)' else 0) for k, v in H3even.items())

for k, v in R.items():
    print(f"{k}: {v}")
json.dump({k: (v if isinstance(v, (bool, int, dict, list)) else str(v)) for k, v in R.items()},
          open(OUT / "locality_check.json", "w"), indent=1, default=str)
bools = [v for v in R.values() if isinstance(v, bool)]
print("ALL_PASS" if all(bools) else "SOME_FAIL")
