#!/usr/bin/env python3
"""Operatope 2207.14321 §4: triangle (72)/(75), bitriangle (96), tritriangle (119) at z=0,
and the quadratic relation (51) at z=0 on the sliding graphs (78), (92), (97), (108), (114).

Conventions.
  paper (33): I_G[lam;z] = int_{Delta_G} prod_e e^{-y_e.z_e} d^2y_e prod_{v!=v0} delta(...), edges in
  lexicographic order (footnote 3), (a^b) = a^1 b^2 - a^2 b^1, reference vertex = largest label.
  REPO (code/htk/CONVENTIONS.md §3): I^{S1}_G = (-1)^{n(n+1)/2} K_G  (H=2, T=0), K_G = htk kernel.
  Hypothesis tested: I_G = I^{S1}_G in the same edge order.
  Relation (51) at z=0: sum_{Laman S} sigma(G,S) I_{G[S]}[lam_v + d_v] I_{G(S)}[lam_p] = 0,
  d_v = sum_{l(0)=v} d/dz_l - sum_{l(1)=v} d/dz_l; on the quotient integral d/dz_l -> -y_l,
  so I_{G[S]} is evaluated at the currents J_v = lam_v - sum_{l(0)=v} y_l + sum_{l(1)=v} y_l
  and integrated as a current insertion of the htk quotient kernel.
  sigma(G,S): sign of the reordering (edges of G[S], edges of G(S)), each in the order of G.
Exact rational arithmetic (fractions, sympy). htk imported read-only from REPO/code.
"""
import sys, os, itertools, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("REPO_ROOT", os.path.normpath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, os.path.join(REPO, 'code'))
from fractions import Fraction as F
import sympy as sp
from htk import Graph, sp_reduce, kernel_exact

def wedge(a, b):
    return a[0]*b[1] - a[1]*b[0]

def perm_sign(seq):
    return (-1)**sum(1 for i in range(len(seq)) for j in range(i+1, len(seq)) if seq[i] > seq[j])

def htk_graph(labels, edges):
    """labels: vertex labels, root = labels[-1]; edges: list of (a,b) labels, order kept."""
    idx = {v: i for i, v in enumerate(labels)}
    return Graph(len(labels), [(idx[a], idx[b]) for a, b in edges])

def loops(labels, edges):
    return len(edges) - len(labels) + 1

def S1(n):
    return (-1)**(n*(n+1)//2)

def K_symbolic(labels, edges, lam):
    """lam: dict label -> 2-vector (sympy); root source implied."""
    G = htk_graph(labels, edges)
    return sp.expand(sp_reduce(G).kernel([list(lam[v]) for v in labels[:-1]]))

# ---------------------------------------------------------------- part 1: closed values at z=0
sym = {v: (sp.Symbol('a%d' % v), sp.Symbol('b%d' % v)) for v in range(1, 7)}
def W(i, j):
    return wedge(sym[i], sym[j])

TRI = ([1, 2, 3], [(1, 2), (1, 3), (2, 3)])
BI = ([1, 2, 3, 4], [(1, 3), (1, 4), (2, 3), (2, 4), (3, 4)])
TT = ([1, 2, 3, 4, 5], [(1, 3), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5), (4, 5)])

P72 = sp.Rational(1, 2)*W(1, 2)                                    # (75) at Z=0, reference vertex 3
P96 = sp.Rational(1, 24)*wedge(sym[1], [sym[2][k] + 2*sym[3][k] for k in (0, 1)]) \
      * wedge(sym[2], [sym[1][k] + 2*sym[3][k] for k in (0, 1)])    # (96)
T119 = [(1, 864, ((1, 2), (1, 2), (1, 2))), (1, 288, ((1, 3), (1, 2), (1, 2))), (1, 288, ((1, 4), (1, 2), (1, 2))),
        (-1, 96, ((1, 3), (2, 3), (1, 2))), (-1, 96, ((1, 4), (2, 3), (1, 2))), (-1, 96, ((1, 4), (2, 4), (1, 2))),
        (1, 144, ((2, 3), (2, 4), (1, 2))), (-1, 288, ((2, 3), (1, 2), (1, 2))), (-1, 288, ((2, 4), (1, 2), (1, 2))),
        (1, 288, ((1, 4), (1, 4), (1, 2))), (1, 288, ((2, 3), (2, 3), (1, 2))), (7, 96, ((3, 4), (3, 4), (1, 2))),
        (1, 144, ((1, 3), (1, 4), (1, 2))), (-1, 48, ((1, 3), (1, 4), (2, 3))), (1, 96, ((1, 3), (1, 3), (2, 4))),
        (-1, 96, ((1, 4), (1, 4), (2, 4))), (1, 96, ((1, 4), (2, 3), (2, 3))), (-1, 96, ((1, 3), (2, 4), (2, 4))),
        (-1, 96, ((1, 4), (1, 4), (2, 3))), (-1, 48, ((1, 3), (1, 4), (2, 4))), (1, 48, ((1, 3), (2, 3), (2, 4))),
        (-1, 48, ((1, 3), (2, 3), (3, 4))), (1, 16, ((1, 4), (2, 3), (3, 4))), (-1, 48, ((1, 4), (2, 4), (3, 4))),
        (-1, 96, ((1, 3), (2, 4), (1, 2))), (1, 96, ((1, 3), (2, 3), (2, 3))), (1, 48, ((1, 4), (2, 3), (2, 4))),
        (-1, 8, ((1, 3), (2, 4), (3, 4)))]                         # (119), 28 terms in printed order
P119 = sp.expand(sum(sp.Rational(c, d)*sp.Mul(*[W(i, j) for i, j in fs]) for c, d, fs in T119))

print("part 1: I^{S1} = (-1)^{n(n+1)/2} K_htk, paper lexicographic edge order, reference = last label")
res = {}
for name, (lab, ed), printed, eq in (("triangle", TRI, P72, "(75)"), ("bitriangle", BI, P96, "(96)"),
                                      ("tritriangle", TT, P119, "(119)")):
    n = loops(lab, ed)
    I = S1(n)*K_symbolic(lab, ed, sym)
    dp, dm = sp.expand(I - printed), sp.expand(I + printed)
    res[name] = (dp == 0, dm == 0)
    print("  %-11s n=%d  I^{S1} - %s = %s   I^{S1} + %s = %s" % (name, n, eq, "0" if dp == 0 else "nonzero",
                                                             eq, "0" if dm == 0 else "nonzero"))
nterms = len(sp.Add.make_args(sp.expand(S1(3)*K_symbolic(*TT, sym))))
print("  tritriangle: monomials in (a_v,b_v) of K_htk:", nterms, "; printed (119) monomials:",
      len(sp.Add.make_args(P119)))

# ---------------------------------------------------------------- part 2: relation (51) at z=0
def induced(edges, S):
    return [e for e in edges if e[0] in S and e[1] in S]

def laman(vs, es):
    if len(es) != 2*len(vs) - 3:
        return False
    if len(set(frozenset(e) for e in es)) != len(es):
        return False
    for k in range(2, len(vs)):
        for sub in itertools.combinations(vs, k):
            if len(induced(es, set(sub))) > 2*k - 3:
                return False
    return True

def relation_terms(labels, edges, lam_num):
    """Return list of (S, m, n, sigma, value) with value = sigma * I_in(J) I_q in the I^{S1} convention."""
    out = []
    V = list(labels)
    for k in range(2, len(V)):
        for S in itertools.combinations(V, k):
            S = list(S)
            ES = induced(edges, set(S))
            if not laman(S, ES):
                continue
            p0 = 0
            Eq_orig = [e for e in edges if e not in ES]
            Eq = [tuple(p0 if x in S else x for x in e) for e in Eq_orig]
            Vq = [v for v in V if v not in S] + [p0]
            if len(set(frozenset(e) for e in Eq)) != len(Eq) or not laman(Vq, Eq):
                continue                                   # non-Laman quotient: I = 0
            order = [edges.index(e) for e in ES] + [edges.index(e) for e in Eq_orig]
            sigma = perm_sign(order)
            m, n = loops(S, ES), loops(Vq, Eq)
            # inner polynomial in the currents J_v (symbols), I^{S1} convention
            Jsym = {v: (sp.Symbol('J%s_1' % v), sp.Symbol('J%s_2' % v)) for v in S}
            Pin = sp.Integer(1) if k == 2 else S1(m)*K_symbolic(S, ES, Jsym)
            # currents: y symbols for the quotient edges
            Y = [(sp.Symbol('y%d_1' % i), sp.Symbol('y%d_2' % i)) for i in range(len(Eq))]
            subs = {}
            for v in S[:-1]:
                for c in (0, 1):
                    val = sp.Rational(lam_num[v][c].numerator, lam_num[v][c].denominator)
                    for i, e in enumerate(Eq_orig):
                        if e[0] == v:
                            val -= Y[i][c]
                        if e[1] == v:
                            val += Y[i][c]
                    subs[Jsym[v][c]] = val
            poly = sp.Poly(sp.expand(Pin.subs(subs, simultaneous=True)), *[s for yy in Y for s in yy]) \
                if Pin != 1 else None
            lam_q = {v: lam_num[v] for v in Vq if v != p0}
            lam_q[p0] = [sum(lam_num[v][c] for v in S) for c in (0, 1)]
            Gq = htk_graph(Vq, Eq)
            lq = [lam_q[v] for v in Vq[:-1]]
            if poly is None:
                val = kernel_exact(Gq, lq)
            else:
                val = F(0)
                for mon, coeff in poly.terms():
                    pw = {}
                    for j, p in enumerate(mon):
                        if p:
                            pw[(j // 2, j % 2)] = p
                    kv = kernel_exact(Gq, lq, powers=pw) if pw else kernel_exact(Gq, lq)
                    val += F(int(coeff.p), int(coeff.q))*kv
            val = sigma*S1(n)*val
            out.append((S, m, n, sigma, val))
    return out

SLIDING = {
    "(78) square":        ([1, 2, 3, 4], [(1, 2), (1, 3), (2, 4), (3, 4)]),
    "(92) square-triangle": ([1, 2, 3, 4, 5], [(1, 4), (1, 5), (2, 3), (2, 4), (3, 5), (4, 5)]),
    "(97) flying V":      ([1, 2, 3, 4, 5], [(1, 4), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5)]),
    "(108) sliding":      ([1, 2, 3, 4, 5, 6], [(1, 3), (1, 5), (2, 4), (2, 6), (3, 6), (4, 5), (4, 6), (5, 6)]),
    "(114) sliding":      ([1, 2, 3, 4, 5, 6], [(1, 3), (1, 4), (2, 5), (2, 6), (3, 4), (3, 5), (4, 6), (5, 6)]),
}
print("part 2: relation (51) at z=0; A = terms with a 3-loop quotient (segment inner), B = all other terms;")
print("        I_3 = s*I^{S1}_3: s=+1 requires A+B=0, s=-1 (printed (119)) requires -A+B=0")
rng = random.Random(20261214)
rel_ok, flip_detected = True, False
for name, (lab, ed) in SLIDING.items():
    ntot = loops(lab, ed)
    for trial in range(3):
        lam = {v: [F(rng.randint(-9, 9), rng.randint(1, 5)) for _ in (0, 1)] for v in lab[:-1]}
        lam[lab[-1]] = [-sum(lam[v][c] for v in lab[:-1]) for c in (0, 1)]
        terms = relation_terms(lab, ed, lam)
        A = sum((t[4] for t in terms if t[2] == 3), F(0))
        B = sum((t[4] for t in terms if t[2] != 3), F(0))
        if trial == 0:
            desc = ", ".join("S=%s(m=%d,n=%d,sigma=%+d)" % ("".join(map(str, t[0])), t[1], t[2], t[3]) for t in terms)
            print("  %s, %d loops: %d Laman terms: %s" % (name, ntot, len(terms), desc))
        rel_ok &= (A + B == 0)
        if ntot < 3:
            print("    sources #%d: sum = %s" % (trial + 1, A + B))
        else:
            flip_detected |= (-A + B != 0)
            print("    sources #%d: A = %s, B = %s, A+B = %s, -A+B = %s" % (trial + 1, A, B, A + B, -A + B))
ok = res["triangle"][0] and res["bitriangle"][0] and res["tritriangle"][1] and rel_ok and flip_detected
print("RESULT (75), (96) = I^{S1}(lex); (119) = -I^{S1}(lex) = -K_htk(lex); (51) holds at z=0 on (78), (92), (97), (108),"
      " (114) with I_3 = +I^{S1}(lex) and fails with the printed sign of (119): %s" % ("PASS" if ok else "FAIL"))
