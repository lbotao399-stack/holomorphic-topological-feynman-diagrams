"""[chk] Step 4: graph-level quadratic identity with exact kernel values (htk.kernel_exact).

For every rooted composite graph G (N = Dn+2, |V| = (D-1)n+3, built by inserting an admissible graph into a
vertex of an admissible rooted graph), random vertex labels / orientations / edge order, rational sources lam,
insertion word m (z-jets):

    sum_{A in A(G)} s_A  K_{G/A}[ K_A(lam^A; m_A) ](lam_{G/A}; m_out) = 0,
    A(G) = {A = I_S connected, |A| = D l(A) + 1},
    s_A  = eps_A (-1)^{|A|+1}  *  (-1)^{C(H,2) l(n-l)} [eps_A pi_V (-1)^{l(|V_{G/A}|-1)} chi_A chi_{G/A}]^D,
    lam^A_v = lam_v - sum_{f not in A} B_fv y_f   (y_f = current of G/A -> insertion -d/dz_f).

Face classes: v_* in V_A (terms of sum_{a+b=n} Q_a Q_b), v_* not in V_A (QME insertions).
Negative controls: one face sign flipped; sign rule without (-1)^{C(H,2) l(n-l)}; without eps_A^{D+1};
without pi_V^D; without chi; without (-1)^{|A|+1}.  Rows (0,2), (1,2) are n = 0 only (trees, outside T <= 1).
Graphs whose pieces are not series-parallel are outside kernel_exact and are listed as skipped.
Run:  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/bv/check_quadratic.py
"""
import os
import random
import sys
import time
from fractions import Fraction as Fr

import sympy as sp
from sympy.polys.domains import QQ

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bvlib as bv
import htk
from htk import brute

_cache = {}


def to_sympy(v):
    if isinstance(v, Fr):
        return sp.Rational(v.numerator, v.denominator)
    if isinstance(v, htk.PiNumber):
        return sum((sp.Rational(c.numerator, c.denominator) * sp.pi ** k for k, c in v.c.items()), sp.Integer(0))
    return sp.sympify(v)


def tree_kernel(Gx, lam, powers):
    """single edge (n = 0): Omega = 1, K = prod (y^i)^p, y = B_{e,0} lam_0 (htk convention without chi)."""
    assert Gx.ne == 1 and Gx.nv == 2
    b = 1 if Gx.edges[0][0] == 0 else -1
    out = sp.Integer(1)
    for (e, i), p in powers.items():
        out *= (b * sp.sympify(lam[0][i])) ** p
    return out


def kernel(Gx, lam, T, powers):
    if Gx.ne - Gx.nv + 1 == 0:
        return sp.expand(tree_kernel(Gx, lam, powers))
    key = (Gx.nv, tuple(Gx.edges), None if lam is None else tuple(tuple(r) for r in lam), T,
           tuple(sorted(powers.items())))
    if key not in _cache:
        _cache[key] = to_sympy(htk.kernel_exact(Gx, lam, T=T, powers=dict(powers) or None, check=1))
    return _cache[key]


def vanishes(Gx, H, T, rng):
    """Omega_X = 0 at three random rational points (exact)."""
    for _ in range(3):
        t = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(Gx.ne)]
        lam = [[Fr(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(H)] for _ in range(Gx.nv - 1)]
        if brute.density(Gx, t, lam if H else None, T=T).coeff != 0:
            return False
    return True


def face_value(G, A, H, T, lam, ins, rng, stats):
    D = H + T
    F = bv.Face(G, A)
    Aset = set(F.A)
    ins_in = {(F.A.index(e), i): p for (e, i), p in ins.items() if e in Aset}
    ins_out = {(F.out.index(e), i): p for (e, i), p in ins.items() if e not in Aset}
    adm_in = bv.locally_admissible(F.GA.nv, F.GA.edges, D)
    adm_out = bv.locally_admissible(F.GO.nv, F.GO.edges, D)
    if not (adm_in and adm_out):
        stats["nonadm"] += 1
        z = (not adm_in and vanishes(F.GA, H, T, rng)) or (not adm_out and vanishes(F.GO, H, T, rng))
        if z:
            stats["nonadm_zero"] += 1
            return F, sp.Integer(0)
    X = [[sp.Symbol("x_%d_%d" % (v, i)) for i in range(H)] for v in range(F.GA.nv - 1)]
    Y = [[sp.Symbol("Y_%d_%d" % (j, i)) for i in range(H)] for j in range(len(F.out))]
    KA = kernel(F.GA, X if H else None, T, ins_in) if H else kernel(F.GA, None, T, ins_in)
    lamS = [[sp.Rational(x.numerator, x.denominator) for x in r] for r in lam]
    lamA = F.inner_sources(lamS, Y, H)
    sub = {X[v][i]: lamA[v][i] for v in range(F.GA.nv - 1) for i in range(H)}
    expr = sp.expand(KA.subs(sub, simultaneous=True)) if H else sp.expand(KA)
    lam_out = F.outer_sources(lam, H, Fr(0))
    ysyms = [s for row in Y for s in row]
    total = sp.Integer(0)
    if expr == 0:
        return F, total
    P = sp.Poly(expr, *ysyms) if ysyms else None
    terms = P.terms() if P is not None else [((), expr)]
    for mon, coeff in terms:
        pw = dict(ins_out)
        for k, p in enumerate(mon):
            if p:
                j, i = divmod(k, H)
                pw[(j, i)] = pw.get((j, i), 0) + p
        total += coeff * kernel(F.GO, lam_out if H else None, T, pw)
    return F, sp.expand(total)


VARIANTS = ["true", "no_binomH", "no_epsD1", "no_piV", "no_chi", "no_orient"]


def sign_variant(F, H, T, var):
    D = H + T
    l, n = F.ell, F.n
    o = F.eps * (-1) ** (len(F.A) + 1)
    binom = (-1) ** ((H * (H - 1) // 2) * l * (n - l))
    chi = bv.tree_chi(F.GA) * bv.tree_chi(F.GO)
    if var == "no_orient":
        o = F.eps
    if var == "no_chi":
        chi = 1
    if var == "no_binomH":
        binom = 1
    x = F.eps * F.piV * (-1) ** (l * (F.GO.nv - 1)) * chi
    if var == "no_epsD1":
        x = F.piV * (-1) ** (l * (F.GO.nv - 1)) * chi
        return binom * x ** D * (-1) ** (len(F.A) + 1)
    if var == "no_piV":
        x = F.eps * (-1) ** (l * (F.GO.nv - 1)) * chi
    return o * binom * x ** D


def run_graph(G, H, T, lam, ins, rng, stats):
    D = H + T
    vals = []
    for A in bv.faces(G, D):
        F, v = face_value(G, A, H, T, lam, ins, rng, stats)
        vals.append((F, v))
    sums = {var: sp.expand(sum((sign_variant(F, H, T, var) * v for F, v in vals), sp.Integer(0)))
            for var in VARIANTS}
    nz = [(F, v) for F, v in vals if v != 0]
    applicable = {}
    for var in VARIANTS[1:]:
        k = sum(1 for F, v in nz if sign_variant(F, H, T, var) != sign_variant(F, H, T, "true"))
        applicable[var] = "none" if k == 0 else ("all" if k == len(nz) else "proper")
    root_nz = sum(1 for F, v in nz if (G.nv - 1) in F.VA)
    flip = None
    if nz:
        F0, v0 = nz[0]
        flip = sp.expand(sums["true"] - 2 * sign_variant(F0, H, T, "true") * v0)
    return sums, applicable, len(vals), len(nz), root_nz, flip


def main():
    rng = random.Random(20261214)
    t0 = time.time()
    print("check_quadratic.py  (exact kernels: htk.kernel_exact; sum over saturated faces)")
    plan = [((1, 0), [0, 1, 2, 3]), ((2, 0), [0, 1, 2, 3]), ((3, 0), [0, 1, 2]), ((0, 1), [0, 2, 4]),
            ((1, 1), [0, 2]), ((2, 1), [0, 2]), ((0, 2), [0]), ((1, 2), [0])]
    keys = ["graphs", "evals", "pass", "nontriv", "faces", "nz_faces", "skipped"]
    G_tot = {k: 0 for k in keys}
    neg_tot = {v: [0, 0, 0] for v in VARIANTS[1:] + ["flip_one"]}
    for (H, T), ns in plan:
        D = H + T
        for n in ns:
            tn = time.time()
            stats = {"nonadm": 0, "nonadm_zero": 0}
            comps = bv.composites(D, n)
            row = {k: 0 for k in keys}
            row.update({"graphs": len(comps), "root_nz": 0, "qme_nz": 0})
            neg = {v: [0, 0, 0] for v in VARIANTS[1:] + ["flip_one"]}
            for (nv, E) in comps:
                G = bv.random_labelled(nv, E, rng)
                for rep in range(2):
                    lam = [[Fr(rng.randint(-6, 6), rng.randint(1, 3)) for _ in range(H)] for _ in range(G.nv - 1)]
                    ins = {}
                    if rep == 1 and H:
                        for _ in range(rng.randint(1, 2)):
                            key = (rng.randrange(G.ne), rng.randrange(H))
                            ins[key] = ins.get(key, 0) + 1
                    try:
                        sums, appl, nf, nnz, rnz, flip = run_graph(G, H, T, lam, ins, rng, stats)
                    except Exception as exc:      # kernel_exact needs series-parallel pieces
                        row["skipped"] += 1
                        print("  skipped", (H, T), n, G.edges, type(exc).__name__, str(exc)[:80])
                        continue
                    row["evals"] += 1
                    row["faces"] += nf
                    row["nz_faces"] += nnz
                    row["root_nz"] += rnz
                    row["qme_nz"] += nnz - rnz
                    row["pass"] += sums["true"] == 0
                    if sums["true"] != 0:
                        print("  FAIL", (H, T), n, G.edges, lam, ins, sums["true"])
                    if nnz >= 2:
                        row["nontriv"] += 1
                        for v in VARIANTS[1:]:
                            if appl[v] == "proper":
                                neg[v][0] += 1
                                neg[v][1] += sums[v] != 0
                            elif appl[v] == "all":
                                neg[v][2] += 1
                        neg["flip_one"][0] += 1
                        neg["flip_one"][1] += flip != 0
            print("(H,T)=(%d,%d) n=%d: graphs %d, evaluations %d, identity holds %d/%d, nontrivial (>=2 nonzero faces) %d, "
                  "skipped %d; faces %d, nonzero %d (Q_aQ_b-type %d, QME-type %d); non-admissible pieces %d (Omega=0: %d); %.1f s"
                  % (H, T, n, row["graphs"], row["evals"], row["pass"], row["evals"], row["nontriv"], row["skipped"],
                     row["faces"], row["nz_faces"], row["root_nz"], row["qme_nz"], stats["nonadm"], stats["nonadm_zero"],
                     time.time() - tn))
            print("      negative controls, fail / proper subset of nonzero faces flipped [global sign flips]: " +
                  ", ".join("%s %d/%d [%d]" % (v, neg[v][1], neg[v][0], neg[v][2]) for v in neg))
            for k in G_tot:
                G_tot[k] += row[k]
            for v in neg:
                for k in range(3):
                    neg_tot[v][k] += neg[v][k]
    print("total: graphs %d, evaluations %d, identity holds %d/%d, nontrivial %d, skipped %d, faces %d (nonzero %d)"
          % (G_tot["graphs"], G_tot["evals"], G_tot["pass"], G_tot["evals"], G_tot["nontriv"], G_tot["skipped"],
             G_tot["faces"], G_tot["nz_faces"]))
    print("negative controls total, fail / proper subset flipped [global sign flips]: " +
          ", ".join("%s %d/%d [%d]" % (v, neg_tot[v][1], neg_tot[v][0], neg_tot[v][2]) for v in neg_tot))
    print("a structural variant that flips a proper subset S of the nonzero faces passes iff sum_{A in S} s_A F_A = 0 "
          "(sub-cancellation); flip_one flips exactly one nonzero face")
    print("kernel calls cached %d; runtime %.1f s" % (len(_cache), time.time() - t0))


if __name__ == "__main__":
    main()
