r"""Task 3(a): (1,1), k = 2, delta = 0.  lambda-bracket of the position amplitude vs the Schwinger kernel.

A_Gamma(x) = int_{R^N_{>0}} Omega^pos_{(N,1)}  (1-form f1 dzb + f2 du on R^3 \ 0),
L_Gamma(la, lam) = int_{S^2} dz e^{la z} ^ A_Gamma   (outward orientation; degree n = |V| - 2 part in (la, lam)),
K^pos_Gamma(la, lam) = int_{RP^{N-1}} Omega^bulk  (vertex a integrated with e^{la z}, root at 0) = varsigma^ext K_Gamma.
Reduction (nl_ht_int): L_Gamma = int_Delta Ldens(s) d sigma,
    Ldens(s) = sum_{terms} lam-monomial la^k/k! M * Gamma(p) c(s) S(s)^{-p},  p = w + a + b/2,
    M = -2i m(cz + k, a, b + 1) (dzb terms), M = i m(cz + 1 + k, a, b) (du terms),  m(c,a,b) = int_{S^2} z^c zb^a u^b dA.
c_real = 1/2 here, htk uses c = 1: D = 2^{-n} varsigma^ext D_htk (real Pfaffian carries n factors dt).
Claim tested pointwise on Delta (exact sympy at rational s, every lambda monomial):
    Ldens(s) = -2 i pi^{3/2} D(s)        (D: bulk density, nl_ht_int.bulk_density)
hence L_Gamma = -2 i pi^{3/2} K^pos_Gamma.  K^pos vs htk.kernel_exact: K^pos = varsigma^ext K_Gamma (pointwise density check
against htk.brute.density at the same t), and the values of K_Gamma from htk.
Controls: orientation of S^2 reversed (factor -1), c = 1 in the real direction.
"""
import os
import random
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from nl_ht_graphs import build, GRAPHS  # noqa: E402
from nl_ht_int import position_terms, bulk_density, s2_moment  # noqa: E402

la = sp.Symbol("la")
NAMES = ["edge", "triangle", "diamond_22", "diamond_33", "diamond_32"]
_MOM = {}


def mom(c, a, b):
    if (c, a, b) not in _MOM:
        _MOM[(c, a, b)] = s2_moment(c, a, b)
    return _MOM[(c, a, b)]


def ldens(Bb, n, c_sign=1):
    N = Bb["N"]
    lamvars = list(Bb["lam"].values())
    tot = sp.Integer(0)
    for j in range(0, n + 1):
        k = n - j
        for bits, w, kind in (([N], sp.Integer(1), 1), ([N + 1], sp.Rational(1, 2), 2)):
            terms, S = position_terms(Bb, bits, w, j, lamvars)
            for lm, a, b, cz, coef in terms:
                p = w + a + sp.Rational(b, 2)
                M = -2 * sp.I * mom(cz + k, a, b + 1) if kind == 1 else sp.I * mom(cz + 1 + k, a, b)
                if M == 0:
                    continue
                tot += c_sign * lm * la ** k / sp.factorial(k) * M * sp.gamma(p) * coef * S ** (-p)
    return sp.expand(tot)


def htk_density(name, tv, lamv):
    sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "code"))
    import htk
    from htk import brute
    nv, edges = GRAPHS[name]
    G = htk.Graph(nv, edges)
    from fractions import Fraction as Fr
    t = [Fr(int(x.p), int(x.q)) for x in tv]
    lam = [[Fr(int(sp.Rational(lamv[i]).p), int(sp.Rational(lamv[i]).q))] for i in range(nv - 1)]
    d = brute.density(G, t, lam, T=1)
    return d


def main():
    rng = random.Random(11)
    lines = []
    sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "code"))
    import htk
    from htk import brute
    from fractions import Fraction as Fr
    for name in NAMES:
        nv, edges = GRAPHS[name]
        N = len(edges)
        n = N - nv + 1
        okL, okK, tried = 0, 0, 0
        sgn_prev = 1
        ctrl = [0, 0]
        for trial in range(3):
            tv = [sp.Rational(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(N)]
            tot = sum(tv)
            tv = [x / tot for x in tv]
            Bb = build(name, "both", tvals=tv)
            Bk = build(name, "bulk", tvals=tv)
            L = ldens(Bb, n)
            D = sp.expand(bulk_density(Bk).subs(Bk["la"], la))
            diff = sp.simplify(sp.expand(L + 2 * sp.I * sp.pi ** sp.Rational(3, 2) * D))
            okL += diff == 0
            tried += 1
            # controls
            Bc = build(name, "both", c=sp.Integer(1), tvals=tv)
            Lc = ldens(Bc, n)
            ctrl[0] += sp.simplify(sp.expand(Lc + 2 * sp.I * sp.pi ** sp.Rational(3, 2) * D)) != 0 or D == 0
            ctrl[1] += sp.simplify(sp.expand(-L + 2 * sp.I * sp.pi ** sp.Rational(3, 2) * D)) != 0 or D == 0
            # varsigma^ext: D vs htk brute density at numeric sources
            lamv = [sp.Rational(rng.randint(1, 5) * rng.choice((1, -1)), 3) for _ in range(nv - 1)]
            subsl = {la: lamv[0], **{Bk["lam"][v]: lamv[v] for v in Bk["lam"]}}
            Dnum = sp.nsimplify(sp.simplify(D.subs(subsl)))
            G = htk.Graph(nv, edges)
            dens = brute.density(G, [Fr(int(x.p), int(x.q)) for x in tv],
                                 [[Fr(int(sp.Rational(l).p), int(sp.Rational(l).q))] for l in lamv], T=1)
            hval = dens.coeff * sp.sqrt(sp.Rational(dens.radicand.numerator, dens.radicand.denominator)) ** (-1) \
                if dens.radicand != 1 else dens.coeff
            hval = sp.Rational(hval.numerator, hval.denominator) if hasattr(hval, "numerator") else hval
            ratio = sp.simplify(Dnum / hval / sp.Rational(1, 2) ** n) if hval != 0 else (0 if Dnum == 0 else None)
            okK += ratio in (1, -1, 0)
            sgn = ratio if ratio != 0 else sgn_prev
            sgn_prev = sgn
        lams = [la] + [sp.Symbol("l%d" % v) for v in range(1, nv - 1)]
        K = htk.kernel_exact(htk.Graph(nv, edges), [[x] for x in lams], T=1)
        lines.append("%-10s n=%d  Ldens = -2i pi^{3/2} D pointwise: %d/%d   D = 2^{-n} varsigma^ext D_htk, varsigma^ext = %s (%d/%d)   K_Gamma(htk) = %s"
                     "   =>  L_Gamma = %s   controls fail: c=1 %d/3, S^2 orientation %d/3"
                     % (name, n, okL, tried, sgn, okK, tried, sp.factor(K),
                        sp.factor(-2 * sp.I * sp.pi ** sp.Rational(3, 2) * sp.Rational(1, 2) ** n * sgn * K), ctrl[0], ctrl[1]))
        print(lines[-1], flush=True)
    open(os.path.join(HERE, "nl_dict0.log"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
