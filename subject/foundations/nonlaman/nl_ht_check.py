r"""Checks of the symbolic (1,1) position integrand nl_ht.omega_pos.

(a) = mixed.py (formula_mixed, c = 1, then direction rescaling dt -> c dt, nl_common.closed_form) at random rational
    points: U_a, exponent and every monomial, all graphs of nl_ht_graphs, modes both/uline/zplane/bulk.
(b) closedness d Omega^pos = 0, d = sum_e dt_e d/dt_e + dzb d/dzb + du d/du  (z a parameter), c = 1/2;
    control c = 1: not closed.
(c) horizontality iota_{E'} Omega^pos = 0, E' = sum_e 2 t_e d/dt_e + 2 zb d/dzb + u d/du  (c = 1/2);
    control c = 1: fails.
Points: 40-digit mpmath values of sympy expressions; threshold 1e-25 relative.
"""
import os
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from nl_common import closed_form, single_key  # noqa: E402
from nl_ht_graphs import GRAPHS, build, z, zb, u  # noqa: E402

mp.mp.dps = 40


def rq(rng, pos=False):
    x = Fr(rng.randint(1, 9), rng.randint(1, 9))
    return x if pos else x * rng.choice((1, -1))


def vs_mixed(B, rng):
    nv, edges, N, t, lam, la = B["nv"], B["edges"], B["N"], B["t"], B["lam"], B["la"]
    spec = B["spec"]
    tv = [rq(rng, True) for _ in range(N)]
    zv, zbv, uv = rq(rng), rq(rng), rq(rng)
    lv = {v: rq(rng) for v in lam}
    lav = rq(rng)
    dirs = []
    for kind, F, X, src, db in spec:
        fx = {}
        for v in F:
            if kind == "hol":
                fx[v] = (Fr(0), Fr(0)) if X[v] == (0, 0) else (zv, zbv)
            else:
                fx[v] = Fr(0) if X[v] == 0 else uv
        s = {}
        for v in range(nv):
            if v in F:
                continue
            if kind == "hol":
                s[v] = lav if v == 0 else lv[v]
            else:
                s[v] = Fr(0)
        dirs.append(dict(kind=kind, fixed=fx, source=s))
    tot, _ = closed_form(nv, edges, tv, dirs)
    key, form = single_key(tot)
    if key is None:
        return not B["form"]          # both identically zero
    # bit map: mixed bits N.. per direction over sorted fixed sets; keep only vertex 0
    bitmap, b = {}, N
    mine = {}
    for a, (kind, F, X, src, db) in enumerate(spec):
        for v in sorted(F):
            bitmap[b] = db.get(v)
            b += 1
    conv = {}
    for m, c in form.items():
        if not c:
            continue
        keep, newm, ok = m & ((1 << N) - 1), 0, True
        for bb, tgt in bitmap.items():
            if m >> bb & 1:
                if tgt is None:
                    ok = False
                    break
                newm |= 1 << tgt
        if ok:
            conv[keep | newm] = c
    subs = {**{t[e]: sp.Rational(tv[e].numerator, tv[e].denominator) for e in range(N)},
            z: sp.Rational(zv.numerator, zv.denominator), zb: sp.Rational(zbv.numerator, zbv.denominator),
            u: sp.Rational(uv.numerator, uv.denominator), la: sp.Rational(lav.numerator, lav.denominator),
            **{lam[v]: sp.Rational(lv[v].numerator, lv[v].denominator) for v in lam}}
    ok = True
    Us, expo = key
    for (kind, *_), d, Um in zip(spec, B["ds"], Us):
        ok &= sp.Rational(Um.numerator, Um.denominator) == sp.simplify(d["U"].subs(subs))
    ex = sp.simplify(B["expo"].subs(subs))
    ok &= (ex == sp.Rational(expo.re.numerator, expo.re.denominator)) and expo.im == 0
    vsgn = B["pref"]
    for d, (kind, *_) in zip(B["ds"], spec):
        vsgn = vsgn * d["U"] ** (1 if kind == "hol" else sp.Rational(1, 2))
    vsgn = sp.simplify(vsgn)
    mine = {m: sp.simplify(vsgn * c.subs(subs)) for m, c in B["form"].items()}
    mine = {m: c for m, c in mine.items() if c != 0}
    conv = {m: sp.Rational(c.re.numerator, c.re.denominator) for m, c in conv.items() if c.im == 0 and c.re != 0}
    ok &= mine == conv
    return ok


def num(expr, subs):
    return mp.mpf(sp.N(expr.subs(subs), 45)) if expr != 0 else mp.mpf(0)


def dform(B, subs_pt):
    """d(pref e^expo form) / (pref e^expo), evaluated: coefficients of the 3-forms etc."""
    N, t = B["N"], B["t"]
    var = {e: t[e] for e in range(N)}
    var[N] = zb
    var[N + 1] = u
    lp = sp.log(B["pref"]) + B["expo"]
    out = {}
    for m, c in B["form"].items():
        for bit, x in var.items():
            if m >> bit & 1:
                continue
            dc = sp.diff(c, x) + sp.diff(lp, x) * c
            # d x ^ (monomial m): sign of moving bit into m
            s = -1 if bin(m & ((1 << bit) - 1)).count("1") & 1 else 1
            k = m | (1 << bit)
            out[k] = out.get(k, 0) + s * dc
    vals = {k: num(sp.together(v), subs_pt) for k, v in out.items()}
    scale = max([abs(num(c, subs_pt)) for c in B["form"].values()] + [mp.mpf(1)])
    return max([abs(v) for v in vals.values()] + [mp.mpf(0)]) / scale


def euler_contr(B, subs_pt):
    N, t = B["N"], B["t"]
    var = {e: 2 * t[e] for e in range(N)}
    var[N] = 2 * zb
    var[N + 1] = u
    out = {}
    for m, c in B["form"].items():
        for bit, x in var.items():
            if m >> bit & 1:
                s = -1 if bin(m & ((1 << bit) - 1)).count("1") & 1 else 1
                k = m & ~(1 << bit)
                out[k] = out.get(k, 0) + s * x * c
    vals = [abs(num(sp.together(v), subs_pt)) for v in out.values()]
    scale = max([abs(num(c, subs_pt)) for c in B["form"].values()] + [mp.mpf(1)])
    return max(vals + [mp.mpf(0)]) / scale


def main():
    rng = random.Random(3)
    lines = []
    names = list(GRAPHS)
    na = nt = 0
    for name in names:
        for mode in ("both", "uline", "zplane", "bulk"):
            B = build(name, mode)
            ok = all(vs_mixed(B, rng) for _ in range(2))
            na += ok
            nt += 1
            if not ok:
                lines.append("(a) MISMATCH %s %s" % (name, mode))
    lines.append("(a) nl_ht.omega_pos = mixed.py (c-rescaled), exact, 2 points each: %d/%d (graph, mode)" % (na, nt))
    for name in ("edge", "path", "triangle", "paw_t1p", "C4_opp", "diamond_22"):
        for mode in ("both", "uline", "zplane"):
            res = {}
            for c in (sp.Rational(1, 2), sp.Integer(1)):
                B = build(name, mode, c)
                pt = {**{x: sp.Rational(rng.randint(1, 9), rng.randint(1, 9)) for x in B["t"]},
                      z: sp.Rational(rng.randint(-9, 9), 7), zb: sp.Rational(rng.randint(-9, 9), 5),
                      u: sp.Rational(rng.randint(-9, 9), 3), B["la"]: sp.Rational(2, 3),
                      **{v: sp.Rational(rng.randint(-5, 5), 3) for v in B["lam"].values()}}
                res[c] = (dform(B, pt), euler_contr(B, pt) if mode == "both" else None)
            lines.append("(b,c) %-10s %-6s  |dOmega| c=1/2: %.1e  c=1: %.1e   |iota_E' Omega| c=1/2: %s  c=1: %s" % (
                name, mode, res[sp.Rational(1, 2)][0], res[sp.Integer(1)][0],
                "-" if res[sp.Rational(1, 2)][1] is None else "%.1e" % res[sp.Rational(1, 2)][1],
                "-" if res[sp.Integer(1)][1] is None else "%.1e" % res[sp.Integer(1)][1]))
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(HERE, "nl_ht_check.log"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
