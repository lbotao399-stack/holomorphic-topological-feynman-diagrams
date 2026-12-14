"""[chk] Step 3: face factorization  Omega_G|_{F_A} = sigma_A Omega_A ^ Omega_{G/A}, exact.

t_e = d s_e (e in A), t_f fixed (f not in A); restriction to the slice d = const multiplies a dt_A-leg by d.
For every component dt_{S_in} ^ dt_{S_out} (|S_in| = |A|-1, |S_out| = N-|A|-1):
    T = 0:  lim_{d->0} d^{|A|-1} W_G = sigma_A W_A W_{G/A}
    T = 1:  U_G = d^l (U_A U_{G/A} + O(d)),  lim d^{|A|-1-l/2} W_G = sigma_A W_A W_{G/A}  (l even), -> 0 (l odd)
W_A at times s with sources lam^A_v = lam_v - sum_{f not in A} B_fv y^{G/A}_f;  W_{G/A} at t_out.
sigma_A predicted:  (-1)^{C(H,2) l (n-l)} [eps_A pi_V (-1)^{l(|V_{G/A}|-1)} chi_A chi_{G/A}]^D,
chi_X = sign det B_X^T if X is a tree (htk: Omega_tree = 1), chi_X = 1 otherwise (det(B^T;C) > 0).
Also: non-saturated connected vertex-induced A, disconnected A, non-induced A  ->  limit 0.
Run:  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/bv/check_faces.py
"""
import itertools
import os
import random
import sys
import time
from fractions import Fraction as Fr

import sympy as sp
from sympy.polys.domains import QQ

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bvlib as bv

DS = sp.Symbol("d")
KD = QQ.frac_field(DS)


def q(x):
    return QQ(x.numerator, x.denominator)


def slice_form(G, A, s, tout, lam, H, T):
    Aset = set(A)
    t, k, j = [], 0, 0
    for e in range(G.ne):
        if e in Aset:
            t.append(bv.kc(KD, s[k]) * KD.from_sympy(DS))
            k += 1
        else:
            t.append(bv.kc(KD, tout[j]))
            j += 1
    lamK = [[bv.kc(KD, x) for x in r] for r in lam]
    return bv.omega(G, t, lamK, H, T, KD)


def limit_component(c, U, ellA, nA, T):
    """lim of d^{|A|-1} c (T=0) or d^{|A|-1-l/2} c (T=1, l even); returns (finite, value)."""
    shift = nA - 1
    if T == 1:
        if ellA % 2:
            o, _ = bv.order_and_lead(c, KD)
            return (o is None or 2 * (o + shift) > ellA), QQ(0)   # limit 0 iff d^{|A|-1} c = o(d^{l/2})
        shift -= ellA // 2
    o, lead = bv.order_and_lead(c, KD)
    if o is None or o + shift > 0:
        return True, QQ(0)
    if o + shift < 0:
        return False, None
    return True, lead


def check_face(G, A, H, T, rng, expect_formula=True):
    """returns dict(status, sigma_emp, sigma_pred, ncomp)."""
    D = H + T
    F = bv.Face(G, A)
    nA = len(F.A)
    s = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in F.A]
    tout = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in F.out]
    lam = [[Fr(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(H)] for _ in range(G.nv - 1)]
    WG, UG, _ = slice_form(G, F.A, s, tout, lam, H, T)
    # outer and inner forms at the face point
    lam_out = F.outer_sources([[q(x) for x in r] for r in lam], H, QQ(0))
    WO, UO, yO = bv.omega(F.GO, [q(x) for x in tout], lam_out, H, T, QQ)
    lamA = F.inner_sources([[q(x) for x in r] for r in lam], yO, H)
    WA, UA, _ = bv.omega(F.GA, [q(x) for x in s], lamA, H, T, QQ)
    res = {"sat": nA == D * F.ell + 1, "ell": F.ell}
    if T == 1:
        o, lead = bv.order_and_lead(UG, KD)
        res["U_factor"] = (o == F.ell and lead == UA * UO)
    ratios, bad, ncomp = set(), 0, 0
    for Sin in itertools.combinations(range(nA), nA - 1):
        for Sout in itertools.combinations(range(len(F.out)), len(F.out) - 1):
            mi = sum(1 << F.A[i] for i in Sin)
            mo = sum(1 << F.out[i] for i in Sout)
            c = WG.get(mi | mo, KD.zero)
            fin, lim = limit_component(c, UG, F.ell, nA, T)
            pa = WA.get(sum(1 << i for i in Sin), QQ(0))
            po = WO.get(sum(1 << i for i in Sout), QQ(0))
            pred = bv.sign_merge(mi, mo) * pa * po
            ncomp += 1
            if not fin:
                bad += 1
                continue
            if pred == 0:
                if lim != 0:
                    bad += 1
            elif lim == 0:
                bad += 1
            else:
                ratios.add(lim / pred)
    sig_pred = F.sigma_pred(H, T)
    if bad:
        res["status"] = "FAIL"
    elif not ratios:
        res["status"] = "zero"
    elif len(ratios) == 1 and abs(next(iter(ratios))) == 1:
        res["sigma_emp"] = int(next(iter(ratios)))
        res["status"] = "ok" if res["sigma_emp"] == sig_pred else "SIGN"
    else:
        res["status"] = "FAIL"
    res["sigma_pred"] = sig_pred
    res["ncomp"] = ncomp
    return res


def check_bad_subset(G, A, H, T, rng):
    """disconnected or non-vertex-induced A: every face component must tend to 0."""
    Aset = set(A)
    out = [e for e in range(G.ne) if e not in Aset]
    s = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in A]
    tout = [Fr(rng.randint(1, 9), rng.randint(1, 4)) for _ in out]
    lam = [[Fr(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(H)] for _ in range(G.nv - 1)]
    WG, UG, _ = slice_form(G, sorted(A), s, tout, lam, H, T)
    oU, _ = bv.order_and_lead(UG, KD)
    for Sin in itertools.combinations(sorted(A), len(A) - 1):
        for Sout in itertools.combinations(out, len(out) - 1):
            c = WG.get(sum(1 << e for e in Sin) | sum(1 << e for e in Sout), KD.zero)
            o, _ = bv.order_and_lead(c, KD)
            if o is None:
                continue
            # Omega = U^{-T/2} W: exponent of d is o + |A|-1 - T*oU/2
            if 2 * (o + len(A) - 1) - T * oU <= 0:
                return False
    return True


def main():
    rng = random.Random(7)
    t0 = time.time()
    print("check_faces.py  (exact limits in Q(d))")
    grand = {}
    for (H, T) in [(1, 0), (2, 0), (3, 0), (0, 1), (1, 1), (2, 1)]:
        D = H + T
        stat = {"ok": 0, "zero": 0, "SIGN": 0, "FAIL": 0, "Ufac": 0, "Ufac_n": 0, "comps": 0,
                "nonsat_zero": 0, "nonsat": 0, "bad_zero": 0, "bad": 0, "sig+": 0, "sig-": 0}
        for n in ([1, 2] if T == 0 else [2]):
            comps = bv.composites(D, n)
            pick = list(comps) if len(comps) <= 8 else rng.sample(comps, 8)
            for (nv, E) in pick:
                G = bv.random_labelled(nv, E, rng)
                for A in bv.faces(G, D, saturated_only=False):
                    F = bv.Face(G, A)
                    if not F.vertex_induced:
                        continue
                    r = check_face(G, A, H, T, rng)
                    stat["comps"] += r["ncomp"]
                    if "U_factor" in r:
                        stat["Ufac_n"] += 1
                        stat["Ufac"] += r["U_factor"]
                    if r["sat"]:
                        stat[r["status"]] += 1
                        if r["status"] == "ok":
                            stat["sig+" if r["sigma_emp"] > 0 else "sig-"] += 1
                    else:
                        stat["nonsat"] += 1
                        stat["nonsat_zero"] += r["status"] == "zero"
                # disconnected / non-induced subsets
                cnt = 0
                for k in range(2, G.ne - 1):
                    for A in itertools.combinations(range(G.ne), k):
                        Vs = {v for e in A for v in G.edges[e]}
                        induced = all(e in A for e, (a, b) in enumerate(G.edges) if a in Vs and b in Vs)
                        conn = bv.components(Vs, [G.edges[e] for e in A]) == 1
                        if (not induced or not conn) and cnt < 6 and rng.random() < 0.3:
                            cnt += 1
                            stat["bad"] += 1
                            stat["bad_zero"] += check_bad_subset(G, list(A), H, T, rng)
        grand[(H, T)] = stat
        print("(H,T)=(%d,%d): saturated faces ok %d (sigma +%d/-%d), zero %d, sign-mismatch %d, FAIL %d; "
              "components %d; non-saturated faces -> 0: %d/%d; disconnected/non-induced -> 0: %d/%d%s"
              % (H, T, stat["ok"], stat["sig+"], stat["sig-"], stat["zero"], stat["SIGN"], stat["FAIL"],
                 stat["comps"], stat["nonsat_zero"], stat["nonsat"], stat["bad_zero"], stat["bad"],
                 ("; U_G = d^l U_A U_{G/A} + O(d^{l+1}): %d/%d" % (stat["Ufac"], stat["Ufac_n"])) if T else ""))
    tot = {k: sum(s[k] for s in grand.values()) for k in next(iter(grand.values()))}
    print("total: saturated ok %d, sign-mismatch %d, FAIL %d, zero %d; non-saturated -> 0 %d/%d; bad subsets -> 0 %d/%d"
          % (tot["ok"], tot["SIGN"], tot["FAIL"], tot["zero"], tot["nonsat_zero"], tot["nonsat"], tot["bad_zero"], tot["bad"]))
    print("runtime %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
