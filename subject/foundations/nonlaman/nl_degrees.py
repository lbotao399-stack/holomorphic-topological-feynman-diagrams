r"""Task 1: degree identities (P1), (P2) by exact forms.

(P1) k vertices fixed (V_f = F in every direction), V_int = |V|-k integrated with plane waves e^{lam z}, e^{2i kappa u}:
     Omega^pos = int_{X_b} prod_e P_e e^{src} on R^I_{>0} x Conf_k, total degree D|I| - D V_int;
     top-dt component (deg_dt = |I|) has deg_dX = e := (D-1)|I| - D V_int = D(k-1) - 1 - delta.
     Checked: every nonzero monomial has deg_dt + deg_dX = D|I| - D V_int; iota_{xi^a} Omega^pos = 0
     (xi^a = translation of the fixed points in direction a); hence deg_dX <= D(k-1); top-dt present => 0 <= e <= D(k-1).
(P2) k = 1, X_f = 0, kappa = 0 (basic bulk form Omega_Gamma up to varsigma^ext): degree Dn = |I| - 1 - delta, iota_E = 0.
Exact rationals at two random points per case; c_real = 1/2 (closed convention; nonvanishing is c-independent).
Usage: python3 nl_degrees.py  -> nl_degrees.log, nl_degrees.jsonl
"""
import json
import os
import random
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from nl_common import (simple_graphs, multigraphs, subsets_mod_aut, deficit, closed_form, bidegree_split,  # noqa: E402
                       contract, euler_contract, single_key, assign_bits)

TYPES = [(0, 1), (1, 0), (1, 1), (2, 0)]


def rq(rng):
    return Fr(rng.randint(1, 13), rng.randint(1, 11)) * rng.choice((1, -1))


def make_dirs(nv, F, H, T, rng, zero_fixed=False, kappa=True):
    dirs = []
    for _ in range(H):
        dirs.append(dict(kind="hol", fixed={v: ((Fr(0), Fr(0)) if zero_fixed else (rq(rng), rq(rng))) for v in F},
                         source={v: rq(rng) for v in range(nv) if v not in F}))
    for _ in range(T):
        dirs.append(dict(kind="real", fixed={v: (Fr(0) if zero_fixed else rq(rng)) for v in F},
                         source={v: (rq(rng) if kappa else Fr(0)) for v in range(nv) if v not in F}))
    return dirs


def p1_case(nv, edges, F, H, T, rng, npts=2):
    N, D, k = len(edges), H + T, len(F)
    Vint = nv - k
    delta = deficit(D, nv, N)
    e = D * (k - 1) - 1 - delta
    bid, horiz_bad, tot_bad = {}, 0, 0
    for _ in range(npts):
        t = [abs(rq(rng)) for _ in range(N)]
        dirs = make_dirs(nv, F, H, T, rng)
        tot, _ = closed_form(nv, edges, t, dirs)
        key, form = single_key(tot)
        if not form:
            continue
        for bd, c in bidegree_split(form, N).items():
            bid[bd] = max(bid.get(bd, 0), c)
            if bd[0] + bd[1] != D * N - D * Vint:
                tot_bad += 1
        bits = assign_bits(nv, N, dirs)
        for b in bits:
            if contract(form, list(b.values())):
                horiz_bad += 1
    top = sorted(bd[1] for bd in bid if bd[0] == N)
    return dict(nv=nv, N=N, edges=edges, F=F, H=H, T=T, k=k, Vint=Vint, delta=delta, e=e,
                bideg=sorted([list(b) + [c] for b, c in bid.items()]), top_dX=top,
                tot_bad=tot_bad, horiz_bad=horiz_bad)


def p2_case(nv, edges, H, T, rng, npts=2):
    N, D = len(edges), H + T
    n = N - nv + 1
    delta = deficit(D, nv, N)
    degs, basic_bad = set(), 0
    for _ in range(npts):
        t = [abs(rq(rng)) for _ in range(N)]
        dirs = make_dirs(nv, [nv - 1], H, T, rng, zero_fixed=True, kappa=False)
        tot, _ = closed_form(nv, edges, t, dirs)
        key, form = single_key(tot)
        form = {m: v for m, v in form.items() if not (m >> N)}  # dX_f = 0
        for m in form:
            degs.add(bin(m).count("1"))
        if euler_contract(form, t, N):
            basic_bad += 1
    return dict(nv=nv, N=N, edges=edges, H=H, T=T, n=n, delta=delta, Dn=D * n, degs=sorted(degs), basic_bad=basic_bad)


def main():
    rng = random.Random(20261214)
    graphs = [("simple", g) for g in simple_graphs(5)]
    graphs += [("multi", g) for g in multigraphs(2, 6, 6)]
    graphs += [("multi", g) for g in multigraphs(3, 4, 6)]
    graphs += [("multi", g) for g in multigraphs(4, 2, 7)]
    t0 = time.time()
    out = open(os.path.join(HERE, "nl_degrees.jsonl"), "w")
    summ, summ2 = {}, {}
    ncase = 0
    for kind, (nv, edges) in graphs:
        for H, T in TYPES:
            D = H + T
            r2 = p2_case(nv, edges, H, T, rng)
            r2["kind"] = kind
            out.write(json.dumps(dict(P=2, **r2)) + "\n")
            s = summ2.setdefault((H, T, r2["delta"]), [0, 0, 0, 0])
            s[0] += 1
            s[1] += bool(r2["degs"])
            s[2] += r2["degs"] not in ([], [D * r2["n"]])
            s[3] += r2["basic_bad"]
            for k in range(1, nv + 1):
                for F in subsets_mod_aut(nv, edges, k):
                    r = p1_case(nv, edges, F, H, T, rng)
                    r["kind"] = kind
                    out.write(json.dumps(dict(P=1, **r)) + "\n")
                    ncase += 1
                    s = summ.setdefault((H, T, k, r["delta"]), [0, 0, 0, 0, 0, set()])
                    s[0] += 1
                    s[1] += bool(r["top_dX"])
                    s[2] += any(x != r["e"] for x in r["top_dX"])
                    s[3] += r["tot_bad"] + r["horiz_bad"]
                    s[4] += bool(r["top_dX"]) and not (0 <= r["e"] <= D * (k - 1))
                    for b in r["bideg"]:
                        s[5].add(b[1])
        out.flush()
    out.close()
    lines = ["# nl_degrees: %d graphs, %d (P1) cases, %.1f s" % (len(graphs), ncase, time.time() - t0),
             "# (P1) columns: H T k delta e | cases | top-dt nonzero | top-dt deg_dX != e | total-degree or horizontality"
             " violations | top-dt nonzero with e outside [0, D(k-1)] | dX degrees seen (all components)"]
    for key in sorted(summ):
        H, T, k, d = key
        s = summ[key]
        e = (H + T) * (k - 1) - 1 - d
        lines.append("P1 %d %d %d %+d %+d | %4d | %4d | %d | %d | %d | %s" % (H, T, k, d, e, s[0], s[1], s[2], s[3], s[4],
                                                                       sorted(s[5])))
    lines.append("# (P2) columns: H T delta | graphs | Omega nonzero | degree != Dn | iota_E != 0")
    for key in sorted(summ2):
        s = summ2[key]
        lines.append("P2 %d %d %+d | %4d | %4d | %d | %d" % (key + tuple(s)))
    bad1 = sum(s[2] + s[3] + s[4] for s in summ.values())
    bad2 = sum(s[2] + s[3] for s in summ2.values())
    neg2 = sum(s[1] for k_, s in summ2.items() if k_[2] < 0)
    lines.append("# violations: P1 %d, P2 %d; P2 nonzero with delta<0: %d" % (bad1, bad2, neg2))
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(HERE, "nl_degrees.log"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
