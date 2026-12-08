"""Two-loop d_2 = [Q2hat] on H(Q_0(k)) at nonzero classical level (af not a grading; sectors (flav, Rw)).
CS vertices do not enter Q2hat (3dN2-supercharge REPORT sec. 2.2); {Q_0(k), Q2hat} = 0 is re-checked here
on every basis monomial (exact).  rank d_2^R = rank [[M_R, 0], [Q2hat_R, M_R]] - 2 rank M_R, M_R = Q_0(k): C^R -> C^{R+1}.
Usage: python3 d2level.py THEORY JW LEVEL [--primes ..] [--kernel-order 4] [--weyl]
LEVEL: kappa (U(1)) or s1,s2 (GL(2))."""
import argparse, json, time
from fractions import Fraction as Fr
import ilevel as IL


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("theory"); ap.add_argument("Jw", type=int); ap.add_argument("level")
    ap.add_argument("--primes", default="0,%d" % IL.P1)
    ap.add_argument("--kernel-order", type=int, default=4)
    ap.add_argument("--no-check", action="store_true")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    t0 = time.time()
    th, gw = IL.make(a.theory)
    A = IL.Alg(th, a.Jw, gw)
    ops = IL.Ops(A, IL.load_K(a.kernel_order))
    primes = [int(x) for x in a.primes.split(",")]
    if a.theory.startswith("U1_"):
        form = {(0, 0): Fr(a.level)}
    else:
        s1, s2 = [Fr(x) for x in a.level.split(",")]
        form = IL.gl2_form(s1, s2)
    G = th.G
    def qk_letter(x):
        L = A.letters[x]
        out = list(ops.q0_letter(x))
        if L[0] == "B":
            for b in range(G):
                v = form.get((L[1], b), 0)
                if v and ("c", b, L[2] + 1) in A.ix:
                    out.append(((A.ix[("c", b, L[2] + 1)],), Fr(v)))
        return out
    qk = lambda m: ops.derivation(m, qk_letter)
    secs = IL.enumerate_sectors(A)
    byfR = {}
    for (f, R, af), b in secs.items():
        byfR.setdefault((f, R), []).extend(b)
    byfR = {k: sorted(v) for k, v in byfR.items()}
    idx = {k: {m: i for i, m in enumerate(b)} for k, b in byfR.items()}
    def lin(op, P):
        out = {}
        for m, c in P.items():
            for u, d in op(m).items():
                v = out.get(u, 0) + c * d
                if v: out[u] = v
                else: out.pop(u, None)
        return out
    fails = 0
    if not a.no_check:
        for k, b in byfR.items():
            for m in b:
                s = lin(qk, ops.q2(m))
                for u, c in lin(ops.q2, qk(m)).items():
                    v = s.get(u, 0) + c
                    if v: s[u] = v
                    else: s.pop(u, None)
                fails += bool(s)
                sq = lin(qk, qk(m))
                fails += bool(sq)
    print(th.name, "Jw", a.Jw, "level", a.level, "monomials", sum(map(len, byfR.values())),
          "{Q0(k),Q2}=0 and Q0(k)^2=0 failures", fails if not a.no_check else "skipped", flush=True)
    res = {"theory": a.theory, "Jw": a.Jw, "level": a.level, "primes": primes, "check_failures": fails, "sectors": {}}
    flavs = sorted({f for f, R in byfR})
    for f in flavs:
        Rs = sorted(R for g, R in byfR if g == f)
        M, rk = {}, {}
        for R in Rs:
            M[R] = IL.columns(byfR[(f, R)], idx.get((f, R + 4), {}), qk)
            rk[R] = [IL.rank_blocks([(0, 0, M[R])], len(byfR.get((f, R + 4), [])), len(byfR[(f, R)]), p) for p in primes]
            assert len(set(rk[R])) == 1
        H = {R: len(byfR[(f, R)]) - rk[R][0] - rk.get(R - 4, [0])[0] for R in Rs}
        d2 = {}
        for R in Rs:
            if not H.get(R) or not H.get(R + 4):
                continue
            n, t = len(byfR[(f, R)]), len(byfR[(f, R + 4)])
            P = IL.columns(byfR[(f, R)], idx[(f, R + 4)], ops.q2)
            rr = [IL.rank_blocks([(0, 0, M[R]), (t, 0, P), (t, n, M[R])], 2 * t, 2 * n, p) - 2 * rk[R][0] for p in primes]
            assert len(set(rr)) == 1
            if rr[0]: d2[R] = rr[0]
        E3 = {R: H[R] - d2.get(R, 0) - d2.get(R - 4, 0) for R in Rs}
        rec = {"H_R": {str(R // 4): v for R, v in H.items() if v}, "d2": {str(R // 4): v for R, v in d2.items()},
               "E3_R": {str(R // 4): v for R, v in E3.items() if v}}
        res["sectors"][str(f)] = rec
        if rec["H_R"]:
            print("flav", f, "H(Q0(k))", rec["H_R"], "d2", rec["d2"], "E3", rec["E3_R"], "t=%.0fs" % (time.time() - t0), flush=True)
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1, sort_keys=True)
    print("done t=%.0fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
