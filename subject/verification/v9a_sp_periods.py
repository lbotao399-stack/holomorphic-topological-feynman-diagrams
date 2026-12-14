"""s08 Definition def:spindex, Theorem thm:sp (eq:sp).
(1) k(G) by def:spindex on own two-terminal SP decomposition trees, every terminal pair with G = N1 || N2, random
    binary foldings; (2) exact I_q(G;alpha) by own Beta reduction (random reduction orders), every convergent alpha
    (eq:Pq) for q in {1,3/2,...,4}: pi-power of the product vs k(G), Gamma arguments > 0;
(3) direct numerical integration of I_q (Hepp sectors + Gauss-Jacobi, v9lib.period_sector_gj) vs the exact value;
    second integrators: mpmath.quad in t (theta), vperiod.dexp (DE in log t, earlier independent library)."""
import math
import random
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import v9lib as V  # noqa: E402
import vperiod as VP  # noqa: E402

rng = random.Random(9001)
T0 = time.time()


def log(*a):
    print(*a, flush=True)


GRAPHS = {
    "Theta=B3": (2, [(0, 1)] * 3),
    "B4": (2, [(0, 1)] * 4),
    "B5": (2, [(0, 1)] * 5),
    "C3||C3": (3, [(0, 1), (0, 1), (1, 2), (1, 2), (2, 0), (2, 0)]),
    "C3+1dbl": (3, [(0, 1), (0, 1), (1, 2), (2, 0)]),
    "C3+2dbl": (3, [(0, 1), (0, 1), (1, 2), (1, 2), (2, 0)]),
    "K4-e=Th122": (4, [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3)]),
    "Th113": (4, [(0, 1), (0, 1), (0, 2), (2, 3), (3, 1)]),
    "B4sub": (3, [(0, 1), (0, 1), (0, 1), (0, 2), (2, 1)]),
    "K23=Th222": (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
    "Th123": (5, [(0, 1), (0, 2), (2, 1), (0, 3), (3, 4), (4, 1)]),
    "K4-e+dbl": (4, [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3), (0, 2)]),
    "B3.B3||e": (3, [(0, 1)] * 3 + [(1, 2)] * 3 + [(0, 2)]),
}


def kpart():
    log("== def:spindex: k(G), h(G) over all terminal pairs (s,t) with G = N1 || N2, 8 random foldings each")
    K = {}
    for name, (nv, ed) in GRAPHS.items():
        res = V.k_over_decompositions(nv, ed, rng, reps=8)
        vals = set().union(*res.values())
        hG = len(ed) - nv + 1
        assert all(h == hG for _, h in vals)
        ks = sorted(k for k, _ in vals)
        K[name] = ks[0] if len(ks) == 1 else tuple(ks)
        if len(ks) == 1:
            log("%-11s |E|=%d h=%d: terminal pairs %d, (k,h) = %s on every pair and folding" % (name, len(ed), hG, len(res), (ks[0], hG)))
        else:
            log("%-11s |E|=%d h=%d: DECOMPOSITION-DEPENDENT k: %s" % (name, len(ed), hG,
                {st: sorted(v) for st, v in res.items()}))
    return K


def random_network(rng, ne, nxt):
    """random two-terminal SP network with ne edges; returns (edges, s, t, next label)."""
    if ne == 1:
        s, t = nxt, nxt + 1
        return [(s, t)], s, t, nxt + 2
    a = rng.randint(1, ne - 1)
    e1, s1, t1, nxt = random_network(rng, a, nxt)
    e2, s2, t2, nxt = random_network(rng, ne - a, nxt)
    ren = {s2: s1, t2: t1} if rng.random() < 0.5 else {s2: t1}
    e2 = [(ren.get(x, x), ren.get(y, y)) for x, y in e2]
    if len(ren) == 2:
        return e1 + e2, s1, t1, nxt
    return e1 + e2, s1, t2, nxt


def random_scan(nsamp=400):
    log("== def:spindex on random 2-connected SP graphs G = N1 || N2 (|E| = 4..9): k over all terminal pairs;")
    log("   h even: pi-power of the exact Beta value at a convergent alpha, smallest half-integer q <= 9/2 found")
    stats = {"even": [0, 0, 0, 0], "odd": [0, 0]}
    examples = []
    for it in range(nsamp):
        ne = rng.randint(4, 9)
        e1, s, t, nxt = random_network(rng, rng.randint(1, ne - 1), 0)
        e2, s2, t2, nxt = random_network(rng, ne - len(e1), nxt)
        e2 = [({s2: s, t2: t}.get(x, x), {s2: s, t2: t}.get(y, y)) for x, y in e2]
        ed = e1 + e2
        labs = sorted(set(v for e in ed for v in e))
        mp_ = {v: i for i, v in enumerate(labs)}
        ed = [(mp_[a], mp_[b]) for a, b in ed]
        nv = len(labs)
        h = len(ed) - nv + 1
        res = V.k_over_decompositions(nv, ed, rng, reps=3)
        ks = sorted(set(k for v in res.values() for k, _ in v))
        if h % 2 == 1:
            stats["odd"][0] += 1
            if len(ks) > 1:
                stats["odd"][1] += 1
                if len(examples) < 3:
                    examples.append((nv, ed, h, {st: sorted(v) for st, v in res.items()}))
            continue
        stats["even"][0] += 1
        if len(ks) > 1:
            stats["even"][1] += 1
            log("  h even, decomposition-dependent k:", nv, ed, res)
            continue
        found = None
        for q2 in range(3, 10, 2):
            q = Fr(q2, 2)
            S = int(q * h)
            if S < len(ed):
                continue
            for _ in range(3000):
                base = [S // len(ed)] * len(ed)
                for j in rng.sample(range(len(ed)), S - sum(base)):
                    base[j] += 1
                for _ in range(rng.randint(0, 3)):
                    i, j = rng.sample(range(len(ed)), 2)
                    if base[i] > 1:
                        base[i] -= 1
                        base[j] += 1
                if V.convergent(nv, ed, base, q):
                    found = (q, base)
                    break
            if found:
                break
        if found is None:
            continue
        stats["even"][2] += 1
        r, p, _, _ = V.sp_value(nv, ed, found[1], found[0], rng)
        if Fr(p, 2) != ks[0]:
            stats["even"][3] += 1
            log("  DISAGREE pi-power", nv, ed, found, Fr(p, 2), ks)
    log("random SP graphs: h even %d (decomposition-dependent k: %d; Beta pi-power tested %d, != k: %d); h odd %d (decomposition-dependent k: %d)"
        % (stats["even"][0], stats["even"][1], stats["even"][2], stats["even"][3], stats["odd"][0], stats["odd"][1]))
    for nv, ed, h, res in examples:
        log("  h odd example: nv=%d edges=%s h=%d: (k,h) per terminal pair %s" % (nv, ed, h, res))


def exact_part(K):
    log("== thm:sp exact: every convergent alpha (eq:Pq), Beta reduction (3 random orders); pi-power vs k(G)")
    tot = bad = 0
    conv = {}
    for name, (nv, ed) in GRAPHS.items():
        N = len(ed)
        h = N - nv + 1
        for q2 in range(2, 9):
            q = Fr(q2, 2)
            if (q * h).denominator != 1:
                continue
            S = int(q * h)
            if S < N:
                continue
            ncomp = nconv = 0
            pows, minarg = set(), None
            t1 = time.time()
            lst = []
            for al in V.compositions(S, N):
                ncomp += 1
                if not V.convergent(nv, ed, al, q):
                    continue
                nconv += 1
                lst.append(al)
                outs = set()
                for rep in range(3):
                    r, p, mn, _ = V.sp_value(nv, ed, al, q, rng if rep else None)
                    outs.add((r, p))
                    minarg = mn if minarg is None else min(minarg, mn)
                if len(outs) != 1:
                    bad += 1
                    log("  ORDER DEPENDENCE", name, q, al, outs)
                r, p = outs.pop()
                pows.add(Fr(p, 2))
                exp_pow = K[name] if q.denominator == 2 else 0
                assert not isinstance(exp_pow, tuple)
                if Fr(p, 2) != exp_pow or r <= 0:
                    bad += 1
                    log("  DISAGREE", name, q, al, r, Fr(p, 2), "expected pi^%s" % exp_pow)
            conv[(name, q)] = lst
            tot += nconv
            log("%-11s q=%-3s: compositions %5d, convergent %5d, pi-powers %s (k=%s), all r>0, min Gamma arg %s, %.1fs"
                % (name, q, ncomp, nconv, sorted(str(x) for x in pows), K[name], minarg, time.time() - t1))
    log("exact: %d convergent (G,q,alpha), disagreements %d" % (tot, bad))
    return conv


def numeric_part(K, conv):
    log("== thm:sp numeric: direct sector Gauss-Jacobi integral vs exact Beta value (alpha = 1 if convergent, else random)")
    worst = 0.0
    for name, (nv, ed) in GRAPHS.items():
        N = len(ed)
        qs = [q for (nm, q) in conv if nm == name and conv[(nm, q)]]
        half = sorted(q for q in qs if q.denominator == 2)[:2]
        integ = sorted(q for q in qs if q.denominator == 1)[:1]
        sel = (half[:1] + integ) if N >= 7 else (half + integ)
        if N >= 7:
            sel = integ
        for q in sel:
            lst = conv[(name, q)]
            al = tuple([1] * N) if tuple([1] * N) in lst else lst[rng.randrange(len(lst))]
            r, p, _, _ = V.sp_value(nv, ed, al, q)
            ex = float(r) * math.pi ** (p / 2)
            ms = {3: (14, 20), 4: (12, 16), 5: (10, 13), 6: (8, 11), 7: (7, 9)}[N]
            nums = []
            t1 = time.time()
            for m in ms:
                nums.append(V.period_sector_gj(nv, ed, al, float(q), m))
            rel = abs(nums[-1] - ex) / ex
            worst = max(worst, rel)
            kk = K[name] if q.denominator == 2 else 0
            log("%-11s q=%-3s alpha=%s: exact %s pi^%s = %.15g; numeric m=%d %.15g, m=%d %.15g; rel %.1e; pi-power %s %s k(G)=%s; %.1fs"
                % (name, q, list(al), r, Fr(p, 2), ex, ms[0], nums[0], ms[1], nums[1], rel, Fr(p, 2),
                   "=" if Fr(p, 2) == kk else "!=", str(K[name]), time.time() - t1))
    log("numeric: worst rel deviation %.1e" % worst)


def second_integrators():
    log("== second integrators (non-integer alpha included: the Beta rules themselves)")
    mp.mp.dps = 25
    nv, ed = GRAPHS["Theta=B3"]
    for q, al in ((Fr(3, 2), (Fr(7, 10), Fr(11, 10), Fr(6, 5))), (Fr(5, 2), (1, 2, 2)), (Fr(9, 4), (Fr(3, 2), Fr(3, 2), Fr(3, 2)))):
        a1, a2, a3 = [mp.mpf(x.numerator) / x.denominator if isinstance(x, Fr) else mp.mpf(x) for x in al]
        qq = mp.mpf(q.numerator) / q.denominator
        # Beta rules with general exponents
        beta = mp.gamma(qq - a1) * mp.gamma(qq - a2) / mp.gamma(2 * qq - a1 - a2) * mp.gamma(a1 + a2 - qq) * mp.gamma(a3) / mp.gamma(qq)
        f = lambda x, y: x ** (a1 - 1) * y ** (a2 - 1) * (x * y + x + y) ** (-qq)  # t3 = 1, U = t1 t2 + t1 t3 + t2 t3
        direct = mp.quad(f, [0, 1, mp.inf], [0, 1, mp.inf])
        gj = V.period_sector_gj(nv, ed, [float(x) for x in al], float(q), 16)
        log("Theta q=%s alpha=%s: mpmath direct %s, Beta rules %s, sector GJ %.15g" % (q, [str(x) for x in al], mp.nstr(direct, 16), mp.nstr(beta, 16), gj))
    for name, q, al in (("C3+1dbl", 1.5, [1.0, 1.0, 0.5, 0.5]), ("K4-e=Th122", 2.5, [1, 1, 1, 1, 1])):
        nv, ed = GRAPHS[name]
        comps = V.kirchhoff_complements(nv, ed)
        mar = VP.convergence_margin(ed, nv, al, q)
        vmax = math.asinh(2 / math.pi * 38 / mar)
        t1 = time.time()
        with np.errstate(all="ignore"):
            de = VP.dexp(len(ed), al, [(comps, q)], h=0.06 if len(ed) == 4 else 0.12, vmax=vmax, shift=0.37)
        gj = V.period_sector_gj(nv, ed, al, q, 14)
        ex = V.sp_value_mp(nv, ed, al, q)
        log("%s q=%s alpha=%s: vperiod.dexp %.12g, sector GJ %.15g, Beta rules (mpmath Gamma) %s (%.1fs)"
            % (name, q, al, de, gj, mp.nstr(ex, 16), time.time() - t1))


if __name__ == "__main__":
    K = kpart()
    assert K["Theta=B3"] == 1 and K["C3||C3"] == 4
    random_scan()
    log("text examples: k(Theta)=%d, k(C3||C3)=%d" % (K["Theta=B3"], K["C3||C3"]))
    conv = exact_part(K)
    numeric_part(K, conv)
    second_integrators()
    log("total %.1fs" % (time.time() - T0))
