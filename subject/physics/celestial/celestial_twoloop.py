"""Two-loop J~J OPE of the SDYM(+axion) celestial chiral algebra from the defect fan on PT.

Diagram value (CELESTIAL.md eq. (V)):
    F_m(r,t;k) = kappa^m * r! t! [P^r Q^t] I^S1_m[ prod_i y_{s_i}^{k_i} / k_i! ],
    I^S1_m = (-1)^{m(m+1)/2} K_htk(fan(m); lambda_0 = P, lambda_m = Q),   kappa = 1/(16 pi^2),
    f^(m)_{(r,t)}(k) = -F_m(r,t;k)   (2412.17168 eq. (50) chain carries an explicit minus sign).
All F, f printed in units kappa^m = (16 pi^2)^{-m}.

Sections (log tags):
  [K]  kernels: htk.kernel_exact (series-parallel reduction, brute-force self-check) vs
       htk.fan_current_moment (ordered-simplex transfer) vs htk.kernel_numeric (lattice oracle)
  [1L] one loop vs 2412 (74)+(65) closed form, 2412 (78) (coefficients.one), Fernandez fixed-endpoint
       residue (explore/line-defects/chain.py gauge_box), seed 1/(32 pi^2)
  [2L] two loops vs 2412 (80) recursion (coefficients.coefficient, both unit-step orders)
  [AS] associativity residual of the ħ^2 recursion evaluated on the diagram values
  [NC] negative controls
  [3L] three loops (same rule, no new constant)
  [G]  typed graph list at order ħ^m (B AA vertices, defect C = {v=0}) and leg counting with axion/matter
  [PS] position space (H,T)=(3,0) with the defect, posspace.fiber_exact at rational Schwinger times:
       defect fan = det B_z (= +-1) x transverse (2,0) fan, U_z = 1; double-spoke graphs: fiber form = 0
"""
import itertools
import random
import sys
import time
from fractions import Fraction as Fr
from math import factorial as fac
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
for p in (REPO / "code", REPO / "explore/line-defects", REPO / "explore/line-defects/higher_f"):
    sys.path.insert(0, str(p))

import sympy as sp  # noqa: E402
from htk import fan, kernel_exact, kernel_numeric, fan_current_moment  # noqa: E402
from coefficients import coefficient, one  # noqa: E402  (2412.17168 (78), (80))
from chain import gauge_box  # noqa: E402  (Fernandez 2302.14292 (C.10) fixed-endpoint residue)
from htk import brute  # noqa: E402
sys.path.insert(0, str(REPO / "subject/foundations/defects"))
from posspace import fiber_exact, bulk_density_exact, QI, idet, incidence  # noqa: E402  (canon position-space fiber)

P1, P2, Q1, Q2 = sp.symbols("P1 P2 Q1 Q2")
T0 = time.time()
CHECKS = {}


def tally(tag, ok):
    a, b = CHECKS.get(tag, (0, 0))
    CHECKS[tag] = (a + bool(ok), b + (not ok))


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def nonneg(*xs):
    return all(min(x) >= 0 for x in xs)


def mfac(k):
    return fac(k[0]) * fac(k[1])


def spokes(m):
    """Spoke edge ids of htk.fan(m) in spine order (vertex 0 = B_ext end, vertex m = c end)."""
    G = fan(m)
    s = [e for e, (a, b) in enumerate(G.edges) if b == m + 1]
    assert [G.edges[e][0] for e in s] == list(range(m + 1))
    return G, s


def modes(total):
    return [(a, total - a) for a in range(total + 1)]


def output_words(m, level):
    for tot in itertools.product(range(level + 1), repeat=m + 1):
        if sum(tot) <= level:
            yield from itertools.product(*[modes(x) for x in tot])


_CACHE = {}


def diagram(m, ks):
    """{(r,t): F_m(r,t;ks)} in units kappa^m, from htk.kernel_exact with symbolic endpoint sources."""
    key = (m, tuple(ks))
    if key in _CACHE:
        return _CACHE[key]
    G, s = spokes(m)
    powers = {}
    for e, k in zip(s, ks):
        for i in range(2):
            if k[i]:
                powers[(e, i)] = k[i]
    K = kernel_exact(G, {0: [P1, P2], m: [Q1, Q2]}, powers=powers)
    I = sp.expand((-1) ** (m * (m + 1) // 2) * K)
    norm = 1
    for k in ks:
        norm *= mfac(k)
    out = {}
    if I != 0:
        for (a, b, c, d), co in sp.Poly(I, P1, P2, Q1, Q2).terms():
            co = sp.Rational(co)
            out[((a, b), (c, d))] = Fr(fac(a) * fac(b) * fac(c) * fac(d) * int(co.p), int(co.q) * norm)
    _CACHE[key] = out
    return out


def F(m, r, t, ks):
    if not nonneg(r, t, *ks):
        return Fr(0)
    return diagram(m, tuple(ks)).get((r, t), Fr(0))


def f_diag(m, r, t, ks, sign_pattern=1):
    """2412 normalization f^(m) = -F_m; sign_pattern=-1 at m=2 is the K_htk (non-uniform) control."""
    v = -F(m, r, t, ks)
    return v * sign_pattern if m == 2 else v


def rt_pairs(m, ks):
    tot = add((m, m), *ks)
    for a in range(tot[0] + 1):
        for b in range(tot[1] + 1):
            yield (a, b), sub(tot, (a, b))


# ---------------------------------------------------------------- [K] kernel engines
def section_kernels():
    print("[K] kernel engines")
    for m in (1, 2, 3):
        G, s = spokes(m)
        K = sp.factor(kernel_exact(G, {0: [P1, P2], m: [Q1, Q2]}))
        target = (-1) ** (m * (m + 1) // 2) * (P1 * Q2 - P2 * Q1) ** m / (fac(m) ** 3 * (m + 1))
        ok = sp.expand(K - target) == 0
        tally("K exact = (-1)^{m(m+1)/2} det^m/((m!)^3(m+1))", ok)
        print("  m=%d  K_htk = %s   I^S1 = det(P,Q)^%d/%d  %s" % (m, K, m, fac(m) ** 3 * (m + 1), ok))
    rng = random.Random(20261214)
    n = 0
    for m, level in ((1, 4), (2, 3), (3, 2)):
        G, s = spokes(m)
        for ks in output_words(m, level):
            powers = {}
            for e, k in zip(s, ks):
                for i in range(2):
                    if k[i]:
                        powers[(e, i)] = k[i]
            K = kernel_exact(G, {0: [P1, P2], m: [Q1, Q2]}, powers=powers)
            for _ in range(2):
                P = (Fr(rng.randint(-5, 5), rng.randint(1, 4)), Fr(rng.randint(-5, 5), rng.randint(1, 4)))
                Q = (Fr(rng.randint(-5, 5), rng.randint(1, 4)), Fr(rng.randint(-5, 5), rng.randint(1, 4)))
                a = sp.Rational(K.subs({P1: P[0], P2: P[1], Q1: Q[0], Q2: Q[1]}))
                b = fan_current_moment(m, P, Q, powers)
                ok = Fr(int(a.p), int(a.q)) == b
                tally("kernel_exact == fan_current_moment", ok)
                n += 1
    print("  kernel_exact (SP reduction) vs fan_current_moment (ordered simplex), %d evaluations: %s"
          % (n, CHECKS["kernel_exact == fan_current_moment"]))
    G, s = spokes(2)
    for P, Q, powers in (((1, 2), (3, -1), {}), ((1, 2), (3, -1), {(s[1], 0): 1, (s[2], 1): 1})):
        exact = kernel_exact(G, {0: list(P), 2: list(Q)}, powers=powers)
        val, err = kernel_numeric(G, [list(P), [0, 0], list(Q)], powers=powers)
        ok = abs(float(exact) - val) <= max(5 * err, 1e-6 * abs(float(exact)))
        tally("kernel_numeric (lattice oracle) within error", ok)
        print("  m=2 oracle: P=%s Q=%s ins=%s exact=%s=%.12g numeric=%.12g err=%.1e  %s"
              % (P, Q, powers, exact, float(exact), val, err, ok))


# ---------------------------------------------------------------- [1L] one loop
def f74(r, k, l):
    """2412.17168 (74): f^(1)_{(r1,r2)(1,0)}(k,l) in units 1/(16 pi^2)."""
    if r != (k[0] + l[0], 1 + k[1] + l[1]) or not nonneg(r, k, l):
        return Fr(0)
    return Fr(fac(r[0]) * fac(r[1]) * fac(1 + sum(k)) * fac(sum(l)),
              fac(r[0] + r[1] + 1) * mfac(k) * mfac(l))


def f_closed(r, t, k, l):
    """(74) for t=(1,0); (65) f_{(r1,r2)(t1,t2)}(k1,k2,l1,l2) = -f_{(r2,r1)(t2,t1)}(k2,k1,l2,l1) for t=(0,1)."""
    if t == (1, 0):
        return f74(r, k, l)
    if t == (0, 1):
        return -f74(r[::-1], k[::-1], l[::-1])
    raise ValueError


def section_one_loop():
    print("[1L] one loop, m=1")
    seed = -F(1, (0, 1), (1, 0), ((0, 0), (0, 0)))
    tally("seed f(0,1)(1,0)(0,0) = 1/2", seed == Fr(1, 2))
    print("  f^(1)_{(0,1),(1,0)}(0,0) = -F_1 = %s /(16 pi^2) = 1/(32 pi^2) [Fernandez alpha, 2412 fn 24]: %s"
          % (seed, seed == Fr(1, 2)))
    n74 = nfern = n78 = 0
    for ks in output_words(1, 6):
        for r, t in rt_pairs(1, ks):
            d = f_diag(1, r, t, ks)
            ok = d == one(r, t, *ks)
            tally("1L diagram == 2412 (78)", ok)
            n78 += 1
            if t in ((1, 0), (0, 1)):
                tally("1L diagram == 2412 (74)+(65)", d == f_closed(r, t, *ks))
                n74 += 1
            if sum(ks[0]) + sum(ks[1]) <= 4:
                fern = 16 * sum(gauge_box((*r, *t), (*ks[0], *ks[1])))
                tally("1L diagram == Fernandez fixed-endpoint residue", d == fern)
                nfern += 1
    print("  vs 2412 (78) [coefficients.one], output level <= 6: %d coefficients %s" % (n78, CHECKS["1L diagram == 2412 (78)"]))
    print("  vs 2412 (74)+(65) closed form (t=(1,0),(0,1)): %d %s" % (n74, CHECKS["1L diagram == 2412 (74)+(65)"]))
    print("  vs Fernandez (C.10) fixed-endpoint chain, 16*sum(gauge_box), level <= 4: %d %s"
          % (nfern, CHECKS["1L diagram == Fernandez fixed-endpoint residue"]))


# ---------------------------------------------------------------- [2L] two loops
def section_two_loop(level=5):
    print("[2L] two loops, m=2, output level <= %d" % level)
    n = nz = 0
    for ks in output_words(2, level):
        for r, t in rt_pairs(2, ks):
            d = f_diag(2, r, t, ks)
            ref = coefficient(r, t, ks)
            ok = d == ref == coefficient(r, t, ks, True)
            tally("2L diagram == 2412 (80) both step orders", ok)
            if not ok:
                print("  MISMATCH", r, t, ks, d, ref)
            n += 1
            nz += d != 0
    print("  %d coefficients (%d nonzero): %s" % (n, nz, CHECKS["2L diagram == 2412 (80) both step orders"]))
    print("  lowest level, J~[r](z)J[t](0) ⊃ (ħ^2/z) f K^{d1d2d3}_ab :J~[0]J~[0]J~[0]:, units (16 pi^2)^-2:")
    z3 = ((0, 0),) * 3
    for r in ((2, 0), (1, 1), (0, 2)):
        t = sub((2, 2), r)
        print("    f^(2)_{%s,%s}(0,0,0) = %s   [2412 recursion: %s]" % (r, t, f_diag(2, r, t, z3), coefficient(r, t, z3)))
    print("  first output-mode level (sum k = (1,0)), all spoke positions:")
    for pos in range(3):
        ks = tuple((1, 0) if i == pos else (0, 0) for i in range(3))
        vals = ["f_{%s,%s}=%s" % (r, t, f_diag(2, r, t, ks)) for r, t in rt_pairs(2, ks) if f_diag(2, r, t, ks)]
        print("    k=%s: %s" % (ks, ", ".join(vals)))
    # selection rules
    zero_ok = all(f_diag(2, r, t, ks) == 0 == coefficient(r, t, ks)
                  for ks in output_words(2, 3) for r, t in rt_pairs(2, ks) if min(sum(r), sum(t)) < 2)
    tally("2L zero when min(|r|,|t|) < 2", zero_ok)
    print("  min(|r|,|t|)<2 => f^(2)=0 (diagram: det(P,Q)^2 | I^S1_2; 2412): %s" % zero_ok)


# ---------------------------------------------------------------- [AS] associativity residual on diagram values
def residual(fd, r, t, outputs, reverse):
    """f^(m)(r,t;out) minus the right side of the 2412 (80) unit-step recursion, all f from fd."""
    m = len(outputs) - 1
    ONE = (1, 1)
    axis = int(not t[0]) if not reverse else int(bool(t[1]))
    step = ((1, 0), (0, 1))[axis]
    if not nonneg(sub(t, step)):
        return None
    reduced = sub(t, step)
    last = outputs[-1]
    l = sub(add(outputs[-2], last, ONE), step)
    h = sub(sub(t, ONE), last)
    rhs = (fd(m, r, reduced, (*outputs[:-1], sub(last, step)))
           - fd(m - 1, r, reduced, (*outputs[:-2], l)) * fd(1, l, step, (outputs[-2], last))
           + fd(m - 1, r, h, outputs[:-1]) * fd(1, reduced, step, (h, last)))
    return fd(m, r, t, outputs) - rhs


def section_assoc(level=4):
    print("[AS] ħ^2 associativity recursion (2412 (52)/(80)) evaluated on diagram values, level <= %d" % level)
    for pattern, tag in ((1, "uniform per-loop sign (I^S1)"), (-1, "[NC1] K_htk sign pattern")):
        def fd(m, r, t, ks, p=pattern):
            if not nonneg(r, t, *ks) or min(sum(r), sum(t)) < m:
                return Fr(0)
            return f_diag(m, r, t, ks, p)
        tot = bad = inh = 0
        for ks in output_words(2, level):
            for r, t in rt_pairs(2, ks):
                for rev in (False, True):
                    res = residual(fd, r, t, ks, rev)
                    if res is None:
                        continue
                    tot += 1
                    bad += res != 0
        tally("AS residual zero, uniform sign" if pattern == 1 else "NC1 residual nonzero, K sign", (bad == 0) if pattern == 1 else (bad > 0))
        print("  %s: %d recursion instances, %d nonzero residuals" % (tag, tot, bad))


# ---------------------------------------------------------------- [NC] further negative controls
def section_controls():
    print("[NC] negative controls")
    # NC2: reversed spoke order without the (r,t) swap and (-1)^m of 2412 eq. (65)-type symmetry
    bad = tot = 0
    sym_ok = True
    for ks in output_words(2, 3):
        rk = tuple(reversed(ks))
        for r, t in rt_pairs(2, ks):
            tot += 1
            bad += f_diag(2, r, t, rk) != coefficient(r, t, ks)
            sym_ok &= f_diag(2, t, r, rk) == coefficient(r, t, ks)  # f_(r,t)(k reversed) = (-1)^2 f_(t,r)(k)
    tally("NC2 reversed spokes differ", bad > 0)
    tally("2412 reversal symmetry on diagram values", sym_ok)
    print("  [NC2] spokes read in reverse order: %d of %d coefficients differ from 2412; "
          "with (r,t) swapped (2412 reversal symmetry, (-1)^m=+1): all agree %s" % (bad, tot, sym_ok))
    # NC3: drop the r!t! of the J[t] <-> v^t duality (J[t] dual to v^t/t!): fails beyond |r|,|t| <= 1
    bad = tot = 0
    for ks in output_words(2, 2):
        for r, t in rt_pairs(2, ks):
            d = f_diag(2, r, t, ks)
            alt = d / (mfac(r) * mfac(t))
            tot += 1
            bad += alt != coefficient(r, t, ks)
    tally("NC3 without r!t! fails", bad > 0)
    print("  [NC3] external modes dual to v^r/r! instead of v^r: %d of %d coefficients wrong" % (bad, tot))
    # NC4: J[1,0]J[0,1] has no ħ^2 term: every two-loop coefficient with |r|=|t|=1 vanishes
    ok = all(f_diag(2, (1, 0), (0, 1), ks) == 0 and f_diag(2, (0, 1), (1, 0), ks) == 0 for ks in output_words(2, 2))
    tally("NC4 J[1,0]J[0,1] ħ^2 = 0", ok)
    print("  [NC4] |r|=|t|=1 (J[1,0]J[0,1] class) at ħ^2: all zero %s" % ok)


# ---------------------------------------------------------------- [G] graph list
def typed_graphs(m):
    """All graphs of J~_a[r] J_b[t] -> :J~^{m+1}: with m+1 vertices B A A (vertex 0 carries B_ext on its B leg).
    Every other B leg is joined to an A leg (propagator <A B>): parent map p(w).  c on one A leg; the
    remaining m+1 A legs are spokes to the defect.  Returns canonical representatives."""
    n = m + 1
    reps = {}
    for par in itertools.product(range(n), repeat=n - 1):
        p = {w + 1: par[w] for w in range(n - 1)}
        kids = {v: sum(1 for w in p if p[w] == v) for v in range(n)}
        if any(k > 2 for k in kids.values()):
            continue
        for c in range(n):
            if kids[c] == 2:
                continue
            best = None
            for perm in itertools.permutations(range(1, n)):
                mp = {0: 0, **{i + 1: perm[i] for i in range(n - 1)}}
                key = (tuple(sorted((mp[p[w]], mp[w]) for w in p)), mp[c])
                best = key if best is None or key < best else best
            reps[best] = (p, c)
    return list(reps.values())


def admissible_bulk(n, bulk, D=3):
    """Canon eq:admissible on bulk induced subgraphs: (D-1)|I_S| <= D|V_S| - D - 1 whenever I_S nonempty."""
    for size in range(1, n + 1):
        for S in itertools.combinations(range(n), size):
            I = [e for e in bulk if e[0] in S and e[1] in S]
            if I and (D - 1) * len(I) > D * size - D - 1:
                return False
    return True


def classify(m, p, c):
    n = m + 1
    cyc = 0
    for w in p:
        x, seen = w, []
        while x != 0 and x not in seen:
            seen.append(x)
            x = p[x]
        if x != 0:
            cyc = len(seen) - seen.index(x)
    free = {v: 2 - sum(1 for w in p if p[w] == v) - (v == c) for v in range(n)}
    adm = admissible_bulk(n, [(p[w], w) for w in p])
    if cyc:
        assert not adm or cyc >= 4
        return "bulk cycle length %d, admissible %s" % (cyc, adm), free
    assert adm
    return ("double-spoke" if max(free.values()) == 2 else "fan"), free


def realize(m, p, c, free):
    """Defect points split: one vertex per spoke.  Fan: edge order of htk.fan(m)."""
    n = m + 1
    if all(p.get(i + 1) == i for i in range(m)) and c == m:
        edges = []
        for i in range(m):
            edges += [(i, i + 1), (i, n + i)]
        edges.append((m, n + m))
        return edges, 2 * n, list(range(n, 2 * n))
    edges = [(p[w], w) for w in sorted(p)]
    d = n
    for v in range(n):
        for _ in range(free[v]):
            edges.append((v, d))
            d += 1
    return edges, d, list(range(n, d))


def describe(m, p, c, free):
    names = ["V%d" % v for v in range(m + 1)]
    parts = []
    for v in range(m + 1):
        legs = (["B_ext"] if v == 0 else ["B<-V%d" % p[v]]) + ["A->V%d" % w for w in p if p[w] == v]
        legs += ["c"] * (v == c) + ["spoke"] * free[v]
        parts.append("%s{%s}" % (names[v], ",".join(legs)))
    return " ".join(parts)


def section_graphs():
    print("[G] graphs at order ħ^m, J~[r] J[t] -> :J~[k_0]...J~[k_m]:")
    for m in (1, 2, 3):
        gs = typed_graphs(m)
        cls = [classify(m, p, c)[0] for p, c in gs]
        print("  m=%d: %d graphs: %s" % (m, len(gs), ", ".join("%s x%d" % (k, cls.count(k)) for k in sorted(set(cls)))))
        tally("unique fan per order", cls.count("fan") == 1)
        for p, c in gs:
            k, free = classify(m, p, c)
            if m <= 2 and not k.startswith("bulk cycle"):
                print("    %-58s %s" % (describe(m, p, c, free), k))

    print("  leg count, n_B (B AA) + n_eta (axion eta AA) + j (matter psi~ A psi):")
    print("    A legs 2n_B+2n_eta+j = (n_B-1) + (m+1) + 1  =>  n_B = m+1-2n_eta-j >= 1,  n_eta even,"
          " j=0 or j>=4 (matter cycle of length j admissible, D=3)")
    for m in (2, 3, 4, 5):
        sols = [(ne, j) for ne in range(0, m + 1, 2) for j in [0] + list(range(4, m + 1)) if m + 1 - 2 * ne - j >= 1]
        conn = [(ne, j) for ne, j in sols if (ne, j) == (0, 0) or m + 1 - 2 * ne - j >= 2]
        print("    m=%d: (n_eta, j) allowed %s; B-tree connected to the eta/matter block (n_B >= 2) %s" % (m, sols, conn))
    ok = [(ne, j) for ne in range(0, 3, 2) for j in [0] + list(range(4, 3)) if 3 - 2 * ne - j >= 1] == [(0, 0)]
    ok &= [L for L in range(1, 8) if admissible_bulk(L, [(i, (i + 1) % L) for i in range(L)])] == [4, 5, 6, 7]
    tally("m=2 pure B AA (axion/matter absent)", ok)


# ---------------------------------------------------------------- [PS] position space, (3,0) with defect
def section_posspace(npts=2):
    print("[PS] posspace.fiber_exact, (H,T)=(3,0), defect C={v^1=v^2=0}; directions (z, v^1, v^2)")
    rng = random.Random(77)
    for m in (1, 2, 3):
        for p, c in typed_graphs(m):
            kind, free = classify(m, p, c)
            if kind.startswith("bulk cycle"):
                continue
            if kind == "fan":  # relabel: spine 0 -> 1 -> ... -> m, c at m
                p, c, free = {i + 1: i for i in range(m)}, m, {v: 1 for v in range(m + 1)}
            edges, nv, defs = realize(m, p, c, free)
            res = []
            for _ in range(npts):
                t = [Fr(rng.randint(1, 9), rng.randint(1, 5)) for _ in edges]
                P = [Fr(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(2)]
                Q = [Fr(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(2)]
                src = [{0: P[i]} for i in range(2)]
                for i in range(2):
                    src[i][c] = src[i].get(c, 0) + Q[i]
                trans = [("hol", {d: (0, 0) for d in defs}, src[i]) for i in range(2)]
                lon = [("hol", {defs[0]: (0, 0)}, {})]
                f3 = fiber_exact(nv, edges, t, lon + trans, spectators=False)
                f2 = fiber_exact(nv, edges, t, trans, spectators=False)
                keys = set(f3["form"]) | set(f2["form"])
                if kind == "double-spoke":
                    ok = not any(f3["form"].values()) and not any(f2["form"].values())
                    tally("PS double-spoke fiber form = 0", ok)
                    res.append(ok)
                    continue
                Bz = incidence(nv, edges)
                sgn = idet([[row[v] for v in range(nv) if v != defs[0]] for row in Bz])
                ok3 = (f3["U"][0] == 1 and sgn in (1, -1) and any(f2["form"].values())
                       and all(f3["form"].get(k, QI(0)) == sgn * f2["form"].get(k, QI(0)) for k in keys))
                tally("PS defect fan (3,0) = det B_z x transverse (2,0), det B_z = +-1, U_z = 1", ok3)
                # merged defect points = htk.fan(m) root
                G = fan(m)
                lam = [[P[0], P[1]]] + [[0, 0]] * (m - 1) + [[Q[0], Q[1]]]
                bdirs = [("hol", {m + 1: (0, 0)}, {v: lam[v][i] for v in range(m + 1)}) for i in range(2)]
                fm = fiber_exact(m + 2, G.edges, t, bdirs, spectators=False)
                okm = all(fm["form"].get(k, QI(0)) == f2["form"].get(k, QI(0)) for k in set(fm["form"]) | keys)
                tally("PS split defect points = merged root (htk.fan)", okm)
                cpos, U, pw, ex = bulk_density_exact(m + 2, G.edges, t, 2, 0, lam)
                N, n = len(G.edges), m
                sext = (-1) ** ((N * (N - 1) // 2) + n * 2 + (m + 1) * n)
                d = brute.density(G, t, lam, 0)
                okb = (not cpos.im) and ex == 0 and cpos.re / U ** 2 == sext * d.coeff
                tally("PS D_pos(fan) = s_ext D_htk (pointwise.py rule)", okb)
                res.append((ok3, okm, okb, "detBz=%+d" % sgn, "s_ext=%+d" % sext))
            print("  m=%d %-12s %s" % (m, kind, res))
    print("  fan chain (direction-major fiber orientation): D_pos^(3,0)(defect fan) = det B_z D_pos^(2,0)(fan_m)"
          " = det B_z s_ext D_htk,  |det B_z| = 1, s_ext = (-1)^m")


# ---------------------------------------------------------------- [3L] three loops, same rule
def section_three_loop(level=3):
    print("[3L] three loops, m=3, output level <= %d (no new constant)" % level)
    n = 0
    for ks in output_words(3, level):
        for r, t in rt_pairs(3, ks):
            ok = f_diag(3, r, t, ks) == coefficient(r, t, ks)
            tally("3L diagram == 2412 (80)", ok)
            n += 1
    z = ((0, 0),) * 4
    print("  %d coefficients %s; f^(3)_{(3,0),(0,3)}(0,0,0,0) = %s (16 pi^2)^-3 = -1/(4!(16pi^2)^3)"
          % (n, CHECKS["3L diagram == 2412 (80)"], f_diag(3, (3, 0), (0, 3), z)))
    # zero output modes, all m: I^S1_m = det(P,Q)^m/((m!)^3(m+1))  =>  closed form
    ok = True
    for mm in range(1, 7):
        zz = ((0, 0),) * (mm + 1)
        for j in range(mm + 1):
            r, t = (mm - j, j), (j, mm - j)
            cf = Fr((-1) ** (j + 1) * fac(j) * fac(mm - j), fac(mm) ** 2 * (mm + 1))
            ok &= cf == coefficient(r, t, zz) and (mm > 3 or cf == f_diag(mm, r, t, zz))
    tally("k=0 closed form (-1)^{j+1} j!(m-j)!/((m!)^2(m+1)), m<=6 vs 2412, m<=3 vs diagram", ok)
    print("  k=0: f^(m)_{(m-j,j),(j,m-j)} = (-1)^{j+1} j!(m-j)!/((m!)^2(m+1)) (16 pi^2)^-m;"
          " vs 2412 recursion m<=6, vs diagram m<=3: %s" % ok)


if __name__ == "__main__":
    print("celestial_twoloop.py  REPO=%s" % REPO)
    section_kernels()
    section_one_loop()
    section_two_loop()
    section_assoc()
    section_controls()
    section_three_loop()
    section_graphs()
    section_posspace()
    print("checks:")
    for k, (a, b) in CHECKS.items():
        print("  %-55s pass %d fail %d" % (k, a, b))
    fails = sum(b for a, b in CHECKS.values())
    print("RESULT %s  (%d checks, %d failures)  wall %.1f s" % ("PASS" if fails == 0 else "FAIL",
          sum(a + b for a, b in CHECKS.values()), fails, time.time() - T0))
