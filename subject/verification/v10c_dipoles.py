"""v10c: s09 thm:A8int (internal sources), cor:A8int (dipoles in tight subgraphs), thm:A8ser (series class),
cor:A8ser (series paths). T=1. Exact rational forms (v10_lib.KForm): W = R ^ prod_{i,r} psi^i_r, Omega^kappa = i^{n}
e^{-P} U^{-H-1/2} W; R by the Wick realisation (kappa != 0) or (-1)^{n/2} Pf(A) (kappa = 0); every dt component.
Zero: W = {} at two random rational t (fresh sources each). Instances with W = 0 for all-generic sources are discarded.
atlas/graphs.json read as data.  Run: python3 v10c_dipoles.py"""
import itertools
import json
import os
import random
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v10_lib as L  # noqa: E402

T0 = time.time()
rng = random.Random(141214)
QUICK = os.environ.get("V10_QUICK") == "1"      # development only
BUDGET1, BUDGET2 = (20, 20) if QUICK else (420, 300)
NFAIL = 0


def log(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    global NFAIL
    NFAIL += (not ok)
    log(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


def head(s):
    log("-" * 100)
    log("%s   [t=%.1fs]" % (s, time.time() - T0))


def rand_t(N):
    return [Fr(rng.randint(1, 40), rng.randint(1, 40)) for _ in range(N)]


def generic(nv):
    v = [Fr(rng.randint(-20, 20), rng.randint(1, 5)) for _ in range(nv)]
    v[-1] -= sum(v)
    return v


def supported(nv, comps):
    """random vector supported on the union of the vertex sets comps, zero sum on each."""
    v = [Fr(0)] * nv
    for comp in comps:
        cs = sorted(comp)
        x = [Fr(rng.randint(-20, 20), rng.randint(1, 5)) for _ in cs]
        x[-1] -= sum(x)
        for c, val in zip(cs, x):
            v[c] = val
    return v


PTS = {}


def W_is_zero(nv, ed, H, make, npts=2):
    """make() -> (lams, kappa) fresh draw; True if W = 0 at npts random rational t (two t points per graph, reused;
    R = (-1)^{n/2} Pf(A) cached per point when kappa = 0)."""
    key = (nv, tuple(ed))
    if key not in PTS:
        PTS[key] = [L.KForm(nv, ed, rand_t(len(ed))) for _ in range(2)]
    for K in PTS[key][:npts]:
        lams, kap = make()
        if K.W(lams, kap):
            return False
    return True


def rand_conn(nv, N, simple=False):
    pairs = list(itertools.combinations(range(nv), 2))
    if simple and N > len(pairs):
        simple = False
    while True:
        ed = rng.sample(pairs, N) if simple else [tuple(rng.sample(range(nv), 2)) for _ in range(N)]
        if L.components(nv, ed) == 1:
            return ed


def subdivide(nv, ed, k):
    ed = list(ed)
    for _ in range(k):
        i = rng.randrange(len(ed))
        a, b = ed[i]
        ed[i] = (a, nv)
        ed.append((nv, b))
        nv += 1
    return nv, ed


ATL = json.load(open(os.path.join(HERE, "..", "atlas", "graphs.json")))["graphs"]

# ====================================================================== thm:A8int
POOL = [g for g in ATL if (g["D"], g["n"]) in ((2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2), (4, 3), (5, 2), (6, 2))]
head("thm:A8int: two of (kappa, lambda^1..lambda^H) S-internal, l(S) < n, D l(S) >= |S|-1 => Omega^kappa == 0")
st = Counter()
ctrl = Counter()
kinds = Counter()
t_end = time.time() + BUDGET1
while time.time() < t_end and st["instances"] < 600:
    if rng.random() < 0.5:
        g = rng.choice(POOL)
        H, D = g["D"] - 1, g["D"]
        nv, ed = subdivide(g["nv"], [tuple(e) for e in g["edges"]], rng.randint(0, 2))
        N = len(ed)
    else:
        H = rng.choice([1, 2, 2, 3, 3])
        D = H + 1
        nv = rng.randint(3, 8)
        Nmax = (D * (nv - 1)) // (D - 1)
        if Nmax < nv + 1:
            continue
        N = rng.randint(nv + 1, min(Nmax, nv + 5))
        ed = rand_conn(nv, N, simple=rng.random() < 0.8)
    n = N - nv + 1
    if n * D > N:
        continue
    cand, cand2 = [], []
    for r in range(1, N):
        for S in itertools.combinations(range(N), r):
            l, c = L.loops_edges(nv, ed, S)
            if l >= n:
                continue
            if D * l >= len(S) - 1:
                cand.append(S)
            elif D * l == len(S) - 2 and l >= 1:
                cand2.append(S)
    if not cand:
        continue
    S = rng.choice(cand)
    comps = L.edge_components(nv, ed, S)
    l, _ = L.loops_edges(nv, ed, S)
    opts = [("k0", 1)] + ([("k", 1)]) + ([("l", 2), ("k", 2)] if H >= 2 else [])
    a, b = rng.choice(opts)     # ("k0",1): kappa=0, lambda^1 internal; ("k",i): kappa, lambda^i internal; ("l",2): lambda^1, lambda^2
    if a == "k0" and n % 2:
        continue

    def make(S_int=True, which=(a, b), comps=comps):
        kap = None if which[0] == "k0" else (supported(nv, comps) if which[0] == "k" else generic(nv))
        lams = []
        for i in range(1, H + 1):
            internal = (i == which[1]) or (which[0] == "l" and i == 1)
            lams.append(supported(nv, comps) if (internal and S_int) else generic(nv))
        return lams, kap

    # generic control on the same graph (all sources generic, kappa generic or 0 as in the instance)
    def make_gen():
        return [generic(nv) for _ in range(H)], (None if a == "k0" else generic(nv))
    if W_is_zero(nv, ed, H, make_gen, npts=1):
        st["discarded (W=0 for generic sources)"] += 1
        continue
    st["instances"] += 1
    kinds[(H, a + str(b), "tight" if D * l == len(S) - 1 else "over")] += 1
    st["zero"] += W_is_zero(nv, ed, H, make)
    st["kappa != 0"] += (a != "k0")
    st["D l(S) = |S|-1 (beyond Lemma V)"] += (D * l == len(S) - 1)
    # control 1: only one internal (the second one generic)

    def make_one():
        lams, kap = make()
        if a == "k0" or a == "k":
            lams[b - 1] = generic(nv)
        else:
            lams[1] = generic(nv)
        return lams, kap
    ctrl["one internal"] += 1
    ctrl["one internal nonzero"] += not W_is_zero(nv, ed, H, make_one, npts=1)
    if cand2:
        S2 = rng.choice(cand2)
        c2 = L.edge_components(nv, ed, S2)
        ctrl["D l(S) = |S|-2"] += 1
        ctrl["D l(S) = |S|-2 nonzero"] += not W_is_zero(nv, ed, H, lambda: make(comps=c2), npts=1)
log("   %s" % dict(st))
log("   kinds (H, pair, S): %s" % dict(sorted(kinds.items())))
log("   controls: %s" % dict(ctrl))
check("thm:A8int: Omega^kappa == 0 on every instance", st["zero"] == st["instances"], "%d/%d" % (st["zero"], st["instances"]))
check("thm:A8int controls nonzero (one internal; D l(S) = |S|-2)",
      ctrl["one internal nonzero"] > 0 and ctrl["D l(S) = |S|-2 nonzero"] > 0,
      "%d/%d; %d/%d" % (ctrl["one internal nonzero"], ctrl["one internal"], ctrl["D l(S) = |S|-2 nonzero"], ctrl["D l(S) = |S|-2"]))

# ====================================================================== cor:A8int
head("cor:A8int (a): D=2, kappa=0, |I_S| = 2|V_S|-3, S proper => Omega[e_p - e_q] == 0, p,q in V_S")


def dipole(nv, p, q):
    v = [Fr(0)] * nv
    v[p], v[q] = Fr(1), Fr(-1)
    return v


def tight_sets(nv, ed, D, connected_only=False):
    N = len(ed)
    out = []
    for r in range(1, N):
        for S in itertools.combinations(range(N), r):
            vs = {v for e in S for v in ed[e]}
            l, c = L.loops_edges(nv, ed, S)
            if D == 2 and not connected_only:
                if r == 2 * len(vs) - 3:
                    out.append((S, vs))
            elif c == 1 and r == D * l + 1:
                out.append((S, vs))
    return out


ca = Counter()
graphs_a = [(g["id"], g["nv"], [tuple(e) for e in g["edges"]]) for g in ATL if g["D"] == 2 and g["n"] in (2, 4)]
graphs_a += [(g["id"], g["nv"], [tuple(e) for e in g["edges"]]) for g in
             rng.sample([g for g in ATL if g["id"].startswith("D2n6-")], 1 if QUICK else 8)]
# random bridgeless (non-admissible allowed), D=2, n even, N >= 2n
NA = len(graphs_a) + (3 if QUICK else 25)
while len(graphs_a) < NA:
    nv = rng.randint(4, 7)
    N = rng.randint(nv + 1, 2 * (nv - 1))
    ed = rand_conn(nv, N)
    n = N - nv + 1
    if n % 2 or L.bridges(nv, ed):
        continue
    graphs_a.append(("rand", nv, ed))
for gid, nv, ed in graphs_a:
    pairs_cov = set()
    for S, vs in tight_sets(nv, ed, 2):
        for p, q in itertools.combinations(sorted(vs), 2):
            pairs_cov.add((p, q))
    if not W_is_zero(nv, ed, 1, lambda: ([generic(nv)], None), npts=1):
        for p, q in sorted(pairs_cov):
            ca["dipoles in tight S"] += 1
            ca["zero"] += W_is_zero(nv, ed, 1, lambda: ([dipole(nv, p, q)], None))
        for p, q in itertools.combinations(range(nv), 2):
            if (p, q) not in pairs_cov:
                ca["controls (no tight S)"] += 1
                ca["controls nonzero"] += not W_is_zero(nv, ed, 1, lambda: ([dipole(nv, p, q)], None), npts=1)
        ca["graphs"] += 1
log("   %s" % dict(ca))
check("cor:A8int (a): every dipole inside a tight edge set vanishes", ca["zero"] == ca["dipoles in tight S"],
      "%d/%d on %d graphs (atlas D2n2, D2n4, 8 x D2n6, 25 random bridgeless)" % (ca["zero"], ca["dipoles in tight S"], ca["graphs"]))

head("cor:A8int (b): H>=1, kappa=0, S connected, |S| = D l(S)+1, lambda^1 = e_p - e_q, lambda^{i>=2} arbitrary")
cb = Counter()
graphs_b = [(g["id"], g["nv"], [tuple(e) for e in g["edges"]], g["D"] - 1) for g in ATL
            if (g["D"], g["n"]) in ((3, 2), (4, 2), (2, 2), (2, 4))]
while len(graphs_b) < 19 + 30:
    H = rng.choice([2, 3])
    D = H + 1
    nv = rng.randint(4, 8)
    Nmax = (D * (nv - 1)) // (D - 1)
    N = rng.randint(nv + 1, max(nv + 1, Nmax))
    if N > Nmax:
        continue
    ed = rand_conn(nv, N)
    n = N - nv + 1
    if n % 2 or L.bridges(nv, ed):
        continue
    graphs_b.append(("rand", nv, ed, H))
for gid, nv, ed, H in graphs_b:
    D = H + 1
    if W_is_zero(nv, ed, H, lambda: ([generic(nv) for _ in range(H)], None), npts=1):
        cb["discarded (generic W = 0)"] += 1
        continue
    pairs_cov = set()
    for S, vs in tight_sets(nv, ed, D, connected_only=True):
        for p, q in itertools.combinations(sorted(vs), 2):
            pairs_cov.add((p, q))
    for p, q in sorted(pairs_cov):
        cb["dipoles"] += 1
        cb["dipoles H=%d" % H] += 1
        cb["zero"] += W_is_zero(nv, ed, H, lambda: ([dipole(nv, p, q)] + [generic(nv) for _ in range(H - 1)], None))
    cb["graphs"] += 1
log("   %s" % dict(cb))
check("cor:A8int (b): Omega == 0", cb["zero"] == cb["dipoles"], "%d/%d dipoles on %d graphs (H=1,2,3)" % (cb["zero"], cb["dipoles"], cb["graphs"]))

head("cor:A8int (c): S = {e0}, e0 not a bridge; kappa ∝ e_{e0(0)} - e_{e0(1)}")
cc = Counter()
for _ in range(1500 if not QUICK else 100):
    if cc["graphs"] >= 60:
        break
    H = rng.choice([1, 2])
    D = H + 1
    nv = rng.randint(3, 7)
    Nmax = (D * (nv - 1)) // (D - 1)
    if Nmax < nv + 1:
        continue
    N = rng.randint(nv + 1, min(Nmax, nv + 4))
    ed = rand_conn(nv, N)
    br = set(L.bridges(nv, ed))
    nb = [e for e in range(N) if e not in br]
    if not nb:
        continue
    e0 = rng.choice(nb)
    p, q = ed[e0]
    if W_is_zero(nv, ed, H, lambda: ([generic(nv) for _ in range(H)], generic(nv)), npts=1):
        continue
    cc["graphs"] += 1
    s = Fr(rng.randint(1, 9), rng.randint(1, 9))
    kd = [x * s for x in dipole(nv, p, q)]
    # (c1) kappa dipole and lambda^1 dipole on e0: two S-internal
    cc["(c1) zero"] += W_is_zero(nv, ed, H, lambda: ([dipole(nv, p, q)] + [generic(nv) for _ in range(H - 1)], kd))
    # (c2) kappa dipole only, lambda generic
    cc["(c2) zero"] += W_is_zero(nv, ed, H, lambda: ([generic(nv) for _ in range(H)], kd))
    # (c0) Theorem dipole: kappa = 0, lambda^1 dipole, n even
    if (N - nv + 1) % 2 == 0:
        cc["(c0) n even"] += 1
        cc["(c0) zero"] += W_is_zero(nv, ed, H, lambda: ([dipole(nv, p, q)] + [generic(nv) for _ in range(H - 1)], None))
log("   %s" % dict(cc))
check("cor:A8int (c) with lambda^1 also a dipole on e0 (two S-internal): Omega^kappa == 0", cc["(c1) zero"] == cc["graphs"],
      "%d/%d" % (cc["(c1) zero"], cc["graphs"]))
check("cor:A8int (c) S={e0}, kappa=0, lambda^1 dipole (Theorem dipole), n even: Omega == 0", cc["(c0) zero"] == cc["(c0) n even"],
      "%d/%d" % (cc["(c0) zero"], cc["(c0) n even"]))
log("   (c2) kappa dipole on e0 alone, lambda generic: Omega^kappa == 0 in %d/%d graphs" % (cc["(c2) zero"], cc["graphs"]))

# ====================================================================== thm:A8ser, cor:A8ser
head("thm:A8ser: n even, kappa=0, Q in a series class (non-bridges, C columns equal up to sign), lambda^1 = B^T j, supp j in Q")
cs = Counter()
cp = Counter()
t_end = time.time() + BUDGET2
while time.time() < t_end and cs["instances"] < 500:
    H = rng.choice([1, 1, 2, 3])
    D = H + 1
    nv0 = rng.randint(3, 5)
    N0 = rng.randint(nv0 + 1, nv0 + 4)
    ed0 = rand_conn(nv0, N0)
    nv, ed = subdivide(nv0, ed0, rng.randint(0, 4))
    N = len(ed)
    n = N - nv + 1
    if n % 2 or n * D > N or n == 0:
        continue
    if W_is_zero(nv, ed, H, lambda: ([generic(nv) for _ in range(H)], None), npts=1):
        cs["discarded (generic W = 0)"] += 1
        continue
    K0 = L.KForm(nv, ed, [Fr(1)] * N)
    classes = L.series_classes(K0.C, N)
    br = set(L.bridges(nv, ed))
    assert all(e not in br for cl in classes for e in cl)

    def lam_from_j(j):
        lam = [Fr(0)] * nv
        for e, (a, b) in enumerate(ed):
            lam[a] += j[e]
            lam[b] -= j[e]
        return lam
    for cl in classes:
        Q = rng.sample(cl, rng.randint(1, len(cl)))

        def make():
            j = [Fr(0)] * N
            for e in Q:
                j[e] = Fr(rng.randint(-9, 9) or 1, rng.randint(1, 5))
            return [lam_from_j(j)] + [generic(nv) for _ in range(H - 1)], None
        cs["instances"] += 1
        cs["instances H=%d" % H] += 1
        cs["|Q|>=2"] += (len(Q) >= 2)
        cs["zero"] += W_is_zero(nv, ed, H, make)
    if len(classes) >= 2:
        c1, c2 = rng.sample(classes, 2)
        e1, e2 = rng.choice(c1), rng.choice(c2)

        def make_ctrl():
            j = [Fr(0)] * N
            j[e1], j[e2] = Fr(rng.randint(1, 9)), Fr(rng.randint(1, 9))
            return [lam_from_j(j)] + [generic(nv) for _ in range(H - 1)], None
        cs["control (two classes)"] += 1
        cs["control nonzero"] += not W_is_zero(nv, ed, H, make_ctrl, npts=1)
    # cor:A8ser (a): maximal paths through degree-2 vertices
    deg = L.degrees(nv, ed)
    for v in range(nv):
        if deg[v] != 2:
            continue
        path_e, path_v = [], [v]
        ok = True
        for side in (0, 1):
            cur, prev_e = v, None
            inc = [e for e in range(N) if v in ed[e]]
            e = inc[side]
            while True:
                a_, b_ = ed[e]
                w = b_ if a_ == cur else a_
                if side:
                    path_e.append(e)
                    path_v.append(w)
                else:
                    path_e.insert(0, e)
                    path_v.insert(0, w)
                if deg[w] != 2 or w == v:
                    break
                nxt = [f for f in range(N) if w in ed[f] and f != e]
                cur, e = w, nxt[0]
        if path_v[0] == path_v[-1] or any(e in br for e in path_e):
            continue
        VP = sorted(set(path_v))
        cp["paths"] += 1
        cp["zero"] += W_is_zero(nv, ed, H, lambda: ([supported(nv, [VP])] + [generic(nv) for _ in range(H - 1)], None))
        outside = [x for x in range(nv) if x not in VP]
        if outside:
            ext = VP + [rng.choice(outside)]
            cp["control (+1 vertex)"] += 1
            cp["control nonzero"] += not W_is_zero(nv, ed, H, lambda: ([supported(nv, [ext])] +
                                                                       [generic(nv) for _ in range(H - 1)], None), npts=1)
        break
log("   series class: %s" % dict(cs))
log("   series paths: %s" % dict(cp))
check("thm:A8ser: Omega == 0 for lambda^1 = B^T j, supp j in a series class", cs["zero"] == cs["instances"],
      "%d/%d (|Q|>=2: %d); control nonzero %d/%d" % (cs["zero"], cs["instances"], cs["|Q|>=2"], cs["control nonzero"],
                                                    cs["control (two classes)"]))
check("cor:A8ser (a): supp lambda^1 in V(P), P a path of degree-2 interior vertices: Omega == 0", cp["zero"] == cp["paths"],
      "%d/%d; control (one vertex outside V(P)) nonzero %d/%d" % (cp["zero"], cp["paths"], cp["control nonzero"],
                                                                  cp["control (+1 vertex)"]))

head("cor:A8ser (b): D=2 atlas (n<=7): series classes by 2-edge cuts")
cb2 = Counter()
for g in ATL:
    if g["D"] != 2 or g["n"] < 2:
        continue
    nv, ed = g["nv"], [tuple(e) for e in g["edges"]]
    N = len(ed)
    deg = L.degrees(nv, ed)
    cls = {e: {e} for e in range(N)}
    for e, f in itertools.combinations(range(N), 2):
        if L.components(nv, [ed[k] for k in range(N) if k not in (e, f)]) > 1:
            cls[e].add(f)
            cls[f].add(e)
    big = {frozenset(c) for c in cls.values() if len(c) >= 2}
    cb2["graphs"] += 1
    ok = True
    for Q in big:
        cb2["classes |Q|>=2"] += 1
        if len(Q) != 2:
            ok = False
            continue
        ea, eb = sorted(Q)
        common = set(ed[ea]) & set(ed[eb])
        if len(common) != 1 or deg[next(iter(common))] != 2:
            ok = False
            continue
        v = next(iter(common))
        a = (set(ed[ea]) - {v}).pop()
        b = (set(ed[eb]) - {v}).pop()
        rest = [k for k in range(N) if k not in Q]
        for S in (rest, [ea], [eb]):
            l, c = L.loops_edges(nv, ed, S)
            ok &= (c == 1 and len(S) == 2 * l + 1)
        Vr = {x for k in rest for x in ed[k]}
        ok &= {a, b} <= Vr and len(rest) == 2 * (g["n"] - 1) + 1
    cb2["ok"] += ok
log("   %s" % dict(cb2))
check("cor:A8ser (b): |Q|>=2 => Q={e_a,e_b} at a degree-2 vertex; I-Q, {e_a}, {e_b} connected with |S| = 2l(S)+1",
      cb2["ok"] == cb2["graphs"], "%d/%d graphs (D=2, 2<=n<=7, all n; the corollary assumes n even); n=1 (C3): |Q|=3" %
      (cb2["ok"], cb2["graphs"]))
log("=" * 100)
log("v10c: %d FAIL; wall %.1f s" % (NFAIL, time.time() - T0))
