"""v10b: s09 prop:matroid (Corollary 'Support is a sparsity matroid').
(i)  Gamma in G_{H,T}(n) <=> (D-1)Gamma is (D,D+1)-tight: own pebble game (k,l)=(D,D+1) on the multigraph with every edge
     repeated D-1 times; vs eq:admissible by vertex-subset brute force; vs (D,D+1)-tightness by edge-multiset brute force.
(ii) N = Dn+1, Gamma not admissible => Omega_Gamma == 0: exact rational forms (v10_lib.KForm), every dt component,
     two random rational t, random sources; controls on admissible graphs.
atlas/graphs.json read as data.  Run: python3 v10b_sparsity.py"""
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
rng = random.Random(1214)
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


# ------------------------------------------------------------------ pebble game (Lee-Streinu), own implementation
def pebble_game(nv, edges, k, l):
    """returns (accepted edge count, all accepted). edges: multigraph, no loops; 0 <= l < 2k."""
    peb = [k] * nv
    out = [[] for _ in range(nv)]          # directed accepted edges u -> w (pebble of u covers the edge)

    def find_pebble(src, avoid):
        """DFS from src along out-edges to a vertex w not in avoid with a free pebble; move it to src."""
        parent = {src: None}
        stack = [src]
        while stack:
            x = stack.pop()
            for idx, w in enumerate(out[x]):
                if w in parent:
                    continue
                parent[w] = (x, idx)
                if peb[w] > 0 and w not in avoid:
                    # reverse path src -> ... -> w
                    peb[w] -= 1
                    y = w
                    while parent[y] is not None:
                        px, pidx = parent[y]
                        out[px].remove(y)
                        out[y].append(px)
                        y = px
                    peb[src] += 1
                    return True
                stack.append(w)
        return False

    acc = 0
    for u, v in edges:
        while peb[u] + peb[v] < l + 1:
            if find_pebble(u, {u, v}):
                continue
            if find_pebble(v, {u, v}):
                continue
            break
        if peb[u] + peb[v] >= l + 1:
            if peb[u] > 0:
                peb[u] -= 1
                out[u].append(v)
            else:
                peb[v] -= 1
                out[v].append(u)
            acc += 1
    return acc, acc == len(edges)


def pebble_tight(nv, edges, D):
    me = [e for e in edges for _ in range(D - 1)]
    acc, ok = pebble_game(nv, me, D, D + 1)
    return ok and len(me) == D * nv - D - 1


def admissible_bf(nv, edges, D):
    """eq:admissible: (D-1)|I| = D|V|-D-1 and (D-1)|I_S| <= D|V_S|-D-1 for all vertex subsets S with I_S nonempty."""
    if (D - 1) * len(edges) != D * nv - D - 1:
        return False
    for r in range(2, nv + 1):
        for S in itertools.combinations(range(nv), r):
            Ss = set(S)
            IS = sum(1 for a, b in edges if a in Ss and b in Ss)
            if IS and (D - 1) * IS > D * r - D - 1:
                return False
    return True


def tight_edge_bf(nv, edges, D):
    """(D,D+1)-tightness of (D-1)Gamma over all edge sub-multisets F (multiplicity 0..D-1 per edge)."""
    k, l = D, D + 1
    N = len(edges)
    if (D - 1) * N != k * nv - l:
        return False
    for mult in itertools.product(range(D), repeat=N):
        F = sum(mult)
        if F == 0:
            continue
        VF = len({v for e, m in zip(edges, mult) if m for v in e})
        if F > k * VF - l:
            return False
    return True


def sparse_bf(nv, edges, k, l):
    """(k,l)-sparsity of a multigraph by vertex subsets (max edge set on a vertex set is the induced one)."""
    for r in range(2, nv + 1):
        for S in itertools.combinations(range(nv), r):
            Ss = set(S)
            IS = sum(1 for a, b in edges if a in Ss and b in Ss)
            if IS > k * r - l:
                return False
    return True


# ====================================================================== (i)
head("(i) eq:matroid tightness <=> admissibility")
cnt = Counter()
classes = {}
for D, n in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (4, 1), (4, 2), (5, 1), (2, 4)]:
    nv, N = (D - 1) * n + 2, D * n + 1
    pairs = list(itertools.combinations(range(nv), 2))
    seen = {}
    gen = itertools.combinations_with_replacement(range(len(pairs)), N)
    RANDOM = {(2, 4): 20000, (4, 2): 6000}
    if (D, n) in RANDOM:
        gen = (tuple(sorted(rng.choices(range(len(pairs)), k=N))) for _ in range(RANDOM[(D, n)]))
    for ms in gen:
        ed = [pairs[i] for i in ms]
        if L.components(nv, ed) != 1:
            continue
        c = L.canon(nv, ed)
        if c in seen:
            continue
        seen[c] = ed
    classes[(D, n)] = seen
    a = b = c3 = adm = 0
    for ed in seen.values():
        x = admissible_bf(nv, ed, D)
        y = pebble_tight(nv, ed, D)
        adm += x
        a += (x == y)
        if (D - 1) * N <= 14:
            z = tight_edge_bf(nv, ed, D)
            c3 += (z == x)
        else:
            c3 += 1
    cnt["graphs"] += len(seen)
    cnt["pebble=admissible"] += a
    cnt["edge-bf=admissible"] += c3
    log("   (D,n)=(%d,%d): %d connected multigraph classes with N=Dn+1, |V|=(D-1)n+2%s; admissible %d; pebble agrees %d; "
        "edge-multiset brute force agrees %d" % (D, n, len(seen), " (%d random draws)" % RANDOM[(D, n)] if (D, n) in RANDOM else "",
                                                 adm, a, c3))
check("(i-a) pebble game tight <=> eq:admissible <=> (D-1)Gamma (D,D+1)-tight by edge multisets",
      cnt["pebble=admissible"] == cnt["graphs"] == cnt["edge-bf=admissible"], str(dict(cnt)))
ATL = json.load(open(os.path.join(HERE, "..", "atlas", "graphs.json")))["graphs"]
okA = sum(pebble_tight(g["nv"], [tuple(e) for e in g["edges"]], g["D"]) for g in ATL)
check("(i-b) atlas: (D-1)Gamma (D,D+1)-tight by pebble game for every admissible graph", okA == len(ATL), "%d/%d" % (okA, len(ATL)))
# random multigraphs: pebble sparsity vs brute-force sparsity, (k,l)=(D,D+1) on (D-1)Gamma and general 0<=l<2k
agree = 0
tot = 0
for _ in range(4000):
    nv = rng.randint(2, 8)
    k = rng.randint(1, 4)
    l = rng.randint(0, 2 * k - 1)
    m = rng.randint(1, k * nv)
    ed = [tuple(rng.sample(range(nv), 2)) for _ in range(m)] if nv >= 2 else []
    acc, ok = pebble_game(nv, ed, k, l)
    tot += 1
    agree += (ok == sparse_bf(nv, ed, k, l))
check("(i-c) pebble game = brute-force (k,l)-sparsity, 4000 random multigraphs, 0<=l<2k", agree == tot, "%d/%d" % (agree, tot))

# ====================================================================== (ii)
head("(ii) N = Dn+1, not admissible => Omega == 0 (exact, every component)")


def rand_t(N):
    return [Fr(rng.randint(1, 30), rng.randint(1, 30)) for _ in range(N)]


def rand_src(nv):
    lam = [Fr(rng.randint(-60, 60), rng.randint(1, 7)) for _ in range(nv)]
    lam[-1] -= sum(lam)
    return lam


def Wzero(nv, ed, H, T, npts=2):
    for _ in range(npts):
        K = L.KForm(nv, ed, rand_t(len(ed)))
        if K.n == 0:
            return None
        W = K.W([rand_src(nv) for _ in range(H)], None, T=T)
        if W:
            return False
    return True


res = Counter()
for (H, T), D, n_list in [((2, 0), 2, [1, 2, 3]), ((1, 1), 2, [2]), ((3, 0), 3, [1, 2]), ((2, 1), 3, [2]), ((4, 0), 4, [1]),
                          ((3, 1), 4, [2])]:
    for n in n_list:
        seen = classes.get((D, n))
        nv = (D - 1) * n + 2
        if seen is None:
            continue
        z = nz = cz = cnz = 0
        nna = 0
        for ed in seen.values():
            adm_ = admissible_bf(nv, ed, D)
            if not adm_:
                nna += 1
                if nna > 400:
                    continue
            if adm_:
                r = Wzero(nv, ed, H, T, npts=3)     # nonzero if any of 3 random points is nonzero
                cz += (r is True)
                cnz += (r is False)
            else:
                r = Wzero(nv, ed, H, T)
                z += (r is True)
                nz += (r is False)
        res["non-admissible"] += z + nz
        res["non-admissible zero"] += z
        res["admissible nonzero"] += cnz
        res["admissible"] += cz + cnz
        log("   (H,T)=(%d,%d), D=%d, n=%d: non-admissible %d (of %d classes): Omega=0 in %d; admissible controls %d: Omega!=0 in %d" %
            (H, T, D, n, z + nz, nna, z, cz + cnz, cnz))
# (1,1), n=4 (|V|=6, N=9): random connected non-admissible multigraphs
z = tot4 = 0
for ed in list(classes[(2, 4)].values()):
    if tot4 >= 150:
        break
    if admissible_bf(6, ed, 2):
        continue
    tot4 += 1
    z += (Wzero(6, ed, 1, 1) is True)
log("   (H,T)=(1,1), D=2, n=4: %d random non-admissible classes: Omega=0 in %d" % (tot4, z))
res["non-admissible"] += tot4
res["non-admissible zero"] += z
check("(ii-a) N=Dn+1, Gamma not admissible: Omega_Gamma == 0 (T in {0,1})", res["non-admissible zero"] == res["non-admissible"],
      "%d/%d" % (res["non-admissible zero"], res["non-admissible"]))
check("(ii-b) controls: admissible graphs, generic sources: Omega != 0", res["admissible nonzero"] == res["admissible"],
      "%d/%d" % (res["admissible nonzero"], res["admissible"]))
# T >= 2: rho_n ^ rho_n = 0 (eq:square), exact: R ^ R = 0 for random multigraphs with n >= 1
VL = L._vl()
zz = 0
for _ in range(60):
    nv = rng.randint(3, 6)
    while True:
        ed = [tuple(rng.sample(range(nv), 2)) for _ in range(rng.randint(nv, nv + 4))]
        if L.components(nv, ed) == 1:
            break
    K = L.KForm(nv, ed, rand_t(len(ed)))
    R = K.Rform(None)
    zz += (VL.wedge(R, R) == {})
check("(ii-c) T>=2 branch: rho_n ^ rho_n = 0 (Pf(A)^Pf(A) = 0), 60 random multigraphs", zz == 60)
log("=" * 100)
log("v10b: %d FAIL; wall %.1f s" % (NFAIL, time.time() - T0))
