"""v10a: s07 lem:reach-critical, thm:reach-nf, prop:reach-spqr, thm:reach, cor:reach-kernel (formal Beta products),
prop:reach-y0, prop:reach-cost (move count, worklist linearity, #alpha_C).
Own code: v10_lib (canonical form, enumeration of frak G by ear augmentation, S/P moves, K4-minor search by
deletion/contraction, triconnected components by brute-force split pairs); v9lib.sp_tree (own TTSP decomposition).
atlas/graphs.json read as data only.
Run: python3 v10a_moves.py"""
import itertools
import json
import math
import os
import random
import sys
import time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v10_lib as L  # noqa: E402
import v9lib as V9  # noqa: E402

T0 = time.time()
QUICK = os.environ.get("V10_QUICK") == "1"     # development only; the recorded run uses the defaults
EMAX = 8 if QUICK else 12          # DP over isomorphism classes
EMAX_CP = 7 if QUICK else 11       # critical pairs
EMAX_LAB = 7 if QUICK else 9       # labelled, all orders
EMAX_SPQR = 7 if QUICK else 10
rng = random.Random(20261214)
NFAIL = 0


def log(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    global NFAIL
    NFAIL += (not ok)
    log(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


NDIS = 0


def disagree(name, detail=""):
    global NDIS
    NDIS += 1
    log("DISAGREE " + name + ("  " + detail if detail else ""))


def head(s):
    log("-" * 100)
    log("%s   [t=%.1fs]" % (s, time.time() - T0))


B2 = L.canon(2, [(0, 1), (0, 1)])
B3 = L.canon(2, [(0, 1)] * 3)
C3 = L.canon(3, [(0, 1), (1, 2), (2, 0)])
K4E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
K4 = L.canon(4, K4E)


def irreducible_shape(nv, ed):
    return (nv == 2 and len(ed) == 2) or (L.is_simple(ed) and min(L.degrees(nv, ed)) >= 3)


# ====================================================================== A. enumeration
head("A. enumeration of frak G (2-connected loopless multigraphs, |E|>=2) by ear augmentation, own IR canonical form")
BY = L.enumerate_frak(EMAX)
ALL = {}
for E in BY:
    ALL.update(BY[E])
log("counts |E|=2..%d: %s" % (EMAX, [len(BY[E]) for E in sorted(BY)]))
check("A1 every enumerated graph 2-connected, loopless", all(L.two_connected(*g) for g in ALL.values()))
# independent brute force |E| <= 7: all multisets of vertex pairs on k vertices, networkx multigraph isomorphism
import networkx as nx  # noqa: E402
bf = Counter()
for E in range(2, 8):
    for k in range(2, E + 1):
        pairs = list(itertools.combinations(range(k), 2))
        buckets = {}
        for ms in itertools.combinations_with_replacement(range(len(pairs)), E):
            ed = [pairs[i] for i in ms]
            if len({v for e in ed for v in e}) != k or not L.two_connected(k, ed):
                continue
            G = nx.MultiGraph()
            G.add_nodes_from(range(k))
            G.add_edges_from(ed)
            key = (tuple(sorted(L.degrees(k, ed))), tuple(sorted(Counter(frozenset(e) for e in ed).values())))
            lst = buckets.setdefault(key, [])
            if any(nx.is_isomorphic(G, X) for X in lst):
                continue
            lst.append(G)
            bf[E] += 1
check("A2 brute force (all multisets, networkx multigraph isomorphism) = ear enumeration, |E|<=7",
      all(bf[E] == len(BY[E]) for E in range(2, 8)), "bf %s" % [bf[E] for E in range(2, 8)])
simple_nx = Counter(G.number_of_edges() for G in nx.graph_atlas_g()[1:]
                    if G.number_of_nodes() >= 3 and nx.is_biconnected(G) and G.number_of_edges() <= EMAX)
simple_me = Counter(E for E in BY for (nv, ed) in BY[E].values() if L.is_simple(ed) and nv <= 7)
check("A3 simple members with |V|<=7 = networkx graph atlas biconnected graphs, every |E|<=%d" % EMAX,
      simple_nx == simple_me, str(sorted(simple_me.items())))

# ====================================================================== B. critical pairs
head("B. lem:reach-critical: closure, local confluence (<=1 step each side), table rows; labelled joins")
SUCC = {}


def succ(c):
    if c not in SUCC:
        SUCC[c] = L.sp_succ(*L.from_cert(c))
    return SUCC[c]


def nm(name):
    return name if name[0] == "S" else ("P", frozenset(name[1]))


rows = Counter()
bad = Counter()
lab_fail = Counter()
npairs = 0
nclose = 0
for E in range(2, EMAX_CP + 1):
    for c, (nv, ed) in BY[E].items():
        st = L.Lab.start(nv, ed)
        mv = st.moves()
        res = []
        for name, beta, s2 in mv:
            nv2, ed2 = s2.plain()
            nclose += 1
            if not (L.two_connected(nv2, ed2) and len(ed2) == E - 1):
                bad["closure"] += 1
            res.append((name, s2, L.canon(nv2, ed2), {nm(x[0]): x[2].key() for x in s2.moves()}))
        nbr = {}
        for a, b, _, _ in st.edges:
            nbr.setdefault(a, set()).add(b)
            nbr.setdefault(b, set()).add(a)
        for (n1, s1, c1, m1), (n2, s2, c2, m2) in itertools.combinations(res, 2):
            npairs += 1
            if not (c1 == c2 or c2 in succ(c1) or c1 in succ(c2) or (succ(c1) & succ(c2))):
                bad["unlabelled join"] += 1
            k1, k2 = s1.key(), s2.key()
            v1s, v2s = set(m1.values()), set(m2.values())
            if not (k1 == k2 or k2 in v1s or k1 in v2s or (v1s & v2s)):
                lab_fail[c] += 1
            # table rows
            if n1[0] == "S" and n2[0] == "S":
                v1, v2 = n1[1], n2[1]
                if v2 not in nbr[v1]:
                    rows["S,S nonadjacent"] += 1
                    ok = nv >= 4 and ("S", v2) in m1 and ("S", v1) in m2 and m1[("S", v2)] == m2[("S", v1)]
                    bad["S,S nonadjacent: S_v2 G1 = S_v1 G2, |V|>=4"] += (not ok)
                else:
                    u = (nbr[v1] - {v2}).pop()
                    w = (nbr[v2] - {v1}).pop()
                    if u != w:
                        rows["S,S adjacent u!=w"] += 1
                        bad["S,S adjacent u!=w: G1 iso G2"] += (c1 != c2)
                    else:
                        rows["S,S adjacent u=w"] += 1
                        bad["S,S u=w: G=C3, G1 iso G2 iso B2"] += not (c == C3 and c1 == c2 == B2)
            elif n1[0] == "P" and n2[0] == "P":
                o = set(n1[1]) & set(n2[1])
                if not o:
                    rows["P,P disjoint"] += 1
                    ok = E >= 4 and nm(n2) in m1 and nm(n1) in m2 and m1[nm(n2)] == m2[nm(n1)]
                    bad["P,P disjoint: P_e'f' G1 = P_ef G2, |E|>=4"] += (not ok)
                else:
                    rows["P,P sharing an edge"] += 1
                    bad["P_ef,P_eg: G1 iso G2"] += (c1 != c2)
            else:
                (nS, mS), (nP, mP) = ((n1, m1), (n2, m2)) if n1[0] == "S" else ((n2, m2), (n1, m1))
                v = nS[1]
                pe = [e for e in st.edges if e[2] in nP[1]]
                rows["S,P"] += 1
                if any(v in (e[0], e[1]) for e in pe):
                    bad["S,P: v in boundary of e"] += 1
                ok = E >= 4 and nm(nP) in mS and nS in mP and mS[nm(nP)] == mP[nS]
                bad["S,P: P_ef G1 = S_v G2, |E|>=4"] += (not ok)
log("graphs |E|<=%d: %d; moves (closure checks): %d; move pairs: %d" %
    (EMAX_CP, sum(len(BY[E]) for E in range(2, EMAX_CP + 1)), nclose, npairs))
log("row counts: %s" % dict(rows))
check("B1 closure: G'in frak G, |E'|=|E|-1", bad["closure"] == 0, "%d/%d" % (nclose - bad["closure"], nclose))
check("B2 every pair joinable in <=1 step each side (up to isomorphism)", bad["unlabelled join"] == 0,
      "%d/%d" % (npairs - bad["unlabelled join"], npairs))
for k in ["S,S nonadjacent: S_v2 G1 = S_v1 G2, |V|>=4", "S,S adjacent u!=w: G1 iso G2", "S,S u=w: G=C3, G1 iso G2 iso B2",
          "S,P: v in boundary of e", "S,P: P_ef G1 = S_v G2, |E|>=4", "P,P disjoint: P_e'f' G1 = P_ef G2, |E|>=4",
          "P_ef,P_eg: G1 iso G2"]:
    check("B3 row: " + k, bad[k] == 0, "failures %d" % bad[k])
check("B4 labelled (edge sets, alpha labels) joins in <=1 step except exactly at C3 and B3",
      set(lab_fail) <= {C3, B3} and C3 in lab_fail and B3 in lab_fail,
      "failing classes %s" % [("C3" if x == C3 else "B3" if x == B3 else str(x)) for x in lab_fail])

# ====================================================================== C. normal form (iso classes, all orders)
head("C. thm:reach-nf over isomorphism classes, all move orders (DP over the reduction graph), |E|<=%d" % EMAX)
NF, PS = {}, {}
nbranch = 0
for E in range(2, EMAX + 1):
    for c, (nv, ed) in BY[E].items():
        mv = L.sp_moves(nv, ed)
        if not mv:
            NF[c] = {c}
            PS[c] = {(0, 0)}
            continue
        kinds = {}
        for kind, _, nv2, ed2 in mv:
            kinds.setdefault(L.canon(nv2, ed2), set()).add(kind)
        nbranch += (len(kinds) >= 2)
        NF[c] = set().union(*[NF[s] for s in kinds])
        PS[c] = {(a + (k == "S"), b + (k == "P")) for s, ks in kinds.items() for k in ks for a, b in PS[s]}
irr = [c for c in ALL if not L.sp_moves(*ALL[c])]
check("C1 nf unique for every G (all orders)", all(len(v) == 1 for v in NF.values()),
      "%d graphs, %d with >=2 distinct successor classes" % (len(NF), nbranch))
check("C2 irreducible <=> B2 or (simple, min degree >=3)", all(irreducible_shape(*ALL[c]) == (c in irr) for c in ALL),
      "%d irreducible classes" % len(irr))
okc = True
for c, (nv, ed) in ALL.items():
    (C,) = NF[c]
    nvC, edC = L.from_cert(C)
    h, hC = L.cyclomatic(nv, ed), L.cyclomatic(nvC, edC)
    okc &= PS[c] == {(nv - nvC, h - hC)}
check("C3 #S = |V|-|V_C|, #P = h-h_C on every path", okc)

head("C'. labelled normal form, all orders (DFS with memo), |E|<=%d: unique C[c->N_c], alpha_C, Beta products" % EMAX_LAB)


def prodkey(cnt, h=None):
    """formal Gamma product; h given: labels reduced modulo sum_e alpha_e = q h (alpha_{N-1} eliminated)."""
    if h is not None:
        red = Counter()
        for k, v in cnt.items():
            c = k[-2]
            kk = tuple(x - c for x in k[:-2]) + (0, k[-1] + c * h)
            red[kk] += v
        cnt = red
    return tuple(sorted((k, v) for k, v in cnt.items() if v != 0))


def beta_counter(beta):
    (n1, n2), (d,) = beta
    c = Counter()
    c[n1] += 1
    c[n2] += 1
    c[d] -= 1
    return c


def bigon_counter(st):
    (a1, b1, o1, l1), (a2, b2, o2, l2) = st.edges
    q = tuple([0] * (len(l1) - 1) + [1])
    c = Counter()
    c[l1] += 1
    c[l2] += 1
    c[q] -= 1
    return c


def all_orders(nv, ed):
    """{(final key, product counter key incl. bigon factor if final is B2)} over all S/P orders."""
    memo = {}

    def F(st):
        k = st.key()
        if k in memo:
            return memo[k]
        mv = st.moves()
        if not mv:
            if len(st.verts) == 2 and len(st.edges) == 2:
                out = {(None, prodkey(bigon_counter(st)))}     # B2: final labels differ by order; keep product only
            else:
                out = {(k, ())}
        else:
            out = set()
            for name, beta, s2 in mv:
                bc = beta_counter(beta)
                for fk, pk in F(s2):
                    cc = Counter(dict(pk))
                    cc.update(bc)
                    out.add((fk, prodkey(cc)))
        memo[k] = out
        return out
    return F(L.Lab.start(nv, ed)), len(memo)


def check_final(nv, ed, fkey):
    """alpha_C(c) = sum_{N_c} alpha - q h(N_c); N_c two-terminal SP between its ends; G = C[c->N_c] (partition)."""
    verts, edges = fkey
    N = len(ed)
    ok = True
    used = set()
    inner_all = []
    for a, b, oset, lab in edges:
        Nc = [ed[i] for i in sorted(oset)]
        vs = {v for e in Nc for v in e}
        h = len(Nc) - len(vs) + 1
        exp = tuple([1 if i in oset else 0 for i in range(N)] + [-h])
        ok &= lab == exp
        ok &= V9.sp_tree([tuple(e) for e in Nc], a, b) is not None
        ok &= not (used & oset)
        used |= oset
        inner = vs - {a, b}
        ok &= not (inner & set(verts))
        inner_all.append(inner)
    ok &= used == set(range(N))
    for x, y in itertools.combinations(inner_all, 2):
        ok &= not (x & y)
    return ok


cnt = Counter()
for E in range(2, EMAX_LAB + 1):
    for c, (nv, ed) in BY[E].items():
        res, nstates = all_orders(nv, ed)
        cnt["graphs"] += 1
        cnt["states"] += nstates
        finals = {fk for fk, _ in res}
        hG = L.cyclomatic(nv, ed)
        prods_free = {pk for _, pk in res}
        prods = {prodkey(Counter(dict(pk)), hG) for _, pk in res}
        cnt["products equal as free linear forms"] += (len(prods_free) == 1)
        (C,) = NF[c]
        if C == B2:
            cnt["B2"] += 1
            cnt["B2 product unique"] += (len(prods) == 1 and finals == {None})
        else:
            cnt["C!=B2"] += 1
            cnt["C!=B2 labelled final unique"] += (len(finals) == 1)
            cnt["C!=B2 product unique"] += (len(prods) == 1)
            cnt["C!=B2 product unique as free linear forms"] += (len(prods_free) == 1)
            if len(finals) == 1:
                cnt["C!=B2 alpha_C, N_c SP, partition"] += check_final(nv, ed, next(iter(finals)))
log(dict(cnt))
check("C4 C!=B2: labelled nf (V_C, edge sets N_c, labels) identical over all orders",
      cnt["C!=B2 labelled final unique"] == cnt["C!=B2"], "%d/%d" % (cnt["C!=B2 labelled final unique"], cnt["C!=B2"]))
check("C5 C!=B2: alpha_C(c) = sum_{N_c} alpha - q h(N_c), N_c two-terminal SP (v9lib.sp_tree), G = C[c->N_c]",
      cnt["C!=B2 alpha_C, N_c SP, partition"] == cnt["C!=B2"])
check("C6 formal Beta products (Gamma multisets, modulo sum alpha = q h) path-independent: C!=B2 (beta_Gamma), B2 (bigon included)",
      cnt["C!=B2 product unique"] == cnt["C!=B2"] and cnt["B2 product unique"] == cnt["B2"],
      "%d + %d classes" % (cnt["C!=B2"], cnt["B2"]))

# atlas graphs: 6 random orders
head("C''. atlas graphs (17,236; graphs.json as data): 6 random orders each")
ATL = json.load(open(os.path.join(HERE, "..", "atlas", "graphs.json")))["graphs"]
if QUICK:
    ATL = [g for g in ATL if g["nv"] <= 8 or g["id"] == "D2n5-11"]
ca = Counter()
NFATL = {}
for g in ATL:
    nv, ed = g["nv"], [tuple(e) for e in g["edges"]]
    outs = []
    for r in range(6):
        st, path, betas = L.reduce_random(nv, ed, rng)
        pc = Counter()
        for b in betas:
            pc.update(beta_counter(b))
        if len(st.verts) == 2 and len(st.edges) == 2:
            pc.update(bigon_counter(st))
        outs.append((st, prodkey(pc, L.cyclomatic(nv, ed)), len(path)))
    cs = {L.canon(*s.plain()) for s, _, _ in outs}
    ca["graphs"] += 1
    ca["nf iso over orders"] += (len(cs) == 1)
    C = cs.pop()
    NFATL[g["id"]] = (C, outs[0][2])
    ca["product equal"] += (len({p for _, p, _ in outs}) == 1)
    if C != B2:
        ca["C!=B2"] += 1
        ca["labelled equal"] += (len({s.key() for s, _, _ in outs}) == 1)
        ca["alpha_C ok"] += check_final(nv, ed, outs[0][0].key())
nfdp = [(NF[L.canon(g["nv"], [tuple(e) for e in g["edges"]])] == {NFATL[g["id"]][0]}) for g in ATL if g["ne"] <= EMAX]
log(dict(ca))
check("C7a atlas graphs with |E|<=%d: random-order nf = DP nf (all orders)" % EMAX, all(nfdp), "%d/%d" % (sum(nfdp), len(nfdp)))
check("C7 atlas: nf isomorphic over 6 orders", ca["nf iso over orders"] == ca["graphs"], "%d/%d" % (ca["nf iso over orders"], ca["graphs"]))
check("C8 atlas C!=B2: labelled nf and alpha_C equal over orders", ca["labelled equal"] == ca["C!=B2"] == ca["alpha_C ok"],
      "%d/%d" % (ca["labelled equal"], ca["C!=B2"]))
check("C9 atlas: formal Gamma products (modulo sum alpha = q h) equal over orders (bigon factor included)",
      ca["product equal"] == ca["graphs"], "%d/%d" % (ca["product equal"], ca["graphs"]))
tab = Counter()
for g in ATL:
    tab[(g["D"], g["n"], NFATL[g["id"]][0])] += 1
names = {B2: "B2", K4: "K4", L.canon(5, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 0), (4, 1), (4, 2), (4, 3)]): "W4",
         L.canon(6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]): "prism",
         L.canon(6, [(a, b) for a in range(3) for b in range(3, 6)]): "K33",
         L.canon(5, [e for e in itertools.combinations(range(5), 2) if e != (0, 1)]): "K5-e",
         L.canon(6, [(0, 1), (0, 2), (0, 4), (1, 3), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5), (4, 5)]): "G610"}
TEXT_ATLAS = {(2, 4): (13, 5, 5, [("K4", 4), ("W4", 2), ("K33", 1)]), (2, 5): (70, 12, 14, [("K4", 20), ("W4", 13), ("K5-e", 5)]),
              (2, 6): (608, 39, 69, [("K4", 95), ("W4", 86), ("G610", 62)]),
              (2, 7): (7222, 136, 499, [("W4", 513), ("G610", 508), ("K4", 478)]),
              (3, 4): (230, 66, 5, [("K4", 83), ("W4", 42), ("prism", 28)]),
              (3, 5): (6856, 618, 19, [("K4", 1391), ("W4", 1190), ("G610", 681)]),
              (4, 4): (1798, 317, 5, [("K4", 622), ("prism", 388), ("W4", 358)]),
              (3, 3): (16, 10, 2, [("K4", 6)]), (6, 3): (242, 111, 2, [("K4", 131)]),
              (2, 3): (3, 2, 2, [("K4", 1)]), (4, 3): (42, 22, 2, [("K4", 20)]), (5, 3): (116, 60, 2, [("K4", 56)])}
for (D, n), (tG, tB2, tcl, tlist) in sorted(TEXT_ATLAS.items()):
    row = sorted(((v, names.get(C, "(%d,%d)" % (C[0], len(C[1])))) for (d, m, C), v in tab.items() if (d, m) == (D, n)),
                 key=lambda x: -x[0])
    if not row:
        continue
    others = [x for x in row if x[1] != "B2"]
    mine = {nm_: v for v, nm_ in others}
    nG, nB = sum(v for v, _ in row), sum(v for v, nm_ in row if nm_ == "B2")
    log("   eq:reach-atlas (D,n)=(%d,%d): |G|=%d, B2=%d, #classes=%d, other classes (name or (|V|,|E|)): %s" %
        (D, n, nG, nB, len(row), others[:5]))
    listed_ok = all(mine.get(k) == v for k, v in tlist)
    largest_ok = all(v <= min(x for _, x in tlist) for v, k in others if k not in dict(tlist)) if len(tlist) == 3 else \
        len(others) == len(tlist)
    ok = (nG, nB, len(row)) == (tG, tB2, tcl) and listed_ok
    check("C10 eq:reach-atlas row (%d,%d): |G|, B2, #classes, listed class counts" % (D, n), ok)
    if ok and not largest_ok:
        disagree("eq:reach-atlas row (%d,%d) 'largest other classes' %s" % (D, n, tlist),
                 "omits %s" % [(k, v) for v, k in others if k not in dict(tlist) and v > min(x for _, x in tlist)])

# ====================================================================== D. SPQR
head("D. prop:reach-spqr: own triconnected components (split pairs + merge)")


def spqr_checks(nv, ed, C):
    nodes, tadj, N = L.spqr_tree(nv, ed)
    Rg = Counter(L.skeleton_cert(K) for t, K in nodes if t == "R")
    nvC, edC = L.from_cert(C)
    nodesC, tadjC, NC = L.spqr_tree(nvC, edC)
    Rc = Counter(L.skeleton_cert(K) for t, K in nodesC if t == "R")
    r = {}
    r["R-skeletons equal"] = Rg == Rc
    r["nf=B2 <=> no R"] = (C == B2) == (not Rg)
    if C != B2:
        leaves_ok = all(nodesC[k][0] == "R" for k in tadjC if len(tadjC[k]) <= 1)
        s_ok = p_ok = True
        for t, K in nodesC:
            real = [e for e in K if e[0] < NC]
            if t == "S":
                cnt_v = Counter(v for _, a, b in real for v in (a, b))
                s_ok &= all(x <= 1 for x in cnt_v.values())
            if t == "P":
                p_ok &= len(real) <= 1
        r["leaves R"] = leaves_ok
        r["S: no consecutive real"] = s_ok
        r["P: <=1 real"] = p_ok
    sane = True
    for t, K in nodes + nodesC:
        if t == "R":
            vs = sorted({v for _, a, b in K for v in (a, b)})
            rl = {v: i for i, v in enumerate(vs)}
            ek = [(rl[a], rl[b]) for _, a, b in K]
            sane &= L.is_simple(ek) and len(vs) >= 4 and all(
                L.components(len(vs), ek, (x, y)) == 1 for x, y in itertools.combinations(range(len(vs)), 2))
    r["R nodes simple 3-connected"] = sane
    return r, len([1 for t, _ in nodes if t == "R"])


def two_sum_graph(rng):
    cores = [(4, K4E), (5, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 0), (4, 1), (4, 2), (4, 3)]),
             (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
             (6, [(a, b) for a in range(3) for b in range(3, 6)]), (5, list(itertools.combinations(range(5), 2)))]
    nv, ed = rng.choice(cores)
    ed = list(ed)
    for _ in range(rng.randint(1, 2)):
        nv2, ed2 = rng.choice(cores)
        a, b = rng.choice(ed)
        x, y = rng.choice(ed2)
        rl = {}
        k = nv
        for v in range(nv2):
            if v == x:
                rl[v] = a
            elif v == y:
                rl[v] = b
            else:
                rl[v] = k
                k += 1
        new = [(rl[p], rl[q]) for p, q in ed2 if {p, q} != {x, y}]
        if rng.random() < 0.5:
            ed = [e for e in ed if set(e) != {a, b}] + new + ([(a, b)] if rng.random() < 0.5 else [])
        else:
            ed = ed + new
        nv = k
    for _ in range(rng.randint(0, 6)):
        r = rng.random()
        if r < 0.5:
            i = rng.randrange(len(ed))
            a, b = ed[i]
            ed[i] = (a, nv)
            ed.append((nv, b))
            nv += 1
        else:
            ed.append(rng.choice(ed))
    return nv, ed


sc = Counter()
tot = Counter()
seen_C = {}
sources = [("frak G |E|<=%d" % EMAX_SPQR, [(c, g) for E in range(2, EMAX_SPQR + 1) for c, g in BY[E].items()]),
           ("atlas", [(NFATL[g["id"]][0], (g["nv"], [tuple(e) for e in g["edges"]])) for g in ATL])]
rnd = []
for _ in range(400):
    nv, ed = two_sum_graph(rng)
    if L.two_connected(nv, ed):
        rnd.append((None, (nv, ed)))
sources.append(("random 2-sums of K4/W4/prism/K33/K5 + subdivisions/parallels", rnd))
for label, lst in sources:
    loc = Counter()
    nR = Counter()
    for c, (nv, ed) in lst:
        if label.startswith("frak"):
            (C,) = NF[c]
        elif label == "atlas":
            C = c
        else:
            st, _, _ = L.reduce_random(nv, ed, rng)
            C = L.canon(*st.plain())
            st2, _, _ = L.reduce_random(nv, ed, rng)
            loc["nf iso (2 orders)"] += (L.canon(*st2.plain()) == C)
        r, k = spqr_checks(nv, ed, C)
        nR[k] += 1
        loc["graphs"] += 1
        for key, v in r.items():
            loc[key] += v
            tot[key] += (not v)
        if C != B2:
            loc["C!=B2"] += 1
            seen_C[C] = True
    log("  %s: %s; R-node count distribution %s" % (label, dict(loc), dict(sorted(nR.items()))))
for key in ["R-skeletons equal", "nf=B2 <=> no R", "leaves R", "S: no consecutive real", "P: <=1 real",
            "R nodes simple 3-connected"]:
    check("D1 " + key, tot[key] == 0, "failures %d" % tot[key])
# Step 3: bridges of separation pairs of irreducible C
npair = nbr_ = nfail = 0
for C in seen_C:
    nv, ed = L.from_cert(C)
    comp = [(i, a, b) for i, (a, b) in enumerate(ed)]
    for x, y in itertools.combinations(range(nv), 2):
        cls = L._sep_classes(comp, x, y)
        big = [k for k in cls if len(k) >= 2]
        if len(cls) >= 2 and len([k for k in cls if not (len(k) == 1 and set(k[0][1:]) == {x, y})]) >= 2:
            npair += 1
            for k in big:
                nbr_ += 1
                vs = sorted({v for _, a, b in k for v in (a, b)} | {x, y})
                rl = {v: i for i, v in enumerate(vs)}
                eb = [(rl[a], rl[b]) for _, a, b in k] + [(rl[x], rl[y])]
                nfail += not L.k4_minor(len(vs), eb)
check("D2 Step 3: every bridge beta (|E(beta)|>=2) of a separation pair {x,y} of an irreducible C: K4 minor in beta+xy",
      nfail == 0, "%d non-bigon nf classes, %d separation pairs, %d bridges" % (len(seen_C), npair, nbr_))

# ====================================================================== E. reach
head("E. thm:reach: closed classes, closure counterexample, nf=B2 <=> no K4 minor <=> SP; admissible graphs in frak G")


def reach_set(c):
    out, stack = {c}, [c]
    while stack:
        x = stack.pop()
        for y in succ(x):
            if y not in out:
                out.add(y)
                stack.append(y)
    return out


allc = list(ALL)
ntest = nok = 0
REACH = {}
big = [c for c in allc if len(ALL[c][1]) >= 7]
for c in rng.sample(big, min(400, len(big))):
    R = reach_set(c)
    (C,) = NF[c]
    pool = [x for x in allc if len(ALL[x][1]) <= len(ALL[c][1])]
    for _ in range(15):
        X = rng.sample(sorted(R), min(len(R), rng.randint(1, 3))) if rng.random() < 0.6 else []
        X += rng.sample(pool, rng.randint(0, 3))
        Ccl = set()
        for x in X:
            Ccl |= reach_set(x)
        ntest += 1
        nok += (bool(R & Ccl) == (C in Ccl))
check("E1 G ->* Cl <=> nf(G) in Cl, Cl = S/P-closure of random sets", nok == ntest, "%d/%d (400 graphs x 15 classes)" % (nok, ntest))
# every H in Reach(G) has nf(H) = nf(G): implied by C1 (NF sets are unions over successors); explicit
okE2 = all(NF[h] == NF[c] for c in rng.sample(allc, min(500, len(allc))) for h in reach_set(c))
check("E2 nf(H) = nf(G) for every H in Reach(G) (500 random G)", okE2)
G1 = L.canon(5, [(0, 4), (4, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])          # K4, edge 01 subdivided once
G2e = [(0, 4), (4, 5), (5, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]              # subdivided twice
check("E3 closure needed: Cl={K4 with one edge subdivided once}, G (subdivided twice): G -> Cl, nf(G)=K4 not in Cl, Cl not closed",
      G1 in succ(L.canon(6, G2e)) and NF[L.canon(6, G2e)] == {K4} and K4 in succ(G1))
k4c = Counter()
for c, (nv, ed) in ALL.items():
    if len(ed) > 10:
        continue
    (C,) = NF[c]
    a = (C == B2)
    b = not L.k4_minor(nv, ed)
    sps = {V9.sp_tree([tuple(e) for e in ed], e[0], e[1]) is not None for e in ed}
    k4c["graphs"] += 1
    k4c["agree"] += (len(sps) == 1 and a == b == sps.pop())
    k4c["B2"] += a
check("E4 frak G |E|<=10: nf=B2 <=> no K4 minor (deletion/contraction search) <=> SP (TTSP at every edge)",
      k4c["agree"] == k4c["graphs"], "%d/%d, nf=B2: %d" % (k4c["agree"], k4c["graphs"], k4c["B2"]))
ka = Counter()
for g in ATL:
    nv, ed = g["nv"], [tuple(e) for e in g["edges"]]
    C = NFATL[g["id"]][0]
    sp = V9.sp_tree(ed, ed[0][0], ed[0][1]) is not None
    ka["graphs"] += 1
    ka["in frak G (2-conn, simple)"] += (L.two_connected(nv, ed) and L.is_simple(ed))
    ka["nf=B2 <=> SP"] += ((C == B2) == sp)
    if nv <= 8:
        ka["K4 tested"] += 1
        ka["nf=B2 <=> no K4"] += ((C == B2) == (not L.k4_minor(nv, ed)))
log(dict(ka))
check("E5 atlas: every admissible graph 2-connected and simple (in frak G)", ka["in frak G (2-conn, simple)"] == ka["graphs"])
check("E6 atlas: nf=B2 <=> SP (TTSP); nf=B2 <=> no K4 minor (|V|<=8)",
      ka["nf=B2 <=> SP"] == ka["graphs"] and ka["nf=B2 <=> no K4"] == ka["K4 tested"],
      "%d/%d; %d/%d" % (ka["nf=B2 <=> SP"], ka["graphs"], ka["nf=B2 <=> no K4"], ka["K4 tested"]))

# ====================================================================== F. cost
head("F. prop:reach-cost: #moves, linear-time worklist, #alpha_C")
okF = all(len(ALL[c][1]) - len(L.from_cert(next(iter(NF[c])))[1]) == sum(next(iter(PS[c]))) <= len(ALL[c][1]) - 2
          for c in ALL)
check("F1 frak G |E|<=12: #moves = |E|-|E_C| <= |E|-2 (every path)", okF)
fa = Counter()
for g in ATL:
    D, n, nv = g["D"], g["n"], g["nv"]
    mvs = NFATL[g["id"]][1]
    fa["graphs"] += 1
    fa["ok"] += (mvs <= D * n - 1 <= 2 * nv - 5)
    fa["= Dn-1"] += (mvs == D * n - 1)
check("F2 atlas: #moves <= Dn-1 <= 2|V|-5", fa["ok"] == fa["graphs"], "%d/%d; equality #moves=Dn-1 (nf=B2): %d" %
      (fa["ok"], fa["graphs"], fa["= Dn-1"]))
# worklist = labelled reduction on random graphs
wa = 0
for _ in range(3000):
    nv, ed = L.random_2conn(rng, rng.randint(3, 40))
    st, path, _ = L.reduce_random(nv, ed, rng)
    nV, nE, mv, ops = L.nf_worklist(nv, ed)
    wa += (nV, nE, mv) == (len(st.verts), len(st.edges), len(path))
check("F3 worklist algorithm = labelled reduction (|V_C|, |E_C|, #moves), 3000 random 2-connected multigraphs", wa == 3000)
coresF = [(4, K4E), (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)])]
for size in [10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5]:
    rat, tim = [], []
    for k in range(3):
        nv, ed = L.random_2conn(rng, size, cores=coresF if k else ())
        t = time.time()
        nV, nE, mv, ops = L.nf_worklist(nv, ed)
        tim.append((time.time() - t) / (nv + len(ed)) * 1e6)
        rat.append(ops / (nv + len(ed)))
    log("   |E|~%6d: ops/(|V|+|E|) = %s ; microseconds/(|V|+|E|) = %s" % (size, [round(x, 2) for x in rat], [round(x, 2) for x in tim]))
# #alpha_C at T=0 (q integer): exhaustive convergent alpha
for name, nv, ed, q in [("K4, edge 01 subdivided", 5, [(0, 4), (4, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], 3),
                        ("K4, edge 01 doubled", 4, [(0, 1), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], 3),
                        ("K4, edge 01 doubled", 4, [(0, 1), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], 4)]:
    st, _, _ = L.reduce_random(nv, ed, rng)
    h = L.cyclomatic(nv, ed)
    labs = [lab for _, _, _, lab in st.edges]
    acs = set()
    nconv = 0
    for al in V9.compositions(q * h, len(ed)):
        if V9.convergent(nv, ed, al, q):
            nconv += 1
            acs.add(tuple(sum(l[i] * al[i] for i in range(len(ed))) + l[-1] * q for l in labs))
    hC, EC = 3, 6
    bnd = math.comb(q * hC - 1, EC - 1)
    check("F4 #alpha_C <= binom(q h_C - 1, |E_C|-1), %s, q=%d" % (name, q),
          len(acs) <= bnd and all(min(a) >= 1 for a in acs),
          "%d convergent alpha, %d distinct alpha_C (all in Z_{>0}), bound %d" % (nconv, len(acs), bnd))

# T=0, admissible: D2n3 K4-cored graph at q' = H(n+1) = 8 (H=2), and T=1: D2n4 graph, q' = (H+1/2)(n+1) = 15/2 (H=1)
import numpy as np  # noqa: E402


def alphaC_count(nv, ed, qq, labs):
    """all convergent alpha in Z^N_{>0}, sum = qq*h; returns (#convergent, set of alpha_C as tuples of 2*alpha_C)."""
    N = len(ed)
    h = L.cyclomatic(nv, ed)
    tot = int(round(qq * h))
    subs = [S for r in range(1, N) for S in itertools.combinations(range(N), r)]
    Smat = np.zeros((len(subs), N), dtype=np.int64)
    rhs2 = np.zeros(len(subs), dtype=np.int64)
    for k, S in enumerate(subs):
        Smat[k, list(S)] = 1
        rhs2[k] = int(round(2 * qq)) * V9.loops_of(nv, ed, S)
    Lm = np.array([l[:N] for l in labs], dtype=np.int64)
    Lq2 = np.array([l[N] for l in labs], dtype=np.int64) * int(round(2 * qq))
    gen = itertools.combinations(range(tot - 1), N - 1)
    nconv = 0
    acs = set()
    while True:
        chunk = list(itertools.islice(gen, 40000))
        if not chunk:
            break
        bars = np.array(chunk, dtype=np.int64)
        ext = np.concatenate([-np.ones((len(bars), 1), dtype=np.int64), bars,
                              np.full((len(bars), 1), tot - 1, dtype=np.int64)], axis=1)
        al = np.diff(ext, axis=1)
        sums = 2 * (al @ Smat.T)                       # int64, no BLAS
        ok = np.all(sums > rhs2[None, :], axis=1)
        al = al[ok]
        nconv += len(al)
        ac2 = 2 * (al @ Lm.T) + Lq2[None, :]
        for row in np.unique(ac2, axis=0):
            acs.add(tuple(row))
    return nconv, acs


def gbinom(x, k):
    from math import lgamma, exp
    return exp(lgamma(x + 1) - lgamma(k + 1) - lgamma(x - k + 1))


for gid, qq, HT in [("D2n3", 8, "(2,0)"), ("D2n4", 7.5, "(1,1)")]:
    g = [x for x in ATL if x["id"].startswith(gid + "-") and NFATL[x["id"]][0] == K4][0]
    nv, ed = g["nv"], [tuple(e) for e in g["edges"]]
    st, _, _ = L.reduce_random(nv, ed, rng)
    labs = [lab for _, _, _, lab in st.edges]
    hNc = [len(o) - len({v for i in o for v in ed[i]}) + 1 for _, _, o, _ in st.edges]
    nconv, acs = alphaC_count(nv, ed, qq, labs)
    integral = all(x % 2 == 0 for a in acs for x in a)
    positive = all(x > 0 for a in acs for x in a)
    bnd = gbinom(qq * 3 - 1, 5)
    log("   %s %s, q'=%s, h(N_c)=%s: %d convergent alpha, #alpha_C=%d, alpha_C in Z: %s, >0: %s, binom(q'h_C-1,5)=%.1f" %
        (g["id"], HT, qq, hNc, nconv, len(acs), integral, positive, bnd))
    if gid == "D2n3":
        check("F5 T=0 admissible (D2n3 K4 core, q'=8): alpha_C in Z_{>0}, #alpha_C <= binom(q'h_C-1,|E_C|-1)",
              integral and positive and len(acs) <= bnd)
    else:
        check("F6 T=1 (D2n4 K4 core, q'=15/2): alpha_C > 0, #alpha_C <= Gamma-binomial binom(q'h_C-1,|E_C|-1)",
              positive and len(acs) <= bnd)
        if not integral:
            disagree("prop:reach-cost Step 3 'alpha_C in Z^{E_C}_{>0}': false at T=1",
                     "%s, q'=15/2: alpha_C(c) = alpha(N_c) - q' h(N_c) in 1/2+Z for the N_c with h(N_c)=1; "
                     "q'h_C = 45/2, binom(q'h_C-1,|E_C|-1) has non-integer top 43/2" % g["id"])

# ====================================================================== H. Y0
head("H. prop:reach-y0: states (G,S); S_v (v in S adds N(v) to S), P, Y0_v (deg 3, |N(v)|=3, v not in S)")


class St:
    def __init__(self, edges, S):
        self.edges = sorted(tuple(sorted(e)) for e in edges)
        self.S = frozenset(S)

    def verts(self):
        return sorted({v for e in self.edges for v in e})

    def nbrs(self, v):
        return [b if a == v else a for a, b in self.edges if v in (a, b)]

    def apply(self, m):
        kind, v = m
        ed = list(self.edges)
        if kind == "S":
            nb = self.nbrs(v)
            if len(self.verts()) < 3 or len(nb) != 2 or nb[0] == nb[1]:
                return None
            u, w = nb
            ed = [e for e in ed if v not in e] + [(u, w)]
            S = (self.S - {v}) | ({u, w} if v in self.S else set())
            return St(ed, S)
        if kind == "Y0":
            nb = self.nbrs(v)
            if len(nb) != 3 or len(set(nb)) != 3 or v in self.S:
                return None
            u, w, x = nb
            ed = [e for e in ed if v not in e] + [(u, w), (w, x), (x, u)]
            return St(ed, self.S)
        if kind == "P":
            if len(ed) < 3:
                return None
            c = Counter(ed)
            e = tuple(sorted(v))
            if c[e] < 2:
                return None
            ed.remove(e)
            return St(ed, self.S)

    def all_moves(self):
        out = []
        for v in self.verts():
            for k in ("S", "Y0"):
                s = self.apply((k, v))
                if s is not None:
                    out.append(((k, v), s))
        for e in set(self.edges):
            s = self.apply(("P", e))
            if s is not None:
                out.append((("P", e), s))
        return out

    def pclose(self):
        s = self
        while True:
            pm = [x for x in s.all_moves() if x[0][0] == "P"]
            if not pm:
                return s
            s = pm[0][1]

    def cert(self):
        vs = self.verts()
        rl = {v: i for i, v in enumerate(vs)}
        return L.canon(len(vs), [(rl[a], rl[b]) for a, b in self.edges], vcol=[int(v in self.S) for v in vs])

    def plaincert(self):
        vs = self.verts()
        rl = {v: i for i, v in enumerate(vs)}
        return L.canon(len(vs), [(rl[a], rl[b]) for a, b in self.edges])


def irreducibles(s0):
    seen = {s0.cert(): s0}
    stack = [s0]
    finals = {}
    while stack:
        s = stack.pop()
        mv = s.all_moves()
        if not mv:
            finals[s.cert()] = s
        for _, s2 in mv:
            k = s2.cert()
            if k not in seen:
                seen[k] = s2
                stack.append(s2)
    return finals, len(seen)


def run_seq(s, seq, pclose):
    trace = []
    for m in seq:
        if pclose:
            s = s.pclose()
        s2 = s.apply(m)
        if s2 is None:
            trace.append("%s not applicable" % (m,))
            return None, trace
        s = s2
        trace.append("%s%d" % (m[0], m[1]))
    if pclose:
        s = s.pclose()
    return s, trace


TH = St([(0, 1), (0, 4), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5)], {0, 1, 2, 3})
desc = {B2: "B2", K4: "K4", L.canon(5, list(itertools.combinations(range(5), 2))): "K5"}
for pc in (False, True):
    sL, trL = run_seq(TH, [("S", 3), ("S", 2), ("S", 5), ("S", 4)], pc)
    log("   left  S3 S2 S5 S4 (P moves %s): %s -> %s" % ("inserted" if pc else "not inserted", trL,
                                                       None if sL is None else (desc.get(sL.plaincert(), sL.edges), sorted(sL.S))))
    sR, trR = run_seq(TH, [("Y0", 5), ("Y0", 4)], pc)
    log("   right Y0_5 Y0_4 (P moves %s): %s -> %s" % ("inserted" if pc else "not inserted", trR,
                                                      None if sR is None else (desc.get(sR.plaincert(), sR.edges), sorted(sR.S))))
sL0, _ = run_seq(TH, [("S", 3), ("S", 2), ("S", 5), ("S", 4)], False)
sL1, _ = run_seq(TH, [("S", 3), ("S", 2), ("S", 5), ("S", 4)], True)
sR0, _ = run_seq(TH, [("Y0", 5), ("Y0", 4)], False)
sR1, _ = run_seq(TH, [("Y0", 5), ("Y0", 4)], True)
check("H0 eq:reach-y0 sequences reach B2 and K4 once P moves are interleaved",
      sL1 is not None and sL1.plaincert() == B2 and sR1 is not None and sR1.plaincert() == K4)
if sL0 is None:
    disagree("eq:reach-y0 left 'S_3, then S_2 S_5 S_4 -> B2'", "S_5 not applicable after S_3 S_2 (vertex 5 has edges 15,45,45: "
             "degree 3); a P move on the doubled edge 45 is needed: S_3 S_2 P S_5 S_4 -> B2")
if sR0 is None or sR0.plaincert() != K4:
    disagree("eq:reach-y0 right 'Y0_5 Y0_4 -> K4' (and Step 2 'Y0_4 -> K4')", "Y0_4 gives K4 plus a second edge 23 (7 edges); "
             "K4 after one P move")
s5 = TH.apply(("Y0", 5))
check("H1 Y0_5 Theta_{3,2,2}: edges 01,04,24,34,12,23,13", s5 is not None and
      sorted(s5.edges) == sorted(tuple(sorted(e)) for e in [(0, 1), (0, 4), (2, 4), (3, 4), (1, 2), (2, 3), (1, 3)]))
a = s5.apply(("S", 0))
b = s5.apply(("Y0", 4))
check("H2 after Y0_5: S_0 -> K4 (S=V); Y0_4 -> K4 + parallel edge 23, then P -> K4 (S=V)",
      a.plaincert() == K4 and set(a.S) == set(a.verts()) and b.plaincert() != K4 and b.pclose().plaincert() == K4
      and set(b.S) == set(b.verts()), "Y0_4 result edges %s" % b.edges)
sl = TH.apply(("S", 3))
check("H3 S_3: sources 4,5 added, S=V", sl is not None and set(sl.S) == set(sl.verts()))
fin, nst = irreducibles(TH)
fd = sorted((desc.get(s.plaincert(), str(s.edges)), len(s.S) == len(s.verts())) for s in fin.values())
check("H4 Theta_{3,2,2}, S={0,1,2,3}: reachable irreducible states include B2 and K4 (S=V)",
      ("B2", True) in fd and ("K4", True) in fd, "%d states, irreducible: %s" % (nst, fd))
fS3, _ = irreducibles(TH.apply(("S", 3)))
fY5, _ = irreducibles(TH.apply(("Y0", 5)))
check("H4b Step 1/3: from S_3 only B2, from Y0_5 only K4 (pair (S_3, Y0_5) not joinable)",
      {s.plaincert() for s in fS3.values()} == {B2} and {s.plaincert() for s in fY5.values()} == {K4})
g11 = [g for g in ATL if g["id"] == "D2n5-11"][0]
G11 = St([tuple(e) for e in g11["edges"]], set())
for seq, name in [([("Y0", 4), ("Y0", 3), ("Y0", 6), ("Y0", 5), ("S", 2)], "Y0_4 Y0_3 Y0_6 Y0_5 S_2"),
                  ([("Y0", 2), ("S", 0)], "Y0_2 S_0")]:
    for pc in (False, True):
        s, tr = run_seq(G11, seq, pc)
        log("   D2n5-11 %s (left to right, P moves %s): %s -> %s" % (name, "inserted" if pc else "not inserted", tr,
                                                                      None if s is None else desc.get(s.plaincert(), s.edges)))
fin11, nst11 = irreducibles(G11)
fd11 = sorted({desc.get(s.plaincert(), "other") for s in fin11.values()})
check("H5 D2n5-11 (S empty): reachable irreducible states include B2 and K5", "B2" in fd11 and "K5" in fd11,
      "%d states, irreducible classes %s" % (nst11, fd11))
s0_, _ = run_seq(G11, [("Y0", 4), ("Y0", 3), ("Y0", 6), ("Y0", 5), ("S", 2)], False)
if s0_ is None:
    disagree("prop:reach-y0 Step 3, D2n5-11 'Y0_4 Y0_3 Y0_6 Y0_5 S_2 -> B2'", "Y0_6 not applicable after Y0_4 Y0_3 (doubled "
             "edges 25, 56, 26); with P moves interleaved the sequence reaches B2")
s, _ = run_seq(G11, [("Y0", 2), ("S", 0)], False)
check("H6 D2n5-11: Y0_2 then S_0 gives K5 (min degree 4) without P moves", s is not None and s.plaincert() in desc and
      desc[s.plaincert()] == "K5")
# |B| and |SP| rows of calc:reach (sources on bivalent vertices)
textB = {(2, 3): 3, (2, 4): 13, (2, 5): 62, (2, 6): 426, (3, 3): 11, (3, 4): 77, (4, 3): 23, (5, 3): 61, (6, 3): 112}
textSP = {(2, 3): 2, (2, 4): 5, (2, 5): 12, (2, 6): 39, (3, 3): 10, (3, 4): 66, (4, 3): 22, (5, 3): 60, (6, 3): 111}


def reducible_B2(s0):
    seen = {s0.cert()}
    stack = [s0]
    while stack:
        s = stack.pop()
        mv = s.all_moves()
        if not mv and len(s.verts()) == 2 and len(s.edges) == 2:
            return True
        for _, s2 in mv:
            k = s2.cert()
            if k not in seen:
                seen.add(k)
                stack.append(s2)
    return False


rowB, rowSP = {}, {}
for (D, n) in textB:
    gs = [g for g in ATL if g["D"] == D and g["n"] == n]
    nb = nsp = 0
    for g in gs:
        ed = [tuple(e) for e in g["edges"]]
        deg = L.degrees(g["nv"], ed)
        nb += reducible_B2(St(ed, {v for v in range(g["nv"]) if deg[v] == 2}))
        nsp += NFATL[g["id"]][0] == B2
    rowB[(D, n)], rowSP[(D, n)] = nb, nsp
    log("   calc:reach (D,n)=(%d,%d): |G|=%d, |SP|=%d (text %d), |B|=%d (text %d)   [t=%.0fs]" %
        (D, n, len(gs), nsp, textSP[(D, n)], nb, textB[(D, n)], time.time() - T0))
check("H7 calc:reach rows |SP|, |B| (S,P,Y0; sources = bivalent vertices) = text, 9 columns",
      rowB == textB and rowSP == textSP)
log("=" * 100)
log("v10a: %d FAIL, %d DISAGREE; wall %.1f s" % (NFAIL, NDIS, time.time() - T0))
