"""Checks of REACH.md (reach theorem for the series/parallel(/Y0) reduction calculus).

Run from the repo root, under the guard:
  PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:code \
  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/reach/check_reach.py [sections]
Sections: forms sp minor table y0 y0x cex cost (default: all).  Output: check_reach.log (same folder) via tee.

forms : Omega_Gamma = (-1)^{nH} rho_n^T ^ prod_i d^n ell^i  (ell = chord currents) vs htk.brute.density, T=0,1;
        lambda_v = 0 at a bivalent vertex => Omega_Gamma = 0.
sp    : S/P normal forms, R random move orders per atlas graph, weighted (exponents alpha, pole q, formal Gamma
        monomial); uniqueness up to isomorphism, labelled uniqueness for nf != B2, branch structure G = C[e -> N_e].
minor : nf = B2 <=> atlas 'sp' <=> htk is_sp <=> treewidth <= 2 (networkx min-degree, verified decomposition);
        explicit K4-minor certificates for nf != B2.
table : normal-form classes per (D,n).
y0    : S/P/Y0 on (graph, sourced set), R random orders, patterns gen/none/all.
y0x   : exhaustive search over eliminated sets X (Kron states), terminal classes, B-reducibility.
cex   : smallest non-confluent pair of reduction paths, printed move by move.
cost  : move counts vs 2|V|-5, timing, core-period count bounds.
"""
import itertools
import json
import math
import os
import random
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import networkx as nx
from networkx.algorithms.approximation import treewidth_min_degree

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "code"))
from htk import brute, linalg  # noqa: E402
from htk.catalog import is_sp  # noqa: E402
from htk.graph import Graph  # noqa: E402

R_ORDERS = 6
ATLAS = json.load(open(os.path.join(REPO, "subject", "atlas", "graphs.json")))
GRAPHS = ATLAS["graphs"]
DN = sorted({(g["D"], g["n"]) for g in GRAPHS})
S07_B = {(2, 3): 3, (2, 4): 13, (2, 5): 62, (2, 6): 426, (3, 3): 11, (3, 4): 77, (4, 3): 23, (5, 3): 61, (6, 3): 112}
S07_SP = {(2, 3): 2, (2, 4): 5, (2, 5): 12, (2, 6): 39, (3, 3): 10, (3, 4): 66, (4, 3): 22, (5, 3): 60, (6, 3): 111}


def out(*a):
    print(*a, flush=True)


def popcount(x):
    return bin(x).count("1")


def bits(x):
    v = 0
    while x:
        if x & 1:
            yield v
        x >>= 1
        v += 1


# ====================================================================== section forms
def chord_forms(G, t, lam, C):
    """d ell^i_r = C[r][c_r] d y^i_{c_r}, order i outer, r inner; exact derivative of the currents."""
    g, N = G.nv - 1, G.ne
    B = G.incidence()
    Linv = linalg.inverse(brute.laplacian(G, t))
    y = brute.currents(G, t, lam)
    H = len(y[0])
    LB = [[sum((Linv[v][u] * B[j][u] for u in range(g)), Fr(0)) for v in range(g)] for j in range(N)]
    cot = G.cotree()
    forms = []
    for i in range(H):
        for r, c in enumerate(cot):
            s = C[r][c]
            assert s in (1, -1) and all(C[rr][c] == 0 for rr in range(len(cot)) if rr != r)
            co = []
            for j in range(N):
                val = sum((B[c][v] * LB[j][v] for v in range(g)), Fr(0)) * y[j][i] / (t[c] * t[j])
                if j == c:
                    val -= y[c][i] / t[c]
                co.append(s * val)
            forms.append(linalg.one_form(co))
    return forms


def section_forms():
    out("== forms: Omega = (-1)^{nH} rho_n^T ^ prod_i d^n ell^i ; unsourced bivalent vertex => Omega = 0")
    rng = random.Random(20261214)
    cases = [(2, 0, 2), (2, 0, 3), (3, 0, 2), (2, 0, 4), (4, 0, 2), (1, 1, 2), (1, 1, 4), (2, 1, 2), (3, 1, 2)]
    ok = bad = nonzero = 0
    zero_ok = zero_bad = 0
    for (H, T, n) in cases:
        D = H + T
        pool = [g for g in GRAPHS if g["D"] == D and g["n"] == n]
        for g in rng.sample(pool, min(4, len(pool))):
            G = Graph(g["nv"], [tuple(e) for e in g["edges"]])
            C = G.cycle_matrix()
            for _ in range(2):
                t = [Fr(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(G.ne)]
                lam = [[rng.randint(-4, 4) for _ in range(H)] for _ in range(G.nv - 1)]
                lam.append([-sum(l[i] for l in lam) for i in range(H)])
                dens = brute.density(G, t, lam, T=T)
                fl = linalg.wedge_all(chord_forms(G, t, lam, C))
                if T == 1:
                    top, _ = brute.topological_form(G, t, C)
                    fl = linalg.wedge(top, fl)
                mine = (-1) ** (n * H) * linalg.basic_coefficient(fl, t)
                if mine == dens.coeff and (T == 0 or dens.radicand == brute.symanzik_U(G, t, C)):
                    ok += 1
                    nonzero += int(mine != 0)
                else:
                    bad += 1
                    out("  MISMATCH", g["id"], H, T, mine, dens)
                biv = [v for v in range(G.nv) if G.degree(v) == 2]
                if biv:
                    v0 = rng.choice(biv)
                    lam0 = [list(l) for l in lam]
                    lam0[v0] = [0] * H
                    root = G.nv - 1
                    if v0 != root:
                        lam0[root] = [-sum(lam0[u][i] for u in range(G.nv - 1)) for i in range(H)]
                    else:
                        lam0[0] = [-sum(lam0[u][i] for u in range(1, G.nv)) for i in range(H)]
                    d0 = brute.density(G, t, lam0, T=T)
                    if d0.coeff == 0:
                        zero_ok += 1
                    else:
                        zero_bad += 1
                        out("  NONZERO with unsourced bivalent vertex", g["id"], v0, d0)
    out("  identity: %d/%d exact, %d of them nonzero (cases (H,T,n) = %s)" % (ok, ok + bad, nonzero, cases))
    out("  lambda_v=0 at a bivalent vertex: Omega=0 at %d/%d points" % (zero_ok, zero_ok + zero_bad))
    return bad == 0 and zero_bad == 0


# ====================================================================== S/P engine (weighted, labelled)
class WG:
    """Labelled loopless multigraph; edge = [u, v, alpha, orig frozenset, h]; formal Gamma monomial."""

    def __init__(self, nv, edges, alpha, q):
        self.q = q
        self.V = set(range(nv))
        self.E = {}
        self.inc = {v: set() for v in range(nv)}
        self.nid = 0
        for k, ((u, v), a) in enumerate(zip(edges, alpha)):
            self.add(u, v, a, frozenset([k]), 0)
        self.mono = Counter()
        self.log = []

    def add(self, u, v, a, orig, h):
        e = self.nid
        self.nid += 1
        self.E[e] = (u, v, a, orig, h)
        self.inc[u].add(e)
        self.inc[v].add(e)
        return e

    def rem(self, e):
        u, v, _, _, _ = self.E.pop(e)
        self.inc[u].discard(e)
        self.inc[v].discard(e)

    def other(self, e, v):
        u, w = self.E[e][0], self.E[e][1]
        return w if u == v else u

    def moves(self):
        mv = []
        if len(self.V) >= 3:
            for v in sorted(self.V):
                if len(self.inc[v]) == 2:
                    e1, e2 = sorted(self.inc[v])
                    if self.other(e1, v) != self.other(e2, v):
                        mv.append(("S", v))
        if len(self.E) >= 3:
            grp = defaultdict(list)
            for e, (u, v, _, _, _) in self.E.items():
                grp[(min(u, v), max(u, v))].append(e)
            for es in grp.values():
                for e1, e2 in itertools.combinations(sorted(es), 2):
                    mv.append(("P", e1, e2))
        return mv

    def apply(self, m):
        q = self.q
        if m[0] == "S":
            v = m[1]
            e1, e2 = sorted(self.inc[v])
            u, w = self.other(e1, v), self.other(e2, v)
            _, _, a1, o1, h1 = self.E[e1]
            _, _, a2, o2, h2 = self.E[e2]
            self.rem(e1)
            self.rem(e2)
            self.V.discard(v)
            del self.inc[v]
            self.add(u, w, a1 + a2, o1 | o2, h1 + h2)
            self.mono.update([a1, a2])
            self.mono.subtract([a1 + a2])
            self.log.append(("S", v, u, w))
        else:
            _, e1, e2 = m
            u, w, a1, o1, h1 = self.E[e1]
            _, _, a2, o2, h2 = self.E[e2]
            self.rem(e1)
            self.rem(e2)
            self.add(u, w, a1 + a2 - q, o1 | o2, h1 + h2 + 1)
            self.mono.update([q - a1, q - a2])
            self.mono.subtract([2 * q - a1 - a2])
            self.log.append(("P", u, w))

    def reduce(self, rng):
        while True:
            mv = self.moves()
            if not mv:
                return
            self.apply(rng.choice(mv))

    def is_bigon(self):
        return len(self.V) == 2 and len(self.E) == 2

    def total_mono(self):
        m = Counter(self.mono)
        if self.is_bigon():
            m.update([a for (_, _, a, _, _) in self.E.values()])
            m.subtract([self.q])
        return frozenset((k, c) for k, c in m.items() if c)

    def labelled(self):
        return (frozenset(self.V), tuple(sorted((min(u, v), max(u, v), a, tuple(sorted(o)), h)
                                                for (u, v, a, o, h) in self.E.values())))

    def multigraph(self):
        M = nx.MultiGraph()
        M.add_nodes_from(self.V)
        M.add_edges_from((u, v) for (u, v, _, _, _) in self.E.values())
        return M


def nf_plain(g, rng=None):
    """Unweighted S/P normal form of an atlas record (first-move order if rng is None)."""
    W = WG(g["nv"], [tuple(e) for e in g["edges"]], [1] * g["ne"], 1)
    if rng is None:
        while True:
            mv = W.moves()
            if not mv:
                break
            W.apply(mv[0])
    else:
        W.reduce(rng)
    return W


def is_irreducible_shape(M):
    if M.number_of_nodes() == 2 and M.number_of_edges() == 2:
        return True
    S = nx.Graph(M)
    return (S.number_of_edges() == M.number_of_edges() and min(d for _, d in S.degree()) >= 3
            and nx.is_biconnected(S))


def random_alpha(rng, ne, n, q):
    """alpha in Z_{>0}^E, sum = q n (random composition)."""
    tot = q * n
    cuts = sorted(rng.sample(range(1, tot), ne - 1))
    parts = [b - a for a, b in zip([0] + cuts, cuts + [tot])]
    return parts


def branch_ok(g, core_vertices, u, v, orig, h, a, alpha, q):
    """orig: edges of N_e; N_e two-terminal SP with terminals {u,v}, interior disjoint from the core."""
    ed = [tuple(g["edges"][k]) for k in orig]
    verts = {x for e in ed for x in e}
    if verts & core_vertices != {u, v}:
        return False
    if len(orig) - len(verts) + 1 != h:
        return False
    if sum(alpha[k] for k in orig) - q * h != a:
        return False
    if len(orig) == 1:
        return set(ed[0]) == {u, v}
    Hh = nx.MultiGraph()
    Hh.add_edges_from(ed)
    Hh.add_edge(u, v)
    S = nx.Graph(Hh)
    if not nx.is_biconnected(S) and S.number_of_nodes() > 2:
        return False
    # two-terminal SP <=> N_e + uv is 2-connected without K4 minor
    return is_sp(S)


def section_sp():
    out("== sp: S/P normal forms, %d random orders per graph, weighted exponents and formal Gamma monomials"
        % R_ORDERS)
    rng = random.Random(1214)
    stats = Counter()
    nfs = {}
    t0 = time.time()
    for g in GRAPHS:
        D, n = g["D"], g["n"]
        q = D + 1 + rng.randint(0, 2)
        alpha = random_alpha(rng, g["ne"], n, q)
        runs = []
        for k in range(R_ORDERS):
            W = WG(g["nv"], [tuple(e) for e in g["edges"]], alpha, q)
            W.reduce(random.Random(rng.random()))
            runs.append(W)
        W0 = runs[0]
        M0 = W0.multigraph()
        stats["graphs"] += 1
        stats["runs"] += len(runs)
        iso = all(nx.is_isomorphic(M0, W.multigraph()) for W in runs[1:])
        stats["iso_ok" if iso else "iso_FAIL"] += 1
        irr = is_irreducible_shape(M0)
        stats["irreducible_ok" if irr else "irreducible_FAIL"] += 1
        mono = all(W.total_mono() == W0.total_mono() for W in runs[1:])
        stats["mono_ok" if mono else "mono_FAIL"] += 1
        if W0.is_bigon():
            stats["nf_B2"] += 1
        else:
            lab = all(W.labelled() == W0.labelled() for W in runs[1:])
            stats["labelled_ok" if lab else "labelled_FAIL"] += 1
            orig_all = sorted(k for (_, _, _, o, _) in W0.E.values() for k in o)
            part = orig_all == list(range(g["ne"]))
            br = all(branch_ok(g, W0.V, u, v, o, h, a, alpha, q) for (u, v, a, o, h) in W0.E.values())
            stats["branches_ok" if (part and br) else "branches_FAIL"] += 1
        for W in runs:
            nS = sum(1 for x in W.log if x[0] == "S")
            nP = len(W.log) - nS
            ok = (nS == g["nv"] - len(W.V) and nP == (g["ne"] - g["nv"] + 1) - (len(W.E) - len(W.V) + 1)
                  and len(W.log) == g["ne"] - len(W.E))
            stats["count_ok" if ok else "count_FAIL"] += 1
        nfs[g["id"]] = M0
    out("  %s" % dict(sorted(stats.items())))
    out("  time %.1f s" % (time.time() - t0))
    fails = [k for k in stats if k.endswith("FAIL")]
    return not fails, nfs


# ====================================================================== section minor
def verify_tree_decomposition(G, T):
    if not nx.is_tree(T) and T.number_of_nodes() > 1:
        return False
    bags = list(T.nodes())
    if set().union(*bags) != set(G.nodes()):
        return False
    for u, v in G.edges():
        if not any(u in b and v in b for b in bags):
            return False
    for x in G.nodes():
        sub = [b for b in bags if x in b]
        if not nx.is_connected(T.subgraph(sub)):
            return False
    return True


def k4_minor_certificate(G, rng, tries=400):
    """Four disjoint connected vertex sets, pairwise adjacent; random region growth from 4 seeds."""
    nodes = list(G.nodes())
    big = [v for v in nodes if G.degree(v) >= 3]
    seeds_all = list(itertools.combinations(big, 4))
    rng.shuffle(seeds_all)
    for seeds in seeds_all[:tries]:
        for _ in range(3):
            owner = {s: i for i, s in enumerate(seeds)}
            frontier = [(s, u) for s in seeds for u in G[s] if u not in owner]
            while frontier:
                k = rng.randrange(len(frontier))
                s, u = frontier[k]
                frontier[k] = frontier[-1]
                frontier.pop()
                if u in owner:
                    continue
                owner[u] = owner[s]
                frontier.extend((u, w) for w in G[u] if w not in owner)
            sets = [set(v for v, i in owner.items() if i == j) for j in range(4)]
            adj = set()
            for a, b in G.edges():
                if a in owner and b in owner and owner[a] != owner[b]:
                    adj.add(frozenset((owner[a], owner[b])))
            if len(adj) == 6:
                if all(nx.is_connected(G.subgraph(S)) for S in sets):
                    return sets
    return None


def section_minor(nfs):
    out("== minor: nf = B2 <=> atlas sp <=> htk is_sp <=> tw <= 2 (verified decomposition) ; K4-minor certificates")
    rng = random.Random(7)
    st = Counter()
    for g in GRAPHS:
        G = nx.Graph([tuple(e) for e in g["edges"]])
        M = nfs[g["id"]]
        b2 = M.number_of_nodes() == 2
        sp1 = g["sp"]
        sp2 = is_sp(G)
        w, T = treewidth_min_degree(G)
        tdok = verify_tree_decomposition(G, T)
        st["treedec_valid" if tdok else "treedec_FAIL"] += 1
        tw2 = w <= 2
        agree = (b2 == sp1 == sp2 == tw2)
        st["agree" if agree else "agree_FAIL"] += 1
        if b2:
            st["B2_with_width<=2_certificate"] += int(tw2 and tdok)
        else:
            cert = k4_minor_certificate(G, rng)
            st["nonB2_K4_certificate" if cert else "nonB2_K4_undecided"] += 1
    out("  %s" % dict(sorted(st.items())))
    return st["agree_FAIL"] == 0 and st["treedec_FAIL"] == 0 and st["nonB2_K4_undecided"] == 0


# ====================================================================== section table
NAMED = {}


def _named():
    if NAMED:
        return NAMED
    def W(k):
        return nx.wheel_graph(k + 1)
    K33 = nx.complete_bipartite_graph(3, 3)
    K33e = K33.copy(); K33e.add_edge(0, 1)
    K5e = nx.complete_graph(5); K5e.remove_edge(0, 1)
    prism = nx.circular_ladder_graph(3)
    K4K4 = nx.Graph([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (0, 4), (0, 5), (1, 4), (1, 5), (4, 5)])
    K4K4m = K4K4.copy(); K4K4m.remove_edge(0, 1)
    for name, G in [("K4", nx.complete_graph(4)), ("W4", W(4)), ("W5", W(5)), ("W6", W(6)), ("K5-e", K5e),
                    ("K5", nx.complete_graph(5)), ("prism", prism), ("K33", K33), ("K33+e", K33e),
                    ("K34", nx.complete_bipartite_graph(3, 4)), ("cube", nx.hypercube_graph(3)),
                    ("Wagner", nx.circulant_graph(8, [1, 4])), ("Petersen", nx.petersen_graph()),
                    ("K4+2K4", K4K4), ("K4-2K4", K4K4m), ("K6", nx.complete_graph(6))]:
        NAMED[name] = nx.Graph(G)
    return NAMED


def nf_name(M, registry):
    if M.number_of_nodes() == 2:
        return "B2"
    S = nx.Graph(M)
    for name, G in _named().items():
        if G.number_of_nodes() == S.number_of_nodes() and G.number_of_edges() == S.number_of_edges() \
                and nx.is_isomorphic(G, S):
            return name
    key = (S.number_of_nodes(), S.number_of_edges())
    lst = registry.setdefault(key, [])
    for i, G in enumerate(lst):
        if nx.is_isomorphic(G, S):
            return "(%d,%d)#%d" % (key[0], key[1], i + 1)
    lst.append(S)
    return "(%d,%d)#%d" % (key[0], key[1], len(lst))


def section_table(nfs):
    out("== table: S/P normal-form classes per (D,n); named classes with counts; unnamed classes binned by (|V_C|,|E_C|)")
    registry = {}
    rows = []
    for (D, n) in DN:
        cnt = Counter()
        selfnf = 0
        for g in GRAPHS:
            if g["D"] == D and g["n"] == n:
                M = nfs[g["id"]]
                cnt[nf_name(M, registry)] += 1
                selfnf += int(M.number_of_edges() == g["ne"])
        named = sorted(((k, v) for k, v in cnt.items() if not k.startswith("(")), key=lambda x: (-x[1], x[0]))
        bins = defaultdict(lambda: [0, 0])
        for k, v in cnt.items():
            if k.startswith("("):
                key = k.split("#")[0]
                bins[key][0] += 1
                bins[key][1] += v
        rows.append((D, n, cnt))
        out("  D=%d n=%d graphs %d classes %d (nf = graph itself: %d) | %s | unnamed %s"
            % (D, n, sum(cnt.values()), len(cnt), selfnf, ", ".join("%s %d" % kv for kv in named),
               ", ".join("%s: %d classes %d graphs" % (k, b[0], b[1]) for k, b in sorted(bins.items()))))
    for key in sorted(registry):
        if key[0] <= 6:
            for i, G in enumerate(registry[key]):
                out("  class (%d,%d)#%d: degrees %s, edges %s" % (key[0], key[1], i + 1,
                    sorted((d for _, d in G.degree()), reverse=True),
                    sorted(nx.convert_node_labels_to_integers(G).edges())))
    classes = [G for G in _named().values()] + [G for v in registry.values() for G in v]
    used = set()
    for (D, n, cnt) in rows:
        used |= set(cnt)
    out("  distinct nf classes over the atlas: %d" % len(used))
    # separation-pair lemma: every bridge with >= 2 edges of every separation pair of nf is not SP
    ok = tot = pairs = 0
    for name in sorted(used):
        if name == "B2":
            continue
        if name.startswith("("):
            key = tuple(int(x) for x in name.split("#")[0][1:-1].split(","))
            C = registry[key][int(name.split("#")[1]) - 1]
        else:
            C = _named()[name]
        tot += 1
        good = True
        for x, y in itertools.combinations(C.nodes(), 2):
            R = C.copy()
            R.remove_nodes_from([x, y])
            comps = list(nx.connected_components(R))
            if len(comps) < 2:
                continue
            pairs += 1
            for K in comps:
                Bset = [(a, b) for a, b in C.edges() if (a in K or b in K)]
                if len(Bset) >= 2:
                    Bg = nx.Graph(Bset)
                    Bg.add_edge(x, y)
                    if is_sp(Bg):
                        good = False
        ok += int(good)
    out("  separation-pair lemma on nf classes: %d/%d classes, %d separation pairs, every bridge with >= 2 edges non-SP"
        % (ok, tot, pairs))
    return rows


# ====================================================================== Y0 engine (multigraph, sources)
class SG:
    def __init__(self, nv, edges, src):
        self.adj = {v: Counter() for v in range(nv)}
        for u, v in edges:
            self.adj[u][v] += 1
            self.adj[v][u] += 1
        self.ne = len(edges)
        self.src = set(src)
        self.log = []

    def deg(self, v):
        return sum(self.adj[v].values())

    def moves(self, y0=True):
        mv = []
        if len(self.adj) >= 3:
            for v in sorted(self.adj):
                d = self.deg(v)
                if d == 2 and len(self.adj[v]) == 2:
                    mv.append(("S", v))
                elif y0 and d == 3 and len(self.adj[v]) == 3 and v not in self.src:
                    mv.append(("Y", v))
        if self.ne >= 3:
            for u in sorted(self.adj):
                for w, m in sorted(self.adj[u].items()):
                    if u < w and m >= 2:
                        mv.append(("P", u, w))
        return mv

    def _remove_vertex(self, v):
        nb = list(self.adj[v].elements())
        for u in set(nb):
            del self.adj[u][v]
        del self.adj[v]
        self.ne -= len(nb)
        return sorted(set(nb))

    def _edge(self, u, w):
        self.adj[u][w] += 1
        self.adj[w][u] += 1
        self.ne += 1

    def apply(self, m):
        if m[0] == "S":
            v = m[1]
            u, w = self._remove_vertex(v)
            self._edge(u, w)
            if v in self.src:
                self.src |= {u, w}
            self.src.discard(v)
        elif m[0] == "Y":
            v = m[1]
            u, w, x = self._remove_vertex(v)
            self._edge(u, w)
            self._edge(w, x)
            self._edge(x, u)
        else:
            _, u, w = m
            self.adj[u][w] -= 1
            self.adj[w][u] -= 1
            self.ne -= 1
        self.log.append(m)

    def reduce(self, rng, y0=True):
        while True:
            mv = self.moves(y0)
            if not mv:
                return
            self.apply(rng.choice(mv))

    def nfgraph(self):
        M = nx.MultiGraph()
        for v in self.adj:
            M.add_node(v, src=v in self.src)
        for u in self.adj:
            for w, m in self.adj[u].items():
                if u < w:
                    for _ in range(m):
                        M.add_edge(u, w)
        return M


NM = nx.algorithms.isomorphism.categorical_node_match("src", False)


def pattern(g, kind):
    G = nx.Graph([tuple(e) for e in g["edges"]])
    if kind == "gen":
        return {v for v in G if G.degree(v) == 2}
    if kind == "all":
        return set(G.nodes())
    return set()


def section_y0():
    out("== y0: S/P/Y0 on (graph, sourced set), %d random orders per graph" % R_ORDERS)
    rng = random.Random(99)
    res = {}
    for kind in ("gen", "none", "all"):
        per = defaultdict(Counter)
        for g in GRAPHS:
            src = pattern(g, kind)
            Ms = []
            for _ in range(R_ORDERS):
                Sg = SG(g["nv"], [tuple(e) for e in g["edges"]], src)
                Sg.reduce(random.Random(rng.random()))
                Ms.append(Sg.nfgraph())
            classes = []
            for M in Ms:
                if not any(nx.is_isomorphic(M, C, node_match=NM) for C in classes):
                    classes.append(M)
            gclasses = []
            for M in classes:
                if not any(nx.is_isomorphic(M, C) for C in gclasses):
                    gclasses.append(M)
            key = (g["D"], g["n"])
            per[key]["graphs"] += 1
            per[key]["L1"] += int(len(classes) > 1)
            per[key]["L2"] += int(len(gclasses) > 1)
            sb = any(M.number_of_nodes() == 2 for M in Ms)
            ab = all(M.number_of_nodes() == 2 for M in Ms)
            per[key]["L3"] += int(sb and not ab)
            per[key]["some_order_B2"] += int(sb)
            res[(kind, g["id"])] = classes
        out("  pattern %s:  L1 = distinct (graph, sourced set); L2 = distinct graphs; L3 = B2 and non-B2 both reached" % kind)
        for key in DN:
            c = per[key]
            out("    D=%d n=%d graphs %d  L1 %d  L2 %d  L3 %d  B2 in some order %d"
                % (key + (c["graphs"], c["L1"], c["L2"], c["L3"], c["some_order_B2"])))
    return res


# ====================================================================== exhaustive Kron-state search
def x_search(nv, edges, S0, keep_parent=False):
    adj0 = [0] * nv
    for u, v in edges:
        adj0[u] |= 1 << v
        adj0[v] |= 1 << u
    full = (1 << nv) - 1
    smask = sum(1 << v for v in S0)
    seen = {0: None}
    stack = [(0, tuple(adj0), smask)]
    terminals = []
    while stack:
        X, adj, S = stack.pop()
        alive = full & ~X
        moved = False
        if popcount(alive) >= 3:
            for v in bits(alive):
                nb = adj[v]
                d = popcount(nb)
                if d == 2 or (d == 3 and not (S >> v) & 1):
                    moved = True
                    X2 = X | (1 << v)
                    if X2 in seen:
                        continue
                    a = list(adj)
                    a[v] = 0
                    nbl = list(bits(nb))
                    for u in nbl:
                        a[u] = (a[u] & ~(1 << v)) | (nb & ~(1 << u))
                    S2 = S & ~(1 << v)
                    if d == 2 and (S >> v) & 1:
                        S2 |= nb
                    seen[X2] = (X, v, "S" if d == 2 else "Y") if keep_parent else 1
                    stack.append((X2, tuple(a), S2))
        if not moved:
            terminals.append((X, adj, S))
    return terminals, seen


def terminal_graph(nv, X, adj, S):
    G = nx.Graph()
    for v in range(nv):
        if not (X >> v) & 1:
            G.add_node(v, src=bool((S >> v) & 1))
    for v in range(nv):
        if not (X >> v) & 1:
            for u in bits(adj[v]):
                if u > v:
                    G.add_edge(v, u)
    return G


def terminal_classes(nv, terminals):
    classes = []
    buckets = defaultdict(list)
    for (X, adj, S) in terminals:
        G = terminal_graph(nv, X, adj, S)
        key = (G.number_of_nodes(), G.number_of_edges(), tuple(sorted(d for _, d in G.degree())),
               sum(1 for _, s in G.nodes(data="src") if s))
        for C in buckets[key]:
            if nx.is_isomorphic(G, C[0], node_match=NM):
                C[1] += 1
                break
        else:
            buckets[key].append([G, 1, X])
    for b in buckets.values():
        classes.extend(b)
    return classes


def graph_classes(classes):
    out_ = []
    for C in classes:
        if not any(nx.is_isomorphic(C[0], D[0]) for D in out_):
            out_.append(C)
    return out_


def section_y0x(y0res=None, dn_filter=None):
    out("== y0x: exhaustive search over Kron states X (S at degree 2; Y0 at unsourced degree 3; P eager)")
    summary = {}
    for kind in ("gen", "none"):
        out("  pattern %s:" % kind)
        for key in DN:
            if dn_filter and key not in dn_filter:
                continue
            t0 = time.time()
            c = Counter()
            for g in GRAPHS:
                if (g["D"], g["n"]) != key:
                    continue
                edges = [tuple(e) for e in g["edges"]]
                terms, seen = x_search(g["nv"], edges, pattern(g, kind))
                cls = terminal_classes(g["nv"], terms)
                c["graphs"] += 1
                c["states"] += len(seen)
                c["max_states"] = max(c["max_states"], len(seen))
                b2 = any(C[0].number_of_nodes() == 2 for C in cls)
                gcl = graph_classes(cls)
                c["B"] += int(b2)
                c["L1"] += int(len(cls) > 1)
                c["L2"] += int(len(gcl) > 1)
                c["L3"] += int(b2 and len(gcl) > 1)
                c["max_graph_classes"] = max(c["max_graph_classes"], len(gcl))
                c["SP"] += int(g["sp"])
                if y0res is not None:
                    for M in y0res[(kind, g["id"])]:
                        Gs = nx.Graph(M)
                        if M.number_of_nodes() == 2:
                            hit = b2
                        else:
                            hit = any(nx.is_isomorphic(Gs, C[0], node_match=NM) for C in cls)
                        c["random_nf_in_exhaustive"] += int(hit)
                        c["random_nf_checked"] += 1
                summary[(kind, key)] = c
            ref = ""
            if kind == "gen" and key in S07_B:
                ref = "  [s07 Calc 7.4: |B| = %d, |SP| = %d]" % (S07_B[key], S07_SP[key])
            out("    D=%d n=%d graphs %d SP %d B %d  L1 %d L2 %d L3 %d (max graph classes %d) states %d (max %d)%s%s  %.1fs"
                % (key[0], key[1], c["graphs"], c["SP"], c["B"], c["L1"], c["L2"], c["L3"], c["max_graph_classes"],
                   c["states"], c["max_states"],
                   ("  random nf in exhaustive set %d/%d" % (c["random_nf_in_exhaustive"], c["random_nf_checked"]))
                   if y0res is not None else "", ref, time.time() - t0))
    return summary


# ====================================================================== counterexample
def path_to(seen, X):
    path = []
    while seen[X] is not None:
        X0, v, k = seen[X]
        path.append((k, v))
        X = X0
    return path[::-1]


def section_cex():
    out("== cex: smallest atlas graphs (|V|,|E|) with two S/P/Y0 normal forms of different graph type (L2),")
    out("        and with B2 and a non-B2 normal form (L3); exhaustive search, explicit move sequences")
    for kind in ("gen", "none"):
        found = {}
        for g in sorted(GRAPHS, key=lambda g: (g["nv"], g["ne"], g["id"])):
            edges = [tuple(e) for e in g["edges"]]
            terms, seen = x_search(g["nv"], edges, pattern(g, kind), keep_parent=True)
            cls = terminal_classes(g["nv"], terms)
            gcl = graph_classes(cls)
            b2 = any(C[0].number_of_nodes() == 2 for C in gcl)
            if "L2" not in found and len(gcl) > 1:
                found["L2"] = (g, gcl, seen)
            if "L3" not in found and b2 and len(gcl) > 1:
                found["L3"] = (g, gcl, seen)
            if len(found) == 2:
                break
        for lev in ("L2", "L3"):
            if lev not in found:
                out("  pattern %s %s: none" % (kind, lev))
                continue
            g, gcl, seen = found[lev]
            out("  pattern %s %s: %s (D=%d, n=%d, |V|=%d, |E|=%d), edges %s, sourced %s"
                % (kind, lev, g["id"], g["D"], g["n"], g["nv"], g["ne"], g["edges"], sorted(pattern(g, kind))))
            for C in gcl[:3]:
                G, mult, X = C
                out("    nf: vertices %s, edges %s, sourced %s ; path %s"
                    % (sorted(G.nodes()), sorted(G.edges()), sorted(v for v, s in G.nodes(data="src") if s),
                       " ".join("%s%d" % kv for kv in path_to(seen, X))))
    return True


# ====================================================================== cost
def section_cost(nfs):
    out("== cost: S/P moves = |E| - |E_C| <= 2|V| - 5 (admissible); time per normal form; core-period bound")
    rng = random.Random(5)
    by = defaultdict(Counter)
    for g in GRAPHS:
        t0 = time.perf_counter()
        W = nf_plain(g, random.Random(rng.random()))
        dt = time.perf_counter() - t0
        k = (g["D"], g["n"])
        moves = len(W.log)
        by[k]["graphs"] += 1
        by[k]["max_moves"] = max(by[k]["max_moves"], moves)
        by[k]["bound_ok"] += int(moves == g["ne"] - len(W.E) <= 2 * g["nv"] - 5)
        by[k]["max_us"] = max(by[k]["max_us"], int(1e6 * dt))
        by[k]["nv"] = g["nv"]
        by[k]["ne"] = g["ne"]
    for k in DN:
        c = by[k]
        out("  D=%d n=%d |V|=%d |E|=%d: max moves %d, 2|V|-5 = %d, bound holds %d/%d, max time %d us"
            % (k[0], k[1], c["nv"], c["ne"], c["max_moves"], 2 * c["nv"] - 5, c["bound_ok"], c["graphs"], c["max_us"]))
    out("  core-period count binom(q' h_C - 1, |E_C| - 1) vs Prop 8.10 binom(n q' - 1, N - 1); T=0, H=D, |m|=0, q'=H(n+1)")
    for (name, hC, EC) in [("K4", 3, 6), ("W4", 4, 8), ("prism", 4, 9), ("K33", 4, 9), ("K5", 6, 10)]:
        for (D, n) in [(2, 4), (2, 6), (3, 4), (4, 4), (6, 6)]:
            if hC > n:
                continue
            qp = D * (n + 1)
            N = D * n + 1
            out("    core %-5s D=%d n=%d q'=%d: core periods <= %d ; monomials <= %d"
                % (name, D, n, qp, math.comb(qp * hC - 1, EC - 1), math.comb(n * qp - 1, N - 1)))
    return all(by[k]["bound_ok"] == by[k]["graphs"] for k in DN)


# ====================================================================== main
def main():
    secs = sys.argv[1:] or ["forms", "sp", "minor", "table", "y0", "y0x", "cex", "cost"]
    out("check_reach.py  sections %s  atlas graphs %d  (D,n) %s" % (secs, len(GRAPHS), DN))
    T0 = time.time()
    verdict = {}
    nfs = None
    if "forms" in secs:
        verdict["forms"] = section_forms()
    if any(s in secs for s in ("sp", "minor", "table")):
        verdict["sp"], nfs = section_sp()
    if "minor" in secs:
        verdict["minor"] = section_minor(nfs)
    if "table" in secs:
        section_table(nfs)
    y0res = None
    if "y0" in secs:
        y0res = section_y0()
    if "y0x" in secs:
        section_y0x(y0res)
    if "cex" in secs:
        section_cex()
    if "cost" in secs:
        verdict["cost"] = section_cost(nfs)
    out("verdict %s ; total %.1f s" % (verdict, time.time() - T0))


if __name__ == "__main__":
    main()
