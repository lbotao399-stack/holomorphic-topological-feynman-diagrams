"""Census for Y0REACH.md: brute force over move sequences vs the decision procedure, on atlas graphs.

Run from the repo root under the guard:
  PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:code \
  python3 subject/atlas/guard.py --rss 1500 --wall 1200 -- python3 subject/foundations/reach/y0_census.py SECTION [ARGS]

Sections (each writes reach/y0_census_<tag>.log and .json):
  sweep D n [i:j]  all W with |W| <= 3 (up to automorphism, weighted by orbit size), W = bivalent, W = V, for the
                   atlas graphs of (D, n) (slice i:j of the graph list); brute force (exhaustive DFS, P eager, memo
                   on the labelled state) vs decision procedure; certificate of every positive instance (replay,
                   tree decomposition with T_0, Z-form); control: Y at every degree-3 vertex.
  peager           brute force with explicit P moves (multigraph states) vs P-eager brute force: every W, |V| <= 8.
  states           reachable simple quotients (explicit-P brute force) = {G_X : X legal by the recursion}, |V| <= 8.
  summary          census table from the sweep json files.
"""
import itertools
import json
import os
import sys
import time
from collections import Counter, defaultdict

import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from y0_lib import (REPO, automorphisms, bits, brute_multi, brute_simple, certificate, decide,  # noqa: E402
                    load_atlas, mask_of, masks, orbit_reps, Reach, ReachDAG, BruteC, _eliminate)

LOG = None


def out(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    if LOG:
        LOG.write(s + "\n")
        LOG.flush()


# ------------------------------------------------------------------------------------------ named cores
def _named():
    reg = []

    def add(name, G):
        reg.append((name, nx.convert_node_labels_to_integers(G)))
    add("K4", nx.complete_graph(4))
    add("W4", nx.wheel_graph(5))
    add("W5", nx.wheel_graph(6))
    add("W6", nx.wheel_graph(7))
    add("prism", nx.circular_ladder_graph(3))
    add("K33", nx.complete_bipartite_graph(3, 3))
    G = nx.complete_bipartite_graph(3, 3)
    G.add_edge(0, 1)
    add("K33+e", G)
    G = nx.complete_graph(5)
    G.remove_edge(0, 1)
    add("K5-e", G)
    add("K5", nx.complete_graph(5))
    add("K222", nx.octahedral_graph())
    add("V8", nx.circulant_graph(8, [1, 4]))
    add("cube", nx.hypercube_graph(3))
    add("C5xK2", nx.circular_ladder_graph(5))
    add("K34", nx.complete_bipartite_graph(3, 4))
    G = nx.complete_graph(4)
    G.add_edges_from([(0, 4), (1, 4), (0, 5), (1, 5), (4, 5)])
    add("K4+2K4", G)
    G2 = G.copy()
    G2.remove_edge(0, 1)
    add("K4-2K4", G2)
    return reg


NAMED = _named()


def core_of(nv, adj):
    """S/P normal form of a 2-connected simple graph (P eager): repeated degree-2 elimination."""
    adj = list(adj)
    alive = (1 << nv) - 1
    changed = True
    while alive.bit_count() > 2 and changed:
        changed = False
        for v in bits(alive):
            if adj[v].bit_count() == 2:
                adj = _eliminate(adj, v)
                alive &= ~(1 << v)
                changed = True
                break
    if alive.bit_count() == 2:
        return "B2"
    G = nx.Graph()
    for v in bits(alive):
        for u in bits(adj[v]):
            if u > v:
                G.add_edge(v, u)
    for name, H in NAMED:
        if H.number_of_nodes() == G.number_of_nodes() and H.number_of_edges() == G.number_of_edges() \
                and nx.is_isomorphic(G, H):
            return name
    return "(%d,%d)" % (G.number_of_nodes(), G.number_of_edges())


# ------------------------------------------------------------------------------------------ sweep
def sweep(D, n, sl=None):
    tag = "D%dn%d" % (D, n) + ("" if sl is None else "_%d_%d" % sl)
    global LOG
    LOG = open(os.path.join(HERE, "y0_census_%s.log" % tag), "w")
    t0 = time.time()
    A = load_atlas()
    gs = [g for g in A["graphs"] if g["D"] == D and g["n"] == n]
    if sl is not None:
        gs = gs[sl[0]:sl[1]]
    out("== sweep D=%d n=%d graphs %d%s" % (D, n, len(gs), "" if sl is None else " slice %d:%d" % sl))
    stats = defaultdict(Counter)     # key: class -> counters
    biv_cores = Counter()
    nonB_cores = Counter()
    tw4_cores = Counter()
    examples = []
    bc = BruteC()
    for g in gs:
        nv, E = g["nv"], [tuple(e) for e in g["edges"]]
        adj = masks(nv, E)
        auts = automorphisms(nv, E)
        core = core_of(nv, adj)
        dag = ReachDAG(nv, adj)
        tw3 = dag.eval(0)[0]
        ctrl = bc(nv, adj, 0, y0_unsourced=False)[0]          # Y unrestricted: W-independent
        if not tw3:
            tw4_cores[core] += 1
        classes = []
        for k in range(4):
            subs = [mask_of(c) for c in itertools.combinations(range(nv), k)]
            for W, w in orbit_reps(nv, subs, auts).items():
                classes.append(("|W|=%d" % k, W, w))
        biv = mask_of(v for v in range(nv) if adj[v].bit_count() == 2)
        classes.append(("biv", biv, 1))
        classes.append(("all", (1 << nv) - 1, 1))
        for cls, W, w in classes:
            c = stats[cls]
            b, ns = bc(nv, adj, W)
            d, choice = dag.eval(W)
            c["instances"] += w
            c["orbits"] += 1
            c["B_brute"] += w * b
            c["B_dp"] += w * d
            c["disagree"] += w * (b != d)
            c["states"] += ns
            if nv <= 10:                                     # Python brute force, same search: same counts
                bp, nsp, _ = brute_simple(nv, adj, W)
                c["py_checked"] += 1
                c["py_agree"] += int(bp == b and nsp == ns)
            if cls in ("|W|=0", "|W|=1", "biv", "all") or nv <= 9:   # reference recursion (Reach)
                c["ref_checked"] += 1
                c["ref_agree"] += int(decide(nv, E, W)[0] == d)
            c["tw3"] += w * tw3
            c["tw3_notB"] += w * (tw3 and not b)
            c["ctrl_B"] += w * ctrl
            c["ctrl_B_notB"] += w * (ctrl and not b)
            c["sp"] += w * g["sp"]
            if d:
                cert = certificate(nv, E, W, dag.order(choice))
                c["cert_ok"] += w
                c["usesY"] += w * (cert["nY"] > 0)
            if b != d:
                examples.append((g["id"], cls, W, b, d))
            if cls == "biv":
                if d and not g["sp"]:
                    biv_cores[core] += 1
                if not d:
                    nonB_cores[core] += 1
            if cls == "all":
                c["all_B_eq_sp"] += int(d == g["sp"])
    bc.close()
    for cls in sorted(stats):
        c = stats[cls]
        out("  %-6s instances %7d orbits %6d  B brute %7d  B dp %7d  disagree %d  certified %d (Y used %d)  "
            "tw<=3 %7d  tw<=3 & not B %6d  ctrl(Y unrestricted) B %7d  ctrl B & not B %6d  states %d  "
            "python brute %d/%d  reference recursion %d/%d"
            % (cls, c["instances"], c["orbits"], c["B_brute"], c["B_dp"], c["disagree"], c["cert_ok"], c["usesY"],
               c["tw3"], c["tw3_notB"], c["ctrl_B"], c["ctrl_B_notB"], c["states"], c["py_agree"], c["py_checked"],
               c["ref_agree"], c["ref_checked"]))
    out("  W=V: B = SP for %d/%d graphs" % (stats["all"]["all_B_eq_sp"], len(gs)))
    out("  W=biv: SP %d, B %d, B\\SP %d; cores of B\\SP %s" % (stats["biv"]["sp"], stats["biv"]["B_dp"],
                                                             stats["biv"]["B_dp"] - stats["biv"]["sp"],
                                                             dict(biv_cores.most_common())))
    out("  W=biv: cores of not-B %s" % dict(nonB_cores.most_common()))
    out("  W=0: tw>=4 (not B at W=0) %d, cores %s" % (sum(tw4_cores.values()), dict(tw4_cores.most_common())))
    out("  disagreements: %s" % examples[:10])
    out("  time %.1fs" % (time.time() - t0))
    res = {"D": D, "n": n, "slice": sl, "graphs": len(gs), "stats": {k: dict(v) for k, v in stats.items()},
           "biv_cores": dict(biv_cores), "nonB_cores": dict(nonB_cores), "tw4_cores": dict(tw4_cores)}
    json.dump(res, open(os.path.join(HERE, "y0_census_%s.json" % tag), "w"), indent=1)


# ------------------------------------------------------------------------------------------ P eager
def peager():
    global LOG
    LOG = open(os.path.join(HERE, "y0_census_peager.log"), "w")
    t0 = time.time()
    A = load_atlas()
    c = Counter()
    for g in A["graphs"]:
        if g["nv"] > 8:
            continue
        nv, E = g["nv"], [tuple(e) for e in g["edges"]]
        adj = masks(nv, E)
        for W in range(1 << nv):
            b1 = brute_simple(nv, adj, W)[0]
            b2, ns, _ = brute_multi(nv, E, W)
            c["instances"] += 1
            c["agree"] += int(b1 == b2)
            c["B"] += int(b2)
            c["multi_states"] += ns
        c["graphs"] += 1
    out("== peager: explicit-P multigraph search vs P-eager search, every W, atlas graphs with |V| <= 8")
    out("  graphs %d  instances %d  agree %d  B %d  multigraph states %d  time %.1fs"
        % (c["graphs"], c["instances"], c["agree"], c["B"], c["multi_states"], time.time() - t0))


# ------------------------------------------------------------------------------------------ states
def legal_sets(nv, adj, W):
    R = Reach(nv, adj, W)
    full = (1 << nv) - 1
    out_ = set()
    for X in range(1 << nv):
        if (full & ~X).bit_count() < 2:
            continue
        if all(R.E(K) for K in R.comps(X)):
            out_.add(X)
    return out_


def quotient(nv, adj, X):
    a = list(adj)
    for v in bits(X):
        a = _eliminate(a, v)
    alive = ((1 << nv) - 1) & ~X
    V = frozenset(bits(alive))
    Es = frozenset((u, v) for v in bits(alive) for u in bits(a[v]) if u < v)
    return V, Es


def states():
    global LOG
    LOG = open(os.path.join(HERE, "y0_census_states.log"), "w")
    t0 = time.time()
    A = load_atlas()
    c = Counter()
    for g in A["graphs"]:
        if g["nv"] > 8:
            continue
        nv, E = g["nv"], [tuple(e) for e in g["edges"]]
        adj = masks(nv, E)
        biv = mask_of(v for v in range(nv) if adj[v].bit_count() == 2)
        Ws = {0, biv, (1 << nv) - 1} | {mask_of(s) for s in itertools.combinations(range(nv), 2)}
        for W in sorted(Ws):
            _, _, Q = brute_multi(nv, E, W, collect=True)
            Q = {(V, frozenset(Es)) for V, Es in Q}
            L = {quotient(nv, adj, X) for X in legal_sets(nv, adj, W)}
            c["instances"] += 1
            c["equal"] += int(Q == L)
            c["states"] += len(L)
    out("== states: simple quotients reachable with explicit S, P, Y0 = {G_X : every component K of G[X] has E(K)}")
    out("  atlas graphs |V| <= 8, W in {0, bivalent, V, all pairs}: instances %d  equal %d  quotients %d  time %.1fs"
        % (c["instances"], c["equal"], c["states"], time.time() - t0))


# ------------------------------------------------------------------------------------------ summary
def summary():
    global LOG
    LOG = open(os.path.join(HERE, "y0_census_summary.log"), "w")
    rows = defaultdict(lambda: defaultdict(Counter))
    cores = defaultdict(lambda: defaultdict(Counter))
    graphs = Counter()
    for f in sorted(os.listdir(HERE)):
        if f.startswith("y0_census_D") and f.endswith(".json"):
            r = json.load(open(os.path.join(HERE, f)))
            key = (r["D"], r["n"])
            graphs[key] += r["graphs"]
            for cls, st in r["stats"].items():
                rows[key][cls].update(st)
            for k in ("biv_cores", "nonB_cores", "tw4_cores"):
                cores[key][k].update(r[k])
    out("== summary of the sweep json files")
    out("%-7s %6s | %-29s | %-29s | %-29s | %-29s | %-34s | %s" % (
        "(D,n)", "graphs", "|W|=0  inst B dis", "|W|=1", "|W|=2", "|W|=3", "biv  SP B B\\SP dis", "tw3&notB (|W|<=3)"))
    tot = Counter()
    for key in sorted(rows):
        r = rows[key]
        cells = []
        for cls in ("|W|=0", "|W|=1", "|W|=2", "|W|=3"):
            c = r[cls]
            cells.append("%8d %8d %3d" % (c["instances"], c["B_dp"], c["disagree"]))
            tot["inst"] += c["instances"]
            tot["dis"] += c["disagree"]
            tot["cert"] += c["cert_ok"]
            tot["B"] += c["B_dp"]
        cb = r["biv"]
        for cls in ("biv", "all"):
            c = r[cls]
            tot["inst"] += c["instances"]
            tot["dis"] += c["disagree"]
            tot["cert"] += c["cert_ok"]
            tot["B"] += c["B_dp"]
        for cls in r:
            for k in ("py_agree", "py_checked", "ref_agree", "ref_checked", "states"):
                tot[k] += r[cls][k]
        tot["all_eq"] += r["all"]["all_B_eq_sp"]
        tot["graphs"] += graphs[key]
        tw3nb = sum(r[c]["tw3_notB"] for c in ("|W|=0", "|W|=1", "|W|=2", "|W|=3"))
        out("%-7s %6d | %s | %s | %s | %s | %6d %5d %5d %5d %3d | %d" % (
            str(key), graphs[key], cells[0], cells[1], cells[2], cells[3],
            cb["instances"], cb["sp"], cb["B_dp"], cb["B_dp"] - cb["sp"], cb["disagree"], tw3nb))
    out("total instances (|W|<=3 weighted by orbit size, biv, V) %d  B %d  disagreements %d  certified %d  "
        "brute-force states %d" % (tot["inst"], tot["B"], tot["dis"], tot["cert"], tot["states"]))
    out("python brute force = C brute force (result, state count) on %d/%d orbits; reference recursion (Reach) = "
        "ReachDAG on %d/%d orbits; W = V: B = SP on %d/%d graphs" % (tot["py_agree"], tot["py_checked"],
                                                                      tot["ref_agree"], tot["ref_checked"],
                                                                      tot["all_eq"], tot["graphs"]))
    for key in sorted(cores):
        out("  %s  B\\SP cores %s  | not B cores %s | tw>=4 cores %s" % (
            str(key), dict(cores[key]["biv_cores"].most_common()), dict(cores[key]["nonB_cores"].most_common(6)),
            dict(cores[key]["tw4_cores"].most_common())))


if __name__ == "__main__":
    sec = sys.argv[1]
    if sec == "sweep":
        D, n = int(sys.argv[2]), int(sys.argv[3])
        sl = tuple(int(x) for x in sys.argv[4].split(":")) if len(sys.argv) > 4 else None
        sweep(D, n, sl)
    elif sec == "peager":
        peager()
    elif sec == "states":
        states()
    elif sec == "summary":
        summary()
    else:
        raise SystemExit(__doc__)
