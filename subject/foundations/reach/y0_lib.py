"""S, P, Y0 reach at a source set W: brute force over move sequences, decision procedure, certificates.

Graph level (Y0REACH.md section 1).  State (G, S): G a loopless multigraph, S the sourced set (initially W).
  S_v : deg v = 2, |N(v)| = 2, |V| >= 3      G -> G - v + uw,            S -> S - v (+ {u, w} if v in S)
  P   : e || f, |E| >= 3                      G -> G - f
  Y0_v: deg v = 3, |N(v)| = 3, v not in S     G -> G - v + {uw, wx, xu}
Reach: (G, W) ->* B_2.

brute_simple : exhaustive DFS over states, P applied eagerly (simple quotient), memo on the labelled state
brute_multi  : exhaustive DFS over multigraph states with explicit P moves (validation of P-eager)
Decision     : E(C) = [|N(C)| <= 2 or (|N(C)| = 3 and C cap W = 0)] and exists v in C: E(C') for every
               component C' of G[C - v];  reach <=> E(C) for every component C of G (2-connected G: Y0REACH 1.4)
Certificates : elimination order from the decision procedure -> replayed move by move with explicit sources;
               elimination tree -> tree decomposition (width <= 3) with subtree T_0 (bags <= 3, covers W);
               Z-form: Z = W-free part, eliminated first, then S/P to B_2.
"""
import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))


def load_atlas():
    return json.load(open(os.path.join(REPO, "subject", "atlas", "graphs.json")))


def masks(nv, edges):
    adj = [0] * nv
    for u, v in edges:
        if u != v:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def mask_of(vs):
    m = 0
    for v in vs:
        m |= 1 << v
    return m


# ---------------------------------------------------------------------------------------- brute force
def _eliminate(adj, v):
    nb = adj[v]
    a = list(adj)
    a[v] = 0
    for u in bits(nb):
        a[u] = (a[u] & ~(1 << v)) | (nb & ~(1 << u))
    return a


def brute_simple(nv, adj0, W, stop=True, y0_unsourced=True, want_path=False):
    """Exhaustive search over S/Y0 sequences on the simple quotient (P eager), memo on (alive, sourced, adj).
    y0_unsourced=False: Y at every degree-3 vertex, no source condition (control).
    Returns (reaches B_2, number of states, move path or None)."""
    full = (1 << nv) - 1
    start = (full, W & full, tuple(adj0))
    parent = {start: None}
    stack = [start]
    goal = None
    while stack:
        st = stack.pop()
        alive, src, adj = st
        k = alive.bit_count()
        if k == 2:
            goal = st
            if stop:
                break
            continue
        if k < 3:
            continue
        for v in bits(alive):
            nb = adj[v]
            d = nb.bit_count()
            if d == 2:
                kind = "S"
            elif d == 3 and (not y0_unsourced or not (src >> v) & 1):
                kind = "Y"
            else:
                continue
            a = _eliminate(adj, v)
            s2 = src & ~(1 << v)
            if kind == "S" and (src >> v) & 1:
                s2 |= nb
            nst = (alive & ~(1 << v), s2, tuple(a))
            if nst not in parent:
                parent[nst] = (st, kind, v)
                stack.append(nst)
    path = None
    if want_path and goal is not None:
        path = []
        st = goal
        while parent[st] is not None:
            st, kind, v = parent[st]
            path.append((kind, v))
        path.reverse()
    return goal is not None, len(parent), path


def brute_multi(nv, edges, W, collect=False):
    """Exhaustive search with explicit S, P, Y0 on loopless multigraphs; state = (vertex set, edge multiset,
    sourced set).  Returns (B_2 reached, number of states, set of reachable simple quotients if collect)."""
    def key(V, E, S):
        return (V, tuple(sorted(E.items())), S)

    E0 = Counter()
    for u, v in edges:
        E0[(min(u, v), max(u, v))] += 1
    V0 = frozenset(range(nv))
    S0 = frozenset(v for v in range(nv) if (W >> v) & 1)
    start = (V0, E0, S0)
    seen = {key(*start)}
    stack = [start]
    found = False
    quotients = set()
    while stack:
        V, E, S = stack.pop()
        nE = sum(E.values())
        if collect:
            quotients.add((V, frozenset(E)))
        if len(V) == 2 and nE == 2:
            found = True
            if not collect:
                break
        succ = []
        deg = Counter()
        nbr = {v: set() for v in V}
        for (a, b), m in E.items():
            deg[a] += m
            deg[b] += m
            nbr[a].add(b)
            nbr[b].add(a)
        if nE >= 3:
            for e, m in E.items():
                if m >= 2:
                    E2 = Counter(E)
                    E2[e] -= 1
                    succ.append((V, E2, S))
        for v in V:
            if len(V) >= 3 and deg[v] == 2 and len(nbr[v]) == 2:
                u, w = sorted(nbr[v])
                E2 = Counter({e: m for e, m in E.items() if v not in e})
                E2[(u, w)] += 1
                S2 = (S - {v}) | ({u, w} if v in S else set())
                succ.append((V - {v}, E2, frozenset(S2)))
            elif deg[v] == 3 and len(nbr[v]) == 3 and v not in S:
                u, w, x = sorted(nbr[v])
                E2 = Counter({e: m for e, m in E.items() if v not in e})
                for e in ((u, w), (u, x), (w, x)):
                    E2[e] += 1
                succ.append((V - {v}, E2, S))
        for st in succ:
            k = key(*st)
            if k not in seen:
                seen.add(k)
                stack.append(st)
    return found, len(seen), quotients


# ---------------------------------------------------------------------------------------- decision procedure
class Reach:
    """Decision procedure of Y0REACH.md section 1.4 (memoized recursion over connected sets C, |N(C)| <= 3)."""

    def __init__(self, nv, adj, W):
        self.nv, self.adj, self.W = nv, list(adj), W
        self.memo, self.choice = {}, {}
        self.calls = 0

    def nbr(self, C):
        m = 0
        for v in bits(C):
            m |= self.adj[v]
        return m & ~C

    def comps(self, mask):
        out = []
        while mask:
            comp = mask & -mask
            frontier = comp
            while frontier:
                nb = 0
                for v in bits(frontier):
                    nb |= self.adj[v]
                nb &= mask & ~comp
                comp |= nb
                frontier = nb
            out.append(comp)
            mask &= ~comp
        return out

    def E(self, C):
        r = self.memo.get(C)
        if r is not None:
            return r
        self.calls += 1
        k = self.nbr(C).bit_count()
        if k > 3 or (k == 3 and C & self.W):
            self.memo[C] = False
            return False
        for v in bits(C):
            if all(self.E(D) for D in self.comps(C & ~(1 << v))):
                self.memo[C] = True
                self.choice[C] = v
                return True
        self.memo[C] = False
        return False

    def reducible(self):
        return all(self.E(C) for C in self.comps((1 << self.nv) - 1))

    def order(self, C=None):
        if C is None:
            out = []
            for D in self.comps((1 << self.nv) - 1):
                out += self.order(D)
            return out
        v = self.choice[C]
        out = []
        for D in self.comps(C & ~(1 << v)):
            out += self.order(D)
        return out + [v]


def decide(nv, edges, W):
    R = Reach(nv, masks(nv, edges), W)
    return R.reducible(), R


class ReachDAG:
    """Same recursion as Reach, W-independent part precomputed once per graph: every connected C reached from
    the components of G, |N(C)|, and every option (v, Comp(G[C - v])); eval(W) walks it with memo."""

    def __init__(self, nv, adj):
        R = Reach(nv, adj, 0)
        self.nv = nv
        self.tops = tuple(R.comps((1 << nv) - 1))
        self.nodes = {}
        stack = list(self.tops)
        while stack:
            C = stack.pop()
            if C in self.nodes:
                continue
            k = R.nbr(C).bit_count()
            if k > 3:
                self.nodes[C] = (k, None)
                continue
            opts = []
            for v in bits(C):
                ch = tuple(R.comps(C & ~(1 << v)))
                opts.append((v, ch))
                stack.extend(D for D in ch if D not in self.nodes)
            self.nodes[C] = (k, opts)

    def eval(self, W):
        memo, choice = {}, {}
        nodes = self.nodes

        def E(C):
            r = memo.get(C)
            if r is not None:
                return r
            k, opts = nodes[C]
            if opts is None or (k == 3 and C & W):
                memo[C] = False
                return False
            for v, ch in opts:
                if all(E(D) for D in ch):
                    memo[C] = True
                    choice[C] = v
                    return True
            memo[C] = False
            return False

        ok = all(E(C) for C in self.tops)
        return ok, choice

    def order(self, choice, C=None):
        if C is None:
            out = []
            for D in self.tops:
                out += self.order(choice, D)
            return out
        v = choice[C]
        out = []
        for opt_v, ch in self.nodes[C][1]:
            if opt_v == v:
                for D in ch:
                    out += self.order(choice, D)
                break
        return out + [v]


class BruteC:
    """y0_brute.c (same search as brute_simple), compiled into the temp directory, one persistent process."""

    def __init__(self):
        import hashlib
        import subprocess
        import tempfile
        src = os.path.join(HERE, "y0_brute.c")
        h = hashlib.sha1(open(src, "rb").read()).hexdigest()[:12]
        exe = os.path.join(tempfile.gettempdir(), "y0_brute_%s" % h)
        if not os.path.exists(exe):
            subprocess.run(["cc", "-O2", "-o", exe, src], check=True)
        self.p = subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)

    def __call__(self, nv, adj, W, y0_unsourced=True):
        self.p.stdin.write("%d %d %d %s\n" % (nv, W, int(y0_unsourced), " ".join(str(a) for a in adj)))
        self.p.stdin.flush()
        r, ns = self.p.stdout.readline().split()
        return r == "1", int(ns)

    def close(self):
        self.p.stdin.close()
        self.p.wait()


# ---------------------------------------------------------------------------------------- certificates
def replay(nv, adj0, W, order):
    """Replay an elimination order with the move rules (P eager).  Returns list of (kind, v) or raises."""
    adj = list(adj0)
    alive = (1 << nv) - 1
    src = W
    moves = []
    for v in order:
        if alive.bit_count() <= 2:
            break
        nb = adj[v]
        d = nb.bit_count()
        if d == 2:
            kind = "S"
        elif d == 3 and not (src >> v) & 1:
            kind = "Y"
        else:
            raise AssertionError("illegal move at %d: degree %d, sourced %d" % (v, d, (src >> v) & 1))
        adj = _eliminate(adj, v)
        s2 = src & ~(1 << v)
        if kind == "S" and (src >> v) & 1:
            s2 |= nb
        src = s2
        alive &= ~(1 << v)
        moves.append((kind, v))
    if alive.bit_count() != 2:
        raise AssertionError("order ends with %d vertices" % alive.bit_count())
    return moves


def elimination_tree(nv, adj0, order):
    """Bags B_v = {v} u Q(v), parent = first-eliminated vertex of Q(v) (or the root node 'r' with the
    final pair).  order: elimination order of nv - 2 vertices."""
    adj = list(adj0)
    pos = {v: i for i, v in enumerate(order)}
    bags, parent = {}, {}
    alive = (1 << nv) - 1
    for v in order:
        Q = adj[v]
        bags[v] = Q | (1 << v)
        later = [u for u in bits(Q) if u in pos]
        parent[v] = min(later, key=lambda u: pos[u]) if later else "r"
        adj = _eliminate(adj, v)
        alive &= ~(1 << v)
    bags["r"] = alive
    parent["r"] = None
    return bags, parent


def check_tree_decomposition(nv, edges, bags, parent):
    nodes = list(bags)
    # vertices and edges covered
    cover = 0
    for b in bags.values():
        cover |= b
    if cover != (1 << nv) - 1:
        return "vertex not covered"
    for u, v in edges:
        if not any((b >> u) & 1 and (b >> v) & 1 for b in bags.values()):
            return "edge %d-%d not covered" % (u, v)
    # tree: parent pointers reach the root
    for t in nodes:
        seen = set()
        s = t
        while s is not None:
            if s in seen:
                return "cycle"
            seen.add(s)
            s = parent[s]
    # running intersection: nodes containing x induce a connected subtree
    for x in range(nv):
        X = {t for t in nodes if (bags[t] >> x) & 1}
        tops = [t for t in X if parent[t] is None or parent[t] not in X]
        if len(tops) != 1:
            return "vertex %d: %d components" % (x, len(tops))
    return None


def t0_nodes(bags, parent, order, W):
    """T_0 = root node plus every eliminated vertex that is an ancestor-or-self of a vertex of W."""
    T0 = {"r"}
    for w in bits(W):
        s = w if w in parent and w != "r" else None
        if s is None:
            continue
        while s is not None and s not in T0:
            T0.add(s)
            s = parent[s]
    return T0


def certificate(nv, edges, W, order):
    """Full certificate check for a decision-procedure order.  Returns dict or raises AssertionError."""
    adj0 = masks(nv, edges)
    moves = replay(nv, adj0, W, order[:nv - 2])
    bags, parent = elimination_tree(nv, adj0, order[:nv - 2])
    err = check_tree_decomposition(nv, edges, bags, parent)
    if err:
        raise AssertionError("tree decomposition: " + err)
    width = max(b.bit_count() for b in bags.values()) - 1
    if width > 3:
        raise AssertionError("width %d" % width)
    T0 = t0_nodes(bags, parent, order, W)
    if any(bags[t].bit_count() > 3 for t in T0):
        raise AssertionError("T_0 bag of size 4")
    covered = 0
    for t in T0:
        covered |= bags[t]
    if W & ~covered:
        raise AssertionError("W not covered by T_0")
    for t in T0:   # connected: parent of a T_0 node is in T_0
        if t != "r" and parent[t] not in T0:
            raise AssertionError("T_0 not connected")
    # Z-form: Z = eliminated vertices outside T_0; eliminate Z first, then S only
    Z = [v for v in order[:nv - 2] if v not in T0]
    if mask_of(Z) & W:
        raise AssertionError("Z meets W")
    adj = list(adj0)
    for v in Z:
        if adj[v].bit_count() > 3:
            raise AssertionError("Z elimination degree > 3")
        adj = _eliminate(adj, v)
    rest = (1 << nv) - 1 & ~mask_of(Z)
    if not sp_reduces(adj, rest):
        raise AssertionError("torso not series-parallel")
    return {"moves": moves, "nY": sum(1 for k, _ in moves if k == "Y"), "width": width,
            "T0": len(T0), "Z": len(Z)}


def sp_reduces(adj, alive):
    """Greedy S (P eager) on the simple graph restricted to alive: True iff it reaches 2 vertices
    (Theorem thm:reach-nf: S/P confluent)."""
    adj = list(adj)
    changed = True
    while alive.bit_count() > 2 and changed:
        changed = False
        for v in bits(alive):
            if adj[v].bit_count() == 2:
                adj = _eliminate(adj, v)
                alive &= ~(1 << v)
                changed = True
                break
    return alive.bit_count() == 2


# ---------------------------------------------------------------------------------------- misc
def automorphisms(nv, edges):
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(range(nv))
    G.add_edges_from(edges)
    GM = nx.algorithms.isomorphism.GraphMatcher(G, G)
    return [tuple(m[v] for v in range(nv)) for m in GM.isomorphisms_iter()]


def orbit_reps(nv, subsets, auts):
    """Representatives of subsets (bitmasks) under the automorphism group; returns {rep: orbit size}."""
    reps = {}
    seen = set()
    for S in subsets:
        if S in seen:
            continue
        orb = set()
        for p in auts:
            m = 0
            for v in bits(S):
                m |= 1 << p[v]
            orb.add(m)
        seen |= orb
        reps[S] = len(orb)
    return reps
