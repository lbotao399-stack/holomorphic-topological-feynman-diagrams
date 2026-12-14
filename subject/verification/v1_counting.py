"""s03_counting (eq:count, eq:local) and s07 Prop tight chain move (eq:chain).
Independent method: brute-force generation of all simple graphs on |V| vertices by edge augmentation,
isomorphism reduction (WL hash buckets + VF2), subset-by-subset sparsity test via bitmasks.
Run: python3 v1_counting.py [extra]   (extra: also (D,n) = (2,6),(3,4),(4,3))
     python3 v1_counting.py extra2       ((5,3),(6,3) by edge augmentation)
     python3 v1_counting.py cores [D,..] (n = 3 by subdivision of core multigraphs, D = 2..6)"""
import itertools
import warnings
warnings.filterwarnings("ignore")
import sys
import time

import networkx as nx
import numpy as np

T0 = time.time()


def log(*a):
    print(*a, flush=True)


class Sparse:
    """bitmask tables for (D-1)|I_S| <= D|V_S| - D - 1 over all vertex subsets S."""

    def __init__(self, V, D):
        self.V, self.D = V, D
        S = np.arange(1 << V, dtype=np.int64)
        pc = np.zeros(1 << V, dtype=np.int64)
        for v in range(V):
            pc += (S >> v) & 1
        self.bound = D * pc - D - 1          # (D-1)|I_S| <= bound
        self.contain = {}
        for u, v in itertools.combinations(range(V), 2):
            self.contain[(u, v)] = np.nonzero(((S >> u) & 1) & ((S >> v) & 1))[0]

    def counts(self, edges):
        c = np.zeros(1 << self.V, dtype=np.int64)
        for (u, v) in edges:
            c[self.contain[(min(u, v), max(u, v))]] += 1
        return c

    def ok_after_adding(self, counts, u, v):
        idx = self.contain[(min(u, v), max(u, v))]
        return bool(np.all((self.D - 1) * (counts[idx] + 1) <= self.bound[idx]))


def enumerate_admissible(D, n, prune=True):
    V = (D - 1) * n + 2
    E = D * n + 1
    sp = Sparse(V, D)
    level = [nx.empty_graph(V)]
    for k in range(E):
        buckets = {}
        out = []
        for G in level:
            cnt = sp.counts(G.edges())
            for u, v in itertools.combinations(range(V), 2):
                if G.has_edge(u, v):
                    continue
                if not sp.ok_after_adding(cnt, u, v):
                    continue
                H = G.copy()
                H.add_edge(u, v)
                if prune:
                    deficiency = sum(max(0, 2 - d) for _, d in H.degree())
                    if deficiency > 2 * (E - k - 1):
                        continue
                h = nx.weisfeiler_lehman_graph_hash(H, iterations=3)
                lst = buckets.setdefault(h, [])
                if any(nx.is_isomorphic(H, X) for X in lst):
                    continue
                lst.append(H)
                out.append(H)
        level = out
    final = [G for G in level if nx.is_connected(G)]
    return final, len(level)


def census_by_cores(D, n=3, full_check_all=False):
    """second enumeration (n = 3 only): admissible graphs have min degree >= 2, hence are subdivisions of a core
    multigraph (min degree >= 3, cyclomatic number n, c <= 2(n-1) vertices). Sparsity on a subdivision: dangling
    path pieces only add slack, so it suffices to test S = (core vertex set K) + (whole subdivided core edges F in K).
    Survivors are re-checked by the full bitmask test over all vertex subsets."""
    V = (D - 1) * n + 2
    cand = 0
    found = {}
    nsurv = 0
    sp = Sparse(V, D)
    mism = 0
    for c in range(1, 2 * (n - 1) + 1):
        m = c + n - 1
        pairs = [(u, v) for u in range(c) for v in range(u, c)]
        for core in itertools.combinations_with_replacement(pairs, m):
            deg = [0] * c
            for (u, v) in core:
                deg[u] += 1
                deg[v] += 1
            if min(deg) < 3:
                continue
            Gc = nx.MultiGraph()
            Gc.add_nodes_from(range(c))
            Gc.add_edges_from(core)
            if not nx.is_connected(Gc):
                continue
            # all distributions s_e >= 0 with sum = V - c (stars and bars)
            tot = V - c
            dist = np.array([np.diff(np.concatenate(([-1], np.array(b), [tot + m - 1]))) - 1
                             for b in itertools.combinations(range(tot + m - 1), m - 1)], dtype=np.int64)
            ok = np.ones(len(dist), dtype=bool)
            for e, (u, v) in enumerate(core):
                if u == v:
                    ok &= dist[:, e] >= 2
            for (u, v) in set(core):
                if u != v:
                    idx = [e for e, p in enumerate(core) if p == (u, v)]
                    if len(idx) > 1:
                        ok &= (dist[:, idx] == 0).sum(axis=1) <= 1
            # core check: val(K,F) = sum_{e in F} (D-1-k_e) - D|K| + D + 1 <= 0
            for K in range(1, 1 << c):
                Ke = [e for e, (u, v) in enumerate(core) if (K >> u) & 1 and (K >> v) & 1]
                nK = bin(K).count("1")
                for r in range(1, len(Ke) + 1):
                    for F in itertools.combinations(Ke, r):
                        val = (D - 1 - dist[:, list(F)]).sum(axis=1) - D * nK + D + 1
                        ok &= val <= 0
            cand += len(dist)
            for row, good in zip(dist, ok):
                if not (good or full_check_all):
                    continue
                edges = []
                nxt = c
                for e, (u, v) in enumerate(core):
                    path = [u] + list(range(nxt, nxt + row[e])) + [v]
                    nxt += row[e]
                    edges += list(zip(path[:-1], path[1:]))
                if any(a == b for a, b in edges) or len({frozenset(x) for x in edges}) < len(edges):
                    full = False
                else:
                    cnt = sp.counts(edges)
                    has = cnt > 0
                    full = bool(np.all((D - 1) * cnt[has] <= sp.bound[has]))
                mism += (full != bool(good))
                if not good:
                    continue
                nsurv += 1
                G = nx.Graph(edges)
                h = nx.weisfeiler_lehman_graph_hash(G, iterations=4)
                lst = found.setdefault(h, [])
                if not any(nx.is_isomorphic(G, X) for X in lst):
                    lst.append(G)
    classes = sum(len(x) for x in found.values())
    return classes, cand, nsurv, mism


def admissible_direct(G, D):
    """direct check of eq:admissible on a networkx graph (all induced subgraphs with edges)."""
    V = G.number_of_nodes()
    if (D - 1) * G.number_of_edges() != D * V - D - 1:
        return False
    nodes = list(G.nodes())
    for k in range(2, V + 1):
        for S in itertools.combinations(nodes, k):
            m = G.subgraph(S).number_of_edges()
            if m and (D - 1) * m > D * k - D - 1:
                return False
    return True


def edge_subset_bound(G, D):
    """D*l(A) <= |A| - c(A) for all nonempty A subset I; returns number of subsets tested and violations."""
    edges = list(G.edges())
    N = len(edges)
    nodes = {v: i for i, v in enumerate(G.nodes())}
    bad = 0
    for mask in range(1, 1 << N):
        par = {}

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        A = [edges[i] for i in range(N) if mask >> i & 1]
        for a, b in A:
            par.setdefault(a, a)
            par.setdefault(b, b)
        cyc = 0
        for a, b in A:
            ra, rb = f(a), f(b)
            if ra == rb:
                cyc += 1
            else:
                par[ra] = rb
        comps = len({f(x) for x in par})
        ell = len(A) - len(par) + comps
        assert ell == cyc
        if D * ell > len(A) - comps:
            bad += 1
    return (1 << N) - 1, bad


def local_equivalence(G, D):
    """(D-1)|I_S| <= D|V_S|-D-1  <=>  D l(S) <= |I_S|-1 on every connected induced S with edges."""
    tested = mism = 0
    nodes = list(G.nodes())
    for k in range(2, len(nodes) + 1):
        for S in itertools.combinations(nodes, k):
            H = G.subgraph(S)
            m = H.number_of_edges()
            if m == 0 or not nx.is_connected(H):
                continue
            ell = m - k + 1
            lhs = (D - 1) * m <= D * k - D - 1
            rhs = D * ell <= m - 1
            tested += 1
            mism += (lhs != rhs)
    return tested, mism


def chains(G):
    """all paths p..q (p != q) whose interior vertices have degree 2 in G, keyed by {p,q}."""
    res = {}
    for p in G.nodes():
        for nb in G.neighbors(p):
            path = [p, nb]
            while True:
                q = path[-1]
                if q != p:
                    canon = tuple(path) if p < q else tuple(reversed(path))
                    res.setdefault((min(p, q), max(p, q)), set()).add(canon)
                if q == p or G.degree(q) != 2:
                    break
                w = [x for x in G.neighbors(q) if x != path[-2]][0]
                if w in path[1:]:
                    break
                path.append(w)
    return res


def chain_move_check(G, D, n):
    tested = mism = loopbad = 0
    admissible_after = 0
    for (p, q), paths in chains(G).items():
        paths = sorted(paths)
        for k in range(2, len(paths) + 1):
            for sel in itertools.combinations(paths, k):
                interiors = [set(P[1:-1]) for P in sel]
                if any(interiors[i] & interiors[j] for i in range(k) for j in range(i + 1, k)):
                    continue
                a = [len(P) - 1 for P in sel]
                H = nx.MultiGraph(G)
                for P in sel:
                    for x, y in zip(P, P[1:]):
                        H.remove_edge(x, y)
                    H.remove_nodes_from(P[1:-1])
                H.add_edge(p, q)
                Iq, Vq = H.number_of_edges(), H.number_of_nodes()
                nq = Iq - Vq + nx.number_connected_components(H)
                if nq != n - k + 1:
                    loopbad += 1
                count_ok = (Iq == D * (n - k + 1) + 1) and ((D - 1) * Iq == D * Vq - D - 1)
                tight = sum(a) == D * (k - 1) + 1
                tested += 1
                mism += (count_ok != tight)
                admissible_after += count_ok
    return tested, mism, loopbad, admissible_after


def main():
    extra = len(sys.argv) > 1 and sys.argv[1] == "extra"
    expected = {(2, 1): 1, (2, 2): 1, (2, 3): 3, (2, 4): 13, (2, 5): 70,
                (3, 1): 1, (3, 2): 2, (3, 3): 16}
    if extra:
        expected.update({(2, 6): 608, (3, 4): 230, (4, 3): 42})
    if len(sys.argv) > 1 and sys.argv[1] == "cores":         # second enumeration method, n = 3 column of eq:reach
        for D, exp in [(2, 3), (3, 16), (4, 42), (5, 116), (6, 242)]:
            if len(sys.argv) > 2 and str(D) not in sys.argv[2].split(","):
                continue
            t = time.time()
            allchk = (D - 1) * 3 + 2 <= 14
            k, cand, ns, mism = census_by_cores(D, 3, full_check_all=allchk)
            log(f"(D,n)=({D},3) by cores: |V|={(D-1)*3+2}: admissible connected classes {k} (text {exp}); "
                f"labelled subdivisions {cand}, passing core test {ns}; core test vs full bitmask test "
                f"({'all candidates' if allchk else 'survivors'}): {mism} mismatches; {time.time()-t:.1f}s")
        return
    if len(sys.argv) > 1 and sys.argv[1] == "extra2":      # remaining columns of the census table eq:reach (s07)
        for (D, n), exp in {(5, 3): 116, (6, 3): 242}.items():
            t = time.time()
            gs, _ = enumerate_admissible(D, n, prune=True)
            cnt = all(G.number_of_edges() == D * n + 1 and G.number_of_nodes() == (D - 1) * n + 2 for G in gs)
            log(f"(D,n)=({D},{n}): |V|={(D-1)*n+2} |I|={D*n+1}: admissible connected classes {len(gs)} (text {exp}); "
                f"|I|=Dn+1,|V|=(D-1)n+2 for all: {cnt}; {time.time()-t:.1f}s")
        return
    store = {}
    for (D, n), exp in expected.items():
        t = time.time()
        gs, nlev = enumerate_admissible(D, n, prune=True)
        msg = f"(D,n)=({D},{n}): |V|={(D-1)*n+2} |I|={D*n+1}: admissible connected classes {len(gs)} (text {exp})"
        if (D - 1) * n + 2 <= 8 and (D, n) != (2, 6):
            gs2, _ = enumerate_admissible(D, n, prune=False)
            msg += f"; without degree pruning {len(gs2)}"
        # direct re-check of each graph and of eq:count arithmetic
        okdirect = all(admissible_direct(G, D) for G in gs) if (D - 1) * n + 2 <= 11 else None
        cnt = all(G.number_of_edges() == D * n + 1 and G.number_of_nodes() == (D - 1) * n + 2
                  and G.number_of_edges() - G.number_of_nodes() + 1 == n for G in gs)
        msg += f"; direct admissibility re-check {okdirect}; |I|=Dn+1,|V|=(D-1)n+2,n=|I|-|V|+1 for all: {cnt}"
        msg += f"; {time.time()-t:.1f}s"
        log(msg)
        store[(D, n)] = gs
    log("-- eq:local")
    for (D, n), gs in store.items():
        if D * n + 1 > 13:
            continue
        t = time.time()
        tested = mism = 0
        sub_tested = sub_bad = 0
        for G in gs:
            a, b = local_equivalence(G, D)
            tested += a
            mism += b
            if D * n + 1 <= 13:
                c, d = edge_subset_bound(G, D)
                sub_tested += c
                sub_bad += d
        log(f"(D,n)=({D},{n}): equivalence on connected induced S: {tested} tested, {mism} mismatches; "
            f"D l(A) <= |A|-c(A): {sub_tested} edge subsets, {sub_bad} violations; {time.time()-t:.1f}s")
    # negative control for the local bound: graphs with |I|=Dn+1 that are NOT admissible
    rngs = np.random.default_rng(3)
    viol_found = 0
    for D, n in [(2, 3), (3, 2)]:
        V, E = (D - 1) * n + 2, D * n + 1
        for _ in range(200):
            pairs = list(itertools.combinations(range(V), 2))
            sel = rngs.choice(len(pairs), size=E, replace=False)
            G = nx.Graph([pairs[i] for i in sel])
            G.add_nodes_from(range(V))
            if not nx.is_connected(G) or admissible_direct(G, D):
                continue
            _, b = edge_subset_bound(G, D)
            viol_found += (b > 0)
    log(f"control: random connected non-admissible graphs with |I|=Dn+1 violating D l(A)<=|A|-c(A): {viol_found} (expect >0)")
    log("-- eq:chain (Prop tight chain move)")
    for (D, n), gs in store.items():
        t = time.time()
        T = M = L = A = 0
        for G in gs:
            a, b, c, d = chain_move_check(G, D, n)
            T += a
            M += b
            L += c
            A += d
        log(f"(D,n)=({D},{n}): {T} chain selections (k>=2); count(Gamma') <=> sum a_i = D(k-1)+1 mismatches {M}; "
            f"n' != n-k+1: {L}; tight selections {A}; {time.time()-t:.1f}s")
    log(f"total {time.time()-T0:.1f}s")


if __name__ == "__main__":
    main()
