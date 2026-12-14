"""Proposition prop:matroid (s03): admissibility = (D,D+1)-tightness of (D-1)Gamma, decided by the pebble game.

(a) every atlas graph: (D-1)Gamma accepted edge by edge by the (D,D+1) pebble game, D+1 pebbles left (tight);
(b) random connected multigraphs with N=Dn+1 edges, |V|=(D-1)n+2: pebble verdict == brute-force subset sparsity;
(c) atlas counts per (D,n); D=2 vs the Laman counts 1,1,3,13,70,608,7222 (n=1..7).
Run from the repo root: python3 subject/foundations/checks/pebble.py
"""
import itertools
import json
import random
import sys
from collections import Counter, defaultdict


def pebble_tight(nv, edges, k, l):
    """(k,l) pebble game on the multigraph `edges`; returns (accepted all, pebbles left)."""
    peb = [k] * nv
    out = defaultdict(list)  # out[a]: list of b for accepted edges oriented a->b (a paid)

    def gather(x, avoid):
        # DFS from x along out-edges to a vertex w not in avoid with a free pebble; reverse the path
        seen = {x}
        stack = [(x, iter(list(out[x])))]
        parent = {}
        while stack:
            a, it = stack[-1]
            nxt = next(it, None)
            if nxt is None:
                stack.pop()
                continue
            if nxt in seen:
                continue
            seen.add(nxt)
            parent[nxt] = a
            if nxt not in avoid and peb[nxt] > 0:
                w = nxt
                peb[w] -= 1
                peb[x] += 1
                while w != x:
                    a = parent[w]
                    out[a].remove(w)
                    out[w].append(a)
                    w = a
                return True
            stack.append((nxt, iter(list(out[nxt]))))
        return False

    for (u, v) in edges:
        if u == v:
            return False, None
        while peb[u] + peb[v] < l + 1:
            if peb[u] < k and gather(u, {u, v}):
                continue
            if peb[v] < k and gather(v, {u, v}):
                continue
            return False, None
        if peb[u] > 0:
            peb[u] -= 1
            out[u].append(v)
        else:
            peb[v] -= 1
            out[v].append(u)
    return True, sum(peb)


def brute_sparse(nv, edges, k, l):
    for r in range(2, nv + 1):
        for W in itertools.combinations(range(nv), r):
            Ws = set(W)
            m = sum(1 for (a, b) in edges if a in Ws and b in Ws)
            if m > k * r - l:
                return False
    return True


def fold(edges, D):
    return [tuple(e) for e in edges for _ in range(D - 1)]


def main():
    graphs = json.load(open("subject/atlas/graphs.json"))["graphs"]
    bad, cnt = 0, Counter()
    for g in graphs:
        D = g["D"]
        ok, left = pebble_tight(g["nv"], fold(g["edges"], D), D, D + 1)
        tight = ok and left == D + 1
        bad += not tight
        cnt[(D, g["n"])] += 1
    print("(a) atlas graphs: %d; (D-1)Gamma (D,D+1)-tight by pebble game: %d; failures %d"
          % (len(graphs), len(graphs) - bad, bad))
    print("(c) atlas counts:", " ".join("(%d,%d):%d" % (D, n, c) for (D, n), c in sorted(cnt.items())))
    laman = [1, 1, 3, 13, 70, 608, 7222]
    d2 = [cnt[(2, n)] for n in range(1, 8)]
    print("    D=2 counts n=1..7 %s; Laman graphs on n+2 vertices %s: %s" % (d2, laman, "PASS" if d2 == laman else "FAIL"))
    rng = random.Random(20261214)
    agree = disagree = adm = 0
    for D in (2, 3, 4):
        for n in (1, 2, 3, 4):
            nv, N = (D - 1) * n + 2, D * n + 1
            for _ in range(300):
                # random connected multigraph: random spanning tree + random extra edges (multi allowed, no loops)
                perm = list(range(nv))
                rng.shuffle(perm)
                E = [(perm[i], perm[rng.randrange(i)]) for i in range(1, nv)]
                while len(E) < N:
                    a, b = rng.sample(range(nv), 2)
                    E.append((a, b))
                ok, left = pebble_tight(nv, fold(E, D), D, D + 1)
                pv = ok and left == D + 1
                bv = brute_sparse(nv, fold(E, D), D, D + 1)
                agree += pv == bv
                disagree += pv != bv
                adm += pv
    print("(b) random connected multigraphs N=Dn+1, D=2..4, n=1..4, 300 each: pebble == brute force %d, differ %d; admissible %d"
          % (agree, disagree, adm))
    ok = bad == 0 and d2 == laman and disagree == 0
    print("RESULT", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
