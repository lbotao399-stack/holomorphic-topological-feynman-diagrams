"""Ordered odd Wick theorem on C^{3|2}: kappa_Gamma = sigma_Gamma/|Aut(Gamma,r)| from labelled contractions.

Independent of wick_weights.wick_sign except for the final comparison:
  * the word contains the odd vertex volumes Omega_v in their original places,
  * letters at each vertex stand in a random slot order (not the source order),
  * edges are ordered and oriented by the labels (small -> large, root largest),
  * the edge contractions are applied in a random order,
  * |Aut(Gamma,r)| is obtained from the orbit size (exhaustive) and from VF2.
For a labelled representative L = pi(Gamma) the contribution, expressed in the canonical
operator hat Q_Gamma (source-ordered colour tensor, S2 kernel of the listed graph, outputs in
vertex order, printed spoke derivatives), carries the sign

  sigma(L) = s_Leibniz * s_gather * s_out * s_slot * s_kernel * (-1)^{C(N,2)} * (-1)^{n(n+1)/2},

s_kernel = sgn(pi)^3 (-1)^{#reversed edges} (htk CONVENTIONS 2.2, D=3).  The script asserts
sigma(L) = wick_sign(Gamma) for every L examined and
  kappa_Gamma := (1/N!) sum_{distinct labelled L} sigma(L) = sigma_Gamma/|Aut(Gamma,r)|.

usage: python3 wick_orbit.py EXHAUSTIVE_MAX SAMPLE_MAX SAMPLES SEED
"""
import json
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import comb, factorial
from pathlib import Path
from random import Random

import networkx as nx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from rooted_trees import graphs, symmetry_weight  # noqa: E402
from wick_weights import automorphisms, wick_sign  # noqa: E402


def perm_sign(seq):
    seq = list(seq)
    s = 1
    seen = [False] * len(seq)
    pos = {x: i for i, x in enumerate(sorted(seq))}
    p = [pos[x] for x in seq]
    for i in range(len(p)):
        if not seen[i]:
            j, length = i, 0
            while not seen[j]:
                seen[j] = True
                j = p[j]
                length += 1
            if length % 2 == 0:
                s = -s
    return s


class Canonical:
    def __init__(self, edges, n):
        self.edges, self.n = edges, n
        self.N = 2 * n + 1
        self.root = self.N
        self.legs = []
        for u in range(self.N):
            ins = [('e', i) for i, (a, b) in enumerate(edges) if b == u]
            outs = [('e', i) for i, (a, b) in enumerate(edges) if a == u]
            k = 3 - len(ins) - len(outs)
            assert k in (0, 1)
            self.legs.append(ins + [('o',)] * k + outs)
        self.spokes = [i for i, (a, b) in enumerate(edges) if b == self.root]
        assert all(self.root not in e for i, e in enumerate(edges) if i not in self.spokes)
        self.spoke_index = {e: j for j, e in enumerate(self.spokes)}


def sigma_of_labelling(G, pi, rng):
    """pi[u] = label of canonical vertex u.  Returns sigma(L)."""
    N, root, n = G.N, G.root, G.n
    lab = list(pi) + [root]
    # labelled edges, oriented small -> large, ordered lexicographically
    ledges = []
    for i, (a, b) in enumerate(G.edges):
        x, y = lab[a], lab[b]
        ledges.append((min(x, y), max(x, y), i, x > y))
    ledges.sort()
    reversed_count = sum(r for *_, r in ledges)
    inv = [0] * N
    for u in range(N):
        inv[pi[u]] = u
    # word: Omega_w, then the three letters of w in a random slot order
    word = []
    slot_sign = 1
    for w in range(N):
        u = inv[w]
        order = list(range(3))
        rng.shuffle(order)
        slot_sign *= perm_sign(order)
        word.append(('Om', w))
        for k in order:
            leg = G.legs[u][k]
            word.append(('e', leg[1], u) if leg[0] == 'e' else ('o', u))
    word.extend(('X', j) for j in range(n + 1))
    present = [True] * len(word)
    position = {letter: p for p, letter in enumerate(word)}
    contractions = list(ledges)
    rng.shuffle(contractions)
    crossings = 0
    for (x, y, i, rev) in contractions:
        a, b = G.edges[i]
        # labelled tail = endpoint with the smaller label
        tail_u, head_u = (b, a) if rev else (a, b)
        def letter(u):
            return ('X', G.spoke_index[i]) if u == root else ('e', i, u)
        for u in (tail_u, head_u):
            p = position[letter(u)]
            assert present[p]
            crossings += sum(present[:p])
            present[p] = False
    remaining = [word[p] for p in range(len(word)) if present[p]]
    assert all(l[0] in ('Om', 'o') for l in remaining)
    # gather the Omegas in front (they keep their relative order)
    om = [k for k, l in enumerate(remaining) if l[0] == 'Om']
    outs = [k for k, l in enumerate(remaining) if l[0] == 'o']
    s_gather = perm_sign(om + outs)
    # outputs in labelled order -> canonical vertex order
    s_out = perm_sign([remaining[k][1] for k in outs])
    s_kernel = perm_sign(pi) * (-1) ** reversed_count
    s = (-1) ** crossings * s_gather * s_out * slot_sign * s_kernel
    return s * (-1) ** comb(N, 2) * (-1) ** (n * (n + 1) // 2)


def vf2_aut(edges, root):
    g = nx.Graph(edges)
    return sum(f[root] == root for f in nx.isomorphism.GraphMatcher(g, g).isomorphisms_iter())


def exhaustive(n, rng):
    rows = []
    for number, edges in enumerate(graphs(n), 1):
        G = Canonical(edges, n)
        sigma, aut_tree = wick_sign(edges, G.root), automorphisms(edges, G.root)
        seen = set()
        total = 0
        for pi in permutations(range(G.N)):
            key = frozenset(frozenset((pi[a] if a < G.N else G.N, pi[b] if b < G.N else G.N))
                            for a, b in edges)
            if key in seen:
                continue
            seen.add(key)
            s = sigma_of_labelling(G, pi, rng)
            assert s == sigma, (n, number, pi)
            total += s
        kappa = Fraction(total, factorial(G.N))
        orbit = len(seen)
        aut_orbit = factorial(G.N) // orbit
        assert factorial(G.N) % orbit == 0 and aut_orbit == aut_tree == vf2_aut(edges, G.root)
        assert kappa == Fraction(sigma, aut_tree)
        rows.append(dict(n=n, graph=number, sigma=sigma, aut=aut_tree, labelled=orbit, kappa=str(kappa)))
    return rows


def sampled(n, rng, samples):
    rows = []
    for number, edges in enumerate(graphs(n), 1):
        G = Canonical(edges, n)
        sigma, aut_tree = wick_sign(edges, G.root), automorphisms(edges, G.root)
        aut_vf2 = vf2_aut(edges, G.root)
        assert aut_vf2 == aut_tree
        for _ in range(samples):
            pi = list(range(G.N))
            rng.shuffle(pi)
            assert sigma_of_labelling(G, pi, rng) == sigma, (n, number, pi)
        rows.append(dict(n=n, graph=number, sigma=sigma, aut=aut_tree, labelled=None,
                         kappa=str(Fraction(sigma, aut_tree))))
    return rows


def stored_comparisons(table):
    """Compare with every independently stored weight."""
    out = {}
    # n <= 3: weights fixed by exact Ward systems (box, A, B, G1..G5), VERIFY.md / v_nilp3 logs
    names = {(1, 1): 'box'}
    exact = {'box': Fraction(1, 2), 'A': Fraction(1, 2), 'B': Fraction(1, 2)}
    k3 = [Fraction(-1, 2), Fraction(1, 2), Fraction(-1), Fraction(1, 8), Fraction(-1, 2)]
    sys.path.insert(0, str(HERE.parent / 'verify'))
    from vops import GRAPH_SPECS
    import networkx.algorithms.isomorphism as iso
    def rooted_nx(edges, root):
        g = nx.Graph()
        g.add_edges_from(edges)
        for v in g:
            g.nodes[v]['r'] = int(v == root)
        return g
    nm = iso.categorical_node_match('r', 0)
    checked = 0
    for name, known in list(exact.items()) + [('G%d' % (i + 1), k) for i, k in enumerate(k3)]:
        spec = GRAPH_SPECS[name]['edges']
        verts = sorted({v for e in spec for v in e if v != 'O'})
        idx = {v: i for i, v in enumerate(verts)}
        root = len(verts)
        e2 = [(root if a == 'O' else idx[a], root if b == 'O' else idx[b]) for a, b in spec]
        n = (len(e2) - 1) // 3
        # weight of the matching class in the table
        g = rooted_nx(e2, root)
        hit = [r for r in table if r['n'] == n and nx.is_isomorphic(
            g, rooted_nx(list(graphs(n))[r['graph'] - 1], 2 * n + 1), node_match=nm)]
        assert len(hit) == 1
        # the stored graph may differ from the generator representative by a labelling:
        # its own sigma/|Aut| must equal the stored independent weight
        assert Fraction(wick_sign(e2, root), automorphisms(e2, root)) == known
        checked += 1
    out['n<=3 independently fixed weights'] = checked
    # n = 5: 49 stored weights
    hist = [json.loads(l) for l in (HERE.parent / 'five_loop_periods.jsonl').read_text().splitlines()]
    t5 = {r['graph']: Fraction(r['kappa']) for r in table if r['n'] == 5}
    assert all(Fraction(h['wick_weight']) == t5[h['number']] for h in hist) and len(hist) == 49
    out['five_loop_periods.jsonl weights'] = len(hist)
    fo = json.loads((HERE.parent / 'verify' / 'fifth_order.json').read_text())
    m = 0
    for order, rows in fo.items():
        tn = {r['graph']: Fraction(r['kappa']) for r in table if r['n'] == int(order)}
        for r in rows:
            assert Fraction(r['weight']) == tn[r['graph']]
            m += 1
    out['fifth_order.json weights (n=1..5)'] = m
    return out


if __name__ == '__main__':
    ex_max, sm_max, samples, seed = (int(a) for a in sys.argv[1:5])
    rng = Random(seed)
    table = []
    t0 = time.time()
    for n in range(1, ex_max + 1):
        rows = exhaustive(n, rng)
        table += rows
        print('n=%d exhaustive: %d classes, %d labelled graphs = sum N!/|Aut|, kappa = sigma/|Aut| [%.0fs]'
              % (n, len(rows), sum(r['labelled'] for r in rows), time.time() - t0), flush=True)
    for n in range(ex_max + 1, sm_max + 1):
        rows = sampled(n, rng, samples)
        table += rows
        print('n=%d sampled: %d classes x %d random labellings, sigma constant on orbits [%.0fs]'
              % (n, len(rows), samples, time.time() - t0), flush=True)
    for n in range(1, sm_max + 1):
        rows = [r for r in table if r['n'] == n]
        w = sum(Fraction(1, r['aut']) for r in rows)
        assert w == symmetry_weight(n)
        signed = sum(Fraction(r['kappa']) for r in rows)
        print('n=%d: classes %d, sum 1/|Aut| = %s, sum kappa = %s, |Aut| multiplicities %s, sigma=+1/-1: %d/%d'
              % (n, len(rows), w, signed, sorted(Counter(r['aut'] for r in rows).items()),
                 sum(r['sigma'] == 1 for r in rows), sum(r['sigma'] == -1 for r in rows)), flush=True)
    if sm_max >= 5:
        print('stored-weight comparisons:', stored_comparisons(table), flush=True)
    (HERE / ('weights_n%d.json' % sm_max)).write_text(json.dumps(table, indent=1) + '\n')
    print('total %.0fs' % (time.time() - t0))
