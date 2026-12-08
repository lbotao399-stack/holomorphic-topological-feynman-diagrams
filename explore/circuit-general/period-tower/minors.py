"""Minor monotonicity.
(A) minor relation among all cores with data (simple-graph minors, exact search);
(B) span inclusions P_{q'}(G') in P_q(G) for every minor pair and available levels (exact);
(C) exact checks of the two one-edge identities (proved in the report)
    contraction: I_{q-1}(G/e; b) = (q-1) sum_{C cotree, C contains e} I_q(G; b + 1_C)            (b_e := 0)
    deletion:    I_{q-1}(G\\e; b) = (q-1) sum_{T tree, T contains e} I_q(G; b + 1_{E-T} + (q-1) 1_e)
    on all convergent b, together with convergence of every right-hand term.
usage: python3 minors.py   (needs spans.json)  -> minors.json
"""
import itertools
import json
import os
import sys
import time
from fractions import Fraction as F

import networkx as nx
from networkx.algorithms import isomorphism

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import spans as S   # noqa: E402
import gutil        # noqa: E402
import per5         # noqa: E402


def nxg(E):
    G = nx.Graph()
    G.add_edges_from(E)
    return G


def contract(E, C):
    """simple graph G/C (C: edge indices), loops and parallel copies removed"""
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            x = parent[x]
        return x
    for i in C:
        a, b = find(E[i][0]), find(E[i][1])
        if a != b:
            parent[a] = b
    out = set()
    for u, v in E:
        a, b = find(u), find(v)
        if a != b:
            out.add(frozenset((a, b)))
    return [tuple(sorted(e)) for e in out]


def is_minor(Ep, E):
    Vp = len({x for e in Ep for x in e})
    V = len({x for e in E for x in e})
    if len(Ep) >= len(E) or Vp > V or S.loops(Ep) > S.loops(E):
        return False
    H = nxg(Ep)
    for k in range(0, V - Vp + 1):
        for C in itertools.combinations(range(len(E)), k):
            if gutil.cycle_rank([E[i] for i in C]):
                continue
            G = nxg(contract(E, C))
            if G.number_of_nodes() < Vp or G.number_of_edges() < len(Ep):
                continue
            if isomorphism.GraphMatcher(G, H).subgraph_is_monomorphic():
                return True
    return False


def load_spans():
    raw = json.load(open(os.path.join(HERE, 'spans.json')))
    out = {}
    for key, rec in raw.items():
        name, q = key.split('|')
        sp = S.Span()
        for r in rec['rref']:
            sp.add({k: F(x) for k, x in r.items()})
        out[(name, int(q))] = (sp, rec)
    return out


def part_ab():
    spans = load_spans()
    names = sorted({n for n, _ in spans})
    rel = []
    for a in names:
        for b in names:
            if a != b and is_minor(S.GRAPHS[a], S.GRAPHS[b]):
                rel.append((a, b))
    res = []
    for small, big in rel:
        k = len(S.GRAPHS[big]) - len(S.GRAPHS[small])
        qs_small = sorted(q for n, q in spans if n == small and spans[(n, q)][0].rank)
        qs_big = sorted(q for n, q in spans if n == big)
        complete_big = {q: spans[(big, q)][1].get('complete') is not False for q in qs_big}
        for qp in qs_small:
            vs = spans[(small, qp)][0]
            first = None
            for q in qs_big:
                bs = spans[(big, q)][0]
                if all(bs.contains(r) for r in vs.rref()):
                    first = q
                    break
            res.append({'minor': small, 'graph': big, 'edge_difference': k, 'q_minor': qp,
                        'first_available_q_containing': first, 'theorem_level': qp + k,
                        'available_q': qs_big, 'big_tables_complete': all(complete_big.values())})
        # stable spans: largest available levels
        vs = spans[(small, max(qs_small))][0]
        bs = spans[(big, max(qs_big))][0]
        res.append({'minor': small, 'graph': big, 'stable_check': True,
                    'q_minor': max(qs_small), 'q_graph': max(qs_big),
                    'contained': all(bs.contains(r) for r in vs.rref()),
                    'big_tables_complete': all(complete_big.values())})
    return rel, res


def multigraph_minors(E, i):
    con = [e for j, e in enumerate(E) if j != i]
    u, v = E[i]
    con = [tuple(u if x == v else x for x in e) for e in con]   # G/e: v merged into u
    dele = [e for j, e in enumerate(E) if j != i]
    return con, dele


def part_c(G, q, edges_to_test):
    E = list(S.GRAPHS[G])
    N = len(E)
    trees = gutil.spanning_trees(tuple(E))
    cots = gutil.cotrees(tuple(E))
    out = []
    for i in edges_to_test:
        con, dele = multigraph_minors(E, i)
        for kind, Em in (('contraction', con), ('deletion', dele)):
            hm = S.loops(Em)
            n_ok = n_bad = n_conv_fail = 0
            seen = set()
            for b in gutil.compositions(hm * (q - 1), N - 1, 1, q - 2):
                if not gutil.convergent(tuple(Em), b, q - 1):
                    continue
                lhs = per5.value(Em, list(b), q - 1)
                if lhs is None:
                    continue
                full = list(b[:i]) + [0] + list(b[i:])      # b on G with b_e = 0
                rhs = {}
                terms = []
                if kind == 'contraction':
                    for C in cots:
                        if i in C:
                            terms.append([full[j] + (1 if j in C else 0) for j in range(N)])
                else:
                    for T in trees:
                        if i in T:
                            a = [full[j] + (0 if j in T else 1) for j in range(N)]
                            a[i] = q - 1
                            terms.append(a)
                ok_conv = True
                for a in terms:
                    if not gutil.convergent(tuple(E), tuple(a), q):
                        ok_conv = False
                        break
                    v = per5.value(E, a, q)
                    if v is None:
                        ok_conv = False
                        break
                    rhs = per5.vadd(rhs, v)
                if not ok_conv:
                    n_conv_fail += 1
                    continue
                rhs = per5.vscale(rhs, F(q - 1))
                if rhs == lhs:
                    n_ok += 1
                else:
                    n_bad += 1
            out.append({'graph': G, 'q': q, 'edge': i, 'edge_uv': E[i], 'kind': kind,
                        'checked': n_ok, 'mismatch': n_bad, 'rhs_divergent_or_missing': n_conv_fail})
            print(out[-1], flush=True)
    return out


def main():
    t = time.time()
    rel, res = part_ab()
    print('minor pairs:', len(rel), '%.1fs' % (time.time() - t), flush=True)
    for r in res:
        print(r, flush=True)
    cres = []
    # edge orbits: prism (triangle edge 0, rung 6), K33 (0), K5 (0), K33+e (extra edge 0, edge 1, edge 7), Z5 (all)
    cres += part_c('prism', 4, [0, 6])
    cres += part_c('prism', 5, [0, 6])
    cres += part_c('K33', 5, [0])
    cres += part_c('K5', 5, [0])
    cres += part_c('K33+e', 4, [0, 1, 7])
    cres += part_c('Z5', 4, list(range(10)))
    json.dump({'minor_relation': rel, 'span_checks': res, 'identity_checks': cres},
              open(os.path.join(HERE, 'minors.json'), 'w'), indent=1)
    print('total %.1fs' % (time.time() - t))


if __name__ == '__main__':
    main()
