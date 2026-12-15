"""nd_hbar4: graph classes of the QME at hbar^3 and hbar^4, (H,T) = (4,1), with selection rules and counts.

Weights (U(4)): hbar ~ det; I_k cochain arity 3+2k, momentum multidegree (k,k,k,k); anomaly at hbar^k arity 4+2k.
Tight n-loop graph: N = 5n+1 edges, |V| = 4n+2; externals E = sum_v (val_v - intval_v).
Selection: S4 (T = 1, odd n: rho_odd = 0); bridge or cut-vertex block structure: M block diagonal, rho_2 = 0 (n = 2);
bridge: Omega_Gamma has no dt_bridge => D = 0; subgraph bound (convergence, thm:uv Step 5): connected S, l(S) >= 1:
|I_S| >= 5 l(S) + 1.
(A) n = 2 decorated thetas (vertex types I_0 val 3, J_1 val 5, I_2 val 7; junction intval 3, bivalent intval 2).
(B) n = 4 pure I_0: cubic loopless bridgeless multigraph skeletons on 6 vertices, 12 bivalent vertices on 9 chains.
(C) pilot: pointwise htk density at one rational point for a four-loop graph (cost per point).
"""
import itertools
import math
import sys
import time
from collections import Counter
import numpy as np

LOG = open(__file__.replace('.py', '.log'), 'w')
T0 = time.time()


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + '\n')
    LOG.flush()


D = 5
# ------------------------------------------------------------------------------------------- (A) two-loop thetas
SHAPES = [(1, 5, 5), (2, 4, 5), (3, 3, 5), (3, 4, 4)]


def theta_vertices(l):
    """vertex 0 = w, 1..8 interior along A, B, C, 9 = u; returns automorphism group as vertex permutations."""
    V = sum(l) - 1
    paths, nxt = [], 1
    for n_ in l:
        paths.append(list(range(nxt, nxt + n_ - 1)))
        nxt += n_ - 1
    auts = set()
    for pp in itertools.permutations(range(3)):
        if [l[i] for i in pp] != list(l):
            continue
        for flip in (False, True):
            perm = [None] * V
            perm[0], perm[V - 1] = (V - 1, 0) if flip else (0, V - 1)
            for k in range(3):
                src, dst = paths[k], paths[pp[k]]
                dst = dst[::-1] if flip else dst
                for a, b in zip(src, dst):
                    perm[a] = b
            auts.add(tuple(perm))
    return V, paths, sorted(auts)


log('## (A) n = 2 decorated thetas (shapes l_i + l_j >= 6, sum = 11)')
tot = Counter()
for l in SHAPES:
    V, paths, auts = theta_vertices(l)
    junc = {0, V - 1}
    orb1 = {min(tuple([p[v]]) for p in auts) for v in range(V)}
    orbJ = {}
    for v in range(V):
        key = min((p[v],) for p in auts)
        orbJ.setdefault(key, v)
    orbJJ = set()
    for v, w in itertools.combinations(range(V), 2):
        orbJJ.add(min(tuple(sorted((p[v], p[w]))) for p in auts))
    nJ = Counter('junction' if v in junc else 'bivalent' for v in orbJ.values())
    nJJ = Counter(sum(x in junc for x in pr) for pr in orbJJ)
    log('theta%s |Aut| = %d: one J_1 / one I_2: %d orbits (junction %d, bivalent %d);  two J_1: %d orbits '
        '(#junctions occupied 0/1/2: %d/%d/%d)' % (l, len(auts), len(orbJ), nJ['junction'], nJ['bivalent'], len(orbJJ),
                                                   nJJ[0], nJJ[1], nJJ[2]))
    tot['J'] += len(orbJ)
    tot['JJ'] += len(orbJJ)
log('totals: hbar^3 (one J_1): %d decorated thetas;  hbar^4: two J_1: %d, one I_2: %d' % (tot['J'], tot['JJ'], tot['J']))
log('leg types of J_1 = eps^{ijkl} T(A, d_iA, d_jA, d_kA, d_lA): junction internal legs {A,d,d} or {d,d,d}; bivalent {A,d} or {d,d};'
    ' each internal d_i = current insertion y^i_e (htk word), external d_i = p_i')
log('arity check: thetas 8 bivalent I_0 legs + 2 per J_1 + 4 per I_2: hbar^3 10, hbar^4 12;  trees {j,i_3}: 5+9-2 = 12, (1/2){i_2,i_2}: 7+7-2 = 12')

# ------------------------------------------------------------------------------------------- (B) four-loop pure CS
log('## (B) n = 4, pure I_0: N = 21, |V| = 18 (6 trivalent, 12 bivalent = 12 external legs)')
pairs = list(itertools.combinations(range(6), 2))


def connected(nv, edges):
    adj = {v: set() for v in range(nv)}
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    seen, st = {0}, [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                st.append(y)
    return len(seen) == nv


skels = []
seen_can = set()
for mult in itertools.product(range(3), repeat=len(pairs)):
    if sum(mult) != 9:
        continue
    deg = [0] * 6
    for (a, b), m in zip(pairs, mult):
        deg[a] += m
        deg[b] += m
    if deg != [3] * 6:
        continue
    edges = [p for p, m in zip(pairs, mult) for _ in range(m)]
    if not connected(6, edges):
        continue
    if any(not connected(6, edges[:i] + edges[i + 1:]) for i in range(9)):
        continue                                              # bridge
    can = min(tuple(sorted(tuple(sorted((s[a], s[b]))) for a, b in edges)) for s in itertools.permutations(range(6)))
    if can in seen_can:
        continue
    seen_can.add(can)
    skels.append(list(can))
log('skeletons (cubic, loopless, connected, bridgeless, 6 vertices): %d' % len(skels))


def edge_auts(edges):
    out = set()
    for s in itertools.permutations(range(6)):
        img = [tuple(sorted((s[a], s[b]))) for a, b in edges]
        if sorted(img) != sorted(edges):
            continue
        # all edge bijections e -> e' with img[e] = edges[e']
        slots = {}
        for j, e in enumerate(edges):
            slots.setdefault(e, []).append(j)
        choices = [slots[img[i]] for i in range(9)]
        def rec(i, used, cur):
            if i == 9:
                out.add(tuple(cur))
                return
            for j in choices[i]:
                if j not in used:
                    used.add(j)
                    cur.append(j)
                    rec(i + 1, used, cur)
                    cur.pop()
                    used.discard(j)
        rec(0, set(), [])
    return sorted(out)


def subsets_loops(edges):
    """for each nonempty edge subset S (bitmask) that is connected with l(S) >= 1: (mask, l(S))."""
    res = []
    for mask in range(1, 1 << 9):
        S = [edges[i] for i in range(9) if mask >> i & 1]
        vs = sorted({x for e in S for x in e})
        idx = {v: i for i, v in enumerate(vs)}
        if not connected(len(vs), [(idx[a], idx[b]) for a, b in S]):
            continue
        l = len(S) - len(vs) + 1
        if l >= 1:
            res.append((mask, l))
    return res


# compositions of 12 into 9 nonnegative parts via stars and bars
bars = np.array(list(itertools.combinations(range(20), 8)), dtype=np.int16)
ext = np.concatenate([np.full((len(bars), 1), -1, dtype=np.int16), bars, np.full((len(bars), 1), 20, dtype=np.int16)], axis=1)
comps = (np.diff(ext, axis=1) - 1).astype(np.int8)
assert comps.shape == (math.comb(20, 8), 9) and np.all(comps.sum(axis=1) == 12)
grand = 0
rows = []
for k, edges in enumerate(skels):
    auts = edge_auts(edges)
    sub = subsets_loops(edges)
    masks = np.array([[m >> i & 1 for i in range(9)] for m, l in sub], dtype=np.int16)     # (#S, 9)
    need = np.array([5 * l + 1 for m, l in sub], dtype=np.int16)
    full = (1 << 9) - 1
    sizes = masks.sum(axis=1)
    ok = np.zeros(len(comps), dtype=bool)
    for c0 in range(0, len(comps), 8192):
        blk = comps[c0:c0 + 8192].astype(np.int16) @ masks.T + sizes[None, :]                  # |I_S| per comp
        ok[c0:c0 + 8192] = np.all(blk >= need[None, :], axis=1)
    good = comps[ok]
    # orbits under edge automorphisms
    keys = None
    for pi in auts:
        img = good[:, list(pi)]
        enc = np.zeros(len(good), dtype=np.int64)
        for i in range(9):
            enc = enc * 13 + img[:, i]
        keys = enc if keys is None else np.minimum(keys, enc)
    uniq, counts = np.unique(keys, return_counts=True)
    norb = len(uniq)
    # |Aut Gamma| = |Aut_edge| / orbit size; sum 1/|Aut| = (#good)/|Aut_edge|
    import networkx as nx
    Gs = nx.MultiGraph()
    Gs.add_edges_from(edges)
    simple = nx.Graph(Gs)
    from htk.catalog import is_sp
    sp_ = is_sp(simple)
    mult = Counter(edges)
    name = 'K33' if (not sp_ and len(mult) == 9 and nx.is_bipartite(simple)) else ('prism' if (not sp_ and len(mult) == 9) else 'multi')
    rows.append((k, name, edges, len(auts), int(ok.sum()), norb, sp_))
    log('skeleton %d %-6s %s: |Aut_edge| = %d, sparse subdivisions %d (labelled), %d graphs up to iso, sum 1/|Aut| = %s, SP: %s, '
        'max multiplicity %d' % (k, name, edges, len(auts), int(ok.sum()), norb, '%d/%d' % (int(ok.sum()), len(auts)), sp_,
                                  max(mult.values())))
    grand += norb
log('total four-loop tight (4,1) graphs (12 bivalent external vertices): %d' % grand)

# ------------------------------------------------------------------------------------------- (C) pilot
from fractions import Fraction as Fr
import random
import htk
from htk import brute
rng = random.Random(7)
for k, name, edges, na, ng, norb, sp_ in rows:
    if name not in ('K33', 'prism'):
        continue
    # one sparse subdivision: first good composition in lexicographic order
    sub = subsets_loops(edges)
    for c in comps:
        ok = True
        for m, l in sub:
            if sum(1 + int(c[i]) for i in range(9) if m >> i & 1) < 5 * l + 1:
                ok = False
                break
        if ok:
            break
    nv = 6
    E = []
    for i, (a, b) in enumerate(edges):
        prev = a
        for j in range(int(c[i])):
            E.append((prev, nv))
            prev = nv
            nv += 1
        E.append((prev, b))
    perm = list(range(nv))
    G = htk.Graph(nv, [(min(a, b), max(a, b)) for a, b in E], name)
    t = [Fr(rng.randint(1, 9)) for _ in G.edges]
    lam = [[rng.randint(-3, 3) for _ in range(4)] for _ in range(nv - 1)]
    t1 = time.time()
    dens = brute.density(G, t, lam, T=1)
    dt = time.time() - t1
    log('pilot %s subdivision %s: N = %d, |V| = %d, loops = %d; brute.density (T=1, H=4) at one rational point: %.2f s, D = %s'
        % (name, list(map(int, c)), G.ne, G.nv, G.loops, dt, str(dens.coeff)[:60]))
# ------------------------------------------------------------------------------------------- (D) two-loop words
G2, _ = htk.theta(1, 5, 5)
lam2 = [[rng.randint(-3, 3) for _ in range(4)] for _ in range(G2.nv - 1)]
lam2[0] = [0] * 4
for powers in [None, {(1, 0): 1}, {(1, 0): 1, (2, 1): 1}, {(1, 0): 1, (2, 1): 1, (6, 2): 1, (7, 3): 1}]:
    t1 = time.time()
    Kw = htk.kernel_exact(G2, lam2, T=1, powers=powers, check=1)
    log('pilot theta(1,5,5) word %s: htk.kernel_exact (T=1, check=1) %.3f s, K = %s' % (powers, time.time() - t1, Kw))
log('# done in %.1f s' % (time.time() - T0))
