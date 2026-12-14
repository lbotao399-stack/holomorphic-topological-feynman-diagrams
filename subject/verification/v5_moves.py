"""s07_moves: Theorem planar duality (eq:duality), numerical. (Prop tight chain move eq:chain: see v1_counting.py.)
Method: dual graph built from a planar embedding (networkx check_planarity, faces by traversal), own Kirchhoff
polynomials of G and G* from spanning-tree enumeration; both sides integrated numerically (numpy DE in log
coordinates; mpmath tanh-sinh for 2D); non-integer q and random convergent alpha."""
import math
import random
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import networkx as nx

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vlib as L
import vperiod as VP

rng = random.Random(77)
ONLY = [a[5:] for a in sys.argv[1:] if a.startswith("only=")]
T0 = time.time()


def log(*a):
    print(*a, flush=True)


def planar_dual(nv, edges):
    G = nx.Graph()
    G.add_nodes_from(range(nv))
    G.add_edges_from(edges)
    ok, emb = nx.check_planarity(G)
    assert ok
    face_of = {}
    nf = 0
    for u, v in emb.edges():
        if (u, v) in face_of:
            continue
        nodes = emb.traverse_face(u, v)
        for i in range(len(nodes)):
            face_of[(nodes[i], nodes[(i + 1) % len(nodes)])] = nf
        nf += 1
    dual = [(face_of[(u, v)], face_of[(v, u)]) for (u, v) in edges]
    return nf, dual


def main():
    log("== Theorem planar duality: I_q(G*; alpha) = I_q(G; q - alpha o pi)")
    cases = [("C3", 3, [(0, 1), (1, 2), (2, 0)]),
             ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
             ("K4-e", 4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]),
             ("C5", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)])]
    for name, nv, edges in cases:
        nf, dual = planar_dual(nv, edges)
        G, Gs = L.Graph(nv, edges), L.Graph(nf, dual)
        N = G.N
        trees = {frozenset(T) for T in G.spanning_trees()}
        trees_s = {frozenset(T) for T in Gs.spanning_trees()}
        comp_ok = trees_s == {frozenset(range(N)) - T for T in trees}
        monG, monS = G.kirchhoff_monomials(), Gs.kirchhoff_monomials()
        poly_ok = True
        for _ in range(4):
            tt = [Fr(rng.randint(1, 40), rng.randint(1, 9)) for _ in range(N)]
            prod = 1
            for x in tt:
                prod *= x
            poly_ok &= L.U_from_monomials(monS, tt) == prod * L.U_from_monomials(monG, [1 / x for x in tt])
        log(f"{name}: dual has {nf} vertices, edges {dual}; h(G)={G.n}, h(G*)={Gs.n}; "
            f"trees(G*) = complements of trees(G): {comp_ok}; U_G*(t) = prod t * U_G(1/t): {poly_ok}")
        chosen = {}
        for q in (1.7, 2.0, 2.45):
            target = q * Gs.n
            if ONLY and f"{name}|{q}" not in ONLY and name not in ONLY:
                # keep the random stream identical: draw the same alpha candidates
                pass
            best = None
            for attempt in range(4000):
                raw = [rng.uniform(0.2, 1.0) for _ in range(N)]
                al = [x * target / sum(raw) for x in raw]
                be = [q - a for a in al]
                m1 = VP.convergence_margin(Gs.edges, Gs.nv, al, q)
                m2 = VP.convergence_margin(G.edges, G.nv, be, q)
                if min(be) > 0 and (best is None or min(m1, m2) > best[0]):
                    best = (min(m1, m2), al, be, m1, m2)
                if best and best[0] > 0.45:
                    break
            _, al, be, m1, m2 = best
            chosen[q] = (al, be, m1, m2)
            if ONLY and f"{name}|{q}" not in ONLY and name not in ONLY:
                continue
            vmax = math.asinh(2 / math.pi * 38 / min(m1, m2))
            t1 = time.time()
            h = {3: 0.05, 4: 0.045}.get(N, 0.08)
            # independent quadratures: different step sizes (h, 0.8h) and offsets, so that aliasing errors are uncorrelated
            lhs = VP.dexp(N, al, [(monS, q)], h=h, vmax=vmax, shift=0.37)
            rhs = VP.dexp(N, be, [(monG, q)], h=0.8 * h, vmax=vmax, shift=0.71)
            extra = ""
            if N == 3 and q == 1.7:
                lm = VP.mpq(N, al, [(monS, q)], dps=20)
                rm = VP.mpq(N, be, [(monG, q)], dps=20)
                extra = f"; mpmath LHS {mp.nstr(lm, 15)} RHS {mp.nstr(rm, 15)}"
            log(f"   q={q} alpha={[round(a, 4) for a in al]} (margins {m1:.2f}, {m2:.2f}; vmax {vmax:.2f}): I_q(G*;alpha) {lhs:.12g}, "
                f"I_q(G;q-alpha) {rhs:.12g}, rel {abs(lhs/rhs-1):.1e} (h {h}/{0.8*h:.3f}){extra}; {time.time()-t1:.1f}s")
        # controls at q = 2.0 with the alpha of the q = 2.0 test:
        #   (i) wrong bijection (alpha cyclically shifted by one edge; an automorphism for cycles, hence equal there),
        #   (ii) RHS exponent perturbed by +-0.15 on edges 0, 1
        if ONLY and f"{name}|control" not in ONLY and name not in ONLY:
            continue
        q = 2.0
        al, be, m1, m2 = chosen[q]
        hc = 0.14 if N > 3 else 0.06
        right = VP.dexp(N, al, [(monS, q)], h=hc, vmax=math.asinh(2 / math.pi * 38 / m1), shift=0.37)
        out = []
        for lab, bw in (("cyclic shift", [q - a for a in al[1:] + al[:1]]),
                        ("perturbed", [b + (0.15 if e == 0 else -0.15 if e == 1 else 0.0) for e, b in enumerate(be)])):
            mw = VP.convergence_margin(G.edges, G.nv, bw, q)
            if min(bw) > 0 and mw > 0:
                wv = VP.dexp(N, bw, [(monG, q)], h=hc, vmax=math.asinh(2 / math.pi * 38 / mw), shift=0.71)
                out.append(f"{lab} {wv:.10g}")
            else:
                out.append(f"{lab} divergent")
        log(f"   control q={q} (h {hc}): I_q(G*;alpha) = {right:.10g}; I_q(G; .) with {'; '.join(out)}")


if __name__ == "__main__":
    main()
    log(f"total {time.time()-T0:.1f}s")
