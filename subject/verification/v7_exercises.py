"""s90 Exercise 1 (eq:ex-polygon), Exercise 2 (eq:ex-theta); side check of Prop basic (eq:horizontal, eq:scaling,
eq:degree) which underlies eq:count.
Method: own kernel form (vlib.kernel_form, exact rationals) at random points; density identified exactly
(D (sum t)^{H+1} constant, D U^{3/2} constant); numerical projective integral (mpmath 2D, numpy DE 3D/4D/5D)
of the density produced by the generic code."""
import math
import random
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vlib as L
import vnum as VN
import numpy as np

rng = random.Random(7)
T0 = time.time()


def log(*a):
    print(*a, flush=True)


def polygon(H):
    edges = [(k, k + 1) for k in range(H)] + [(H, 0)]
    return L.Graph(H + 1, edges, root=H)


def exercise1():
    log("== Exercise 1: K_{C_{H+1}}(lambda;0) = (-1)^H det(lambda_0..lambda_{H-1}) / H!")
    for H in range(2, 7):
        G = polygon(H)
        C = G.cycle_matrix()
        dBC = L.det_int(L.transpose(G.incidence()) + C)
        ok = True
        consts = set()
        for trial in range(4):
            lam = [[Fr(rng.randint(-9, 9)) for _ in range(H)] for _ in range(H)]   # lam[v][i], v = 0..H-1
            detl = L.det([[lam[v][i] for v in range(H)] for i in range(H)])
            t = [Fr(rng.randint(1, 20), rng.randint(1, 7)) for _ in range(H + 1)]
            W, net = L.kernel_form(G, t, H, 0, lam=lam)
            DW = L.density_from_top(W, t, G.N)
            D = DW / net["U"] ** H
            c = D * sum(t) ** (H + 1)
            consts.add(c == (-1) ** H * detl)
            ok = ok and c == (-1) ** H * detl
        line = f"H={H}: C={C} det(B^T;C)={dBC}; D(t)(sum t)^(H+1) == (-1)^H det(lambda) at 4 random points: {ok}"
        # numerical integral of the generic density (fixed lambda)
        lam = [[Fr(rng.randint(-5, 5)) for _ in range(H)] for _ in range(H)]
        detl = L.det([[lam[v][i] for v in range(H)] for i in range(H)])
        target = (-1) ** H * float(detl) / math.factorial(H)
        if H == 2:
            mp.mp.dps = 15

            def f(a, b):
                t = [mp.mpf(a), mp.mpf(b), mp.mpf(1)]
                W, net = L.kernel_form(G, t, H, 0, lam=[[mp.mpf(float(x)) for x in row] for row in lam])
                return L.density_from_top(W, t, G.N, check=False) / net["U"] ** H
            val = mp.quad(f, [0, 1, mp.inf], [0, 1, mp.inf])
            line += f"; mpmath 2D integral of generic density {mp.nstr(val, 14)} vs {mp.nstr(target, 14)}"
        elif H <= 4:
            net = VN.NetNP(G)
            lamf = np.array([[float(x) for x in row] for row in lam])
            val = VN.projective(lambda T: net.density(T, H, 0, lam=lamf), G.N, h=0.1 if H == 3 else 0.13, vmax=4.0)
            line += f"; numpy DE {H}D integral of vectorized density {val:.12g} vs {target:.12g} (rel {abs(val/target-1):.1e})"
        log(line)


def theta():
    return L.Graph(2, [(0, 1), (0, 1), (0, 1)], root=1)


def exercise2():
    log("== Exercise 2: theta, (H,T)=(0,1): rho_2 = 1/2 U^{-3/2} iota_E vol, K = pi")
    G = theta()
    C = G.cycle_matrix()
    Ctext = [[1, -1, 0], [0, 1, -1]]
    B = G.incidence()
    log(f"own cycle basis C={C}, det(B^T;C)={L.det_int(L.transpose(B) + C)}; text C={Ctext}, det={L.det_int(L.transpose(B) + Ctext)}")
    for CC, name in ((C, "own C"), (Ctext, "text C")):
        res = []
        for trial in range(5):
            t = [Fr(rng.randint(1, 30), rng.randint(1, 9)) for _ in range(3)]
            W, net = L.kernel_form(G, t, 0, 1, C=CC)
            DW = L.density_from_top(W, t, 3)
            # Omega = i^{nT} U^{-H-T/2} W = (-1) U^{-1/2} W  -> D U^{3/2} = -U * DW
            res.append(-net["U"] * DW)
        log(f"{name}: D(t) U^(3/2) at 5 random points = {set(res)} (text 1/2)")
    mp.mp.dps = 20

    def f(a, b):
        t = [mp.mpf(a), mp.mpf(b), mp.mpf(1)]
        W, net = L.kernel_form(G, t, 0, 1)
        return -L.density_from_top(W, t, 3, check=False) / mp.sqrt(net["U"])
    val = mp.quad(f, [0, 1, mp.inf], [0, 1, mp.inf])
    log(f"mpmath 2D integral of generic density over RP^2_>0: {mp.nstr(val, 18)}; pi = {mp.nstr(mp.pi, 18)}; diff {mp.nstr(val - mp.pi, 3)}")


def random_graph(n, N):
    """simple graph: Hamiltonian cycle on N-n+1 vertices plus chords, random root."""
    nv = N - n + 1
    perm = list(range(nv))
    rng.shuffle(perm)
    edges = [(perm[i], perm[(i + 1) % nv]) for i in range(nv)]
    pairs = {frozenset(e) for e in edges}
    while len(edges) < N:
        a, b = rng.sample(range(nv), 2)
        if frozenset((a, b)) in pairs:
            continue
        pairs.add(frozenset((a, b)))
        edges.append((a, b))
    rng.shuffle(edges)
    return L.Graph(nv, edges, root=rng.randrange(nv))


def basic_form():
    log("== Prop basic (input of eq:count): iota_E W = 0, deg = n(H+T), pullback under t->ct (exact)")
    tested = good = 0
    for (n, N, H, T, kap) in [(2, 5, 1, 1, True), (2, 6, 1, 1, True), (2, 6, 1, 1, False), (2, 7, 2, 0, False),
                              (3, 7, 1, 0, False), (2, 7, 2, 1, True), (2, 7, 2, 1, False), (2, 8, 1, 2, True),
                              (4, 9, 1, 1, True), (4, 10, 1, 1, False), (3, 8, 2, 0, False), (2, 6, 0, 2, True),
                              (2, 7, 0, 2, False), (1, 4, 2, 1, True), (3, 9, 1, 1, True)]:
        for attempt in range(60):          # keep the first sample with W != 0 (non-vacuous check)
            G = random_graph(n, N)
            t = [Fr(rng.randint(1, 15), rng.randint(1, 5)) for _ in range(N)]
            lam = [[Fr(rng.randint(-5, 5)) for _ in range(H)] for _ in range(G.nv - 1)] if H else None
            kappa = [[Fr(rng.randint(-5, 5)) for _ in range(T)] for _ in range(G.nv - 1)] if (T and kap) else None
            W, net = L.kernel_form(G, t, H, T, lam=lam, kappa=kappa)
            if W:
                break
        iE = L.contract_E(W, t)
        degs = {bin(k).count("1") for k in W}
        c = Fr(rng.randint(2, 9), rng.randint(1, 5))
        ok_scale = None
        if kappa is None:
            W2, net2 = L.kernel_form(G, [c * x for x in t], H, T, lam=lam)
            # Omega = U^{-H-T/2} W ; pullback: coefficient(ct) c^{deg} U(ct)^{-H-T/2} = coefficient(t) U(t)^{-H-T/2}
            # U(ct) = c^n U(t): W(ct) c^{nD} = c^{n(H+T/2)} W(t)  -> squared to stay rational
            if (n * T) % 2 == 0:
                ok_scale = all(W2.get(k, 0) * c ** (n * (H + T)) == c ** (n * (2 * H + T) // 2) * W[k] for k in W) and set(W2) == set(W)
            else:
                ok_scale = all((W2.get(k, 0) * c ** (n * (H + T))) ** 2 == (c ** (n * (2 * H + T))) * W[k] ** 2 for k in W) and \
                    set(W2) == set(W)
        tested += 1
        g = (iE == {}) and (degs <= {n * (H + T)}) and (ok_scale in (None, True))
        good += g
        log(f"n={n} N={N} (H,T)=({H},{T}) kappa={'yes' if kappa else 'no'}: comps {len(W)}, degrees {degs}, "
            f"iota_E W = 0: {iE == {}}, scaling: {ok_scale}")
    log(f"basic-form checks passed {good}/{tested}")


if __name__ == "__main__":
    exercise1()
    exercise2()
    basic_form()
    log(f"total {time.time()-T0:.1f}s")
