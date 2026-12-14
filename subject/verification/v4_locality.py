"""s06_locality: Lemma sourced Gaussian elimination (eq:elimination), exact; Proposition dressed edge (eq:dressed),
numerical.
Elimination: random graphs (multi-edges allowed), random rational t, random splits o | R', random lambda (H comps),
kappa (T comps); every identity of eq:elimination compared exactly (Fractions), Kirchhoff y from the full solve.
Dressed edge: both sides integrated numerically and independently (LHS on S with U_S, U_{S/pq} from own
spanning-tree enumeration of S and of S with p,q identified; RHS as the full projective integral over S-hat,
no analytic t_* integration)."""
import itertools
import math
import random
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vlib as L
import vperiod as VP

rng = random.Random(606)
ONLY = [a[5:] for a in sys.argv[1:] if a.startswith("only=")]
T0 = time.time()


def log(*a):
    print(*a, flush=True)


def random_graph(nv, N):
    edges = [(rng.randrange(v), v) for v in range(1, nv)]
    while len(edges) < N:
        a, b = rng.sample(range(nv), 2)
        edges.append((a, b))
    edges = [(a, b) if rng.random() < .5 else (b, a) for a, b in edges]
    rng.shuffle(edges)
    return L.Graph(nv, edges, root=rng.randrange(nv))


def sub(A, rows, cols):
    return [[A[r][c] for c in cols] for r in rows]


def elimination():
    log("== Lemma sourced Gaussian elimination (exact)")
    stats = dict(cases=0, det=0, trace=0, y=0, lamprime_is_reduced=0)
    for trial in range(300):
        nv = rng.randint(3, 9)
        N = rng.randint(nv - 1, nv + 6)
        G = random_graph(nv, N)
        H, T = rng.randint(1, 3), rng.randint(1, 2)
        V1 = nv - 1
        t = [Fr(rng.randint(1, 30), rng.randint(1, 7)) for _ in range(N)]
        B = G.incidence()
        Lam = [[sum(B[e][a] * B[e][b] / t[e] for e in range(N)) for b in range(V1)] for a in range(V1)]
        lam = [[Fr(rng.randint(-9, 9)) for _ in range(H)] for _ in range(V1)]
        kap = [[Fr(rng.randint(-9, 9)) for _ in range(T)] for _ in range(V1)]
        k = rng.randint(1, V1 - 1) if V1 > 1 else 1
        circ = sorted(rng.sample(range(V1), k))
        Rp = [j for j in range(V1) if j not in circ]
        Loo, LoR, LRo, LRR = sub(Lam, circ, circ), sub(Lam, circ, Rp), sub(Lam, Rp, circ), sub(Lam, Rp, Rp)
        Looi = L.inv(Loo)
        E = [[-x for x in row] for row in L.matmul(Looi, LoR)] if Rp else [[] for _ in circ]
        Lp = [[LRR[i][j] - L.matmul(L.matmul(LRo, Looi), LoR)[i][j] for j in range(len(Rp))] for i in range(len(Rp))]
        lo, lR = sub(lam, circ, range(H)), sub(lam, Rp, range(H))
        ko, kR = sub(kap, circ, range(T)), sub(kap, Rp, range(T))
        Et = L.transpose(E) if Rp else []
        lp = [[lR[i][a] + sum(Et[i][j] * lo[j][a] for j in range(len(circ))) for a in range(H)] for i in range(len(Rp))]
        kp = [[kR[i][a] + sum(Et[i][j] * ko[j][a] for j in range(len(circ))) for a in range(T)] for i in range(len(Rp))]
        # identities
        ok_det = L.det(Lam) == L.det(Loo) * (L.det(Lp) if Rp else 1)
        Li = L.inv(Lam)

        def trq(K, Minv):
            return sum(K[a][m] * Minv[a][b] * K[b][m] for m in range(len(K[0])) for a in range(len(K)) for b in range(len(K)))
        lhs = trq(kap, Li)
        rhs = trq(ko, Looi) + (trq(kp, L.inv(Lp)) if Rp else 0)
        ok_tr = lhs == rhs
        # currents
        y_full = [[sum(B[e][a] * sum(Li[a][b] * lam[b][i] for b in range(V1)) for a in range(V1)) / t[e] for i in range(H)] for e in range(N)]
        tB = [[B[e][a] / t[e] for a in range(V1)] for e in range(N)]
        tBR, tBo = [[row[j] for j in Rp] for row in tB], [[row[j] for j in circ] for row in tB]
        y_el = []
        Lpi = L.inv(Lp) if Rp else []
        for e in range(N):
            ye = []
            for i in range(H):
                val = 0
                if Rp:
                    coef = [tBR[e][jj] + sum(tBo[e][c] * E[c][jj] for c in range(len(circ))) for jj in range(len(Rp))]
                    phi_p = [sum(Lpi[a][b] * lp[b][i] for b in range(len(Rp))) for a in range(len(Rp))]
                    val += sum(coef[a] * phi_p[a] for a in range(len(Rp)))
                phi_o = [sum(Looi[a][b] * lo[b][i] for b in range(len(circ))) for a in range(len(circ))]
                val += sum(tBo[e][a] * phi_o[a] for a in range(len(circ)))
                ye.append(val)
            y_el.append(ye)
        ok_y = y_el == y_full
        stats["cases"] += 1
        stats["det"] += ok_det
        stats["trace"] += ok_tr
        stats["y"] += ok_y
    log(f"{stats['cases']} random instances (|V|=3..9, multi-edges, H=1..3, T=1..2): det identity {stats['det']}, "
        f"trace identity {stats['trace']}, current formula {stats['y']}")
    # negative control: wrong sign in E
    log("control: same identities with lambda' = lambda_R - E^T lambda_o (sign flipped) fail generically -> checked below")
    bad = 0
    for trial in range(50):
        nv = rng.randint(4, 8)
        G = random_graph(nv, nv + 3)
        V1, N = nv - 1, G.N
        t = [Fr(rng.randint(1, 30), rng.randint(1, 7)) for _ in range(N)]
        B = G.incidence()
        Lam = [[sum(B[e][a] * B[e][b] / t[e] for e in range(N)) for b in range(V1)] for a in range(V1)]
        kap = [[Fr(rng.randint(-9, 9))] for _ in range(V1)]
        circ = sorted(rng.sample(range(V1), rng.randint(1, V1 - 1)))
        Rp = [j for j in range(V1) if j not in circ]
        Looi = L.inv(sub(Lam, circ, circ))
        E = [[-x for x in row] for row in L.matmul(Looi, sub(Lam, circ, Rp))]
        Lp = [[sub(Lam, Rp, Rp)[i][j] - L.matmul(L.matmul(sub(Lam, Rp, circ), Looi), sub(Lam, circ, Rp))[i][j]
               for j in range(len(Rp))] for i in range(len(Rp))]
        kp = [[kap[Rp[i]][0] - sum(E[j][i] * kap[circ[j]][0] for j in range(len(circ)))] for i in range(len(Rp))]
        lhs = sum(kap[a][0] * L.inv(Lam)[a][b] * kap[b][0] for a in range(V1) for b in range(V1))
        ko = [kap[c] for c in circ]
        rhs = sum(ko[a][0] * Looi[a][b] * ko[b][0] for a in range(len(circ)) for b in range(len(circ))) + \
            sum(kp[a][0] * L.inv(Lp)[a][b] * kp[b][0] for a in range(len(Rp)) for b in range(len(Rp)))
        bad += (lhs != rhs)
    log(f"control: flipped-sign kappa' breaks the trace identity in {bad}/50 instances")


def contract(G, p, q):
    """S/pq: identify q with p."""
    edges = []
    for a, b in G.edges:
        a2 = p if a == q else a
        b2 = p if b == q else b
        edges.append((a2, b2))
    lab = {}
    for v in range(G.nv):
        if v == q:
            continue
        lab[v] = len(lab)
    return L.Graph(G.nv - 1, [(lab[a], lab[b]) for a, b in edges])


def dressed_edge():
    log("== Proposition dressed edge: int t^(alpha-1) U_S^-A U_{S/pq}^-B = Gamma(A+B)/(Gamma(A)Gamma(B)) I_{A+B}(S-hat; alpha, A)")
    cases = [
        ("S = path p-v-q", L.Graph(3, [(0, 1), (1, 2)]), 0, 2),
        ("S = two parallel edges p,q", L.Graph(2, [(0, 1), (0, 1)]), 0, 1),
        ("S = triangle, p,q adjacent", L.Graph(3, [(0, 1), (1, 2), (0, 2)]), 0, 1),
        ("S = square, p,q opposite", L.Graph(4, [(0, 1), (1, 2), (2, 3), (3, 0)]), 0, 2),
        ("S = square, p,q adjacent", L.Graph(4, [(0, 1), (1, 2), (2, 3), (3, 0)]), 0, 1),
    ]
    for name, S, p, q in cases:
        Spq = contract(S, p, q)
        Shat = L.Graph(S.nv, S.edges + [(p, q)])
        N = S.N
        monS = S.kirchhoff_monomials()
        monQ = Spq.kirchhoff_monomials()
        monH = Shat.kirchhoff_monomials()
        # polynomial identity U_hat = t_* U_S + U_{S/pq} at random points
        ok_poly = True
        for _ in range(5):
            tt = [Fr(rng.randint(1, 50), rng.randint(1, 9)) for _ in range(N + 1)]
            ok_poly &= L.U_from_monomials(monH, tt) == tt[N] * L.U_from_monomials(monS, tt) + L.U_from_monomials(monQ, tt)
        nhat = Shat.n
        for (A, B) in ((0.7, 1.6), (1.0, 1.0), (1.3, 0.45)):
            if ONLY and f"{name}|{A},{B}" not in ONLY and name not in ONLY:
                continue
            # random alpha on S with sum = nhat (A+B) - A and convergent on S-hat
            target = nhat * (A + B) - A
            best = None
            for attempt in range(3000):
                raw = [rng.uniform(0.2, 1.0) for _ in range(N)]
                al = [x * target / sum(raw) for x in raw]
                mar = VP.convergence_margin(Shat.edges, Shat.nv, al + [A], A + B)
                if best is None or mar > best[0]:
                    best = (mar, al)
                if mar > 0.35:
                    break
            mar, al = best
            # truncation |s| <= 38/margin (decay e^{-margin |s|})
            vmax = math.asinh(2 / math.pi * 38 / mar)
            t1 = time.time()
            hdim = {1: 0.04, 2: 0.04, 3: 0.035, 4: 0.055}
            hL = hdim.get(N - 1, 0.08)       # LHS is (N-1)-dimensional
            hR = hdim.get(N, 0.08)           # RHS is N-dimensional
            lhs = VP.dexp(N, al, [(monS, A), (monQ, B)], h=hL, vmax=vmax)
            rhs_I = VP.dexp(N + 1, al + [A], [(monH, A + B)], h=hR, vmax=vmax)
            rhs = math.gamma(A + B) / (math.gamma(A) * math.gamma(B)) * rhs_I
            extra = ""
            if name.startswith("S = path"):
                extra = f"; closed form Gamma(a1)Gamma(a2)/Gamma(B) = {math.gamma(al[0])*math.gamma(al[1])/math.gamma(B):.12g}"
            if name.startswith("S = two parallel"):
                a1 = al[0]
                extra = f"; closed form B(a1-B, A-a1+B) = {math.gamma(a1-B)*math.gamma(A-a1+B)/math.gamma(A):.12g}"
            log(f"{name} (|S|={N}, n(S^)={nhat}) A={A} B={B} alpha={[round(x, 4) for x in al]} margin {mar:.2f} vmax {vmax:.2f}: "
                f"LHS {lhs:.12g} RHS {rhs:.12g} rel {abs(lhs/rhs-1):.1e}{extra}; U-identity {ok_poly}; h {hL}/{hR}; {time.time()-t1:.1f}s")


if __name__ == "__main__":
    if not ONLY or "elimination" in ONLY:
        elimination()
    if not ONLY or any(o != "elimination" for o in ONLY):
        dressed_edge()
    log(f"total {time.time()-T0:.1f}s")
