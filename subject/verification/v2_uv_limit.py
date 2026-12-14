"""s04_representation, Theorem UV limit (eq:uv) and Calculation calc:uv control (a).
Method: cutoff kernel computed literally from Definition def:boundary: sum over faces {t_e = eps} of the
coefficient of wedge_{f != e} dt_f of Omega^kappa * prod y^m, face orientation (-1)^e; Omega^kappa from
Definition def:kernel (Gaussian moment expanded by Wick with mean i psibar). Face integrals by a double-exponential
product rule in u_f = log(t_f/eps) (u = log(1+exp(pi/2 sinh v))); local kernel by the projective integral.
No use of the proof (no sector decomposition, no face formula eq:face)."""
import math
import random
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vlib as L
import vnum as VN

rng = random.Random(4)
T0 = time.time()


def log(*a):
    print(*a, flush=True)


def softplus_nodes(h, vmax):
    v = np.arange(-vmax, vmax + h / 2, h)
    s = np.pi / 2 * np.sinh(v)
    u = np.logaddexp(0.0, s)
    w = h / (1.0 + np.exp(-s)) * np.pi / 2 * np.cosh(v)
    return u, w


def tanh_nodes(h, vmax, a, b):
    return VN.de_interval(h, vmax, a, b)


def cutoff_kernel(net, H, eps, Lc, lam=None, kappa=None, ins=None, h=0.2, vmax=4.3):
    """K^{eps,L} = sum_e (-1)^e int_{[eps,L]^{N-1}} c_e(t)|_{t_e=eps} prod_{f!=e} dt_f."""
    N = net.N
    if Lc == math.inf:
        u, w = softplus_nodes(h, vmax)
    else:
        u, w = tanh_nodes(h, vmax, 0.0, math.log(Lc / eps))
    total = 0.0
    per_face = []
    for e in range(N):
        others = [f for f in range(N) if f != e]

        def g(X):
            T = np.empty((X.shape[0], N))
            T[:, e] = eps
            T[:, others] = eps * np.exp(X)
            c, _ = net.top_coeff(T, H, 1, lam=lam, kappa=kappa, ins=ins, drop=e)
            return (-1) ** e * c * np.prod(T[:, others], axis=1)
        val = VN.product_sum(g, [u] * (N - 1), [w] * (N - 1))
        per_face.append(val)
        total += val
    return total, per_face


def validate():
    log("== validation of the vectorized evaluator (vnum) against the exact form code (vlib), random points")
    K4e = L.Graph(4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], root=3)
    th = L.Graph(2, [(0, 1), (0, 1), (0, 1)], root=1)
    worst = 0.0
    for G, H in ((th, 0), (K4e, 1)):
        net = VN.NetNP(G)
        for trial in range(4):
            t = [Fr(rng.randint(1, 40), rng.randint(1, 9)) for _ in range(G.N)]
            lam = [[Fr(rng.randint(-5, 5)) for _ in range(H)] for _ in range(G.nv - 1)] if H else None
            kap = [[Fr(rng.randint(-5, 5))] for _ in range(G.nv - 1)]
            W, nt = L.kernel_form(G, t, H, 1, lam=lam, kappa=kap)
            T = np.array([[float(x) for x in t]])
            for e in range(G.N):
                full = (1 << G.N) - 1
                insf = 1.0
                ins = None
                if H:
                    ins = [(e, 0)]
                    insf = float(nt["y"][e][0])
                ex = -float(W.get(full ^ (1 << e), 0)) * math.exp(-float(nt["P"])) * float(nt["U"]) ** (-H - 0.5) * insf
                c, _ = net.top_coeff(T, H, 1, lam=np.array([[float(x) for x in r] for r in lam]) if H else None,
                                     kappa=np.array([[float(x) for x in r] for r in kap]), ins=ins, drop=e)
                worst = max(worst, abs(ex - c[0]) / (abs(ex) + 1e-300))
    log(f"max relative difference over theta (H=0) and K4-e (H=1), kappa != 0, insertion y_e: {worst:.1e}")


def theta_case():
    log("== (H,T)=(0,1), theta graph (3 edges 0->1, root 1); local kernel K = pi (Exercise 2)")
    G = L.Graph(2, [(0, 1), (0, 1), (0, 1)], root=1)
    net = VN.NetNP(G)
    Kloc = VN.projective(lambda T: net.density(T, 0, 1), 3, h=0.05, vmax=4.3)
    log(f"projective integral of own density: {Kloc:.13f}  (pi = {math.pi:.13f})")
    for kap in (0.0, 1.0, 3.0):
        for Lc in (math.inf, 10.0):
            rows = []
            for eps in (1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8):
                val, _ = cutoff_kernel(net, 0, eps, Lc, kappa=np.array([[kap]]), h=0.05, vmax=4.3)
                rows.append(f"eps={eps:g}: {val:.10f} (diff {val-math.pi:+.2e})")
            log(f"kappa_0={kap:g}, L={Lc:g}: " + "; ".join(rows))
    # independent cross-check of one value with mpmath on the exact-rational code path (mpf field)
    mp.mp.dps = 20
    kap, eps = 1, mp.mpf("0.01")

    def face(e):
        def f(a, b):
            t = [None] * 3
            t[e] = eps
            oth = [x for x in range(3) if x != e]
            t[oth[0]], t[oth[1]] = eps * mp.e ** a, eps * mp.e ** b
            W, nt = L.kernel_form(G, t, 0, 1, kappa=[[mp.mpf(kap)]])
            c = W.get(7 ^ (1 << e), 0)
            return (-1) ** e * (-c) * mp.e ** (-nt["P"]) / mp.sqrt(nt["U"]) * t[oth[0]] * t[oth[1]]
        return mp.quad(f, [0, 2, 6, 15, 40], [0, 2, 6, 15, 40])
    tot = sum(face(e) for e in range(3))
    val, _ = cutoff_kernel(net, 0, 0.01, math.inf, kappa=np.array([[1.0]]), h=0.05, vmax=4.3)
    log(f"cross-check kappa_0=1, eps=0.01, L=inf: mpmath (exact-form code, u<=40) {mp.nstr(tot, 12)}; numpy DE {val:.12f}")


def bigon_case():
    log("== Calculation calc:uv (a): bigon 0->1->0, (H,T)=(0,1), kappa_1=1, kappa_0=-1; the root is not stated in the text")
    mp.mp.dps = 30

    def K(root, eps, Lc):
        G = L.Graph(2, [(0, 1), (1, 0)], root=root)
        kap = [[mp.mpf(1)]] if root == 0 else [[mp.mpf(-1)]]     # value on the non-root vertex
        tot = 0
        for e in range(2):
            def f(x):
                t = [None, None]
                t[e] = eps
                t[1 - e] = x
                W, nt = L.kernel_form(G, t, 0, 1, kappa=kap)
                c = W.get(3 ^ (1 << e), 0)
                # Omega = i^{nT} e^{-P} U^{-1/2} W, n=1: i^-1 Omega coefficient = e^{-P} U^{-1/2} c
                return (-1) ** e * c * mp.e ** (-nt["P"]) / mp.sqrt(nt["U"])
            tot += mp.quad(f, [eps, Lc])
        return tot, G.cycle_matrix()
    closed = -4 * mp.e ** (-2) * mp.quad(lambda u: mp.e ** (u * u), [2 / mp.sqrt(16), mp.sqrt(1)])
    for root in (0, 1):
        v, C = K(root, mp.mpf(2), mp.mpf(14))
        log(f"root v*={root} (C={C}): i^-1 K^(2,14) = {mp.nstr(v, 20)}")
    log(f"text interval (-0.496769616816, -0.496769616815); text closed form -4e^-eps int e^(u^2) du = {mp.nstr(closed, 20)}")
    lim = [f"eps={e}: {mp.nstr(K(0, mp.mpf(e), mp.mpf(14))[0], 8)}" for e in ("1e-2", "1e-4", "1e-6", "1e-8")]
    log("root 0, n=1 (odd), limit 0 expected (Cor. vanishing): " + "; ".join(lim))


def k4e_case():
    log("== (H,T)=(1,1), K4-e: edges (0,1),(0,2),(1,2),(1,3),(2,3), root 3; lambda=(1,-2,3) on 0,1,2; kappa=(2,-1,1)")
    G = L.Graph(4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], root=3)
    net = VN.NetNP(G)
    lam = np.array([[1.0], [-2.0], [3.0]])
    kap = np.array([[2.0], [-1.0], [1.0]])
    sel = [a for a in sys.argv[1:] if a.startswith("ins=")]
    choices = {"ins=0": (None, "m=0"), "ins=y": ([(2, 0)], "m=y_{12}")}
    todo = [choices[s] for s in sel] if sel else list(choices.values())
    for ins, name in todo:
        t = time.time()
        k1 = VN.projective(lambda T: net.density(T, 1, 1, lam=lam, ins=ins), 5, h=0.15, vmax=4.3)
        k2 = VN.projective(lambda T: net.density(T, 1, 1, lam=lam, ins=ins), 5, h=0.12, vmax=4.3)
        rat = mp.identify(k2 / math.pi, tol=1e-7)
        log(f"{name}: local kernel K (projective, h=0.15 / 0.12): {k1:.10f} / {k2:.10f}; K/pi ~ {rat}; {time.time()-t:.0f}s")
        rows = []
        for kp, eps, Lc in ((None, 1.0, math.inf), (kap, 1e-1, math.inf), (kap, 1e-2, math.inf),
                            (kap, 1e-3, math.inf), (kap, 1e-4, math.inf), (kap, 1e-6, math.inf), (kap, 1e-4, 10.0)):
            t = time.time()
            val, faces = cutoff_kernel(net, 1, eps, Lc, lam=lam, kappa=kp, ins=ins, h=0.2, vmax=4.0)
            rows.append((kp is not None, eps, Lc, val))
            log(f"   {name} kappa={'on' if kp is not None else 'off'} eps={eps:g} L={Lc:g}: K^(eps,L) = {val:.8f}  "
                f"(diff to K {val-k2:+.2e}); {time.time()-t:.0f}s")


def k4e_job(args):
    """kloc=<ins>: local kernel at h=0.15,0.12,0.10; face=<ins>,<kap on|off>,<eps>,<L>,<h>: one cutoff kernel."""
    G = L.Graph(4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], root=3)
    net = VN.NetNP(G)
    lam = np.array([[1.0], [-2.0], [3.0]])
    kap = np.array([[2.0], [-1.0], [1.0]])
    insd = {"0": None, "y": [(2, 0)]}
    for a in args:
        if a.startswith("kloc="):
            ins = insd[a[5:]]
            for h in (0.15, 0.12, 0.10):
                t = time.time()
                k = VN.projective(lambda T: net.density(T, 1, 1, lam=lam, ins=ins), 5, h=h, vmax=4.3)
                log(f"K4-e (H,T)=(1,1) m={a[5:]}: local kernel (projective DE, h={h}) = {k:.10f}; K/pi = {k/math.pi:.9f}; {time.time()-t:.0f}s")
        if a.startswith("face="):
            i, ko, eps, Lc, h = a[5:].split(",")
            t = time.time()
            val, faces = cutoff_kernel(net, 1, float(eps), float(Lc), lam=lam, kappa=kap if ko == "on" else None,
                                       ins=insd[i], h=float(h), vmax=4.0)
            log(f"K4-e (H,T)=(1,1) m={i} kappa={ko} eps={eps} L={Lc} h={h}: K^(eps,L) = {val:.9f}; faces {[round(f, 6) for f in faces]}; {time.time()-t:.0f}s")


if __name__ == "__main__":
    jobs = [a for a in sys.argv[1:] if a.startswith("kloc=") or a.startswith("face=")]
    if jobs:
        k4e_job(jobs)
        sys.exit(0)
    which = [a for a in sys.argv[1:] if not a.startswith("ins=")] or ["validate", "theta", "bigon", "k4e"]
    if "validate" in which:
        validate()
    if "theta" in which:
        theta_case()
    if "bigon" in which:
        bigon_case()
    if "k4e" in which:
        k4e_case()
    log(f"total {time.time()-T0:.1f}s")
