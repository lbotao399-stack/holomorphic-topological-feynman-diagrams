"""s09 Theorem thm:bv (eq:bv), Definition def:bv-composite. Own kernels (v9lib.Kernel: sector Gauss-Legendre of the
density of def:kernel; T=1, n=4: exact-numerator density), own faces, quotients, lambda^A, signs.
Main: (H,T) = (1,0), (0,1) (D=1, |V|=3). Extension: (2,0) n=1 and (1,1) n=2 (D=2), where eps_A^{D+1} = eps_A matters.
K_{G/A}[K_A]: K_A(lambda^A) enters the G/A integral as a polynomial in y^{G/A}:
  |A|=1: K_A = prod_i (y^{A,i}_e)^{m_{e,i}}, y^A_e = B^A_{eu} lambda^A_u;  |V_A|=2, H=1: K_A = c_A (lambda^A_u)^{l(A)+|m_A|};
  |I\\A|=1: y^{G/A} fixed, K_A evaluated at the numerical lambda^A;  H=0: constants."""
import itertools
import math
import random
import sys
import time
from fractions import Fraction as Fr

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vlib as L  # noqa: E402
import v9lib as V  # noqa: E402

rng = random.Random(9005)
T0 = time.time()
MQ = {1: 1, 2: 40, 3: 24, 4: 16, 5: 12}
_cache = {}


def log(*a):
    print(*a, flush=True)


def psign(seq):
    inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
    return -1 if inv % 2 else 1


def connected(vs, es):
    par = {v: v for v in vs}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in es:
        par[f(a)] = f(b)
    return len({f(v) for v in vs}) == 1


def ell(es):
    vs = sorted({v for e in es for v in e})
    par = {v: v for v in vs}

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    c = len(vs)
    for a, b in es:
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
            c -= 1
    return len(es) - len(vs) + c


def is_composite(nv, edges, D):
    N = len(edges)
    n = N - nv + 1
    if N != D * n + 2 or nv != (D - 1) * n + 3 or not connected(range(nv), edges):
        return False
    for r in range(1, N):
        for S in itertools.combinations(range(N), r):
            if D * ell([edges[e] for e in S]) > r - 1:
                return False
    return True


def faces(nv, edges, D):
    N = len(edges)
    out = []
    for r in range(2, nv + 1):
        for VA in itertools.combinations(range(nv), r):
            A = [e for e, (a, b) in enumerate(edges) if a in VA and b in VA]
            if not A or len(A) == N or not connected(VA, [edges[e] for e in A]):
                continue
            l = len(A) - len(VA) + 1
            if len(A) == D * l + 1:
                out.append((list(VA), A, l))
    return out


def chi(nv, es):
    if len(es) - nv + 1 != 0:
        return 1
    B = L.Graph(nv, es).incidence()
    return 1 if L.det_int(L.transpose(B)) > 0 else -1


def kernel_value(nv, es, H, T, lam, ins=(), extra=()):
    N = len(es)
    n = N - nv + 1
    if T == 1 and n % 2:
        return 0.0
    if N == 1:
        a, b = es[0]
        s = 1 if a == 0 else -1            # B_{e,0}, vertex 0 non-root
        val = 1.0
        for (e, i) in ins:
            val *= s * float(lam[0][i])
        for a0, a, p in extra:
            val *= float(a0) ** p
        return val
    if H == 0 and T == 1 and n == 4:
        assert not ins and not extra
        key = ("exact", nv, tuple(es))
        if key not in _cache:
            with np.errstate(all="ignore"):       # spurious Accelerate matmul flags
                _cache[key] = V.integrate_exact_T1H0(nv, es, 12)
        return _cache[key]
    key = (nv, tuple(es), H, T, tuple(map(tuple, lam)) if lam else None, tuple(ins),
           tuple((a0, tuple(sorted(a.items())), p) for a0, a, p in extra))
    if key not in _cache:
        K = V.Kernel(nv, es, H, T, lam if H else [[] for _ in range(nv - 1)], ins=ins, extra=extra)
        _cache[key] = K.integrate(MQ[N])
    return _cache[key]


def terms(nv, edges, H, T, lam, mins):
    """lam: {v: tuple of H Fractions} for v != root; mins: {(e,i): power}. Returns list of (face, sign parts, value)."""
    D = H + T
    N = len(edges)
    n = N - nv + 1
    root = nv - 1
    Bg = L.Graph(nv, edges).incidence()          # columns: vertices 0..nv-2
    out = []
    for VA, A, l in faces(nv, edges, D):
        rA = max(VA)
        Vq = sorted((set(range(nv)) - set(VA)) | {rA})
        relA = {v: i for i, v in enumerate(VA)}
        relQ = {v: i for i, v in enumerate(Vq)}
        Iq = [e for e in range(N) if e not in A]
        esA = [(relA[edges[e][0]], relA[edges[e][1]]) for e in A]
        mq = lambda v: relQ[rA] if v in VA else relQ[v]
        esQ = [(mq(edges[e][0]), mq(edges[e][1])) for e in Iq]
        nvA, nvQ = len(VA), len(Vq)
        eps = psign(A + Iq)
        pi = psign([v for v in VA if v != rA] + [w for w in Vq if w != root])
        ch = chi(nvA, esA) * chi(nvQ, esQ)
        bs = (-1) ** (math.comb(H, 2) * l * (n - l))
        # lambda^{G/A}
        lamQ = []
        for w in Vq[:-1]:
            if w == rA:
                lamQ.append(tuple(sum((lam[v][i] for v in VA), Fr(0)) for i in range(H)))
            else:
                lamQ.append(tuple(lam[w]))
        insA = [(A.index(e), i) for (e, i), p in mins.items() if e in A for _ in range(p)]
        insQ = [(Iq.index(e), i) for (e, i), p in mins.items() if e not in A for _ in range(p)]
        mA = len(insA)
        if T == 1 and l % 2:
            val = 0.0
        elif H == 0:
            val = kernel_value(nvA, esA, 0, T, [[] for _ in range(nvA - 1)]) * kernel_value(nvQ, esQ, 0, T, [[] for _ in range(nvQ - 1)])
        elif len(Iq) == 1:
            # y^{G/A}_f fixed: B^Q_{f,0} y_f = lambda^Q_0
            sQ = 1 if esQ[0][0] == 0 else -1
            yQ = [sQ * lamQ[0][i] for i in range(H)]
            f = Iq[0]
            lamA = []
            for v in VA[:-1]:
                lamA.append(tuple(lam[v][i] - Bg[f][v] * yQ[i] for i in range(H)))
            KA = kernel_value(nvA, esA, H, T, lamA, ins=insA)
            val = KA * float(np.prod([float(yQ[i]) ** p for (e, i), p in mins.items() if e == f]))
        elif len(A) == 1:
            e = A[0]
            u = VA[0]
            sA = 1 if esA[0][0] == 0 else -1
            extra = []
            for i in range(H):
                p = mins.get((e, i), 0)
                if p:
                    extra.append((sA * lam[u][i], {(Iq.index(f), i): -sA * Bg[f][u] for f in Iq if Bg[f][u]}, p))
            val = kernel_value(nvQ, esQ, H, T, lamQ, ins=insQ, extra=extra)
        elif nvA == 2 and H == 1:
            u = VA[0]
            cA = kernel_value(2, esA, 1, T, [[Fr(1)]], ins=insA)
            d = l + mA
            extra = [(lam[u][0], {(Iq.index(f), 0): -Bg[f][u] for f in Iq if Bg[f][u]}, d)]
            val = cA * kernel_value(nvQ, esQ, H, T, lamQ, ins=insQ, extra=extra)
        else:
            raise NotImplementedError((nvA, len(A), len(Iq), H))
        out.append(dict(VA=VA, A=A, l=l, eps=eps, pi=pi, chi=ch, bs=bs, val=val))
    return out


def assemble(ts, D, drop=None, flip=None):
    s = 0.0
    for k, t in enumerate(ts):
        g = t["eps"] ** (D + 1) * t["pi"] ** D * t["chi"] ** D * t["bs"]
        if drop == "eps":
            g *= t["eps"] ** (D + 1)
        if drop == "pi":
            g *= t["pi"] ** D
        if drop == "chi":
            g *= t["chi"] ** D
        if drop == "bs":
            g *= t["bs"]
        if flip == k:
            g = -g
        s += g * t["val"]
    return s


def random_instance(nv, base_edges, H):
    perm = list(range(nv))
    rng.shuffle(perm)
    es = [(perm[a], perm[b]) if rng.random() < 0.5 else (perm[b], perm[a]) for a, b in base_edges]
    rng.shuffle(es)
    lam = {v: tuple(Fr(rng.choice([-1, 1]) * rng.randint(1, 9), rng.randint(1, 4)) for _ in range(H)) for v in range(nv - 1)}
    mins = {}
    if H:
        for _ in range(rng.randint(0, 3)):
            k = (rng.randrange(len(es)), rng.randrange(H))
            mins[k] = mins.get(k, 0) + 1
    return es, lam, mins


def run(label, H, T, cases, reps):
    D = H + T
    log("== (H,T)=(%d,%d), D=%d: %s" % (H, T, D, label))
    stats = dict(n=0, ok=0, worst=0.0, ctl={})
    for name, nv, base in cases:
        for _ in range(reps):
            es, lam, mins = random_instance(nv, base, H)
            assert is_composite(nv, es, D), (name, es)
            t1 = time.time()
            ts = terms(nv, es, H, T, lam, mins)
            vals = [t["val"] for t in ts]
            scale = max(abs(v) for v in vals)
            if scale < 1e-9:
                log("%s edges=%s: all faces zero (trivial), skipped" % (name, es))
                continue
            res = assemble(ts, D)
            rel = abs(res) / scale
            stats["n"] += 1
            stats["ok"] += rel < 1e-6
            stats["worst"] = max(stats["worst"], rel)
            ctl = {}
            big = max(range(len(ts)), key=lambda k: abs(ts[k]["val"]))
            ctl["one face flipped"] = abs(assemble(ts, D, flip=big)) / scale > 1e-3
            for nm, key, active in (("without eps_A^{D+1}", "eps", D % 2 == 0), ("without pi_V^D", "pi", D % 2 == 1),
                                    ("without chi^D", "chi", D % 2 == 1), ("without binom sign", "bs", math.comb(H, 2) % 2 == 1)):
                if active:
                    c = assemble(ts, D, drop=key)
                    if any(t[key] == -1 and abs(t["val"]) > 1e-9 * scale for t in ts):
                        ctl[nm] = abs(c) / scale > 1e-3
            for k, v in ctl.items():
                a, b = stats["ctl"].get(k, (0, 0))
                stats["ctl"][k] = (a + v, b + 1)
            log("%s edges=%s lam=%s m=%s: faces %d, terms %s, sum %.2e, rel %.1e, controls %s (%.1fs)"
                % (name, es, {v: tuple(str(x) for x in lam[v]) for v in lam} if H else "-", mins if mins else "-",
                   len(ts), ["%+d*%.10g" % (t["eps"] ** (D + 1) * t["pi"] ** D * t["chi"] ** D * t["bs"], t["val"]) for t in ts],
                   res, rel, {k: int(v) for k, v in ctl.items()}, time.time() - t1))
    log("(H,T)=(%d,%d): eq:bv holds (rel < 1e-6) %d/%d, worst rel %.1e; negative controls nonzero: %s"
        % (H, T, stats["ok"], stats["n"], stats["worst"], {k: "%d/%d" % v for k, v in stats["ctl"].items()}))
    return stats


def tri(m01, m02, m12):
    return [(0, 1)] * m01 + [(0, 2)] * m02 + [(1, 2)] * m12


if __name__ == "__main__":
    # sanity: bigon kernels at (0,1)
    k3 = kernel_value(2, [(0, 1)] * 3, 0, 1, [[]])
    k5 = kernel_value(2, [(0, 1)] * 5, 0, 1, [[]])
    log("(0,1) bigon kernels: K_B3 = %.12f (pi = %.12f), K_B5 = %.10f (pi^2 = %.10f)" % (k3, math.pi, k5, math.pi ** 2))
    D1 = [("(%d,%d,%d)" % m, 3, tri(*m)) for m in
          [(1, 1, 1), (2, 1, 0), (2, 1, 1), (2, 2, 0), (3, 1, 0), (1, 2, 2), (3, 1, 1), (2, 2, 1), (4, 1, 1), (3, 2, 1)]]
    s10 = run("composites on 3 vertices, random labels/orientations/edge orders/lambda/insertion words", 1, 0, D1, 3)
    D01 = [("(%d,%d,%d)" % m, 3, tri(*m)) for m in [(1, 1, 2), (1, 1, 4), (1, 2, 3), (3, 3, 0), (5, 1, 0), (3, 1, 2), (1, 3, 2)]]
    s01 = run("composites on 3 vertices, random labels/orientations/edge orders", 0, 1, D01, 3)
    D20 = [("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]), ("C3+pendant", 4, [(0, 1), (1, 2), (2, 0), (2, 3)])]
    s20 = run("extension n=1, |V|=4", 2, 0, D20, 4)
    D11 = [("K4-e+pendant", 5, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (3, 4)]),
           ("K4-e subdivided", 5, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 4), (4, 3)]),
           ("Th123", 5, [(0, 1), (0, 2), (2, 1), (0, 3), (3, 4), (4, 1)]),
           ("Th222", 5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)])]
    s11 = run("extension n=2, |V|=5", 1, 1, D11, 2)
    log("total %.1fs" % (time.time() - T0))
