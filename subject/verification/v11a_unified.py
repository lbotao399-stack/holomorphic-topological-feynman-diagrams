"""v11a: s04 def:mixed, thm:unified, cor:T2limit.  Own code (v11_lib, vlib); atlas/graphs.json and
foundations/defects/controls.jsonl read as data only.
A  int_{X_b} Xi = Omega^mix: direct quadrature (hol d^2z/pi, real du/sqrt(pi), half-lines on boundary directions)
   vs own eq:mixed, every dt and dX_f coefficient, two node counts.
B  Step 2 majorant inequality, random sigma in Sigma, t in [1/L,L]^I, complex X.
C  bulk line: Omega^mix = varsigma^ext Omega^kappa prod y^m exactly (vlib.kernel_form), atlas graphs.
D  (local) => (MA) on atlas bulk lines.
E  (MA): K^{eps,L}_mix -> K^mix (face integrals, def:boundary orientation), and a non-(MA) control.
F  cor:T2limit: polygon controls (H,2), H<=2 numerically, H<=4 exact Omega^mix|_{kappa=0}=0 and (MA).
Run: python3 v11a_unified.py"""
import itertools
import json
import math
import os
import random
import re
import sys
import time
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v11_lib as L  # noqa: E402
import vlib  # noqa: E402

T0 = time.time()
NFAIL = 0
rng = random.Random(11011)


def log(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    global NFAIL
    NFAIL += (not ok)
    log(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


def head(s):
    log("-" * 100)
    log(s)


def fr(a, b=10):
    return Fr(a, b)


# ====================================================================== A
head("A. int_{X_b} Xi = Omega^mix at fixed t (eq:mixed; quadrature vs formula, all dt / dX_f coefficients)")
TRI = [(0, 1), (1, 2), (2, 0)]
BAN = [(0, 1), (1, 0), (0, 1)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
CASES = [
    ("I1 triangle: hol(Vf={1,2},X_f,mu,word e0) + real(Vf={2},kappa,X_f)", 3, TRI, [fr(7), fr(13), fr(9)],
     [dict(kind="hol", Vf=[1, 2], zf=[fr(3), fr(-2)], zbf=[fr(3), fr(-2)], lam={0: fr(4)}, mu={0: fr(-2)}, words=[1, 0, 0]),
      dict(kind="real", Vf=[2], uf=[fr(-5, 20)], kappa={0: fr(6), 1: fr(-4)})], (28, 36)),
    ("I2 triangle: bdry real(Vf={2},eta=(+,-,-)) + hol(Vf={1,2},word e1^2,mu)", 3, TRI, [fr(7), fr(13), fr(9)],
     [dict(kind="real", bdry=True, Vf=[2], uf=[fr(2)], kappa={0: fr(5), 1: fr(-3)}, eta=[1, -1, -1]),
      dict(kind="hol", Vf=[1, 2], zf=[fr(2), 0], zbf=[fr(2), 0], lam={0: fr(-10, 30)}, mu={0: fr(1, 4)}, words=[0, 2, 0])],
     (28, 36)),
    ("I3 triangle: bdry real Vf=empty, eta=(+,+,-) (Sigma = unbalanced sigma)", 3, TRI, [fr(8), fr(11), fr(6)],
     [dict(kind="real", bdry=True, Vf=[], uf=[], kappa={0: fr(3), 1: fr(-6), 2: fr(4)}, eta=[1, 1, -1])], (48, 64)),
    ("I4 banana (0,1),(1,0),(0,1): two bdry real Vf={1}, X_f != 0", 2, BAN, [fr(9), fr(12), fr(7)],
     [dict(kind="real", bdry=True, Vf=[1], uf=[fr(3)], kappa={0: fr(4)}, eta=[1, -1, 1]),
      dict(kind="real", bdry=True, Vf=[1], uf=[fr(-2)], kappa={0: fr(-7)}, eta=[-1, -1, 1])], (60, 90)),
    ("I5 triangle: hol Vf={2} (two bulk), words (1,1,0), mu, X_f", 3, TRI, [fr(6), fr(10), fr(14)],
     [dict(kind="hol", Vf=[2], zf=[fr(-3)], zbf=[fr(-3)], lam={0: fr(3), 1: fr(-5)}, mu={0: fr(2), 1: fr(1)},
           words=[1, 1, 0])], (28, 36)),
    ("I6 C4: real(Vf={1,3}) + bdry real(Vf={0,1,2}, Dirichlet eta=-1)", 4, C4, [fr(7), fr(9), fr(12), fr(8)],
     [dict(kind="real", Vf=[1, 3], uf=[fr(2), fr(-1)], kappa={0: fr(5), 2: fr(-3)}),
      dict(kind="real", bdry=True, Vf=[0, 1, 2], uf=[fr(1), fr(-2), fr(3)], kappa={3: fr(6)}, eta=[-1, -1, -1, -1])],
     (48, 64)),
    ("I7 triangle D=3: real(Vf={0,1}) + hol(Vf={1,2}) + bdry real(Vf={0,2}, Neumann eta=+1)", 3, TRI,
     [fr(9), fr(7), fr(11)],
     [dict(kind="real", Vf=[0, 1], uf=[fr(1), fr(-3)], kappa={2: fr(4)}),
      dict(kind="hol", Vf=[1, 2], zf=[fr(2), fr(-1)], zbf=[fr(2), fr(-1)], lam={0: fr(5)}, mu={0: fr(-3)}, words=[0, 0, 1]),
      dict(kind="real", bdry=True, Vf=[0, 2], uf=[fr(-2), fr(1)], kappa={1: fr(3)}, eta=[1, 1, 1])], (24, 30)),
]
for name, nv, edges, t, dirs, (n1, n2) in CASES:
    t1 = time.time()
    rv, lab = L.mixed_numeric(nv, edges, [float(x) for x in t], dirs)
    res = []
    for nd in (n1, n2):
        lv, _ = L.lhs_mixed(nv, edges, t, dirs, nodes=nd, box=4.5)
        keys = set(lv) | set(rv)
        mx = max(abs(rv.get(k, 0)) for k in keys)
        dev = max(abs(lv.get(k, 0) - rv.get(k, 0)) for k in keys)
        res.append((dev / mx, len(keys), sum(1 for k in keys if abs(rv.get(k, 0)) > 1e-12 * mx)))
    check(name, res[1][0] < 2e-3 and (res[1][0] <= res[0][0] * 1.5 or res[1][0] < 1e-10),
          "coefficients %d (nonzero %d); rel dev %.1e (n=%d) -> %.1e (n=%d); %.1fs"
          % (res[1][1], res[1][2], res[0][0], n1, res[1][0], n2, time.time() - t1))

# exact vs float route of the formula itself, and sigma notin Sigma excluded
nb_ok = 0
for _ in range(20):
    t = [Fr(rng.randint(3, 15), 10) for _ in range(3)]
    dirs = [dict(kind="real", bdry=True, Vf=[], uf=[], kappa={v: Fr(rng.randint(-6, 6), 10) for v in range(3)},
                 eta=[rng.choice([1, -1]) for _ in range(3)])]
    ss = L.sigma_sets(3, TRI, dirs)[0]
    nb_ok += all(s[0] * s[1] * s[2] == -1 for s in ss) and len(ss) == 4
check("A'. triangle, all vertices on the boundary: Sigma = {sigma: s0 s1 s2 = -1} (signed-graph unbalanced), 20/20",
      nb_ok == 20, "%d/20" % nb_ok)

# ====================================================================== B
head("B. Step 2 majorant: sum_e |(B^s X)_e|^2/t_e >= (1/L)(lambda_s/2 |X_b|^2 - ||B^s_f||^2 |X_f|^2)")
cnt = [0, 0]
for _ in range(400):
    nv = rng.randint(2, 6)
    N = rng.randint(nv, nv + 4)
    edges = []
    while len(edges) < N:
        p, q = rng.sample(range(nv), 2)
        edges.append((p, q))
    Vf = sorted(rng.sample(range(nv), rng.randint(0, nv - 1)))
    Vb = [v for v in range(nv) if v not in Vf]
    sig = tuple(rng.choice([1, -1]) for _ in range(N))
    Bb = np.array(L.Bsig_b(nv, edges, Vf, sig), dtype=float)
    if np.linalg.matrix_rank(Bb) < len(Vb):
        continue
    Bs = np.zeros((N, nv))
    for e, (p, q) in enumerate(edges):
        Bs[e, p] += 1
        Bs[e, q] -= sig[e]
    Bf = Bs[:, Vf]
    lam_s = np.linalg.eigvalsh(Bb.T @ Bb).min()
    nBf = np.linalg.norm(Bf, 2) if Vf else 0.0
    Lc = rng.choice([1.0, 2.0, 5.0, 20.0])
    for _ in range(25):
        t = np.exp(np.array([rng.uniform(-math.log(Lc), math.log(Lc)) for _ in range(N)]))
        X = np.array([complex(rng.gauss(0, 2), rng.gauss(0, 2)) for _ in range(nv)])
        lhs = np.sum(np.abs(Bs @ X) ** 2 / t)
        rhs = (lam_s / 2 * np.sum(np.abs(X[Vb]) ** 2) - nBf ** 2 * np.sum(np.abs(X[Vf]) ** 2)) / Lc
        cnt[0] += 1
        cnt[1] += lhs >= rhs - 1e-9 * (1 + abs(rhs))
check("B. random graphs, sigma in Sigma, t in [1/L,L]^I, X in C^V", cnt[0] == cnt[1] and cnt[0] > 5000, "%d/%d" % (cnt[1], cnt[0]))

# ====================================================================== C
head("C. bulk line (d = empty, V_f={v*}, X_f=0): Omega^mix = varsigma^ext Omega^kappa prod y^m (exact)")
ATL = json.load(open(os.path.join(HERE, "..", "atlas", "graphs.json")))["graphs"]


def sext(N, D, n, nv):
    return (-1) ** (math.comb(N, 2) * math.comb(D, 2) + n * D + (nv - 1) * n * math.comb(D, 2))


def bulk_dirs(nv, H, T, lam, kap, words):
    root = nv - 1
    dirs = []
    for mu in range(T):
        dirs.append(dict(kind="real", Vf=[root], uf=[0], kappa={v: kap[v][mu] for v in range(nv - 1)}))
    for i in range(H):
        dirs.append(dict(kind="hol", Vf=[root], zf=[0], zbf=[0], lam={v: lam[v][i] for v in range(nv - 1)},
                         mu={v: Fr(0) for v in range(nv - 1)}, words=words[i]))
    return dirs


pool = [g for g in ATL if g["ne"] <= 9 and g["D"] <= 5]
rng.shuffle(pool)
cnt = [0, 0, 0]
for g in pool[:60]:
    nv, edges, D, n = g["nv"], [tuple(e) for e in g["edges"]], g["D"], g["n"]
    N = len(edges)
    for T in sorted({0, min(1, D), min(2, D)}):
        H = D - T
        t = [Fr(rng.randint(1, 20), rng.randint(1, 9)) for _ in range(N)]
        lam = [[Fr(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(H)] for _ in range(nv - 1)]
        kap = [[Fr(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(T)] for _ in range(nv - 1)]
        words = [[rng.choice([0, 0, 0, 1, 2]) for _ in range(N)] for _ in range(H)]
        G = vlib.Graph(nv, edges)
        W, net = vlib.kernel_form(G, t, H, T, lam=lam if H else None, kappa=kap if T else None)
        y = net["y"]
        terms, lab = L.mixed_terms(nv, edges, t, bulk_dirs(nv, H, T, lam, kap, words), exact=True)
        assert len(terms) == 1
        form, Ur, Uh, Phi = terms[0]
        form = {k: v for k, v in form.items() if k < (1 << N)}
        pref = Fr(sext(N, D, n, nv))
        for i in range(H):
            for e in range(N):
                pref *= y[e][i] ** words[i][e]
        ph = L.QI(1) if (n * T) % 4 == 0 else (L.I1 if (n * T) % 4 == 1 else (L.QI(-1) if (n * T) % 4 == 2 else L.QI(0, -1)))
        target = {k: ph * (pref * v) for k, v in W.items()}
        okU = all(u == net["U"] for u in Ur + Uh)
        okP = L.QI.c(Phi) == L.QI(-net["P"])
        keys = set(form) | set(target)
        okF = all(L.QI.c(form.get(k, 0)) == L.QI.c(target.get(k, 0)) for k in keys)
        cnt[0] += 1
        cnt[1] += okU and okP and okF
        cnt[2] += any(L.QI.c(v) != 0 for v in target.values())
check("C. U^sigma_a = U, Phi = -P, form = varsigma^ext i^{nT} W prod y^m; atlas graphs N<=9, T in {0,1,2}, random words",
      cnt[0] == cnt[1], "%d/%d (nonzero %d)" % (cnt[1], cnt[0], cnt[2]))

# ====================================================================== D
head("D. eq:local => (MA) on bulk lines (atlas, N <= 11)")


def local_ok(nv, edges, D):
    N = len(edges)
    for r in range(1, N + 1):
        for A in itertools.combinations(range(N), r):
            par = list(range(nv))

            def f(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x
            vs = set()
            rank = 0
            for e in A:
                p, q = edges[e]
                vs |= {p, q}
                rp, rq = f(p), f(q)
                if rp != rq:
                    par[rp] = rq
                    rank += 1
            c = len({f(v) for v in vs})
            ell = len(A) - rank
            if D * ell > len(A) - c:
                return False
    return True


cnt = [0, 0, 0]
pD = [g for g in ATL if g["ne"] <= 11]
rng.shuffle(pD)
for g in pD[:150]:
    nv, edges, D = g["nv"], [tuple(e) for e in g["edges"]], g["D"]
    dirs = [dict(kind="real", Vf=[nv - 1]) for _ in range(D)]
    lo = local_ok(nv, edges, D)
    ma, _ = L.MA_holds(nv, edges, dirs)
    cnt[0] += 1
    cnt[1] += lo
    cnt[2] += (not lo) or ma
check("D. admissible atlas graphs: eq:local holds and bulk line satisfies (MA)", cnt[0] == cnt[1] == cnt[2],
      "local %d/%d, (MA) %d/%d" % (cnt[1], cnt[0], cnt[2], cnt[0]))
# non-admissible control: (MA) fails on a graph violating eq:local
bad = (4, [(0, 1), (1, 0), (1, 2), (2, 3), (3, 0)])
ma, why = L.MA_holds(bad[0], bad[1], [dict(kind="real", Vf=[3]) for _ in range(2)])
check("D'. control: N=5=2n+1, D=2, bigon subgraph (2 ell = 2 > |A|-1 = 1): (MA) fails", not ma and why[1] == (0, 1),
      "first violation A = %s, sum ell = %s" % (why[1], why[2]))

# ====================================================================== E
head("E. (MA): lim_{eps->0} K^{eps,L}_mix = K^mix = int_{RP^{N-1}} Omega^mix|_{kappa=mu=0}")


def omega_fn(nv, edges, dirs):
    N = len(edges)

    def f(e, tl):
        form, _ = L.mixed_numeric(nv, edges, tl, dirs)
        return L.dt_coef(form, N, e)
    return f


def zero_src(dirs):
    out = []
    for d in dirs:
        d = dict(d)
        if d["kind"] == "hol":
            d["mu"] = {v: 0 for v in d["mu"]}
        else:
            d["kappa"] = {v: 0 for v in d["kappa"]}
        out.append(d)
    return out


def horizontal(nv, edges, dirs, ntest=5):
    """Omega^mix = D iota_E vol: (-1)^e omega_e / t_e independent of e."""
    N = len(edges)
    worst = 0.0
    for _ in range(ntest):
        t = [rng.uniform(0.1, 3) for _ in range(N)]
        form, _ = L.mixed_numeric(nv, edges, t, dirs)
        vals = [(-1) ** e * L.dt_coef(form, N, e) / t[e] for e in range(N)]
        sc = max(abs(v) for v in vals) + 1e-300
        worst = max(worst, max(abs(v - vals[0]) for v in vals) / sc)
        other = [k for k in form if k >= (1 << N) and abs(form[k]) > 0]
    return worst


ECASES = [
    ("E1 banana (0,1),(1,0),(0,1), bdry real Vf={1}, eta=(+,-,+)", 2, BAN,
     [dict(kind="real", bdry=True, Vf=[1], uf=[0], kappa={0: fr(7)}, eta=[1, -1, 1])], [1.0, 2.0], 2),
    ("E2 triangle, hol Vf={2} word (1,0,1), mu + hol Vf={0}, mu", 3, TRI,
     [dict(kind="hol", Vf=[2], zf=[0], zbf=[0], lam={0: fr(6), 1: fr(-3)}, mu={0: fr(4), 1: fr(-2)}, words=[1, 0, 1]),
      dict(kind="hol", Vf=[0], zf=[0], zbf=[0], lam={1: fr(5), 2: fr(2)}, mu={1: fr(-3), 2: fr(5)}, words=[0, 0, 0])],
     [1.0, 2.0], 2),
    ("E3 triangle+pendant (0,1),(1,2),(2,0),(0,3), hol Vf={3} word e2, mu + real Vf={1,3}, kappa", 4,
     [(0, 1), (1, 2), (2, 0), (0, 3)],
     [dict(kind="hol", Vf=[3], zf=[0], zbf=[0], lam={0: fr(5), 1: fr(-2), 2: fr(4)}, mu={0: fr(2), 1: fr(1), 2: fr(-3)},
           words=[0, 0, 1, 0]),
      dict(kind="real", Vf=[1, 3], uf=[0, 0], kappa={0: fr(6), 2: fr(-4)})], [1.0], 3),
]
for name, nv, edges, dirs, Ls, dim in ECASES:
    N = len(edges)
    ma, _ = L.MA_holds(nv, edges, dirs)
    hz = max(horizontal(nv, edges, dirs), horizontal(nv, edges, zero_src(dirs)))
    t1 = time.time()
    mm = 8 if dim == 2 else 6
    Kmix = L.face_integral(omega_fn(nv, edges, zero_src(dirs)), N, 1.0, math.exp(-32.0), 1.0, m=mm, width=1.0 if dim == 2 else 1.6)
    Kmix2 = L.face_integral(omega_fn(nv, edges, zero_src(dirs)), N, 1.0, math.exp(-28.0), 1.0, m=mm + 2, width=1.4 if dim == 2 else 2.0)
    rows = []
    for Lc in Ls:
        for k in ([2, 4, 6, 8, 10] if dim == 2 else [2, 4, 6, 8]):
            eps = 4.0 ** (-k)
            Ke = L.face_integral(omega_fn(nv, edges, dirs), N, eps, eps, Lc, m=mm, width=math.log(4))
            rows.append((Lc, k, Ke))
    devs = [abs(r[2] - Kmix) for r in rows]
    mono = all(devs[i + 1] < devs[i] for i in range(len(rows) - 1) if rows[i][0] == rows[i + 1][0] and rows[i][1] >= 4)
    last = [abs(r[2] - Kmix) / abs(Kmix) for r in rows if r[1] == rows[-1][1]]
    check(name + ": (MA) holds; horizontal; |K^{eps,L}-K^mix| decreasing to < 2 pct at eps=4^-%d" % rows[-1][1],
          ma and hz < 1e-9 and mono and max(last) < 0.02 and abs(Kmix - Kmix2) < 1e-4 * abs(Kmix),
          "K^mix=%.10f (%.1e); " % (Kmix.real, abs(Kmix - Kmix2)) +
          "; ".join("L=%g eps=4^-%d: %.6f" % (r[0], r[1], r[2].real) for r in rows) + "; %.1fs" % (time.time() - t1))


# ====================================================================== F
head("F. cor:T2limit: polygon(H+3), (H,T)=(H,2), L=1")
CTRL = [json.loads(l) for l in open(os.path.join(HERE, "..", "foundations", "defects", "controls.jsonl"))]
TXT = {0: 0.0128604274, 1: 0.0057915527, 2: 0.0223617956, 3: 0.0425204131, 4: -1.276728e-4}


def parse_fr(s, rows, cols):
    v = [Fr(int(a), int(b)) for a, b in re.findall(r"Fraction\((-?\d+), (-?\d+)\)", s)]
    assert len(v) == rows * cols
    return [v[r * cols:(r + 1) * cols] for r in range(rows)]


for H in range(5):
    row = [c for c in CTRL if c["T"] == 2 and c["H"] == H][0]
    N = H + 3
    nv = N
    edges = [(k, (k + 1) % N) for k in range(N)]
    D = H + 2
    lam = parse_fr(row["sources"], nv - 1, H) if H else [[] for _ in range(nv - 1)]
    kap = parse_fr(row["momenta"], nv - 1, 2)
    dirs = bulk_dirs(nv, H, 2, lam, kap, [[0] * N for _ in range(H)])
    ma, _ = L.MA_holds(nv, edges, dirs)
    t = [Fr(rng.randint(1, 20), rng.randint(1, 9)) for _ in range(N)]
    dz = zero_src(dirs)
    terms, _ = L.mixed_terms(nv, edges, t, dz, exact=True)
    z0 = all(not {k: v for k, v in f.items() if k < (1 << N)} for f, _, _, _ in terms)
    msg = "(MA) %s; Omega^mix|_{kappa=0} == 0 exactly: %s" % (ma, z0)
    ok = ma and z0
    if H <= 2:
        t1 = time.time()
        mm = {0: 10, 1: 8, 2: 6}[H]
        ks = {0: [1, 2, 3, 4, 5, 6, 7, 9, 11], 1: [1, 2, 3, 4, 5, 6, 7], 2: [1, 2, 3, 4, 5, 6]}[H]
        vals = [L.face_integral(omega_fn(nv, edges, dirs), N, 4.0 ** -k, 4.0 ** -k, 1.0, m=mm, width=math.log(4))
                for k in ks]
        vp = float(re.findall(r"[-0-9.e]+", row["value_pos"].replace("np.float64", ""))[0])
        first = vals[0]
        im = max(abs(v.imag) for v in vals)
        okv = abs(first.real + TXT[H]) < 1e-9 and abs(first.real + vp) < 1e-9 * abs(vp)
        tail = [abs(v) for v in vals[-4:]]
        ok = ok and okv and im < 1e-12 and all(tail[i + 1] < 0.75 * tail[i] for i in range(3))
        msg += "; K^{1/4,1}_mix = %.10f = i^{nT} x (calc:controls %.10f; controls.jsonl value_pos %.12f); " % (first.real, TXT[H], vp)
        msg += "eps=4^-k: " + ", ".join("%d:%.3e" % (k, v.real) for k, v in zip(ks, vals)) + "; %.1fs" % (time.time() - t1)
    check("F. H=%d" % H, ok, msg)

log("=" * 100)
log("v11a: %d FAIL; wall %.1f s" % (NFAIL, time.time() - T0))
