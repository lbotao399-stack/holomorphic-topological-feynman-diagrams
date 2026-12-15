"""v11b: s05 cor:fixedvanish (m_a >= 1), def:classes, thm:unifvanish (Z0)-(Z5), prop:bdryclass.  Own code (v11_lib).
Omega^mix exact: sum over (r, Phi) of sqrt(r) e^Phi F_{r,Phi}, F exact over Q(i); == 0 iff every F == 0
(sqrt of distinct squarefree r, e^Phi of distinct algebraic Phi: linearly independent).
Predicates (Z0)-(Z5) evaluated by own code from def:classes; Omega^mix on 2 random rational t per instance.
Run: python3 v11b_vanish.py"""
import itertools
import math
import os
import random
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v11_lib as L  # noqa: E402

T0 = time.time()
NFAIL = 0
rng = random.Random(11022)
BUDGET = float(os.environ.get("V11B_BUDGET", "420"))


def log(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    global NFAIL
    NFAIL += (not ok)
    log(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


NDIS = 0


def disagree(name, detail=""):
    global NDIS
    NDIS += 1
    log("DISAGREE " + name + ("  " + detail if detail else ""))


def head(s):
    log("-" * 100)
    log(s)


def omega_zero(nv, edges, t, dirs, keep_X=False):
    groups, lab = L.mixed_exact_classes(nv, edges, t, dirs)
    N = len(edges)
    for k, F in groups.items():
        for key, v in F.items():
            if (keep_X or key < (1 << N)) and L.QI.c(v) != 0:
                return False
    return True


def rand_t(N):
    return [Fr(rng.randint(1, 25), rng.randint(1, 9)) for _ in range(N)]


def rq(lo=-9, hi=9):
    return Fr(rng.randint(lo, hi), rng.randint(1, 5))


def rand_graph(nv, N):
    edges = []
    for v in range(1, nv):
        u = rng.randrange(v)
        edges.append((u, v) if rng.random() < 0.5 else (v, u))
    while len(edges) < N:
        p, q = rng.sample(range(nv), 2)
        edges.append((p, q))
    rng.shuffle(edges)
    return edges


def rank(rows):
    return L.rank_int(rows) if rows else 0


# ====================================================================== cor:fixedvanish
head("cor:fixedvanish: R = real directions with X^a_f = 0, kappa^a = 0 (pullback to X^R_f = 0: dX^R_f = 0)")


def fixed_dirs(nv, edges, D):
    dirs = []
    for _ in range(D):
        F = sorted(rng.sample(range(nv), rng.randint(1, nv - 1)))
        Vb = [v for v in range(nv) if v not in F]
        if rng.random() < 0.5:
            dirs.append(dict(kind="hol", Vf=F, zf=[rq() for _ in F], zbf=None, lam={v: rq() for v in Vb},
                             mu={v: rq() for v in Vb}, words=[0] * len(edges)))
            dirs[-1]["zbf"] = list(dirs[-1]["zf"])
        else:
            dirs.append(dict(kind="real", Vf=F, uf=[rq() for _ in F], kappa={v: rq() for v in Vb}))
    return dirs


def drop_RX(nv, edges, t, dirs, R):
    """Omega^mix with dX^a_f (a in R) set to zero, other generators kept."""
    groups, lab = L.mixed_exact_classes(nv, edges, t, dirs)
    bad = 0
    for a in R:
        for j in range(len(dirs[a]["Vf"])):
            bad |= 1 << lab[("X", a, j)]
    return all(L.QI.c(v) == 0 for F in groups.values() for key, v in F.items() if not key & bad)


cnt = Counter()
t_end = time.time() + 0.2 * BUDGET
while time.time() < t_end and cnt["inst"] < 400:
    mode = rng.choice(["odd", "pair", "pair", "pair0", "ctrl", "ctrl2"])
    nv = rng.randint(3, 5)
    if mode == "pair0":
        N = nv - 1
        edges = rand_graph(nv, N)
        F = [rng.randrange(nv)]
    else:
        N = rng.randint(nv, nv + 3)
        edges = rand_graph(nv, N)
        F = sorted(rng.sample(range(nv), rng.randint(1, nv - 1)))
        if mode in ("pair", "ctrl", "ctrl2") and any(p_ in F and q_ in F for p_, q_ in edges):
            continue
    D = rng.randint(2, 3)
    dirs = fixed_dirs(nv, edges, D)
    a = rng.randrange(D)
    Vb = [v for v in range(nv) if v not in F]
    m = N - len(Vb)
    if mode == "odd":
        if m % 2 == 0:
            continue
        dirs[a] = dict(kind="real", Vf=F, uf=[0] * len(F), kappa={v: 0 for v in Vb})
    else:
        if (mode == "pair0") != (m == 0):
            continue
        a2 = (a + 1) % D
        for b in (a, a2):
            dirs[b] = dict(kind="real", Vf=F, uf=[0] * len(F), kappa={v: 0 for v in Vb})
        if mode in ("ctrl", "ctrl2"):
            for b in ((a2,) if mode == "ctrl" else (a, a2)):
                dirs[b]["kappa"] = {v: rq() for v in Vb}
                if all(x == 0 for x in dirs[b]["kappa"].values()):
                    dirs[b]["kappa"][Vb[0]] = Fr(1)
    R = [b for b, d in enumerate(dirs) if d["kind"] == "real" and all(x == 0 for x in d["uf"]) and
         all(x == 0 for x in d["kappa"].values())]
    if sum(N - (nv - len(d["Vf"])) for d in dirs) > N + sum(len(d["Vf"]) for b, d in enumerate(dirs) if b not in R):
        continue
    pred = any((N - (nv - len(dirs[b]["Vf"]))) % 2 for b in R) or any(
        dirs[b]["Vf"] == dirs[b2]["Vf"] and N - (nv - len(dirs[b]["Vf"])) >= 1 for b in R for b2 in R if b < b2)
    t = rand_t(N)
    z = drop_RX(nv, edges, t, dirs, R)
    cnt["inst"] += 1
    if pred:
        cnt["pred"] += 1
        cnt["pred & 0"] += z
        cnt["pred " + mode] += 1
    else:
        cnt["ctrl " + mode] += 1
        cnt["ctrl " + mode + " nonzero"] += (not z)
check("cor:fixedvanish: predicate => eq:fixed|_{dX^R_f=0} == 0 (exact), random graphs, D in {2,3}",
      cnt["pred"] == cnt["pred & 0"] and cnt["pred"] > 100, str(dict(cnt)))
check("cor:fixedvanish controls: pair with m_a = 0 (Pf^2 = 1) nonzero; pair with kappa^a, kappa^{a'} != 0: nonzero instances exist",
      cnt["ctrl pair0"] > 0 and cnt["ctrl pair0 nonzero"] >= 0.8 * cnt["ctrl pair0"] and
      cnt["ctrl ctrl2 nonzero"] >= 1,
      "m_a=0: %d/%d nonzero; kappa^a, kappa^{a'} != 0: %d/%d nonzero; only kappa^{a'} != 0: %d/%d nonzero"
      % (cnt["ctrl pair0 nonzero"], cnt["ctrl pair0"], cnt["ctrl ctrl2 nonzero"], cnt["ctrl ctrl2"],
         cnt["ctrl ctrl nonzero"], cnt["ctrl ctrl"]))

# ====================================================================== def:classes predicates
head("thm:unifvanish: (Z0)-(Z5) by own predicates (def:classes) => Omega^mix == 0; controls")


def is_bdry(d):
    return bool(d.get("bdry"))


def m_of(nv, N, d):
    return N - (nv - len(d["Vf"]))


def gamma_F(nv, edges, F):
    """B_F rows (grounded incidence of Gamma/(F -> r_F)), vertex map."""
    Vb = [v for v in range(nv) if v not in F]
    rows = []
    for p, q in edges:
        r = [0] * len(Vb)
        if p in Vb:
            r[Vb.index(p)] += 1
        if q in Vb:
            r[Vb.index(q)] -= 1
        rows.append(r)
    return Vb, rows


def comps_F(nv, edges, F, S):
    """components of S in Gamma_F: list of vertex sets (vertices of V\\F, and 'r' for r_F)."""
    rep = {}

    def nm(v):
        return "r" if v in F else v

    def f(x):
        while rep.setdefault(x, x) != x:
            x = rep[x]
        return x
    for e in S:
        p, q = nm(edges[e][0]), nm(edges[e][1])
        a, b = f(p), f(q)
        if a != b:
            rep[a] = b
    out = {}
    for e in S:
        for v in edges[e]:
            out.setdefault(f(nm(v)), set()).add(nm(v))
    return list(out.values())


def int_rows(nv, edges, F, S):
    """linear constraints (rows over V\\F) defining Int_F(S)."""
    Vb = [v for v in range(nv) if v not in F]
    cs = comps_F(nv, edges, F, S)
    cover = set().union(*cs) if cs else set()
    rows = []
    for i, v in enumerate(Vb):
        if v not in cover:
            r = [0] * len(Vb)
            r[i] = 1
            rows.append(r)
    for c in cs:
        r = [0] * len(Vb)
        for i, v in enumerate(Vb):
            if v in c:
                r[i] += 1
        if "r" in c:
            r = [x - 1 for x in r]
        rows.append(r)
    return rows


def null_basis(rows, ncol):
    if not rows:
        return [[1 if i == j else 0 for j in range(ncol)] for i in range(ncol)]
    return L.nullspace_int(rows, ncol)


def in_space(rows, vec):
    return all(sum(r[i] * vec[i] for i in range(len(vec))) == 0 for r in rows)


def Delta(k, m):
    return math.comb(k, 2) - math.comb(max(k - m, 0), 2)


def classes_of(dirs):
    cl = {}
    for a, d in enumerate(dirs):
        if not is_bdry(d):
            cl.setdefault(tuple(d["Vf"]), []).append(a)
    return cl


def vec(d, Vb, key):
    return [Fr(d[key].get(v, 0)) for v in Vb]


def series_classes_F(nv, edges, F):
    Vb, BF = gamma_F(nv, edges, F)
    N = len(edges)
    C = L.nullspace_int([[BF[e][i] for e in range(N)] for i in range(len(Vb))], N) if Vb else \
        [[1 if e == f else 0 for e in range(N)] for f in range(N)]
    cols = [[C[r][e] for r in range(len(C))] for e in range(N)]
    out = []
    used = set()
    for e in range(N):
        if e in used or all(x == 0 for x in cols[e]):
            continue
        cl = [e]
        for f in range(e + 1, N):
            if f not in used and (cols[f] == cols[e] or cols[f] == [-x for x in cols[e]]):
                cl.append(f)
        used |= set(cl)
        out.append(cl)
    return out, BF


def predicates(nv, edges, dirs):
    N = len(edges)
    hold = []
    # (Z0)
    z0 = False
    for a, d in enumerate(dirs):
        F = set(d["Vf"])
        for e, (p, q) in enumerate(edges):
            if p in F and q in F:
                z0 = True
            if is_bdry(d) and len({p, q} & F) == 1 and d["eta"][e] == (-1) ** (1 if p not in F else 0):
                z0 = True
        if is_bdry(d):
            for v in range(nv):
                if v in F:
                    continue
                outd = sum(1 for (p, q) in edges if p == v)
                chi = (-1) ** outd
                for e, (p, q) in enumerate(edges):
                    if v in (p, q):
                        chi *= d["eta"][e]
                if chi == 1 and d["kappa"].get(v, 0) == 0:
                    z0 = True
    if z0:
        hold.append("Z0")
    # (Z1)
    if any(d["kind"] == "real" and all(x == 0 for x in d["kappa"].values()) and m_of(nv, N, d) % 2 for d in dirs):
        hold.append("Z1")
    cl = classes_of(dirs)
    # (Z2), (Z4), (Z5)
    for F, mem in cl.items():
        nF = N - (nv - len(F))
        reals = [a for a in mem if dirs[a]["kind"] == "real"]
        hols = [a for a in mem if dirs[a]["kind"] == "hol"]
        z_re = [a for a in reals if all(x == 0 for x in dirs[a]["kappa"].values())]
        if len(z_re) >= 2 and nF >= 1:
            hold.append("Z2")
        Vb = [v for v in range(nv) if v not in F]
        if nF >= 1 and hols and rank([vec(dirs[a], Vb, "lam") for a in hols]) < len(hols):
            hold.append("Z4")
        if len(reals) == 1 and reals[0] in z_re and nF % 2 == 0 and hols:
            scl, BF = series_classes_F(nv, edges, list(F))
            for Q in scl:
                cols = [[BF[e][i] for e in Q] for i in range(len(Vb))]
                for a in hols:
                    lamv = vec(dirs[a], Vb, "lam")
                    if rank(cols) == rank([cols[i] + [lamv[i]] for i in range(len(Vb))]):
                        hold.append("Z5")
                        break
                if "Z5" in hold:
                    break
    # (Z3)
    sig = L.sigma_sets(nv, edges, dirs)
    bd = [a for a, d in enumerate(dirs) if is_bdry(d)]
    z3 = False
    for r in range(1, N + 1):
        if z3:
            break
        for S in itertools.combinations(range(N), r):
            tot = 0
            for a, d in enumerate(dirs):
                if is_bdry(d):
                    tot += min(L.ell_sig(nv, edges, d["Vf"], s, S) for s in sig[a]) if sig[a] else 10 ** 6
            for F, mem in cl.items():
                Vb = [v for v in range(nv) if v not in F]
                _, BF = gamma_F(nv, edges, list(F))
                lF = len(S) - rank([BF[e] for e in S])
                tot += len(mem) * lF
                nF = N - len(Vb)
                rows = int_rows(nv, edges, F, S)
                hols = [vec(dirs[a], Vb, "lam") for a in mem if dirs[a]["kind"] == "hol"]
                kh = 0
                if hols:
                    U = [h for h in hols]
                    W = null_basis(rows, len(Vb))
                    du = rank(U)
                    kh = du + len(W) - rank(U + W) if W else 0
                kr = sum(1 for a in mem if dirs[a]["kind"] == "real" and in_space(rows, vec(dirs[a], Vb, "kappa")))
                tot += Delta(kh + kr, nF - lF)
            if tot >= len(S):
                z3 = True
                break
    if z3:
        hold.append("Z3")
    return hold


def rand_dir(nv, N, kind, F, kappa0=False):
    Vb = [v for v in range(nv) if v not in F]
    if kind == "hol":
        return dict(kind="hol", Vf=F, zf=[0] * len(F), zbf=[0] * len(F), lam={v: rq() for v in Vb},
                    mu={v: (rq() if rng.random() < 0.6 else 0) for v in Vb},
                    words=[rng.choice([0, 0, 0, 1, 2]) for _ in range(N)])
    d = dict(kind="real", Vf=F, uf=[0] * len(F), kappa={v: (0 if kappa0 else rq()) for v in Vb})
    if kind == "bdry":
        d["bdry"] = True
        d["eta"] = [rng.choice([1, -1]) for _ in range(N)]
    return d


def make_instance(target):
    nv = rng.randint(3, 5)
    N = rng.randint(nv, nv + 3)
    edges = rand_graph(nv, N)
    D = rng.randint(1, 3)
    Fs = [sorted(rng.sample(range(nv), rng.randint(1, nv - 1))) for _ in range(2)]
    dirs = []
    nbd = 0
    for _ in range(D):
        kind = rng.choice(["hol", "real", "bdry"] if (nbd == 0 and N <= 6) else ["hol", "real"])
        if kind == "bdry":
            nbd += 1
            F = sorted(rng.sample(range(nv), rng.randint(0, nv - 1)))
        else:
            F = rng.choice(Fs)
        dirs.append(rand_dir(nv, N, kind, F, kappa0=rng.random() < 0.3))
    F = Fs[0]
    Vb = [v for v in range(nv) if v not in F]
    if target == "Z2":
        dirs += [rand_dir(nv, N, "real", F, kappa0=True) for _ in range(2)]
    elif target == "Z4":
        h1 = rand_dir(nv, N, "hol", F)
        h2 = rand_dir(nv, N, "hol", F)
        c = rq()
        h2["lam"] = {v: c * h1["lam"][v] for v in Vb}
        dirs += [h1, h2]
    elif target == "Z5":
        scl, BF = series_classes_F(nv, edges, F)
        if not scl or any(p in F and q in F for p, q in edges):
            return None
        Q = rng.choice(scl)
        Q = rng.sample(Q, rng.randint(1, len(Q)))
        j = {e: rq() for e in Q}
        h = rand_dir(nv, N, "hol", F)
        h["lam"] = {v: sum(j[e] * BF[e][i] for e in Q) for i, v in enumerate(Vb)}
        dirs = [d for d in dirs if tuple(d["Vf"]) != tuple(F) or is_bdry(d)]
        dirs += [rand_dir(nv, N, "real", F, kappa0=True), h] + [rand_dir(nv, N, "hol", F) for _ in range(rng.randint(0, 1))]
    elif target == "Z0c":
        bd = [d for d in dirs if is_bdry(d)]
        if not bd:
            return None
        d = bd[0]
        Vbd = [v for v in range(nv) if v not in d["Vf"]]
        if not Vbd:
            return None
        v = rng.choice(Vbd)
        d["kappa"][v] = 0
        outd = sum(1 for (p, q) in edges if p == v)
        chi = (-1) ** outd
        inc = [e for e, (p, q) in enumerate(edges) if v in (p, q)]
        for e in inc:
            chi *= d["eta"][e]
        if chi == -1:
            d["eta"][inc[0]] *= -1
    elif target == "Z0b":
        bd = [d for d in dirs if is_bdry(d)]
        if not bd:
            return None
        d = bd[0]
        cand = [e for e, (p, q) in enumerate(edges) if len({p, q} & set(d["Vf"])) == 1]
        if not cand:
            return None
        e = rng.choice(cand)
        p, q = edges[e]
        d["eta"][e] = (-1) ** (1 if p not in d["Vf"] else 0)
    elif target == "Z1":
        cand = [d for d in dirs if d["kind"] == "real" and m_of(nv, N, d) % 2]
        if not cand:
            return None
        cand[0]["kappa"] = {v: 0 for v in cand[0]["kappa"]}
    ms = sum(m_of(nv, N, d) for d in dirs)
    if ms > N or not dirs or len(dirs) > 4:
        return None
    nsig = 1
    for d in dirs:
        if is_bdry(d):
            nsig *= 2 ** N
    if nsig > 2 ** 7:
        return None
    return nv, edges, dirs


cnt = Counter()
fails = []
t_end = time.time() + 0.6 * BUDGET
targets = ["Z0c", "Z0b", "Z1", "Z2", "Z4", "Z5", "rand", "rand", "rand"]
while time.time() < t_end:
    tg = rng.choice(targets)
    inst = make_instance(tg)
    if inst is None:
        continue
    nv, edges, dirs = inst
    hold = predicates(nv, edges, dirs)
    z = all(omega_zero(nv, edges, rand_t(len(edges)), dirs) for _ in range(2))
    cnt["instances"] += 1
    if hold:
        cnt["declared"] += 1
        cnt["declared & zero"] += z
        for h in hold:
            cnt[h] += 1
        if len(hold) == 1:
            cnt["only " + hold[0]] += 1
        if not z:
            fails.append((nv, edges, [{k: v for k, v in d.items() if k != "words"} for d in dirs], hold))
    else:
        cnt["undeclared"] += 1
        cnt["undeclared nonzero"] += (not z)
        cnt["undeclared with boundary dir"] += any(is_bdry(d) for d in dirs)
check("thm:unifvanish: (Z0)v...v(Z5) => Omega^mix == 0 (exact, 2 random t each)",
      cnt["declared"] == cnt["declared & zero"] and cnt["declared"] > 200,
      "declared %d/%d zero; by condition %s; sole condition %s" %
      (cnt["declared & zero"], cnt["declared"], {k: cnt[k] for k in ("Z0", "Z1", "Z2", "Z3", "Z4", "Z5")},
       {k[5:]: v for k, v in cnt.items() if k.startswith("only ")}))
log("   controls: no condition declared: %d, nonzero %d" % (cnt["undeclared"], cnt["undeclared nonzero"]))
for f in fails[:5]:
    log("   counterexample:", f)

# (MA) + conditions at kappa = mu = 0 => lim K^{eps,L}_mix = 0
head("thm:unifvanish, kernel line: (MA), (Z..)|_{kappa=mu=0} => lim_{eps->0} K^{eps,L}_mix = 0")
TRI = [(0, 1), (1, 2), (2, 0)]
EX = [
    ("triangle: hol Vf={2} (m=1) + real Vf={0} (m=1, kappa != 0; (Z1) at kappa=0)", 3, TRI,
     [dict(kind="hol", Vf=[2], zf=[0], zbf=[0], lam={0: Fr(3, 5), 1: Fr(-2, 5)}, mu={0: Fr(1, 2), 1: Fr(1, 3)}, words=[0, 1, 0]),
      dict(kind="real", Vf=[0], uf=[0], kappa={1: Fr(7, 10), 2: Fr(-1, 2)})]),
    ("C4: real Vf={3} (m=1) + real Vf={1,3} (m=2), kappa != 0; (Z1) at kappa=0", 4,
     [(0, 1), (1, 2), (2, 3), (3, 0)],
     [dict(kind="real", Vf=[3], uf=[0], kappa={0: Fr(3, 5), 1: Fr(-1, 5), 2: Fr(2, 5)}),
      dict(kind="real", Vf=[1, 3], uf=[0, 0], kappa={0: Fr(1, 2), 2: Fr(-3, 5)})]),
]
for name, nv, edges, dirs in EX:
    N = len(edges)
    ma, _ = L.MA_holds(nv, edges, dirs)
    z0 = []
    for d in dirs:
        d0 = dict(d)
        if d["kind"] == "hol":
            d0["mu"] = {v: 0 for v in d["mu"]}
        else:
            d0["kappa"] = {v: 0 for v in d["kappa"]}
        z0.append(d0)
    pr = predicates(nv, edges, z0)
    zero0 = omega_zero(nv, edges, rand_t(N), z0)
    nonzero1 = not omega_zero(nv, edges, rand_t(N), dirs)

    def om(e, tl, dirs=dirs, nv=nv, edges=edges, N=N):
        form, _ = L.mixed_numeric(nv, edges, tl, dirs)
        return L.dt_coef(form, N, e)
    vals = [L.face_integral(om, N, 4.0 ** -k, 4.0 ** -k, 1.0, m=8 if N == 3 else 6, width=math.log(4))
            for k in ([1, 3, 5, 7, 9] if N == 3 else [1, 3, 5, 7])]
    dec = all(abs(vals[i + 1]) < abs(vals[i]) for i in range(1, len(vals) - 1))
    check(name.split(":")[0] + ": (MA), conditions at kappa=mu=0 %s, Omega^mix|_{0} == 0, Omega^mix != 0 at kappa != 0, "
          "|K^{eps,1}| decreasing" % pr, ma and pr and zero0 and nonzero1 and dec and abs(vals[-1]) < 0.1 * max(map(abs, vals)),
          ", ".join("eps=4^-%d: %.3e%+.3ei" % (k, v.real, v.imag) for k, v in zip(([1, 3, 5, 7, 9] if N == 3 else [1, 3, 5, 7]), vals)))

# ====================================================================== prop:bdryclass
head("prop:bdryclass: Gamma 0-1-2-0, 0-3-2, 1-4; edges (0,1),(2,1),(2,0),(0,3),(3,2),(4,1); V_f={4}; t_e=e+1")
BE = [(0, 1), (2, 1), (2, 0), (0, 3), (3, 2), (4, 1)]
tb = [Fr(e + 1) for e in range(6)]
Vb = [0, 1, 2, 3]


def bdry_dirs(H, eta, bd=True):
    d0 = dict(kind="real", Vf=[4], uf=[0], kappa={v: 0 for v in Vb})
    if bd:
        d0["bdry"] = True
        d0["eta"] = [eta] * 6
    if H == 0:
        d1 = dict(kind="real", Vf=[4], uf=[0], kappa={v: 0 for v in Vb})
    else:
        lam = {v: 0 for v in Vb}
        lam[0], lam[3] = Fr(1), Fr(-1)              # B^T chi_{e3}, e3 = (0,3)
        d1 = dict(kind="hol", Vf=[4], zf=[0], zbf=[0], lam=lam, mu={v: 0 for v in Vb}, words=[0] * 6)
    return [d0, d1]


def coef_dict(groups, key):
    out = {}
    for (rep, Phi), F in groups.items():
        v = F.get(key, 0)
        if L.QI.c(v) != 0:
            assert Phi == L.QI(0)
            c, r = L.rep_to_sqrt(rep)
            out[r] = out.get(r, L.QI(0)) + L.QI.c(v) * c
    return out


def text_terms(terms):
    """sum a/(b sqrt(X)) -> {r: coefficient of sqrt(r)}."""
    out = {}
    for a, b, X in terms:
        s, r = L.squarefree_split(X)
        out[r] = out.get(r, L.QI(0)) + L.QI(Fr(a * s, b * X))
    return out


chi = []
for v in Vb:
    c = (-1) ** sum(1 for (p, q) in BE if p == v)
    for e, (p, q) in enumerate(BE):
        if v in (p, q):
            c *= -1
    chi.append(c)
sig = L.sigma_sets(5, BE, bdry_dirs(0, -1))[0]
Us = set()
for s in sig:
    B = L.Bsig_b(5, BE, [4], s)
    A = [[sum(B[e][i] * B[e][j] / tb[e] for e in range(6)) for j in range(4)] for i in range(4)]
    Us.add(L.det_exact(A) * math.prod(tb))
_, BF = gamma_F(5, BE, [4])
U1 = L.det_exact([[sum(BF[e][i] * BF[e][j] / tb[e] for e in range(6)) for j in range(4)] for i in range(4)]) * math.prod(tb)
check("U_1 = 63; chi_v = -1 (eta = -1)", U1 == 63 and chi == [-1] * 4, "U_1 = %s, chi = %s" % (U1, chi))
if Us != {215, 359}:
    disagree("prop:bdryclass proof 'U^sigma_0 in {215,359}'", "over sigma in Sigma (|Sigma| = %d): U^sigma_0 in %s"
             % (len(sig), sorted(int(u) for u in Us)))


def per_U_class(H, key):
    """sum of the sigma-terms of Omega^mix (coefficient of key), grouped by U^sigma_0."""
    terms, lab = L.mixed_terms(5, BE, tb, bdry_dirs(H, -1), exact=True)
    per = L.direction_terms(5, BE, tb, bdry_dirs(H, -1)[0], 0, lab, True)
    out = {}
    for (form, Ur, Uh, Phi), x in zip(terms, per):
        out.setdefault(x["U"], L.QI(0))
        out[x["U"]] = out[x["U"]] + L.QI.c(form.get(key, 0))
    return out


pu02 = per_U_class(0, 0b100111)
pu11 = per_U_class(1, 0b001111)
check("eta-weighted sigma-sum: classes U^sigma_0 = 63, 351 cancel; 215, 359 survive (both (H,T))",
      all(pu[63] == 0 and pu[351] == 0 and pu[215] != 0 and pu[359] != 0 for pu in (pu02, pu11)),
      "(0,2): %s; (1,1): %s" % ({k: str(v.re) for k, v in pu02.items()}, {k: str(v.re) for k, v in pu11.items()}))
K02 = 0b100111
K11 = 0b001111
g02, _ = L.mixed_exact_classes(5, BE, tb, bdry_dirs(0, -1))
g11, _ = L.mixed_exact_classes(5, BE, tb, bdry_dirs(1, -1))
c02 = coef_dict(g02, K02)
c11 = coef_dict(g11, K11)
e02 = text_terms([(-12, 1505, 215 * 63), (-24, 2513, 359 * 63)])
e11 = text_terms([(1112, 31605 * 63, 215), (88, 17591 * 63, 359)])
fmt = lambda c: " + ".join("(%s)sqrt(%d)" % (v.re if v.im == 0 else v, r) for r, v in sorted(c.items()))
check("(H,T)=(0,2): [Omega^mix]_{dt_0125} = -12/(1505 sqrt(215*63)) - 24/(2513 sqrt(359*63))", c02 == e02,
      "computed %s; text %s" % (fmt(c02), fmt(e02)))
check("(H,T)=(1,1), lambda = B^T chi_{e3}: [Omega^mix]_{dt_0123} = 1112/(31605*63 sqrt215) + 88/(17591*63 sqrt359)",
      c11 == e11, "computed %s; text %s" % (fmt(c11), fmt(e11)))
z_nb02 = omega_zero(5, BE, tb, bdry_dirs(0, -1, bd=False))
z_nb11 = omega_zero(5, BE, tb, bdry_dirs(1, -1, bd=False))
pr02 = predicates(5, BE, bdry_dirs(0, -1, bd=False))
pr11 = predicates(5, BE, bdry_dirs(1, -1, bd=False))
check("partial = empty: Omega^mix == 0; predicates hold: (0,2) %s, (1,1) %s" % (pr02, pr11),
      z_nb02 and z_nb11 and {"Z2", "Z3"} <= set(pr02) and {"Z3", "Z5"} <= set(pr11))
pb02 = predicates(5, BE, bdry_dirs(0, -1))
pb11 = predicates(5, BE, bdry_dirs(1, -1))
check("partial = {0}, eta = -1: no (Z0)-(Z5) declared (consistent with Omega^mix != 0)", not pb02 and not pb11,
      "(0,2) %s, (1,1) %s; sum m_a = %d, N-1 = 5" % (pb02, pb11, 2 * (6 - 4)))
gN02, _ = L.mixed_exact_classes(5, BE, tb, bdry_dirs(0, 1))
gN11, _ = L.mixed_exact_classes(5, BE, tb, bdry_dirs(1, 1))
n02 = coef_dict(gN02, K02)
n11 = coef_dict(gN11, K11)
chiN = []
for v in Vb:
    chiN.append((-1) ** sum(1 for (p, q) in BE if p == v))
zN = omega_zero(5, BE, tb, bdry_dirs(0, 1)) and omega_zero(5, BE, tb, bdry_dirs(1, 1))
predN = predicates(5, BE, bdry_dirs(0, 1))
log("   Neumann eta = +1: chi_v = %s; (Z0) declared: %s; Omega^mix == 0 for both (H,T): %s; dt_0125: %s; dt_0123: %s"
    % (chiN, "Z0" in predN, zN, fmt(n02) or "0", fmt(n11) or "0"))
flip02 = {r: (v if r == 1505 else -v) for r, v in e02.items()}
flip11 = {r: (v if r == 215 else -v) for r, v in e11.items()}
if not (n02 == flip02 and n11 == flip11):
    disagree("prop:bdryclass origin 'Neumann (eta=1): same moduli, second terms with opposite sign'",
             "eta = +1: chi = %s, (Z0) (chi_v = 1, kappa_v = 0) holds, Omega^mix == 0 for (0,2) and (1,1): %s" % (chiN, zN))

log("=" * 100)
log("v11b: %d FAIL, %d DISAGREE; wall %.1f s" % (NFAIL, NDIS, time.time() - T0))
