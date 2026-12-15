"""Second review sweep: evaluate() vs subject/fast vs closed forms vs brute force (review2/).

python3 sweep.py SECTION [SECTION ...]   sections: A B C D E F G   (each prints PASS/FAIL lines and a summary)
Replay: see REVIEW2.md (one guarded job per section).
"""
import random
import sys
import time
import traceback
from collections import Counter
from fractions import Fraction as F

import common
from common import graph, brute_admissible, random_tight, rand_lam, relabel, perm_sign, scale, same, fmt
from evaluate import evaluate, UnsupportedCase, sparsity_tight, SPARSITY_ROUTE
import fast
from htk import brute
from htk.spred import sp_reduce, NotSeriesParallel

SEED = 20261215
COUNT = Counter()
FAILS = []


def check(section, name, ok, detail=""):
    COUNT[section, bool(ok)] += 1
    tag = "PASS" if ok else "FAIL"
    print("%s %s %s %s" % (tag, section, name, detail), flush=True)
    if not ok:
        FAILS.append((section, name, detail))


def is_sp(G, D):
    try:
        sp_reduce(G, D=D)
        return True
    except NotSeriesParallel:
        return False


def admissible_graph(rng, D, n, multi=False, tries=4000):
    for _ in range(tries):
        E = random_tight(rng, D, n, multi=multi)
        nv = 1 + max(max(e) for e in E)
        if brute_admissible(nv, E, D):
            return E
    return None


def nonadmissible_graph(rng, D, n, tries=4000):
    for _ in range(tries):
        E = random_tight(rng, D, n, multi=True)
        nv = 1 + max(max(e) for e in E)
        if not brute_admissible(nv, E, D):
            return E
    return None


# ------------------------------------------------------------------ A: fast vs evaluate, random admissible graphs

def section_A():
    rng = random.Random(SEED + 1)
    plan = [(2, 1, 0), (2, 1, 1), (2, 2, 0), (2, 2, 1), (2, 3, 0), (3, 1, 0), (3, 1, 1), (3, 2, 0), (3, 2, 1),
            (3, 3, 0), (4, 1, 0), (4, 2, 0), (4, 2, 1), (2, 4, 1), (2, 4, 0)]
    for D, n, T in plan:
        H = D - T
        for rep in range(4 if n <= 2 else 2):
            E = admissible_graph(rng, D, n, multi=False)
            if E is None:
                continue
            G = graph(E)
            lam = rand_lam(rng, G.nv, H, lo=-9, hi=9, den=5)
            t0 = time.time()
            try:
                r = evaluate(E, H, T, lam, rss_limit=1500, wall_limit=240)
            except Exception as e:  # noqa: BLE001
                check("A", "evaluate D=%d n=%d T=%d %s" % (D, n, T, E), False, "EXC %s %s" % (type(e).__name__, e))
                continue
            te = time.time() - t0
            if r.kind != "exact":
                print("SKIP A D=%d n=%d T=%d: evaluate kind %s (%s)" % (D, n, T, r.kind, r.evidence.get("reason")))
                continue
            t0 = time.time()
            try:
                f = fast.evaluate_fast(E, H, T, lam)
                route = fast.LAST.get("route")
            except Exception as e:  # noqa: BLE001
                check("A", "fast D=%d n=%d T=%d %s lam=%s" % (D, n, T, E, lam), False,
                      "EXC %s %s; evaluate %s" % (type(e).__name__, e, fmt(r.value)))
                continue
            tf = time.time() - t0
            check("A", "fast = evaluate D=%d n=%d (H,T)=(%d,%d) sp=%s" % (D, n, H, T, is_sp(G, D)), same(f, r.value),
                  "eval %s [%s %.1fs] fast %s [%s %.1fs] E=%s lam=%s" % (fmt(r.value), r.method, te, fmt(f), route, tf,
                                                                     E, [[str(x) for x in row] for row in lam]))
            # covariance of fast: relabel pi, reverse R, permute edges sigma
            nv = G.nv
            perm = list(range(nv))
            rng.shuffle(perm)
            E2, lam2 = relabel(E, lam, H, perm)
            R = [e for e in range(len(E)) if rng.random() < 0.5]
            E2 = [(b, a) if e in R else (a, b) for e, (a, b) in enumerate(E2)]
            sig = list(range(len(E)))
            rng.shuffle(sig)
            E2 = [E2[s] for s in sig]
            want = scale(r.value, perm_sign(perm) ** D * perm_sign(sig) ** (D + 1) * (-1) ** (D * len(R)))
            try:
                f2 = fast.evaluate_fast(E2, H, T, lam2)
                route2 = fast.LAST.get("route")
            except Exception as e:  # noqa: BLE001
                check("A", "fast covariance D=%d n=%d T=%d %s" % (D, n, T, E2), False, "EXC %s %s" % (type(e).__name__, e))
                continue
            check("A", "fast covariance D=%d n=%d (H,T)=(%d,%d)" % (D, n, H, T), same(f2, want),
                  "want %s fast %s [%s] E2=%s" % (fmt(want), fmt(f2), route2, E2))


# ------------------------------------------------------------------ B: sparsity zero beyond the tests

def section_B():
    rng = random.Random(SEED + 2)
    for D in (2, 3, 4, 5, 6):
        for n in (1, 2, 3):
            if D * n + 1 > 19:
                continue
            for rep in range(3):
                E = nonadmissible_graph(rng, D, n)
                if E is None:
                    continue
                G = graph(E)
                for T in range(0, min(D, 2) + 1):
                    H = D - T
                    lam = rand_lam(rng, G.nv, H) if H else None
                    word = [(rng.randrange(G.ne), rng.randrange(H)) for _ in range(rng.randrange(3))] if H else []
                    r = evaluate(E, H, T, lam, word=word)
                    ok = r.value == {} and r.route == SPARSITY_ROUTE
                    detail = "route %s" % r.route
                    if not word:
                        f = fast.evaluate_fast(E, H, T, lam)
                        ok = ok and f == {}
                        detail += ", fast %s" % fast.LAST.get("route")
                    if T <= 1 and H and G.ne <= 13:
                        t = [F(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(G.ne)]
                        d = brute.density(G, t, lam, T=T).coeff
                        ok = ok and d == 0
                        detail += ", brute.density %s" % d
                    check("B", "non-admissible D=%d n=%d (H,T)=(%d,%d) |w|=%d" % (D, n, H, T, len(word)), ok,
                          detail + " E=%s" % E)
    # admissible controls at D = 5, 6 (pebble = brute, density != 0)
    for D in (5, 6):
        for rep in range(3):
            E = admissible_graph(rng, D, 2)
            if E is None:
                continue
            G = graph(E)
            ok = sparsity_tight(G, D) and fast.admissible(G, D)
            t = [F(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(G.ne)]
            lam = rand_lam(rng, G.nv, D)
            d = brute.density(G, t, lam, T=0).coeff
            check("B", "admissible control D=%d n=2: pebble tight (evaluate, fast), brute.density != 0" % D,
                  ok and d != 0, "density %s E=%s" % (d, E))


# ------------------------------------------------------------------ C: words, dipole shortcut, cross-method

def dipole_lam(rng, G, H, edge, comp):
    s = F(rng.choice([-3, -2, -1, 1, 2, 3]), rng.randint(1, 3))
    a, b = G.edges[edge]
    full = [[F(rng.randint(-4, 4), rng.randint(1, 3)) for _ in range(H)] for _ in range(G.nv)]
    for v in range(G.nv):
        full[v][comp] = s * ((v == a) - (v == b))
    for i in range(H):
        if i != comp:
            full[-1][i] = -sum(full[v][i] for v in range(G.nv - 1))
    return [row for row in full[:-1]]


def section_C():
    rng = random.Random(SEED + 3)
    for D, n in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (2, 4), (4, 1)]:
        H, T = D, 0
        for rep in range(4):
            E = admissible_graph(rng, D, n)
            if E is None:
                continue
            G = graph(E)
            sp = is_sp(G, D)
            e0, c0 = rng.randrange(G.ne), rng.randrange(H)
            lam = dipole_lam(rng, G, H, e0, c0)
            # words allowed by htk _dipole_word: every slot on edge e0 or in component c0
            word = [(e0, c0)] * rng.randint(1, 2)
            for _ in range(rng.randint(0, 2)):
                word.append((e0, rng.randrange(H)) if rng.random() < 0.5 else (rng.randrange(G.ne), c0))
            vals = {}
            for m in (["auto", "series-parallel", "periods"] if sp else ["auto", "periods"]):
                try:
                    r = evaluate(E, H, T, lam, word=word, method=m, rss_limit=1500, wall_limit=240)
                    vals[m] = (r.value if r.kind == "exact" else None, r.method)
                except UnsupportedCase as e:
                    vals[m] = (None, "Unsupported: %s" % str(e)[:60])
            exact = [v for v, _ in vals.values() if v is not None]
            ok = len(exact) >= 2 and all(same(v, exact[0]) for v in exact)
            check("C", "dipole word D=%d n=%d sp=%s |w|=%d methods agree" % (D, n, sp, len(word)), ok,
                  " | ".join("%s: %s [%s]" % (m, None if v is None else fmt(v), lab) for m, (v, lab) in vals.items())
                  + " E=%s lam=%s word=%s" % (E, [[str(x) for x in r] for r in lam], word))


# ------------------------------------------------------------------ D: T = 1 fast routes (t1mod / symbolic / sp) with large sources

def section_D(plan=None):
    rng = random.Random(SEED + 4)
    for D, n, big in plan or [(2, 2, False), (2, 2, True), (3, 2, False), (3, 2, True), (4, 2, True), (2, 4, False),
                              (2, 4, True)]:   # (3, 4, False): bug09 (label-dependent cost); section D9
        H, T = D - 1, 1
        for rep in range(3 if n == 2 else 2):
            E = admissible_graph(rng, D, n)
            if E is None:
                continue
            G = graph(E)
            if big:
                lam = [[F(rng.randint(-10 ** 6, 10 ** 6), rng.randint(1, 10 ** 3)) for _ in range(H)]
                       for _ in range(G.nv - 1)]
            else:
                lam = rand_lam(rng, G.nv, H)
            res = {}
            for route in (None, "symbolic", "sp"):
                if route == "sp" and not is_sp(G, D):
                    continue
                t0 = time.time()
                try:
                    v = fast.evaluate_fast(E, H, T, lam, route=route)
                    res[route] = (v, fast.LAST.get("route"), time.time() - t0)
                except Exception as e:  # noqa: BLE001
                    res[route] = (None, "EXC %s %s" % (type(e).__name__, str(e)[:80]), time.time() - t0)
            ev = None
            if n == 2 or (D == 2 and not big):
                try:
                    r = evaluate(E, H, T, lam, rss_limit=1500, wall_limit=300)
                    if r.kind == "exact":
                        ev = r.value
                        res["evaluate"] = (r.value, r.method, 0)
                except Exception as e:  # noqa: BLE001
                    res["evaluate"] = (None, "EXC %s" % e, 0)
            vals = [v for v, _, _ in res.values() if v is not None]
            ok = len(vals) >= 2 and all(same(v, vals[0]) for v in vals) and all(v is not None for v, _, _ in res.values())
            check("D", "T=1 D=%d n=%d big=%s: t1mod = symbolic (= sp) (= evaluate)" % (D, n, big), ok,
                  " | ".join("%s: %s [%s %.1fs]" % (k, None if v is None else fmt(v), lab, s)
                             for k, (v, lab, s) in res.items()) + " E=%s" % (E,))


# ------------------------------------------------------------------ E: input validation (README sections 1, 5)

def raises(fn):
    try:
        r = fn()
        return None, r
    except Exception as e:  # noqa: BLE001
        return e, None


def section_E():
    dbl = [(0, 1), (0, 1), (0, 2), (2, 3), (3, 4), (4, 5), (5, 1)]   # non-admissible, N=7, n=2, D=3
    tri = [(0, 1), (1, 2), (2, 0)]                                   # C_3, (2,0)
    good = [[F(1), F(0)], [F(0), F(1)], [F(0)] * 2, [F(1), F(1)], [F(0), F(1)]]
    cases = [
        ("float lam on a sparsity-zero graph", lambda: evaluate(dbl, 3, 0, [[0.5, 1.0, 0.0]] * 5),
         (ValueError, TypeError)),   # README section 5: TypeError for float data (= control on C_3); fixes 2026-12-14
        ("lam=None at H=3 on a sparsity-zero graph", lambda: evaluate(dbl, 3, 0, None), ValueError),
        ("lam with 2 rows (nv=6) on a sparsity-zero graph", lambda: evaluate(dbl, 3, 0, [[1, 0, 0]] * 2), ValueError),
        ("unbalanced nv rows on a sparsity-zero graph", lambda: evaluate(dbl, 3, 0, [[1, 0, 0]] * 6), ValueError),
        ("control: float lam on C_3 (2,0)", lambda: evaluate(tri, 2, 0, [[0.5, 1.0], [1, 2]]), (ValueError, TypeError)),
        ("control: lam=None on C_3 (2,0)", lambda: evaluate(tri, 2, 0, None), ValueError),
        ("word slot edge 0.7 (non-integer edge index)", lambda: evaluate(tri, 2, 0, [[1, 2], [3, 4]], word=[(0.7, 0)]),
         ValueError),
        ("boundary with word {(0,0): 0} (power 0 = empty word, README section 1)",
         lambda: evaluate([(0, 1)], 0, 1, None, word={(0, 0): 0}, boundary={"t": [1], "eta": 1, "vertices": [1]}),
         None),
        ("fast: dict lam with unbalanced root row", lambda: fast.evaluate_fast(tri, 2, 0, {0: [1, 2], 1: [3, 4], 2: [0, 0]}),
         ValueError),
        ("fast: float lam", lambda: fast.evaluate_fast(tri, 2, 0, [[0.1, 1], [3, 4]]), (ValueError, TypeError)),
        ("fast: word {(0,0): 0}", lambda: fast.evaluate_fast(tri, 2, 0, [[1, 2], [3, 4]], word={(0, 0): 0}), None),
    ]
    for name, fn, want in cases:
        err, r = raises(fn)
        if want is None:
            ok = err is None
        else:
            ok = isinstance(err, want)
        got = ("%s: %s" % (type(err).__name__, str(err)[:90])) if err is not None else \
            ("value %s" % (fmt(r.value) if hasattr(r, "value") and isinstance(r.value, dict) and r.kind != "form"
                           else (r.kind if hasattr(r, "kind") else r)))
        check("E", name, ok, "expected %s, got %s" % (getattr(want, "__name__", want), got))
    # word edge index truncation: value equals the word on edge 0
    a = evaluate(tri, 2, 0, [[1, 2], [3, 4]], word=[(0, 0)]).value
    err, b = raises(lambda: evaluate(tri, 2, 0, [[1, 2], [3, 4]], word=[(0.7, 0)]))
    if err is None:
        check("E", "word (0.7, 0) silently evaluated as (0, 0)", False, "K[(0.7,0)] = %s = K[(0,0)] = %s" % (
            fmt(b.value), fmt(a)))


# ------------------------------------------------------------------ F: boundary closed forms (Theorem 4.7, one edge)

def form_value(r):
    import sympy as sp
    expr = r.as_sympy()
    syms = sorted(expr.free_symbols, key=str)
    scalar = expr.subs({s: 0 for s in syms})
    return sp.nsimplify(sp.simplify(scalar)), syms


def section_F():
    import sympy as sp
    rng = random.Random(SEED + 6)
    for trial in range(12):
        t = F(rng.randint(1, 9), rng.randint(1, 5))
        h = F(rng.randint(0, 6), rng.randint(1, 3))
        kap = F(rng.randint(-4, 4), rng.randint(1, 3))
        edge = rng.choice([(0, 1), (1, 0)])
        # vertex 0 integrated on [0, inf) (kappa_0), vertex 1 fixed at height h
        out0 = 1 if edge == (0, 1) else 0
        for eta in (1, -1):
            chi = (-1) ** out0 * eta
            if chi == 1 and kap == 0:
                continue
            r = evaluate([edge], 0, 1, None, kappa=[[kap], [0]], boundary={"t": [t], "eta": eta, "vertices": {1: h}})
            val, syms = form_value(r)
            T_, H_, K_ = sp.Rational(t.numerator, t.denominator), sp.Rational(h.numerator, h.denominator), \
                sp.Rational(kap.numerator, kap.denominator)
            if edge == (0, 1):
                want = sp.cos(2 * K_ * H_) * sp.exp(-K_ ** 2 * T_) if eta == 1 else \
                    sp.I * sp.sin(2 * K_ * H_) * sp.exp(-K_ ** 2 * T_)
            else:   # p = P(h - u) + eta P(h + u): du-coefficient -g(u-h) + eta g(u+h)
                want = -(sp.I * sp.sin(2 * K_ * H_)) * sp.exp(-K_ ** 2 * T_) if eta == 1 else \
                    -sp.cos(2 * K_ * H_) * sp.exp(-K_ ** 2 * T_)
            diff = complex(sp.N(val - want, 30))
            check("F", "one edge %s, vertex 1 fixed at h, eta=%d, kappa_0=%s: closed form" % (edge, eta, kap),
                  abs(diff) < 1e-20, "formula %s, closed form %s, |diff| %.2e (t=%s, h=%s)" % (
                      val, sp.simplify(want), abs(diff), t, h))


# ------------------------------------------------------------------ G: cost_estimate route vs evaluate dispatch

def section_G():
    from evaluate import cost_estimate
    tri = [(0, 1), (1, 2), (2, 0)]
    th = [(0, 1), (0, 1), (0, 1)]
    cases = [
        ("tree with 2 edges (1,0)", [(0, 1), (1, 2)], 1, 0, [[1], [2]], {}),
        ("theta (0,1) cutoffs + method=oracle", th, 0, 1, None, dict(cutoffs=(2, 14), method="oracle")),
        ("C_3 (2,0) kappa given at T=0", tri, 2, 0, [[1, 2], [3, 4]], dict(kappa=[[1], [2]])),
        ("C_3 (2,0) method='bogus'", tri, 2, 0, [[1, 2], [3, 4]], dict(method="bogus")),
        ("C_3 (2,0) boundary + method=series", tri, 2, 0, [[1, 2], [3, 4]],
         dict(boundary={"t": [1, 1, 1], "eta": 1}, method="series")),
        ("C_3 (2,0) word slot in a real direction index 2 >= H+T", tri, 2, 0, [[1, 2], [3, 4]], dict(word=[(0, 2)])),
        ("disconnected graph (n=0 count), (1,0)", [(0, 1), (2, 3), (2, 3)], 1, 0, [[1], [2], [3]], {}),
    ]
    for name, E, H, T, lam, kw in cases:
        ce_err, ce = raises(lambda: cost_estimate(E, H, T, lam, **kw))
        ev_err, ev = raises(lambda: evaluate(E, H, T, lam, **kw))
        ce_s = "%s: %s" % (type(ce_err).__name__, str(ce_err)[:70]) if ce_err else "route %s" % ce["route"]
        ev_s = "%s: %s" % (type(ev_err).__name__, str(ev_err)[:70]) if ev_err else "method %s" % ev.method
        ok = (ce_err is None) == (ev_err is None) and (ce_err is None or type(ce_err) is type(ev_err))
        check("G", "cost_estimate vs evaluate: %s" % name, ok, "cost_estimate %s | evaluate %s" % (ce_s, ev_s))


# ------------------------------------------------------------------ H: atlas non-SP graphs, random sources, covariance

def section_H(plan=None, t1_d3n4=False):
    import json
    rng = random.Random(SEED + 8)
    gs = json.load(open(common.REPO / "subject/atlas/graphs.json"))["graphs"]
    plan = plan or [("D2n3", 9, 120), ("D2n4", 6, 120), ("D3n3", 6, 120), ("D4n2", 3, 120), ("D4n3", 3, 120),
                    ("D5n2", 2, 120), ("D3n4", 2, 240), ("D5n3", 2, 120)]
    for fam, count, wall in plan:
        D, n = int(fam[1]), int(fam[3])
        pool = [g for g in gs if g["D"] == D and g["n"] == n and not g["sp"]]
        if not pool:
            print("SKIP H %s: no non-SP graph" % fam)
            continue
        for rep in range(count):
            g = rng.choice(pool)
            # D3n4 at (2,1): polarization route of fast exceeds 2 GB on some labellings (bug09); T = 0 only
            for T in ((0, 1) if n % 2 == 0 and (fam != "D3n4" or t1_d3n4) else (0,)):
                H = D - T
                E0 = [tuple(e) for e in g["edges"]]
                nv = g["nv"]
                perm = list(range(nv))
                rng.shuffle(perm)
                R = [e for e in range(len(E0)) if rng.random() < 0.5]
                sig = list(range(len(E0)))
                rng.shuffle(sig)
                lam = rand_lam(rng, nv, H, lo=-6, hi=6, den=3)
                E2, lam2 = relabel(E0, lam, H, perm)
                E2 = [(b, a) if e in R else (a, b) for e, (a, b) in enumerate(E2)]
                E2 = [E2[s] for s in sig]
                c = perm_sign(perm) ** D * perm_sign(sig) ** (D + 1) * (-1) ** (D * len(R))
                # evaluate first: no exact value -> fast not run (FAST.md section 5 limits; D3n4-85 (3,0))
                t0 = time.time()
                try:
                    r = evaluate(E2, H, T, lam2, rss_limit=1500, wall_limit=wall, escalate=False)
                except Exception as e:  # noqa: BLE001
                    print("SKIP H %s evaluate EXC %s" % (g["id"], e))
                    continue
                te = time.time() - t0
                if r.kind != "exact":
                    print("SKIP H %s (H,T)=(%d,%d): evaluate %s %s [%.1fs]" % (g["id"], H, T, r.method, r.evidence.get("reason"), te))
                    continue
                t0 = time.time()
                try:
                    f1 = fast.evaluate_fast(E0, H, T, lam)
                    r1 = fast.LAST.get("route")
                    f2 = fast.evaluate_fast(E2, H, T, lam2)
                    r2 = fast.LAST.get("route")
                except Exception as e:  # noqa: BLE001
                    check("H", "fast %s %s (H,T)=(%d,%d)" % (fam, g["id"], H, T), False, "EXC %s %s" % (type(e).__name__, e))
                    continue
                tf = time.time() - t0
                check("H", "fast covariance %s (H,T)=(%d,%d) [%s/%s]" % (g["id"], H, T, r1, r2), same(f2, scale(f1, c)),
                      "fast %s, transformed %s, factor %d" % (fmt(f1), fmt(f2), c))
                check("H", "fast = evaluate %s (H,T)=(%d,%d) [%s]" % (g["id"], H, T, r.method), same(f2, r.value),
                      "evaluate %s [%.1fs] fast %s [%.1fs]" % (fmt(r.value), te, fmt(f2), tf))


# ------------------------------------------------------------------ I: degenerate / sparse sources, fast vs evaluate

def sparse_sources(rng, nv, H, kind):
    rows = [[F(0)] * H for _ in range(nv)]
    if kind == "zero":
        pass
    elif kind == "one-vertex":
        v = rng.randrange(nv - 1)
        rows[v] = [F(rng.choice([-3, -1, 1, 2]), rng.randint(1, 3)) for _ in range(H)]
    elif kind == "pair":
        a, b = rng.sample(range(nv), 2)
        for i in range(H):
            s = F(rng.choice([-3, -1, 1, 2]), rng.randint(1, 3))
            rows[a][i] += s
            rows[b][i] -= s
    elif kind == "zero-component":
        for v in range(nv):
            rows[v] = [F(rng.randint(-4, 4), rng.randint(1, 3)) for _ in range(H)]
        for v in range(nv):
            rows[v][0] = F(0)
    elif kind == "collinear":
        base = [F(rng.randint(-4, 4), rng.randint(1, 3)) for _ in range(nv)]
        for v in range(nv):
            rows[v] = [base[v] * (i + 1) for i in range(H)]
    for i in range(H):
        rows[-1][i] = -sum(rows[v][i] for v in range(nv - 1))
    return rows[:-1]


def section_I():
    import json
    rng = random.Random(SEED + 9)
    gs = json.load(open(common.REPO / "subject/atlas/graphs.json"))["graphs"]
    pick = []
    for fam, cnt in [((2, 2), 1), ((2, 3), 3), ((2, 4), 4), ((3, 2), 2), ((3, 3), 4), ((4, 2), 2), ((4, 3), 2)]:
        pool = [g for g in gs if (g["D"], g["n"]) == fam]
        nonsp = [g for g in pool if not g["sp"]]
        pick += rng.sample(nonsp, min(cnt, len(nonsp))) + rng.sample(pool, 1)
    for g in pick:
        D, n = g["D"], g["n"]
        E = [tuple(e) for e in g["edges"]]
        for T in ((0, 1) if n % 2 == 0 else (0,)):
            H = D - T
            if H == 0:
                continue
            for kind in ("zero", "one-vertex", "pair", "zero-component", "collinear"):
                if kind == "zero-component" and H < 2:
                    continue
                lam = sparse_sources(rng, g["nv"], H, kind)
                res = {}
                try:
                    res["fast"] = (fast.evaluate_fast(E, H, T, lam), fast.LAST.get("route"))
                except Exception as e:  # noqa: BLE001
                    res["fast"] = (None, "EXC %s: %s" % (type(e).__name__, str(e)[:70]))
                try:
                    r = evaluate(E, H, T, lam, rss_limit=1500, wall_limit=120, escalate=False)
                    res["evaluate"] = (r.value if r.kind == "exact" else None, r.method)
                except Exception as e:  # noqa: BLE001
                    res["evaluate"] = (None, "EXC %s: %s" % (type(e).__name__, str(e)[:70]))
                if res["evaluate"][0] is None and not res["evaluate"][1].startswith("EXC"):
                    print("SKIP I %s (H,T)=(%d,%d) %s: evaluate %s" % (g["id"], H, T, kind, res["evaluate"][1]))
                    continue
                ok = res["fast"][0] is not None and res["evaluate"][0] is not None and same(res["fast"][0], res["evaluate"][0])
                check("I", "%s sp=%s (H,T)=(%d,%d) sources %s: fast = evaluate" % (g["id"], g["sp"], H, T, kind), ok,
                      " | ".join("%s: %s [%s]" % (k, None if v is None else fmt(v), lab) for k, (v, lab) in res.items())
                      + " lam=%s" % [[str(x) for x in row] for row in lam])


# ------------------------------------------------------------------ J: Kirchhoff conservation with words, non-SP routes

def section_J():
    import json
    rng = random.Random(SEED + 10)
    gs = {g["id"]: g for g in json.load(open(common.REPO / "subject/atlas/graphs.json"))["graphs"]}
    plan = [("D2n3-1", 2, 0), ("D2n3-3", 2, 0), ("D2n4-1", 1, 1), ("D2n4-6", 1, 1), ("D3n2-1", 2, 1), ("D3n3-2", 3, 0),
            ("D2n2-1", 1, 1)]
    for gid, H, T in plan:
        g = gs[gid]
        E = [tuple(e) for e in g["edges"]]
        nv, N = g["nv"], len(E)
        lam = rand_lam(rng, nv, H, lo=-4, hi=4, den=3)
        full = [list(r) for r in lam] + [[-sum(r[i] for r in lam) for i in range(H)]]
        w = [(rng.randrange(N), rng.randrange(H)) for _ in range(rng.randint(0, 1))]
        i = rng.randrange(H)
        v = rng.randrange(nv)
        try:
            base = evaluate(E, H, T, lam, word=w, rss_limit=1500, wall_limit=200, escalate=False)
            if base.kind != "exact":
                print("SKIP J %s: %s" % (gid, base.method))
                continue
            acc = {}
            meths = Counter()
            for e, (a, b) in enumerate(E):
                Bev = (v == a) - (v == b)
                if not Bev:
                    continue
                r = evaluate(E, H, T, lam, word=w + [(e, i)], rss_limit=1500, wall_limit=200, escalate=False)
                meths[r.method] += 1
                if r.kind != "exact":
                    raise RuntimeError("no exact value for slot %s: %s" % ((e, i), r.method))
                for k, c in r.value.items():
                    acc[k] = acc.get(k, F(0)) + Bev * c
            want = scale(base.value, full[v][i])
            check("J", "conservation %s (H,T)=(%d,%d) |w|=%d vertex %d comp %d" % (gid, H, T, len(w), v, i), same(acc, want),
                  "sum_e B_ev K[w,(e,i)] = %s, lam_v^i K[w] = %s; methods %s/%s" % (fmt(acc), fmt(want), base.method, dict(meths)))
        except Exception as e:  # noqa: BLE001
            check("J", "conservation %s" % gid, False, "EXC %s %s" % (type(e).__name__, e))


# ------------------------------------------------------------------ K: atlas db.json (exact 'fixed' entries): evaluate (words) and fast

def section_K():
    import json
    rng = random.Random(SEED + 11)
    db = json.load(open(common.REPO / "subject/atlas/db.json"))
    gmap = {g["id"]: g for g in db["graphs"]}
    vals = [v for v in db["values"] if v["kind"] == "fixed" and v["status"] == "exact" and v["kappa"] is None]
    del db

    def cls(v):
        return int(v["id"][1]), int(v["id"].split("n")[1].split("-")[0]), v["T"], bool(v["word"])

    plan = {(2, 2, 0, True): 6, (2, 3, 0, True): 10, (2, 4, 0, True): 10, (2, 4, 1, True): 10, (3, 3, 0, True): 10,
            (4, 2, 1, True): 1, (5, 3, 0, True): 3, (2, 3, 1, False): 3, (2, 4, 1, False): 8, (3, 3, 0, False): 6,
            (3, 3, 1, False): 4, (4, 3, 0, False): 6, (5, 3, 0, False): 4, (2, 5, 1, False): 4, (2, 5, 0, False): 4}
    by = {}
    for v in vals:
        by.setdefault(cls(v), []).append(v)
    for key, cnt in plan.items():
        pool = by.get(key, [])
        for v in rng.sample(pool, min(cnt, len(pool))):
            g = gmap[v["id"]]
            E = [tuple(e) for e in g["edges"]]
            H, T = v["H"], v["T"]
            lam = [[F(x) for x in row] for row in v["sources"]] if H else None
            word = {(e, i): p for e, i, p in v["word"]}
            want = {k: F(x) for k, x in v["value"].items()}
            res = {}
            try:
                r = evaluate(E, H, T, lam, word=word or None, rss_limit=1500, wall_limit=120, escalate=False)
                res["evaluate"] = (r.value if r.kind == "exact" else None, r.method)
            except Exception as e:  # noqa: BLE001
                res["evaluate"] = (None, "EXC %s: %s" % (type(e).__name__, str(e)[:60]))
            if not word:
                try:
                    res["fast"] = (fast.evaluate_fast(E, H, T, lam), fast.LAST.get("route"))
                except Exception as e:  # noqa: BLE001
                    res["fast"] = (None, "EXC %s: %s" % (type(e).__name__, str(e)[:60]))
            got = [x for x, _ in res.values() if x is not None]
            if not got:
                print("SKIP K %s %s: %s" % (v["uid"], v["id"], res))
                continue
            ok = all(x is not None and same(x, want) for x, lab in res.values() if not lab.startswith(("holomorphic", "local-fourier")))
            check("K", "db %s %s (H,T)=(%d,%d) |w|=%d" % (v["uid"], v["id"], H, T, sum(word.values())), ok,
                  "stored %s | %s" % (fmt(want), " | ".join("%s: %s [%s]" % (k, None if x is None else fmt(x), lab)
                                                          for k, (x, lab) in res.items())))


# D9, H9 (added with the fixes, REVIEW2.md 'Fixes'): the cases excluded above for finding 9
SECTIONS = {"D9": lambda: section_D([(3, 4, False)]), "H9": lambda: section_H(t1_d3n4=True),   # H9 = runs 1, 2 of H
            "K": section_K, "J": section_J, "I": section_I, "H": section_H, "A": section_A, "B": section_B, "C": section_C, "D": section_D, "E": section_E, "F": section_F, "G": section_G}

if __name__ == "__main__":
    t0 = time.time()
    for s in sys.argv[1:]:
        try:
            SECTIONS[s]()
        except Exception:  # noqa: BLE001
            traceback.print_exc()
            check(s, "section crashed", False)
    print("SUMMARY", " ".join("%s:%s=%d" % (s, "pass" if ok else "fail", c) for (s, ok), c in sorted(COUNT.items())),
          "wall %.1f s" % (time.time() - t0))
    for f in FAILS:
        print("FAILED", f)
