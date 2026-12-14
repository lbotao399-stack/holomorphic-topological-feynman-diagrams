"""Tests of evaluate():  python3 tests.py [--quick]  ->  PASS/FAIL per test, exit 0 iff all pass.

Groups: closed forms | atlas sample | T=1 | kappa != 0 | T >= 2 zero | fixed vertices | series | errors.
"""
import json
import random
import signal
import sys
import time
from fractions import Fraction as F
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from evaluate import evaluate, UnsupportedCase, canonical_label, REPO, _load  # noqa: E402

from htk.graph import polygon, theta, Graph  # noqa: E402
from htk import brute, catalog  # noqa: E402
from htk.linalg import det  # noqa: E402

SEED = 20261214
BUDGET = 6
RESULTS = []


def report(name, ok, detail=""):
    RESULTS.append((name, ok))
    print("%s  %s%s" % ("PASS" if ok else "FAIL", name, ("  " + detail) if detail else ""), flush=True)


class Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise Timeout()


def run(name, fn, limit=600):
    """fn() -> (ok, detail).  Exceptions and timeouts are FAIL."""
    t = time.time()
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(limit)
    try:
        ok, detail = fn()
    except Timeout:
        ok, detail = False, "TIMEOUT %ds" % limit
    except Exception as e:  # noqa: BLE001
        ok, detail = False, "%s: %s" % (type(e).__name__, e)
    finally:
        signal.alarm(0)
    report(name, ok, "%s [%.2fs]" % (detail, time.time() - t))


def expect_raises(exc, substring, fn):
    def inner():
        try:
            fn()
        except exc as e:
            return substring in str(e), "%s: %s" % (type(e).__name__, str(e)[:110])
        except Exception as e:  # noqa: BLE001
            return False, "wrong exception %s: %s" % (type(e).__name__, e)
        return False, "no exception"
    return inner


def fstr(d):
    return "{%s}" % ", ".join("%s: %s" % (k, v) for k, v in sorted(d.items()))


def rand_rows(rng, rows, H, lo=-5, hi=5):
    return [[F(rng.randint(lo, hi), rng.randint(1, 3)) for _ in range(H)] for _ in range(rows)]


# ============================================================================ 1 closed forms

def closed_forms():
    rng = random.Random(SEED)
    for H in range(2, 6):
        for k in range(3):
            lam = rand_rows(rng, H, H)
            want = {"1": F((-1) ** H) * det(lam) / factorial(H)}
            want = {a: b for a, b in want.items() if b}

            def f(H=H, lam=lam, want=want):
                r = evaluate(polygon(H + 1).edges, H, 0, lam)
                return r.value == want and r.kind == "exact", "C_%d H=%d K=%s method=%s" % (
                    H + 1, H, fstr(r.value), r.method)
            run("closed form polygon C_%d, H=%d, sources #%d: K=(-1)^H det/H!" % (H + 1, H, k), f)

    def theta111():
        G, _ = theta(1, 1, 1)
        r = evaluate(G.edges, 0, 1, None)
        return r.value == {"pi^1": F(1)}, "K=%s method=%s" % (fstr(r.value), r.method)
    run("closed form theta(1,1,1) at (H,T)=(0,1): K = pi", theta111)


# ============================================================================ 2 atlas sample

EXCLUDED = {  # subject/atlas/validate.log
    "V0659": "NOVALUE (ExactHolomorphicCubeSeries)", "V0660": "NOVALUE", "V0661": "NOVALUE",
    "V0603": "NOVALUE", "V0598": "NOVALUE",
    "V0383": "validate.log GUARD KILL rss 2338 MB", "V0353": "validate.log GUARD KILL wall 300 s",
}
NO_EXACT = {  # measured: polynomial_budget 1 and 6 -> cube series (51 s, 553 MB); 20 -> GUARD KILL 2849 MB, 467 s
    "V0444": "bulk3-completion D3n5-220",
}


def det_sum_value(entry, lam):
    H = entry["H"]
    total = {}
    for term in entry["value"]:
        prod = F(1)
        for factor in term["factors"]:
            cols = []
            for col in factor:
                vec = []
                for block in col:
                    v = [F(0)] * H
                    for vert, c in block.items():
                        for a in range(H):
                            v[a] += F(c) * lam[int(vert)][a]
                    vec.extend(v)
                cols.append(vec)
            prod *= det([[cols[j][i] for j in range(len(cols))] for i in range(len(cols[0]))])
        for k, c in term["coeff"].items():
            total[k] = total.get(k, F(0)) + F(c) * prod
    return {k: v for k, v in total.items() if v}


def atlas_case(entry):
    rng = random.Random("%s-%s" % (SEED, entry["vid"]))
    H, T, nv = entry["H"], entry["T"], entry["graph"]["nv"]
    c = entry.get("to_htk", 1)
    if entry["kind"] == "fixed":
        lam = [[F(x) for x in row] for row in entry["sources"]]
        stored = {k: F(v) for k, v in entry["value"].items() if F(v)}
    else:
        lam = [[F(0)] * H for _ in range(nv)]
        sup = entry["support"]
        for v in sup[:-1]:
            lam[v] = [F(rng.randint(-4, 4)) for _ in range(H)]
        lam[sup[-1]] = [-sum(lam[v][a] for v in sup[:-1]) for a in range(H)]
        stored = det_sum_value(entry, lam)
    want = {}
    for k, v in stored.items():
        key = canonical_label(k)
        want[key] = want.get(key, F(0)) + c * v
    want = {k: v for k, v in want.items() if v}
    return lam, want


def atlas_sample(per_family=3):
    V = json.loads((REPO / "subject/atlas/values.json").read_text())["values"]
    fams = {}
    for e in V:
        if e["vid"] not in EXCLUDED and not (e["family"] == "theta" and e["T"] == 1):
            fams.setdefault(e["family"], []).append(e)
    rng = random.Random(SEED)
    sample = []
    for fam in sorted(fams):
        sample += rng.sample(fams[fam], min(per_family, len(fams[fam])))
    return sample


def atlas(per_family):
    sample = atlas_sample(per_family)
    print("# atlas sample: %d entries, %d families, seed %d; excluded %s" % (
        len(sample), len({e["family"] for e in sample}), SEED, sorted(EXCLUDED)), flush=True)
    print("# recomputed exactly: %d; dispatch-only (no exact value within 3000 MB): %s" % (
        sum(e["vid"] not in NO_EXACT for e in sample), [e["vid"] for e in sample if e["vid"] in NO_EXACT]),
        flush=True)
    for e in sample:
        def f(e=e):
            lam, want = atlas_case(e)
            r = evaluate(e["graph"]["edges"], e["H"], e["T"], lam)
            if e["vid"] in NO_EXACT:
                return r.kind == "series" and r.method == "holomorphic-cube-series", \
                    "NO_EXACT (budget x6 series, x20 > 2849 MB): method=%s kind=%s reason=%s; value not recomputed" \
                    % (r.method, r.kind, r.evidence.get("reason"))
            note = ""
            if r.kind != "exact" and "max_terms" in str(r.evidence.get("reason")):
                r = evaluate(e["graph"]["edges"], e["H"], e["T"], lam, polynomial_budget=BUDGET)
                note = " (default budget -> %s; polynomial_budget=%d)" % ("holomorphic-cube-series", BUDGET)
            if r.kind != "exact":
                return False, "method=%s kind=%s reason=%s%s: no exact value" % (
                    r.method, r.kind, r.evidence.get("reason"), note)
            return r.value == want, "method=%s K=%s stored*to_htk=%s%s" % (
                r.method, fstr(r.value), fstr(want), note)
        run("atlas %s %s %s (H,T)=(%d,%d) %s" % (e["vid"], e["id"], e["family"], e["H"], e["T"], e["kind"]),
            f, limit=400)


# ============================================================================ 3 T = 1

def t_one():
    rng = random.Random(SEED + 1)
    import sympy as sp
    for D in range(1, 7):
        H = D - 1
        graphs = [((1, 1, 1),) + theta(1, 1, 1)] if D == 1 else catalog.theta_graphs(D)
        for pqr, G, interior in graphs:
            lam = rand_rows(rng, G.nv - 1, H) if H else None

            def f(pqr=pqr, G=G, interior=interior, lam=lam, H=H):
                Dth = brute.theta_D(lam, interior) if H else F(1)
                c = sp.Rational(1, 2)
                for n_ in pqr:
                    c *= sp.gamma(sp.Rational(2 * H + 3, 2) - n_) / sp.factorial(n_ - 1)
                c = sp.nsimplify(sp.simplify(c / sp.gamma(sp.Rational(2 * H + 3, 2)) / sp.pi))
                s = (-1) ** ((H + 1) // 2 + (H + 1) * (pqr[1] + 1))
                want = {"pi^1": s * F(int(c.p), int(c.q)) * Dth}
                want = {k: v for k, v in want.items() if v}
                r = evaluate(G.edges, H, 1, lam)
                return r.value == want, "K=%s formula=%s method=%s" % (fstr(r.value), fstr(want), r.method)
            run("T=1 theta%s (H,T)=(%d,1): K = s D_theta/2 prod Gamma(H+3/2-n_P)/(Gamma(H+3/2) prod (n_P-1)!)"
                % (pqr, H), f)
    V = json.loads((REPO / "subject/atlas/values.json").read_text())["values"]
    for e in [x for x in V if x["family"] == "theta" and x["T"] == 1]:
        def g(e=e):
            lam, want = atlas_case(e)
            r = evaluate(e["graph"]["edges"], e["H"], e["T"], lam)
            return r.value == want, "method=%s K=%s stored=%s" % (r.method, fstr(r.value), fstr(want))
        run("T=1 atlas %s %s (H,T)=(%d,1)" % (e["vid"], e["id"], e["H"]), g)

    # (H,T) = (1,1), n = 4: all 13 graphs of D2n4, K at random sources; series-parallel <-> forced route
    def sp_vs_auto():
        bad, n = [], 0
        for G in catalog.tight_graphs(2, 4):
            if not catalog.is_series_parallel(G):
                continue
            lam = rand_rows(rng, G.nv - 1, 1)
            a = evaluate(G.edges, 1, 1, lam)
            b = evaluate(G.edges, 1, 1, lam, method="series-parallel")
            n += 1
            if a.value != b.value:
                bad.append(G.edges)
        return not bad and n == 5, "%d SP graphs of D2n4 at (1,1): auto = forced series-parallel" % n
    run("T=1 (H,T)=(1,1) n=4 series-parallel graphs: auto = method='series-parallel'", sp_vs_auto)


# ============================================================================ 4 kappa != 0

def bulk_fourier():
    bf = _load("bulk_fourier_checks", REPO / "explore/circuit-general/bulk-fourier/checks.py")
    d = json.loads((REPO / "explore/circuit-general/composite-topological-response/integrated.json").read_text())
    real = [[2], [-1], [3], [1], [-2]]

    def k33_readme():
        r = evaluate(d["edges"], 1, 1, [[1], [-1], [0], [1], [0]], kappa=real, word=[(0, 0)])
        want = {"pi^2": F(2243, 4725), "pi^4": F(-121, 2520)}
        return r.value == want and r.evidence.get("local_fourier_independence", True), \
            "K33 word y_03: K=%s (bulk-fourier README: 2243/4725 pi^2 - 121/2520 pi^4) method=%s" % (
                fstr(r.value), r.method)
    run("kappa K33 (H,T)=(1,1) n=4, kappa=(2,-1,3,1,-2): README value", k33_readme)

    for si, sample in enumerate(d["samples"] + d["extra"]):
        def f(sample=sample):
            bad = []
            for i, target in enumerate(sample["targets"]):
                r = evaluate(d["edges"], 1, 1, [[x] for x in sample["sources"]], kappa=real,
                             word=[(i - 1, 0)] if i else None)
                want = {canonical_label(k): F(c) for k, c in target["value"].items()}
                if r.value != want:
                    bad.append(i)
            return not bad, "10 outputs (bare + 9 currents) = integrated.json, mismatches %s" % bad
        run("kappa K33 archived integrated outputs, source set %d %s" % (si, sample["sources"]), f)

    def k33_periods():
        sample = d["samples"][0]
        bad = []
        for i, target in enumerate(sample["targets"]):
            r = evaluate(d["edges"], 1, 1, [[x] for x in sample["sources"]], kappa=real,
                         word=[(i - 1, 0)] if i else None, method="periods")
            if r.value != {canonical_label(k): F(c) for k, c in target["value"].items()} \
                    or r.method != "scalar-periods":
                bad.append(i)
        return not bad, "method='periods' (BulkPolynomial + scalar periods, no saved bank): 10 outputs = " \
                        "integrated.json, mismatches %s" % bad
    run("kappa K33 archived outputs, source set 0, recomputed by the scalar-period route", k33_periods)

    def tetra_zero():
        G = Graph(5, [(0, 4), (1, 4), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
        r = evaluate(G.edges, 1, 1, [[1], [2], [-1], [-3]], kappa=[[2], [1], [0], [2]])
        return r.value == {} and r.method == "local-vanishing", "n=3 odd: K=%s method=%s" % (
            fstr(r.value), r.method)
    run("kappa subdivided tetrahedron (1,1) n=3 local value = 0", tetra_zero)

    data = json.loads((REPO / "explore/circuit-general/bulk-fourier-api/checks.json").read_text())["integrals"]

    def bigon_finite():
        r = evaluate([(0, 1), (1, 0)], 0, 1, None, kappa=[[1]], cutoffs=(2, 14), width=F(1, 100))
        a = [bf.bigon_integral(F(1, 2), j) for j in (20, 21)]
        lo, hi = r.interval
        arch = [F(x) for x in data["finite_primitive_bounds"]]
        return lo < min(a) and max(a) < hi and lo < min(arch) and max(arch) < hi and hi - lo <= F(1, 100) \
            and r.phase_power == 1, "i^-1 K_(2,14) in [%.9f, %.9f], analytic Taylor bounds %.12f" % (
                lo, hi, float(a[0]))
    run("kappa bigon (0,1) heat boundary eps=2 L=14: certified interval contains analytic value", bigon_finite)

    def bigon_inf():
        r = evaluate([(0, 1), (1, 0)], 0, 1, None, kappa=[[1]], cutoffs=(2, None), width=F(1, 8))
        lo, hi = r.interval
        arch = [F(x) for x in data["unbounded_primitive_bounds"]]
        return lo < min(arch) and max(arch) < hi, "i^-1 K_(2,inf) in [%.6f, %.6f], archived primitive %.9f" % (
            lo, hi, float(arch[0]))
    run("kappa bigon (0,1) heat boundary eps=2 L=inf: interval contains archived primitive bounds", bigon_inf)

    arch_rows = json.loads((REPO / "explore/circuit-general/bulk-fourier-api/checks.json").read_text())[
        "nonzero_complete_boundaries"]
    for row in arch_rows:
        def g(row=row):
            r = evaluate(row["edges"], row["H"], row["T"], [[F(x) for x in s] for s in row["sources"]],
                         kappa=[[F(x) for x in s] for s in row["momenta"]], word=[tuple(w) for w in row["word"]],
                         cutoffs=(F(row["epsilon"]), F(row["upper_cutoff"])))
            lo, hi = r.series.interval(0, bits=96)
            pairs = [(F(row["circuit_lower"]), F(row["circuit_upper"])),
                     (F(row["polynomial_lower"]), F(row["polynomial_upper"]))]
            return (lo, hi) in pairs and hi < 0, "interval(0, bits=96) = archived %s pair, < 0" % (
                ["circuit", "polynomial"][pairs.index((lo, hi))] if (lo, hi) in pairs else "NO")
        run("kappa archived complete boundary (H,T)=(%d,%d) n=%d word=%s" % (row["H"], row["T"], row["loops"],
                                                                           row["word"]), g)

    rng = random.Random(SEED + 2)

    def local_independence():
        bad = 0
        for pqr, G, interior in catalog.theta_graphs(3):
            lam = rand_rows(rng, G.nv - 1, 2)
            kap = rand_rows(rng, G.nv - 1, 1)
            if evaluate(G.edges, 2, 1, lam, kappa=kap).value != evaluate(G.edges, 2, 1, lam).value:
                bad += 1
        return bad == 0, "theta graphs (2,1): local K(kappa) = K(0)"
    run("kappa local kernel independent of kappa, thetas at (H,T)=(2,1)", local_independence)


# ============================================================================ 5 T >= 2 local zero

def t_two():
    rng = random.Random(SEED + 3)
    cases = []
    for H, T in [(0, 2), (1, 2), (2, 2), (0, 3), (1, 3), (3, 2)]:
        cases.append(("polygon C_%d" % (H + T + 1), polygon(H + T + 1), H, T))
    for H, T in [(0, 2), (1, 2), (2, 3), (0, 4)]:
        for pqr, G, _ in catalog.theta_graphs(H + T)[:2]:
            cases.append(("theta%s" % (pqr,), G, H, T))
    for name, G, H, T in cases:
        def f(G=G, H=H, T=T):
            lam = rand_rows(rng, G.nv - 1, H) if H else None
            kap = rand_rows(rng, G.nv - 1, T)
            word = [(0, 0), (G.ne - 1, H - 1)] if H else None
            r = evaluate(G.edges, H, T, lam, kappa=kap, word=word)
            return r.value == {} and r.method == "local-vanishing", "K=%s method=%s reason=%s" % (
                fstr(r.value), r.method, r.evidence.get("reason"))
        run("T>=2 %s (H,T)=(%d,%d) n=%d, kappa!=0: K = 0" % (name, H, T, G.loops), f)
    for H in (1, 2, 3):
        def g(H=H):
            r = evaluate(polygon(H + 2).edges, H, 1, rand_rows(rng, H + 1, H))
            return r.value == {}, "K=%s method=%s" % (fstr(r.value), r.method)
        run("T=1 odd n=1 polygon C_%d (H,T)=(%d,1): K = 0" % (H + 2, H), g)


# ============================================================================ 6 fixed vertices

def defects():
    cg = _load("htk_line_defect_check_gauge", REPO / "explore/line-defects/check_gauge.py",
               REPO / "explore/line-defects")
    co = _load("htk_line_defect_coefficients", REPO / "explore/line-defects/higher_f/coefficients.py",
               REPO / "explore/line-defects/higher_f")
    path = [(0, 1), (1, 2), (2, 3)]

    def seed():
        r = evaluate(path, 3, 0, None, word={"hol": (0, 1, 1, 0), "bar": (0, 0, 0, 0), "tangent": (1, 0)},
                     fixed=[0, 3])
        return r.value == {"w^1*z^0": F(1, 48), "w^0*z^1": F(1, 96)}, \
            "pi^2(w-z)M_0000/dbar z0 = %s (Fernandez (7.10): (2w+z)/96)" % r.as_sympy()
    run("fixed C^3 gauge box M_0000, fixed endpoints w,z: (2w+z)/96", seed)

    def published():
        count, bad = 0, []
        for total in range(2, 6):
            for r_ in range(total + 1):
                for s in range(total - r_ + 1):
                    for m in range(total - r_ - s + 1):
                        n = total - r_ - s - m
                        for k in range(r_ + m):
                            for h in range(s + n):
                                hol, bar = (r_, s, m, n), (k, h, r_ + m - 1 - k, s + n - 1 - h)
                                res = evaluate(path, 3, 0, None, word={"hol": hol, "bar": bar}, fixed=[0, 3])
                                want = cg.published(hol, bar)
                                got = (res.value.get("w^1*z^0", F(0)), res.value.get("w^0*z^1", F(0)))
                                count += 1
                                if got != want:
                                    bad.append((hol, bar))
        return not bad and count > 100, "%d coefficients = closed form of Fernandez (C.10) (check_gauge.published)" \
            % count
    run("fixed C^3 gauge box vs published closed form (C.10), transverse order <= 5", published)

    def relabelled():
        G = [(2, 0), (3, 2), (1, 3)]
        r = evaluate(G, 3, 0, None, word={"hol": (0, 1, 1, 0), "bar": (0, 0, 0, 0)}, fixed=[1, 0])
        return r.value == {"w^1*z^0": F(1, 48), "w^0*z^1": F(1, 96)}, "path 1-3-2-0, edges reversed and permuted"
    run("fixed gauge box with relabelled vertices", relabelled)

    def fan_graph(m):
        edges = [(i, i + 1) for i in range(m)] + [(i, m + 1 + i) for i in range(m + 1)]
        return edges, [m + 1 + i for i in range(m + 1)]

    def fan_seed():
        e, fx = fan_graph(1)
        r = evaluate(e, 3, 0, None, word={"r": (0, 1), "t": (1, 0), "outputs": [(0, 0), (0, 0)]}, fixed=fx)
        return r.value == {"pi^-2": F(1, 32)}, "f^(1)_{(0,1),(1,0)}(0,0) = %s (README: 1/(32 pi^2))" % r.as_sympy()
    run("fixed ordered fan m=1 seed 1/(32 pi^2)", fan_seed)

    def fan_two():
        e, fx = fan_graph(2)
        a = evaluate(e, 3, 0, None, word={"r": (1, 3), "t": (2, 1), "outputs": [(0, 1), (1, 1), (0, 0)]}, fixed=fx)
        b = evaluate(e, 3, 0, None, word={"r": (1, 3), "t": (2, 1), "outputs": [(0, 0), (1, 1), (0, 1)]}, fixed=fx)
        return a.value == {"pi^-4": F(1, 60 * 256)} and b.value == {"pi^-4": F(-1, 40 * 256)}, \
            "%s, reversed %s (README: 1/(60(16pi^2)^2), -1/(40(16pi^2)^2))" % (a.as_sympy(), b.as_sympy())
    run("fixed ordered fan m=2 values and output reversal", fan_two)

    def zero_modes():
        bad = []
        for m in range(1, 8):
            e, fx = fan_graph(m)
            r = evaluate(e, 3, 0, None, word={"r": (0, m), "t": (m, 0), "outputs": [(0, 0)] * (m + 1)}, fixed=fx)
            if r.value != {"pi^%d" % (-2 * m): F((-1) ** (m + 1), 16 ** m * factorial(m + 1))}:
                bad.append(m)
        return not bad, "m=1..7: f = (-1)^{m+1}/((16pi^2)^m (m+1)!), failures %s" % bad
    run("fixed ordered fan zero output modes m=1..7", zero_modes)

    def recurrence():
        rng = random.Random(SEED + 4)
        bad, count = [], 0
        for m in (1, 2, 3, 4):
            e, fx = fan_graph(m)
            for _ in range(25):
                k = [[0, 0] for _ in range(m + 1)]
                for _ in range(rng.randrange(6)):
                    k[rng.randrange(m + 1)][rng.randrange(2)] += 1
                k = tuple(map(tuple, k))
                total = (m + sum(x[0] for x in k), m + sum(x[1] for x in k))
                r_ = tuple(rng.randrange(j + 1) for j in total)
                t_ = (total[0] - r_[0], total[1] - r_[1])
                res = evaluate(e, 3, 0, None, word={"r": r_, "t": t_, "outputs": k}, fixed=fx)
                want = co.coefficient(r_, t_, k)
                got = res.value.get("pi^%d" % (-2 * m), F(0)) * 16 ** m
                count += 1
                if got != want:
                    bad.append((m, r_, t_, k))
        return not bad, "%d coefficients = published recurrence (higher_f/coefficients.py), failures %s" % (
            count, bad[:3])
    run("fixed ordered fan vs published recurrence (74),(80), m=1..4", recurrence)


# ============================================================================ 7 certified series

def series():
    def poly():
        r = evaluate(polygon(3).edges, 2, 0, [[1, 0], [0, 1]], method="series", width=F(1, 2))
        lo, hi = r.interval
        return r.method == "holomorphic-cube-series" and lo <= F(1, 2) <= hi and hi - lo <= F(1, 2), \
            "C_3 (2,0): [%.4f, %.4f] contains exact 1/2" % (lo, hi)
    run("series holomorphic cube enclosure of polygon C_3 contains 1/2", poly)

    def theta_circuit():
        G, _ = theta(1, 1, 1)
        r = evaluate(G.edges, 0, 1, None, method="series", width=64)
        lo, hi = r.interval
        return r.method == "local-fourier-circuit" and lo <= F(355, 113) and F(333, 106) <= hi, \
            "theta(1,1,1) (0,1): [%.4f, %.4f] contains pi" % (lo, hi)
    run("series local Fourier circuit enclosure of theta(1,1,1) contains pi", theta_circuit)

    V = json.loads((REPO / "subject/atlas/values.json").read_text())["values"]
    e = next(x for x in V if x["vid"] == "V0603")

    def novalue():
        r = evaluate(e["graph"]["edges"], 3, 0, [[F(x) for x in row] for row in e["sources"]], period_timeout=30)
        return r.kind == "series" and r.method == "holomorphic-cube-series" and r.series is not None, \
            "atlas V0603 %s: method=%s kind=%s reason=%s" % (e["id"], r.method, r.kind, r.evidence.get("reason"))
    run("series auto falls back to certified cube series when no exact value exists (V0603)", novalue)

    def exact_refused():
        try:
            evaluate(e["graph"]["edges"], 3, 0, [[F(x) for x in row] for row in e["sources"]], method="exact",
                     period_timeout=30)
        except UnsupportedCase as err:
            return "no exact value" in str(err), str(err)[:100]
        return False, "no exception"
    run("series method='exact' on V0603 raises UnsupportedCase", exact_refused)

    def oracle():
        lam = [[1, 0], [0, 1]]
        r = evaluate(polygon(3).edges, 2, 0, lam, method="oracle")
        return r.kind == "numeric" and abs(r.value["1"] - 0.5) < 1e-6 and r.error < 1e-6, \
            "C_3 oracle %.12f +- %.1e" % (r.value["1"], r.error)
    run("oracle (non-certified) C_3 = 1/2", oracle)


# ============================================================================ 8 error paths

def errors():
    tri = polygon(3).edges
    G, _ = theta(1, 1, 1)
    tet = [(0, 4), (1, 4), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    cases = [
        ("degree mismatch (C_3 at (2,1))", ValueError, "degree mismatch",
         lambda: evaluate(tri, 2, 1, [[1, 0], [0, 1]])),
        ("disconnected graph", ValueError, "not connected",
         lambda: evaluate([(0, 1), (0, 1), (2, 3), (2, 3)], 1, 0, [[1], [1], [1]])),
        ("non-admissible tight graph (banana_3 subgraph in a (2,0) n=3 graph)", UnsupportedCase, "non-admissible",
         lambda: evaluate([(0, 1), (0, 1), (0, 1), (1, 2), (2, 3), (3, 4), (4, 0)], 2, 0,
                          [[1, 0], [0, 1], [1, 1], [2, 1]])),
        ("word edge out of range", ValueError, "edge outside",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], word=[(3, 0)])),
        ("word holomorphic index out of range", ValueError, "holomorphic component",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], word=[(0, 2)])),
        ("topological-current insertion", UnsupportedCase, "topological-current insertion",
         lambda: evaluate(G.edges, 0, 1, None, word=[(0, 0)])),
        ("kappa with T=0", ValueError, "require T >= 1",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], kappa=[[1], [2]])),
        ("unbalanced kappa root row", ValueError, "",
         lambda: evaluate(G.edges, 0, 1, None, kappa=[[1], [5]])),
        ("cutoffs with T=0", ValueError, "require T >= 1",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], cutoffs=(1, 2))),
        ("unknown method", ValueError, "method must be",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], method="magic")),
        ("H>0 without sources", ValueError, "",
         lambda: evaluate(tri, 2, 0, None)),
        ("method='series-parallel' on the subdivided tetrahedron (2,0)", UnsupportedCase, "not series-parallel",
         lambda: evaluate(tet, 2, 0, [[1, 0], [0, 1], [1, 1], [2, -1]], method="series-parallel")),
        ("oracle at T=2", UnsupportedCase, "oracle with T=2",
         lambda: evaluate(polygon(4).edges, 1, 2, [[1], [0], [2]], method="oracle")),
        ("fixed vertices at T=1", UnsupportedCase, "(H,T)=(2,1)",
         lambda: evaluate([(0, 1), (1, 2), (2, 3)], 2, 1, None, word={"hol": (0, 1, 1, 0), "bar": (0, 0, 0, 0)},
                          fixed=[0, 3])),
        ("fixed vertices on a non-caterpillar graph", UnsupportedCase, "only the caterpillar",
         lambda: evaluate(polygon(4).edges, 3, 0, None, word={"r": (0, 1), "t": (1, 0), "outputs": [(0, 0)] * 2},
                          fixed=[0, 2])),
        ("fixed vertices with an unknown observable", UnsupportedCase, "no implemented defect observable",
         lambda: evaluate([(0, 1), (1, 2), (2, 3)], 3, 0, None, word={"denominators": (3, 3, 3)}, fixed=[0, 3])),
        ("gauge box numerator on a two-loop caterpillar", UnsupportedCase, "one-loop",
         lambda: evaluate([(0, 1), (1, 2), (0, 3), (1, 4), (2, 5)], 3, 0, None,
                          word={"hol": (0, 1, 1, 0), "bar": (0, 0, 0, 0)}, fixed=[3, 4, 5])),
        ("fixed vertices with kappa", UnsupportedCase, "topological momenta",
         lambda: evaluate([(0, 1), (1, 2), (2, 3)], 3, 0, None, kappa=[[1]] * 3,
                          word={"hol": (0, 1, 1, 0), "bar": (0, 0, 0, 0)}, fixed=[0, 3])),
        ("boundary without cutoffs", ValueError, "requires cutoffs",
         lambda: evaluate(G.edges, 0, 1, None, method="boundary")),
    ]
    for name, exc, sub, fn in cases:
        run("error %s -> %s" % (name, exc.__name__), expect_raises(exc, sub, fn))


def main():
    quick = "--quick" in sys.argv
    t0 = time.time()
    print("# evaluator tests, seed %d, python %s" % (SEED, sys.version.split()[0]), flush=True)
    for group in (closed_forms, lambda: atlas(1 if quick else 3), t_one, bulk_fourier, t_two, defects, series,
                  errors):
        group()
    npass = sum(ok for _, ok in RESULTS)
    nfail = len(RESULTS) - npass
    print("# summary: %d tests, %d PASS, %d FAIL, %.1f s" % (len(RESULTS), npass, nfail, time.time() - t0))
    sys.exit(0 if nfail == 0 else 1)


if __name__ == "__main__":
    main()
