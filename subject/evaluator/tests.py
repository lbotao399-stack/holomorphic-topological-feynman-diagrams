"""Tests of evaluate():  python3 tests.py [--quick] [--groups g1,..]  ->  PASS/FAIL per test, exit 0 iff all pass.

Groups: closed forms | atlas sample | T=1 | kappa != 0 | T >= 2 zero | fixed vertices | series | errors |
review (adversarial: tree sign, covariance, scaling, current conservation, zeros, kappa, rejections,
method agreement, exact-route escalation and refusal) | c1 (sparsity zero, Cor. 9.5; boundary vertices,
Thm 4.7 / Calc. 4.8; cost_estimate vs measured runs).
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
    ok = bool(ok)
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
NO_EXACT = {  # pre-review: budget 1, 6 -> cube series (51 s, 553 MB); 20 -> GUARD KILL 2849 MB, 467 s.  Review:
    # escalation attempt 2 (Bareiss) is exact at 1424 MB (other sources) or killed at rss_limit 1500 MB (these
    # sources, review_scan.log); dispatch checked with escalate=False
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
    print("# recomputed exactly: %d; dispatch-only (escalate=False): %s" % (
        sum(e["vid"] not in NO_EXACT for e in sample), [e["vid"] for e in sample if e["vid"] in NO_EXACT]),
        flush=True)
    for e in sample:
        def f(e=e):
            lam, want = atlas_case(e)
            if e["vid"] in NO_EXACT:
                r = evaluate(e["graph"]["edges"], e["H"], e["T"], lam, escalate=False)
                return r.kind == "series" and r.method == "holomorphic-cube-series", \
                    "NO_EXACT, escalate=False: method=%s kind=%s reason=%s; value not recomputed" \
                    % (r.method, r.kind, r.evidence.get("reason"))
            r = evaluate(e["graph"]["edges"], e["H"], e["T"], lam)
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
            "atlas V0603 %s: method=%s kind=%s reason=%s, stages %s" % (
                e["id"], r.method, r.kind, r.evidence.get("reason"),
                [(g["stage"], g["status"], g.get("peak_mb")) for g in r.evidence.get("guard", [])])
    run("series auto falls back to certified cube series when no exact value exists (V0603)", novalue)

    def exact_refused():
        try:
            evaluate(e["graph"]["edges"], 3, 0, [[F(x) for x in row] for row in e["sources"]], method="exact",
                     period_timeout=30, escalate=False)
        except UnsupportedCase as err:
            return "no exact value" in str(err), str(err)[:100]
        return False, "no exception"
    run("series method='exact' on V0603 (escalate=False) raises UnsupportedCase", exact_refused)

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
    for name, exc, sub, fn in cases[:2]:
        run("error %s -> %s" % (name, exc.__name__), expect_raises(exc, sub, fn))
    # C1 change: UnsupportedCase('non-admissible') before the sparsity route; now exact 0 (Cor. 9.5)
    run("error non-admissible tight graph (banana_3 subgraph in a (2,0) n=3 graph) -> exact 0, sparsity (Cor. 9.5)",
        lambda: sparsity_case([(0, 1), (0, 1), (0, 1), (1, 2), (2, 3), (3, 4), (4, 0)], 2, 0,
                              [[1, 0], [0, 1], [1, 1], [2, 1]]))
    for name, exc, sub, fn in cases[2:]:
        run("error %s -> %s" % (name, exc.__name__), expect_raises(exc, sub, fn))


def sparsity_case(edges, H, T, lam, kappa_rejected=None):
    """Non-admissible tight graph: exact 0 by the sparsity route; kappa_rejected (T >= 1): UnsupportedCase
    'non-admissible' at that kappa (the local value at kappa != 0 needs admissibility, Thm 4.1)."""
    from evaluate import SPARSITY_ROUTE
    r = evaluate(edges, H, T, lam)
    ok = r.kind == "exact" and r.value == {} and r.route == SPARSITY_ROUTE and r.method == "sparsity-zero"
    detail = "kind=%s value=%s route=%s" % (r.kind, fstr(r.value), r.route)
    if kappa_rejected is not None:
        ok2, d2 = expect_raises(UnsupportedCase, "non-admissible",
                                lambda: evaluate(edges, H, T, lam, kappa=kappa_rejected))()
        ok, detail = ok and ok2, detail + "; kappa != 0: " + d2
    return ok, detail


# ============================================================================ 9 review (adversarial)

def perm_sign(p):
    p, s, seen = list(p), 1, [False] * len(p)
    for i in range(len(p)):
        if not seen[i]:
            j, L = i, 0
            while not seen[j]:
                seen[j] = True
                j = p[j]
                L += 1
            if L % 2 == 0:
                s = -s
    return s


_ATLAS_GRAPHS = {}


def atlas_graph(gid):
    if not _ATLAS_GRAPHS:
        for g in json.loads((REPO / "subject/atlas/graphs.json").read_text())["graphs"]:
            if g["n"] <= 4:
                _ATLAS_GRAPHS[g["id"]] = g
    g = _ATLAS_GRAPHS[gid]
    return Graph(g["nv"], [tuple(e) for e in g["edges"]])


def full_rows(rng, nv, H):
    """nv balanced rational H-vectors (root row = -sum)."""
    rows = rand_rows(rng, nv - 1, H)
    return rows + [[-sum(r[a] for r in rows) for a in range(H)]]


def transport(G, lam, word, D, rng):
    """G relabelled by pi (root may move), edge order sigma, new positions R reversed; returns
    (G', lam', word', eps) with K_{G'}[word'](lam') = eps K_G[word](lam), eps = sgn(pi)^D sgn(sigma)^(D+1)
    (-1)^(D|R|) (-1)^(#word slots on R)  (CONVENTIONS 2.2, z_e -> -z_e on reversed edges)."""
    pi = list(range(G.nv))
    rng.shuffle(pi)
    sigma = list(range(G.ne))
    rng.shuffle(sigma)
    rev = sorted(j for j in range(G.ne) if rng.random() < 0.5)
    G2 = G.relabel(pi).permute_edges(sigma).reverse_edges(rev)
    lam2 = None
    if lam is not None:
        lam2 = [None] * G.nv
        for v in range(G.nv):
            lam2[pi[v]] = lam[v]
    pos = {e: j for j, e in enumerate(sigma)}
    word2 = [(pos[e], i) for e, i in word]
    eps = perm_sign(pi) ** D * perm_sign(sigma) ** (D + 1) * (-1) ** (D * len(rev)) \
        * (-1) ** sum(pos[e] in rev for e, _ in word)
    return G2, lam2, word2, eps, (pi, sigma, rev)


def scaled(value, c):
    return {k: c * v for k, v in value.items() if c * v}


def review_covariance():
    rng = random.Random(SEED + 10)
    cases = [("single edge", Graph(2, [(0, 1)]), H, T) for H, T in [(1, 0), (2, 0), (3, 0), (2, 1), (0, 1)]]
    cases += [("D2n1-1", atlas_graph("D2n1-1"), 2, 0), ("D2n2-1", atlas_graph("D2n2-1"), 2, 0),
              ("D2n2-1", atlas_graph("D2n2-1"), 1, 1), ("D2n3-1 (non-SP)", atlas_graph("D2n3-1"), 2, 0),
              ("D2n3-2", atlas_graph("D2n3-2"), 2, 0), ("D3n2-1", atlas_graph("D3n2-1"), 3, 0),
              ("D3n2-2", atlas_graph("D3n2-2"), 2, 1), ("D3n3-2 (non-SP)", atlas_graph("D3n3-2"), 3, 0),
              ("D4n2-1", atlas_graph("D4n2-1"), 3, 1), ("D2n4-1 (non-SP)", atlas_graph("D2n4-1"), 1, 1),
              ("theta(1,1,1)", theta(1, 1, 1)[0], 0, 1)]
    for name, G, H, T in cases:
        D = H + T

        def f(G=G, H=H, T=T, D=D):
            out = []
            for trial in range(2):
                lam = full_rows(rng, G.nv, H) if H else None
                word = [(rng.randrange(G.ne), rng.randrange(H)) for _ in range(rng.randrange(3))] if H else []
                a = evaluate(G.edges, H, T, lam, word=word)
                G2, lam2, word2, eps, data = transport(G, lam, word, D, rng)
                b = evaluate(G2.edges, H, T, lam2, word=word2)
                if a.kind != "exact" or b.value != scaled(a.value, eps):
                    return False, "trial %d: K=%s, transported K'=%s, eps=%d, (pi,sigma,R)=%s" % (
                        trial, fstr(a.value), fstr(b.value), eps, data)
                out.append("%s eps=%+d" % (fstr(a.value) if len(fstr(a.value)) < 40 else "...", eps))
            return True, "K' = sgn(pi)^D sgn(sigma)^(D+1) (-1)^(D|R|+#word on R) K: %s; method %s" % (
                "; ".join(out), a.method)
        run("review covariance %s (H,T)=(%d,%d) n=%d: relabel + edge order + reversal" % (name, H, T, G.loops), f)


def review_tree():
    """n=0: K = chi^D prod y, chi = sgn det B^T (edge (0,1): +1, edge (1,0): -1)."""
    for H, T in [(1, 0), (2, 0), (3, 0), (0, 1), (1, 1), (2, 1), (4, 1), (2, 2)]:
        D = H + T

        def f(H=H, T=T, D=D):
            lam = [[F(3)] * H] if H else None
            word = [(0, 0)] * min(H, 2)
            bad = []
            for e, chi in (((0, 1), 1), ((1, 0), -1)):
                y = F(3) if e == (0, 1) else F(-3)
                want = {"1": chi ** D * y ** len(word)}
                for method in ("auto", "exact", "series-parallel", "periods", "series", "oracle"):
                    r = evaluate([e], H, T, lam, word=word, method=method)
                    if r.value != want or r.method != "single-edge":
                        bad.append((e, method, r.value))
            return not bad, "K((0,1)) = 3^|w|, K((1,0)) = (-1)^D (-3)^|w| for every method; failures %s" % bad[:3]
        run("review tree n=0 (H,T)=(%d,%d): K = (sgn det B^T)^D prod y, all methods" % (H, T), f)


def review_scaling():
    rng = random.Random(SEED + 11)
    cases = [(atlas_graph("D2n3-1"), 2, 0, 1), (atlas_graph("D3n2-1"), 3, 0, 2), (atlas_graph("D2n2-1"), 1, 1, 1),
             (atlas_graph("D3n3-4"), 3, 0, 0), (atlas_graph("D2n4-1"), 1, 1, 1), (Graph(2, [(1, 0)]), 3, 0, 2)]
    for G, H, T, wl in cases:
        def f(G=G, H=H, T=T, wl=wl):
            lam = rand_rows(rng, G.nv - 1, H)
            word = [(rng.randrange(G.ne), rng.randrange(H)) for _ in range(wl)]
            c = F(-3, 2)
            a = evaluate(G.edges, H, T, lam, word=word)
            b = evaluate(G.edges, H, T, [[c * x for x in row] for row in lam], word=word)
            k = G.loops * H + wl
            return a.value and b.value == scaled(a.value, c ** k), "K(c lam) = c^(nH+|w|) K(lam), c=-3/2, " \
                "nH+|w|=%d, K=%s, method %s" % (k, fstr(a.value) if len(fstr(a.value)) < 50 else "...", a.method)
        run("review scaling (H,T)=(%d,%d) n=%d |w|=%d: degree nH+|w| in lam" % (H, T, G.loops, wl), f)


def review_conservation():
    """sum_e B_ev K[w + (e,i)] = lam_v^i K[w], every vertex v (root included), every i."""
    rng = random.Random(SEED + 12)
    # D3n2-2: fixed generic sources (the seeded draw has lam_0 = -lam_1 on one chain: density = 0 pointwise)
    d3 = [[F(x) for x in row] for row in ([1, 2], [-1, 3], [2, 1], [0, -2], [3, 1], [-5, -5])]
    cases = [(atlas_graph("D2n2-1"), 2, 0, 1, None), (atlas_graph("D2n3-1"), 2, 0, 0, None),
             (atlas_graph("D3n2-2"), 2, 1, 0, d3), (theta(1, 2, 2)[0], 1, 1, 1, None),
             (atlas_graph("D3n3-2"), 3, 0, 0, None), (Graph(2, [(1, 0)]), 2, 0, 1, None)]
    for G, H, T, wl, fixed_lam in cases:
        def f(G=G, H=H, T=T, wl=wl, fixed_lam=fixed_lam):
            lam = fixed_lam if fixed_lam is not None else full_rows(rng, G.nv, H)
            base = [(rng.randrange(G.ne), rng.randrange(H)) for _ in range(wl)]
            K0 = evaluate(G.edges, H, T, lam, word=base).value
            moments = {(e, i): evaluate(G.edges, H, T, lam, word=base + [(e, i)]).value
                       for e in range(G.ne) for i in range(H)}
            bad = 0
            for v in range(G.nv):
                for i in range(H):
                    lhs = {}
                    for e, (a, b) in enumerate(G.edges):
                        B = (a == v) - (b == v)
                        for k, x in moments[(e, i)].items():
                            lhs[k] = lhs.get(k, F(0)) + B * x
                    lhs = {k: x for k, x in lhs.items() if x}
                    if lhs != scaled(K0, lam[v][i]):
                        bad += 1
            nonzero = sum(bool(m) for m in moments.values())
            return bad == 0 and nonzero > 0, "%d vertex-component identities, %d failures, K[w]=%s, %d of %d " \
                "moments K[w,(e,i)] nonzero" % (G.nv * H, bad, fstr(K0) if len(fstr(K0)) < 50 else "...", nonzero,
                                                len(moments))
        run("review current conservation (H,T)=(%d,%d) n=%d |w|=%d: sum_e B_ev K[w,(e,i)] = lam_v^i K[w]"
            % (H, T, G.loops, wl), f)


def review_zeros():
    rng = random.Random(SEED + 13)
    from htk import brute
    for gid, H, T in [("D3n3-2", 1, 2), ("D3n2-1", 0, 3), ("D4n2-2", 2, 2), ("D5n2-1", 1, 4), ("D4n2-3", 0, 4)]:
        def f(gid=gid, H=H, T=T):
            G = atlas_graph(gid)
            lam = rand_rows(rng, G.nv - 1, H) if H else None
            kap = rand_rows(rng, G.nv - 1, T)
            word = [(rng.randrange(G.ne), rng.randrange(H)) for _ in range(2)] if H else []
            vals = [evaluate(G.edges, H, T, lam, kappa=kap, word=word, method=m)
                    for m in ("auto", "exact", "series-parallel", "periods", "series")]
            return all(r.value == {} and r.method == "local-vanishing" for r in vals), \
                "%s: 5 methods, kappa != 0, |w|=%d: K = 0" % (gid, len(word))
        run("review T>=2 zero %s (H,T)=(%d,%d), all methods" % (gid, H, T), f)
    for gid, H in [("D2n3-1", 1), ("D3n3-2", 2), ("D3n3-1", 2), ("D4n3-1", 3), ("D3n1-1", 2)]:
        def g(gid=gid, H=H):
            G = atlas_graph(gid)
            lam = rand_rows(rng, G.nv - 1, H)
            r = evaluate(G.edges, H, 1, lam, word=[(0, 0)])
            dens = [brute.density(G, [F(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(G.ne)], lam, T=1).coeff
                    for _ in range(2)]
            return r.value == {} and dens == [0, 0], "%s n=%d: K=%s, brute.density at 2 rational t = %s" % (
                gid, G.loops, fstr(r.value), dens)
        run("review T=1 odd n zero %s (H,T)=(%d,1): evaluate = 0 = brute density" % (gid, H), g)


def review_kappa():
    rng = random.Random(SEED + 14)
    G = atlas_graph("D2n4-1")
    lam = rand_rows(rng, G.nv - 1, 1)
    kap = rand_rows(rng, G.nv - 1, 1)
    full = kap + [[-sum(r[0] for r in kap)]]

    def formats():
        base = evaluate(G.edges, 1, 1, lam, word=[(2, 0)])
        vals = [evaluate(G.edges, 1, 1, lam, kappa=k, word=[(2, 0)]).value
                for k in (kap, full, {v: row for v, row in enumerate(kap) if any(row)})]
        return base.value and all(v == base.value for v in vals), \
            "D2n4-1 (1,1) non-SP: K(kappa) for nv-1 rows, nv rows, dict = K(0) = %s (%s)" % (fstr(base.value),
                                                                                         base.method)
    run("review kappa formats and local independence, non-SP D2n4-1 (1,1)", formats)
    cases = [
        ("kappa rows of length 2 at T=1", ValueError, "",
         lambda: evaluate(G.edges, 1, 1, lam, kappa=[[1, 0]] * (G.nv - 1))),
        ("unbalanced full kappa", ValueError, "sum to zero",
         lambda: evaluate(G.edges, 1, 1, lam, kappa=full[:-1] + [[F(1)]])),
        ("kappa at T=0", ValueError, "require T >= 1",
         lambda: evaluate(polygon(3).edges, 2, 0, [[1, 0], [0, 1]], kappa=[[1], [1]])),
        ("nonzero kappa with oracle", UnsupportedCase, "oracle at nonzero kappa",
         lambda: evaluate(theta(1, 1, 1)[0].edges, 0, 1, None, kappa=[[1]], method="oracle")),
    ]
    for name, exc, sub, fn in cases:
        run("review kappa error %s -> %s" % (name, exc.__name__), expect_raises(exc, sub, fn))

    def zero_kappa_oracle():
        r = evaluate(theta(1, 1, 1)[0].edges, 0, 1, None, kappa=[[0]], method="oracle")
        return abs(r.value["1"] - 3.141592653589793) < 1e-5, "theta(1,1,1) oracle at kappa=0: %.8f" % r.value["1"]
    run("review kappa = 0 accepted by the oracle", zero_kappa_oracle)


def review_rejections():
    tri = polygon(3).edges
    dbl = [(0, 1), (0, 1), (0, 2), (2, 3), (3, 4), (4, 5), (5, 1)]   # (3,0) n=2 tight, banana_2 subgraph
    cases = [
        ("non-tight graph (C_4 at (2,0))", ValueError, "degree mismatch",
         lambda: evaluate(polygon(4).edges, 2, 0, [[1, 0], [0, 1], [1, 1]])),
        ("self-loop", ValueError, "self-loop",
         lambda: evaluate([(0, 1), (1, 0), (0, 0)], 1, 0, [[1]])),
        ("isolated vertex label", ValueError, "not connected",
         lambda: evaluate([(0, 2)], 1, 0, [[1], [0]])),
        ("negative word power", ValueError, "power",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], word={(0, 0): -1})),
        ("fractional word power", ValueError, "power",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], word={(0, 0): F(3, 2)})),
        ("float sources", TypeError, "rational",
         lambda: evaluate(tri, 2, 0, [[0.5, 0], [0, 1]])),
        ("sources at H=0", ValueError, "",
         lambda: evaluate(theta(1, 1, 1)[0].edges, 0, 1, [[1], [2]])),
        ("cutoffs with method='series-parallel'", ValueError, "cutoffs",
         lambda: evaluate([(0, 1), (1, 0)], 0, 1, None, kappa=[[1]], cutoffs=(2, 14), method="series-parallel")),
        ("cutoffs with method='oracle'", ValueError, "cutoffs",
         lambda: evaluate([(0, 1), (1, 0)], 0, 1, None, kappa=[[1]], cutoffs=(2, 14), method="oracle")),
        ("cutoffs epsilon > L", ValueError, "",
         lambda: evaluate([(0, 1), (1, 0)], 0, 1, None, kappa=[[1]], cutoffs=(3, 2))),
        ("nonpositive rss_limit", ValueError, "rss_limit",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], rss_limit=0)),
        ("polynomial_budget 1.5", ValueError, "polynomial_budget",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], polynomial_budget=1.5)),
    ]
    for name, exc, sub, fn in cases[:1]:
        run("review reject %s -> %s" % (name, exc.__name__), expect_raises(exc, sub, fn))
    # C1 change: these three were UnsupportedCase('non-admissible'); now exact 0 (Cor. 9.5); at kappa != 0 the
    # rejection is unchanged
    run("review reject non-admissible tight (3,0) graph with a double edge -> exact 0, sparsity (Cor. 9.5)",
        lambda: sparsity_case(dbl, 3, 0, [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [0, 1, 1]]))
    run("review reject non-admissible tight graph at T=1, (2,1) -> exact 0 (Cor. 9.5); kappa != 0: UnsupportedCase",
        lambda: sparsity_case(dbl, 2, 1, [[1, 0], [0, 1], [0, 0], [1, 1], [0, 1]],
                              kappa_rejected=[[1], [0], [2], [0], [-1]]))
    run("review reject non-admissible tight graph at T=2 -> exact 0 (Cor. 9.5); kappa != 0: UnsupportedCase",
        lambda: sparsity_case(dbl, 1, 2, [[1], [0], [2], [1], [0]],
                              kappa_rejected=[[1, 0], [0, 1], [2, 0], [0, 0], [-1, 1]]))
    for name, exc, sub, fn in cases[1:]:
        run("review reject %s -> %s" % (name, exc.__name__), expect_raises(exc, sub, fn))

    def zero_power():
        a = evaluate(tri, 2, 0, [[1, 0], [0, 1]], word={(0, 0): 0, (1, 1): 1})
        b = evaluate(tri, 2, 0, [[1, 0], [0, 1]], word=[(1, 1)])
        return a.value == b.value, "word {(0,0):0, (1,1):1} = word [(1,1)]: %s" % fstr(a.value)
    run("review word power 0 is the empty slot", zero_power)


def review_methods():
    rng = random.Random(SEED + 15)
    cases = [("D3n2-1", 3, 0, 1), ("D2n3-2", 2, 0, 2), ("D3n2-2", 2, 1, 1), ("D2n2-1", 1, 1, 0),
             ("D3n3-6", 3, 0, 0), ("D2n4-7", 1, 1, 1)]
    for gid, H, T, wl in cases:
        def f(gid=gid, H=H, T=T, wl=wl):
            G = atlas_graph(gid)
            lam = rand_rows(rng, G.nv - 1, H)
            word = [(rng.randrange(G.ne), rng.randrange(H)) for _ in range(wl)]
            res = {m: evaluate(G.edges, H, T, lam, word=word, method=m)
                   for m in ("auto", "exact", "series-parallel", "periods")}
            vals = {m: r.value for m, r in res.items()}
            same = all(v == vals["auto"] for v in vals.values())
            return same and vals["auto"], "%s: auto (%s) = exact = series-parallel = periods (%s): %s" % (
                gid, res["auto"].method, res["periods"].method,
                fstr(vals["auto"]) if len(fstr(vals["auto"])) < 50 else "...")
        run("review method agreement %s (H,T)=(%d,%d) |w|=%d: exact routes" % (gid, H, T, wl), f)

    def nonsp():
        G = atlas_graph("D2n3-1")
        lam = rand_rows(rng, G.nv - 1, 2)
        a = evaluate(G.edges, 2, 0, lam, word=[(1, 0)])
        b = evaluate(G.edges, 2, 0, lam, word=[(1, 0)], method="periods")
        c = evaluate(G.edges, 2, 0, lam, word=[(1, 0)], rss_limit=None)
        try:
            evaluate(G.edges, 2, 0, lam, method="series-parallel")
            refused = False
        except UnsupportedCase:
            refused = True
        return a.value == b.value == c.value and a.value and refused, \
            "D2n3-1 (2,0) |w|=1: auto (%s) = periods = in-process auto = %s; series-parallel refused" % (
                a.method, fstr(a.value))
    run("review method agreement non-SP D2n3-1 (2,0): auto, periods, unguarded auto; SP refused", nonsp)

    def oracle_cases():
        out, ok = [], True
        for gid, H, T, lam in [("D2n2-1", 1, 1, [[F(1)], [F(2)], [F(-1)]]), ("D2n2-1", 2, 0, [[1, 0], [0, 1], [2, -1]]),
                               ("D3n1-1", 3, 0, [[1, 0, 0], [0, 1, 0], [1, 1, 2]])]:
            G = atlas_graph(gid)
            a = evaluate(G.edges, H, T, lam)
            o = evaluate(G.edges, H, T, lam, method="oracle")
            exact = float(a.as_sympy())
            good = abs(o.value["1"] - exact) <= max(1e-5 * abs(exact), 20 * o.error, 1e-9)
            ok = ok and good and bool(a.value)
            out.append("%s (%d,%d): exact %.10g oracle %.10g" % (gid, H, T, exact, o.value["1"]))
        return ok, "; ".join(out)
    run("review method agreement exact vs oracle: D2n2-1 (1,1), (2,0); D3n1-1 (3,0)", oracle_cases)


def computed_entry(vid):
    V = json.loads((REPO / "subject/atlas/values_computed.json").read_text())["values"]
    e = next(x for x in V if x["vid"] == vid)
    want = {}
    for k, v in e["value"].items():
        want[canonical_label(k)] = want.get(canonical_label(k), F(0)) + F(v)
    return e, [[F(x) for x in row] for row in e["sources"][:-1]], {k: v for k, v in want.items() if v}


def review_exact_routes():
    """Gaps found by the review scan (review_scan.log): budget failures, memory, SP over the limit."""
    from htk.topological_polynomial import BulkPolynomial
    from evaluate import LaplaceBulkPolynomial
    rng = random.Random(SEED + 16)

    def laplace_identity():
        out = []
        for gid, H, T in [("D2n3-1", 2, 0), ("D3n3-2", 3, 0), ("D2n4-1", 1, 1), ("D3n2-1", 2, 1), ("D4n2-1", 3, 1)]:
            G = atlas_graph(gid)
            lam = rand_rows(rng, G.nv - 1, H)
            a = BulkPolynomial(G, lam, H=H, T=T)
            b = LaplaceBulkPolynomial(G, lam, H=H, T=T)
            if a.numerator != b.numerator or a.power != b.power or a.U != b.U:
                return False, "%s (%d,%d): Laplace numerator differs" % (gid, H, T)
            out.append("%s(%d,%d) %d terms" % (gid, H, T, len(a.numerator)))
        return True, "numerator, power, U identical: " + ", ".join(out)
    run("review Laplace determinant wrapper = htk Bareiss polynomial (5 graphs)", laplace_identity)

    cases = [("C0174", "budget failure at default budget -> escalated stage"),
             ("C0697", "Bareiss > 1.9 GB at default budget -> Laplace stage 1"),
             ("C0432", "Bareiss budget failure at 1.1 GB -> Laplace stage 1"),
             ("C0895", "series-parallel route > rss_limit -> route='periods'")]
    for vid, what in cases:
        def f(vid=vid):
            e, lam, want = computed_entry(vid)
            kw = {"rss_limit": 1000} if vid == "C0895" else {}
            r = evaluate(e["graph"]["edges"], e["H"], e["T"], lam, **kw)
            stages = [(g.get("route"), g.get("stage"), g.get("status"), g.get("peak_mb")) for g in
                      r.evidence.get("guard", [])]
            return r.kind == "exact" and r.value == want, "%s %s (H,T)=(%d,%d): method=%s, stages %s" % (
                vid, e["id"], e["H"], e["T"], r.method, stages)
        run("review values_computed %s: %s, K = stored value" % (vid, what), f, limit=500)

    def refusal():
        e, lam, want = computed_entry("C0175")
        r = evaluate(e["graph"]["edges"], e["H"], e["T"], lam, rss_limit=150)
        ok = r.kind == "series" and r.method == "holomorphic-cube-series" and "rss_limit" in str(
            r.evidence.get("reason"))
        try:
            evaluate(e["graph"]["edges"], e["H"], e["T"], lam, rss_limit=150, method="exact")
            ok = False
        except UnsupportedCase as err:
            ok = ok and "rss_limit" in str(err)
        w = evaluate(e["graph"]["edges"], e["H"], e["T"], lam, wall_limit=0.5)
        ok = ok and w.kind == "series" and "wall_limit" in str(w.evidence.get("reason"))
        return ok, "C0175 rss_limit=150: %s; wall_limit=0.5: %s" % (r.evidence.get("reason"),
                                                                   w.evidence.get("reason"))
    run("review clean refusal: exact route over rss_limit / wall_limit -> series (auto), UnsupportedCase (exact)",
        refusal)


def review():
    review_tree()
    review_covariance()
    review_scaling()
    review_conservation()
    review_zeros()
    review_kappa()
    review_rejections()
    review_methods()
    review_exact_routes()


# ============================================================================ 10 C1: sparsity zero, boundary, cost

def _random_multigraph(rng, D, n):
    """subject/foundations/checks/pebble.py (b): random spanning tree on (D-1)n+2 vertices, random extra edges up to
    N = Dn+1 (multi-edges allowed, no self-loops)."""
    nv, N = (D - 1) * n + 2, D * n + 1
    perm = list(range(nv))
    rng.shuffle(perm)
    E = [(perm[i], perm[rng.randrange(i)]) for i in range(1, nv)]
    while len(E) < N:
        a, b = rng.sample(range(nv), 2)
        E.append((a, b))
    return Graph(nv, E)


def c1_sparsity():
    from evaluate import SPARSITY_ROUTE, METHODS, sparsity_tight, _pebble_module
    from htk.bulk_kernels import _check_admissible
    pb = _pebble_module()
    rng = random.Random(SEED + 20)
    methods = [m for m in METHODS if m != "boundary"]
    for D in (2, 3, 4):
        for n in (1, 2, 3, 4):
            def f(D=D, n=n):
                graphs, draws = [], 0
                while len(graphs) < 3:
                    G = _random_multigraph(rng, D, n)
                    draws += 1
                    if not sparsity_tight(G, D):
                        graphs.append(G)
                bad, evals, dens, k = [], 0, 0, 0
                for gi, G in enumerate(graphs):
                    if pb.brute_sparse(G.nv, pb.fold(G.edges, D), D, D + 1):
                        bad.append((gi, "brute-force sparse"))
                    try:
                        _check_admissible(G, D)
                        bad.append((gi, "htk admissible"))
                    except ValueError:
                        pass
                    for T in range(min(D, 2) + 1):
                        H = D - T
                        lam = rand_rows(rng, G.nv - 1, H) if H else None
                        word = [(rng.randrange(G.ne), rng.randrange(H)) for _ in range(rng.randrange(3))] if H else []
                        m = methods[k % len(methods)]
                        k += 1
                        r = evaluate(G.edges, H, T, lam, word=word, method=m)
                        evals += 1
                        if not (r.kind == "exact" and r.value == {} and r.route == SPARSITY_ROUTE):
                            bad.append((gi, H, T, m, r.method))
                        if H and (T == 0 and G.ne <= 13 or T == 1 and G.ne <= 11):
                            for _ in range(2):
                                t = [F(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(G.ne)]
                                dens += 1
                                if brute.density(G, t, lam, T=T).coeff != 0:
                                    bad.append((gi, H, T, "density", t))
                return not bad, "%d non-admissible graphs (%d draws), N=%d |V|=%d: brute-force (D,D+1)-sparsity of " \
                    "(D-1)Gamma false, htk _check_admissible rejects; %d evaluations (T<=2, methods cycled, words " \
                    "|w|<=2) = exact 0 by %s; brute.density = 0 at %d rational t; failures %s" % (
                        len(graphs), draws, D * n + 1, (D - 1) * n + 2, evals, SPARSITY_ROUTE, dens, bad[:3])
            run("c1 sparsity random non-admissible graphs D=%d n=%d: exact 0, brute.density = 0" % (D, n), f)

    def agreement():
        r2 = random.Random(SEED + 22)
        total = agree = adm = 0
        for D in (2, 3, 4):
            for n in (1, 2, 3):
                for _ in range(25):
                    G = _random_multigraph(r2, D, n)
                    p = sparsity_tight(G, D)
                    b = pb.brute_sparse(G.nv, pb.fold(G.edges, D), D, D + 1)
                    try:
                        h = _check_admissible(G, D)
                    except ValueError:
                        h = False
                    total += 1
                    agree += p == b == bool(h)
                    adm += p
        return agree == total and 0 < adm < total, "%d random multigraphs N=Dn+1 (D=2..4, n=1..3): pebble game = " \
            "brute force = htk _check_admissible in %d; admissible %d" % (total, agree, adm)
    run("c1 sparsity pebble game = brute-force sparsity = htk admissibility, random multigraphs", agreement)

    def controls():
        out, bad = [], []
        r3 = random.Random(SEED + 23)
        for gid, H, T in [("D2n3-1", 2, 0), ("D2n2-1", 1, 1), ("D3n2-1", 3, 0), ("D2n4-1", 1, 1), ("D3n3-2", 3, 0)]:
            G = atlas_graph(gid)
            lam = rand_rows(r3, G.nv - 1, H)
            r = evaluate(G.edges, H, T, lam)
            d = brute.density(G, [F(r3.randint(1, 9), r3.randint(1, 9)) for _ in range(G.ne)], lam, T=T).coeff
            if not sparsity_tight(G, H + T) or r.method == "sparsity-zero" or not r.value or d == 0:
                bad.append(gid)
            out.append("%s %s" % (gid, r.method))
        return not bad, "admissible: pebble tight, route unchanged, K != 0, brute.density != 0: %s; failures %s" % (
            ", ".join(out), bad)
    run("c1 sparsity controls: admissible atlas graphs keep their route, brute.density != 0", controls)

    def rejections():
        dbl = [(0, 1), (0, 1), (0, 2), (2, 3), (3, 4), (4, 5), (5, 1)]
        lam = [[1, 0], [0, 1], [0, 0], [1, 1], [0, 1]]
        kap = [[1], [0], [2], [0], [-1]]
        a = expect_raises(UnsupportedCase, "non-admissible", lambda: evaluate(dbl, 2, 1, lam, kappa=kap))()
        b = expect_raises(UnsupportedCase, "non-admissible",
                          lambda: evaluate(dbl, 2, 1, lam, kappa=kap, cutoffs=(1, 2)))()
        c = evaluate(dbl, 2, 1, lam, kappa=[[0]] * 5)
        ok = a[0] and b[0] and c.route == SPARSITY_ROUTE and c.value == {}
        return ok, "kappa != 0: %s; cutoffs: %s; kappa = 0 rows: %s" % (a[1][:60], b[1][:60], c.route)
    run("c1 sparsity scope: kappa != 0 and heat-boundary cutoffs keep UnsupportedCase, kappa = 0 rows -> 0",
        rejections)


def _full(t, dirs):
    return {"t": t, "directions": dirs}


def _kinds(dirs):
    return sum(d["kind"] == "hol" for d in dirs), sum(d["kind"] == "real" for d in dirs)


def c1_boundary():
    import sympy as sp
    from evaluate import _boundary_module, boundary_directions
    cb = _boundary_module()
    lines = (REPO / "subject/foundations/boundary/check_boundary_cases.log").read_text().split("\n")
    rng = random.Random(20261214)  # check_boundary.main: chk1 draws nothing, chk2 replays from here
    state = {"trivial": 0, "trivial_bad": 0, "cases": []}

    def draw():
        while True:
            nv, E, t, dirs = cb.random_case(rng)
            H, T = _kinds(dirs)
            r = evaluate(E, H, T, None, boundary=_full(t, dirs))
            if r.value:
                break
            state["trivial"] += 1
            r1, resid, _ = cb.route1_total(nv, E, t, dirs)
            state["trivial_bad"] += bool(r1) or resid != 0
        return nv, E, t, dirs, H, T, r, rng.randrange(len(E))  # chk2 draws the reversed edge (chk4) here

    for trial in range(48):
        def f(trial=trial):
            nv, E, t, dirs, H, T, r, e0 = draw()
            r1, resid, _ = cb.route1_total(nv, E, t, dirs)
            r2, _ = cb.route2_total(nv, E, t, dirs)
            desc, keys, terms = cb.describe(nv, E, dirs), len(r.value), sum(len(v) for v in r.value.values())
            line = lines[trial]
            logged = desc in line and "keys=%d terms=%d " % (keys, terms) in line and "r1=True resid=0 r2=True" in line
            state["cases"].append(dict(nv=nv, E=E, t=t, dirs=dirs, H=H, T=T, value=r.value, r1=r1, e0=e0))
            return r.kind == "form" and r.value == r1 and resid == 0 and r.value == r2 and logged, \
                "%s keys=%d terms=%d: evaluate = route 1 (half-line, residue %d) = route 2 (unfolded); " \
                "check_boundary_cases.log line %d %s" % (desc, keys, terms, resid, trial, "matches" if logged else
                                                         "DIFFERS")
        run("c1 boundary Thm 4.7 random case %2d (check_boundary chk2, seed 20261214)" % trial, f)

    run("c1 boundary 52 draws with formula 0 (check_boundary.log): evaluate = route 1 = 0",
        lambda: (state["trivial"] == 52 and state["trivial_bad"] == 0,
                 "%d draws, route 1 != 0 or residue in %d" % (state["trivial"], state["trivial_bad"])))

    def bubble():
        out, ok = [], True
        bub = [(0, 1), (1, 0)]
        for eta in (1, -1):
            for t in ([F(3, 4), F(2, 5)], [1, 1], [5, F(1, 7)]):
                a = evaluate(bub, 0, 1, None, boundary={"t": t, "eta": eta})
                b = evaluate(bub, 0, 1, None, boundary=_full(t, [dict(kind="real", fixed={}, source={}, eta=eta)]))
                ok = ok and a.as_sympy() == sp.Rational(eta, 2) == b.as_sympy() and a.value == b.value
            t, k = [F(3, 4), F(2, 5)], [F(1, 2), F(-1, 3)]
            c = evaluate(bub, 0, 1, None, kappa=[[k[0]], [k[1]]], boundary={"t": t, "eta": eta})
            q = [sp.Rational(x.numerator, x.denominator) for x in t + k]
            want = sp.Rational(eta, 4) * (sp.exp(-(q[0] * (q[2] - q[3]) ** 2 + q[1] * (q[2] + q[3]) ** 2) / 4)
                                          + sp.exp(-(q[0] * (q[2] + q[3]) ** 2 + q[1] * (q[2] - q[3]) ** 2) / 4))
            ok = ok and sp.simplify(c.as_sympy() - want) == 0
            out.append("eta=%+d: %s (3 t), kappa=(1/2,-1/3): %s" % (eta, a.as_sympy(), c.as_sympy()))
        return ok, "; ".join(out) + " = Calc. 4.8"
    run("c1 boundary half-space bubble (Calc. 4.8): eta/2 at kappa=0, closed form at kappa != 0", bubble)

    def wrong_eta():
        differ = refused = 0
        for c in state["cases"]:
            dirs = [dict(d) for d in c["dirs"]]
            a = next(i for i, d in enumerate(dirs) if d["eta"] is not None)
            dirs[a]["eta"] = tuple(-h for h in dirs[a]["eta"])
            try:
                v = evaluate(c["E"], c["H"], c["T"], None, boundary=_full(c["t"], dirs)).value
            except UnsupportedCase:
                refused += 1
                continue
            differ += v != c["r1"]
        b = evaluate([(0, 1), (1, 0)], 0, 1, None, boundary={"t": [1, 1], "eta": -1}).as_sympy()
        return differ + refused == len(state["cases"]) == 48 and b != sp.Rational(1, 2), \
            "eta -> -eta in the first boundary direction: evaluate != route 1 (true eta) in %d of %d, refused " \
            "(chi=+1 at kappa=0) %d; bubble eta=-1: %s != 1/2" % (differ, len(state["cases"]), refused, b)
    run("c1 boundary negative control: wrong eta fails (48 cases, bubble)", wrong_eta)

    def reversal():
        good = 0
        for c in state["cases"]:
            e0, E = c["e0"], list(c["E"])
            E[e0] = (E[e0][1], E[e0][0])
            dirs = [dict(d, eta=tuple(-h if i == e0 else h for i, h in enumerate(d["eta"])))
                    if d["eta"] is not None else d for d in c["dirs"]]
            v = evaluate(E, c["H"], c["T"], None, boundary=_full(c["t"], dirs)).value
            s = (-1) ** len(dirs)
            good += v == {k: {m: x * s for m, x in f.items()} for k, f in c["value"].items()}
        return good == len(state["cases"]) == 48, "(e, eta_e) -> (reversed e, -eta_e): K -> (-1)^D K in %d of %d " \
            "(BOUNDARY.md S13 (ii))" % (good, len(state["cases"]))
    run("c1 boundary edge reversal with eta -> -eta: (-1)^D (48 cases)", reversal)

    short = [("theta(1,1,1) (0,1), Dirichlet, no fixed vertex", theta(1, 1, 1)[0].edges, 0, 1, None,
              [[F(1, 3)], [F(-1, 2)]], {"t": [F(1, 2), F(3, 4), F(2, 3)], "eta": -1}),
             ("C_3 (1,1), Neumann, vertex 0 on u=0", polygon(3).edges, 1, 1, [[F(2)], [F(-1, 3)]],
              [[0], [F(1, 2)], [F(-2, 3)]], {"t": [F(1, 2), 2, F(3, 5)], "eta": 1, "vertices": [0]}),
             ("(1,1) 4 edges, per-edge eta, vertex 2 at height 1/2", [(0, 1), (1, 2), (2, 0), (1, 0)], 1, 1,
              {0: [F(1)], 1: [F(-2, 3)]}, {0: [F(1, 4)], 1: [F(-1, 2)], 2: [0]},
              {"t": [1, F(1, 2), F(5, 3), F(2, 7)], "eta": (1, -1, -1, 1), "vertices": {2: F(1, 2)}})]
    for name, E, H, T, lam, kap, bd in short:
        def g(E=E, H=H, T=T, lam=lam, kap=kap, bd=bd):
            G = Graph(1 + max(max(e) for e in E), [tuple(e) for e in E])
            r = evaluate(E, H, T, lam, kappa=kap, boundary=bd)
            t, dirs = boundary_directions(G, H, T, lam, kap, bd)
            root = G.nv - 1
            gauge = all(d["fixed"] == ({root: (0, 0)} if d["kind"] == "hol" else {root: 0})
                        for d in dirs if d["eta"] is None)
            r1, resid, _ = cb.route1_total(G.nv, list(G.edges), t, dirs)
            r2, _ = cb.route2_total(G.nv, list(G.edges), t, dirs)
            return r.value == r1 == r2 and resid == 0 and gauge and r.value, \
                "short form: bulk gauge (root fixed at 0 off the boundary direction) %s; evaluate = route 1 = " \
                "route 2, %d (U,Phi) keys, %d terms" % (gauge, len(r.value), sum(len(v) for v in r.value.values()))
        run("c1 boundary short form %s: evaluate = route 1 = route 2" % name, g)

    bub, tri = [(0, 1), (1, 0)], polygon(3).edges
    cases = [
        ("short form at T=0", ValueError, "T >= 1",
         lambda: evaluate(tri, 2, 0, [[1, 0], [0, 1]], boundary={"t": [1, 1, 1], "eta": 1})),
        ("current word", UnsupportedCase, "current word",
         lambda: evaluate(tri, 1, 1, [[1], [2]], word=[(0, 0)], kappa=[[1], [1], [1]],
                          boundary={"t": [1, 1, 1], "eta": 1})),
        ("odd vertex (chi=+1) at kappa=0", UnsupportedCase, "chi = +1",
         lambda: evaluate([(0, 1), (0, 1)], 0, 1, None, boundary={"t": [1, 1], "eta": 1})),
        ("t of wrong length", ValueError, "t must be",
         lambda: evaluate(bub, 0, 1, None, boundary={"t": [1], "eta": 1})),
        ("missing t", ValueError, "'t'",
         lambda: evaluate(bub, 0, 1, None, boundary={"eta": 1})),
        ("eta = 2", ValueError, "eta",
         lambda: evaluate(bub, 0, 1, None, boundary={"t": [1, 1], "eta": 2})),
        ("float t", TypeError, "rational",
         lambda: evaluate(bub, 0, 1, None, boundary={"t": [0.5, 1], "eta": 1})),
        ("cutoffs", ValueError, "cutoffs",
         lambda: evaluate(bub, 0, 1, None, kappa=[[1]], cutoffs=(1, 2), boundary={"t": [1, 1], "eta": 1})),
        ("fixed", ValueError, "fixed",
         lambda: evaluate(bub, 0, 1, None, fixed=[0, 1], boundary={"t": [1, 1], "eta": 1})),
        ("method='oracle'", ValueError, "method",
         lambda: evaluate(bub, 0, 1, None, method="oracle", boundary={"t": [1, 1], "eta": 1})),
        ("full form with lam", ValueError, "lam = kappa = None",
         lambda: evaluate(tri, 1, 1, [[1], [2]], boundary=_full([1, 1, 1], [
             dict(kind="hol", fixed={2: (0, 0)}), dict(kind="real", eta=1)]))),
        ("full form with (H,T) != direction kinds", ValueError, "H=",
         lambda: evaluate(bub, 1, 1, None, boundary=_full([1, 1], [dict(kind="real", eta=-1)]))),
        ("eta in a holomorphic direction", ValueError, "real directions only",
         lambda: evaluate(bub, 1, 0, None, boundary=_full([1, 1], [dict(kind="hol", eta=1)]))),
    ]
    for name, exc, sub, fn in cases:
        run("c1 boundary error %s -> %s" % (name, exc.__name__), expect_raises(exc, sub, fn))


def c1_cost():
    from evaluate import cost_estimate, _NON_SP_EXACT
    from htk.topological_polynomial import BulkPolynomial
    from htk.spred import sp_reduce
    rng = random.Random(SEED + 24)
    for gid, H, T, wl in [("D2n2-1", 2, 0, 0), ("D2n3-2", 2, 0, 1), ("D3n2-1", 3, 0, 0), ("D3n2-1", 2, 1, 0),
                          ("D2n2-1", 1, 1, 2), ("D3n2-2", 2, 1, 1)]:
        def f(gid=gid, H=H, T=T, wl=wl):
            G = atlas_graph(gid)
            n, N = G.loops, G.ne
            lam = rand_rows(rng, G.nv - 1, H)
            word = [(rng.randrange(N), rng.randrange(H)) for _ in range(wl)]
            c = cost_estimate(G.edges, H, T, lam, word=word)
            r = evaluate(G.edges, H, T, lam, word=word)
            coords = len(sp_reduce(G, D=H + T).coords)
            bp = BulkPolynomial(G, lam, H=H, T=T)
            num, power = bp.inserted(word)
            q, b = c["bound"]["q'"], c["bound"]
            terms, degs = 0, set()
            if num:
                k = q - power
                if k < 0 or k.denominator != 1:
                    return False, "q' - power = %s not a nonnegative integer" % k
                P = num * bp.U ** int(k)
                terms = len(P)
                degs = {sum(int(x) for x in ex[:N]) for ex in P.to_dict()}
            ok = c["route"] == r.method == "series-parallel" and coords == N - 1 == b["beta_factors_per_period"] + 1 \
                and terms <= b["periods"] and (not num or degs == {n * q - N})
            return ok, "route %s = %s; htk reduction: %d barycentric coordinates = N-1 (N-2 Beta + bigon); " \
                "P/t_0 = D U^q': %d monomials of degree %s <= binom(nq'-1,N-1) = %d (q'=%s)" % (
                    c["route"], r.method, coords, terms, sorted(degs), b["periods"], q)
        run("c1 cost series-parallel %s (H,T)=(%d,%d) |w|=%d: Prop. 8.10 bound vs measured" % (gid, H, T, wl), f)

    def cube(width):
        lam = [[1, 0], [0, 1]]
        r = evaluate(polygon(3).edges, 2, 0, lam, method="series", width=width)
        enc = r.evidence["enclosure"]
        c = cost_estimate(polygon(3).edges, 2, 0, lam, method="series", level=enc["order"])
        return c["route"] == r.method and c["bound"]["cells_cumulative"] == enc["evaluations"], \
            "C_3 (2,0) width %s: level %d, measured cells %d, cost_estimate %d (%s)" % (
                width, enc["order"], enc["evaluations"], c["bound"]["cells_cumulative"], c["bound"]["cells_formula"])
    for width in (F(1, 2), F(1, 10)):
        run("c1 cost holomorphic-cube-series C_3 width %s: cells(level) = measured" % width,
            lambda width=width: cube(width))

    def local(width):
        G = theta(1, 1, 1)[0]
        r = evaluate(G.edges, 0, 1, None, method="series", width=width)
        enc = r.evidence["enclosure"]
        c = cost_estimate(G.edges, 0, 1, None, method="series", width=width, level=enc["level"])
        return c["route"] == r.method and c["bound"]["cells"] == enc["cells"], \
            "theta(1,1,1) (0,1) width %s: level %d, L=%s, s=%d, measured cells %d, cost_estimate %d" % (
                width, enc["level"], c["bound"]["upper_cutoff"], c["bound"]["segments"], enc["cells"],
                c["bound"]["cells"])
    for width in (64, 16):
        run("c1 cost local-fourier-circuit theta(1,1,1) width %s: cells(level) = measured" % width,
            lambda width=width: local(width))

    def heat(cut, width):
        r = evaluate([(0, 1), (1, 0)], 0, 1, None, kappa=[[1]], cutoffs=cut, width=width)
        enc = r.evidence["enclosure"]
        c = cost_estimate([(0, 1), (1, 0)], 0, 1, None, kappa=[[1]], cutoffs=cut, width=width, level=enc["level"])
        return c["route"] == r.method and c["bound"]["cells"] == enc["cells"], \
            "bigon (0,1) cutoffs %s width %s: level %d, s=%d, measured cells %d, cost_estimate %d" % (
                cut, width, enc["level"], c["bound"]["segments"], enc["cells"], c["bound"]["cells"])
    for cut, width in [((2, 14), F(1, 100)), ((2, None), F(1, 8))]:
        run("c1 cost fourier-boundary bigon cutoffs %s: cells(level) = measured" % (cut,),
            lambda cut=cut, width=width: heat(cut, width))

    for gid, H, T in [("D2n3-1", 2, 0), ("D3n3-2", 3, 0), ("D2n4-1", 1, 1)]:
        def g(gid=gid, H=H, T=T):
            G = atlas_graph(gid)
            lam = rand_rows(rng, G.nv - 1, H)
            c = cost_estimate(G.edges, H, T, lam, wall_limit=120)
            r = evaluate(G.edges, H, T, lam, wall_limit=120)
            guard, m = r.evidence.get("guard", []), c["measured"]
            peak, secs = max(x["peak_mb"] for x in guard), sum(x["seconds"] for x in guard)
            ok = c["route"] == "exact-attempts" and r.method in _NON_SP_EXACT and m is not None and \
                len(guard) <= c["guard"]["attempts"] and c["guard"]["wall_bound_s"] == 120 * c["guard"]["attempts"] \
                and all(x["seconds"] <= 121 and x["peak_mb"] <= 1500 for x in guard) \
                and peak <= 2 * m["peak_mb"] + 100 and secs <= 10 * m["max_wall_s"] + 5
            return ok, "%s: measured class %s: %d entries, wall median %.2f max %.2f s, peak %d MB; this run %s, " \
                "%d attempt(s), %.2f s, peak %d MB; guard bound %d attempts x 120 s" % (
                    gid, m and m["source"], m and m["entries"], m and m["median_wall_s"], m and m["max_wall_s"],
                    m and m["peak_mb"], r.method, len(guard), secs, peak, c["guard"]["attempts"])
        run("c1 cost exact non-SP %s (H,T)=(%d,%d): measured class, run within guard and class" % (gid, H, T), g)

    dbl = [(0, 1), (0, 1), (0, 2), (2, 3), (3, 4), (4, 5), (5, 1)]
    routes = [("single edge (2,0)", [(0, 1)], 2, 0, [[1, 2]], {}),
              ("C_4 (1,2) T>=2", polygon(4).edges, 1, 2, [[1], [0], [2]], {}),
              ("C_3 (1,1) T=1 n odd", polygon(3).edges, 1, 1, [[1], [2]], {}),
              ("non-admissible (3,0)", dbl, 3, 0, [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [0, 1, 1]], {}),
              ("oracle C_3 (2,0)", polygon(3).edges, 2, 0, [[1, 0], [0, 1]], {"method": "oracle"}),
              ("gauge box", [(0, 1), (1, 2), (2, 3)], 3, 0, None,
               {"fixed": [0, 3], "word": {"hol": (0, 1, 1, 0), "bar": (0, 0, 0, 0)}})]
    for name, E, H, T, lam, kw in routes:
        def h(E=E, H=H, T=T, lam=lam, kw=kw):
            c = cost_estimate(E, H, T, lam, **kw)
            t0 = time.time()
            r = evaluate(E, H, T, lam, **kw)
            wall = time.time() - t0
            m = c["measured"]
            ok = c["route"] == r.method and (c["bound"] is not None or m is not None) and \
                (m is None or wall <= 10 * m["max_wall_s"] + 5)
            return ok, "route %s = %s, %.3f s; bound %s; measured %s" % (
                c["route"], r.method, wall, c["bound"], m and (m["source"], m["max_wall_s"]))
        run("c1 cost route prediction %s" % name, h)

    for name, E, H, T, lam, kap, bd in [
            ("bubble", [(0, 1), (1, 0)], 0, 1, None, None, {"t": [1, 2], "eta": -1}),
            ("C_3 (1,1)", polygon(3).edges, 1, 1, [[F(2)], [F(-1, 3)]], [[0], [F(1, 2)], [F(-2, 3)]],
             {"t": [F(1, 2), 2, F(3, 5)], "eta": 1, "vertices": [0]}),
            ("(1,1) 4 edges, per-edge eta", [(0, 1), (1, 2), (2, 0), (1, 0)], 1, 1, {0: [F(1)], 1: [F(-2, 3)]},
             {0: [F(1, 4)], 1: [F(-1, 2)], 2: [0]},
             {"t": [1, F(1, 2), F(5, 3), F(2, 7)], "eta": (1, -1, -1, 1), "vertices": {2: F(1, 2)}})]:
        def b(E=E, H=H, T=T, lam=lam, kap=kap, bd=bd):
            c = cost_estimate(E, H, T, lam, kappa=kap, boundary=bd)
            r = evaluate(E, H, T, lam, kappa=kap, boundary=bd)
            degs = {bin(mask).count("1") for f in r.value.values() for mask in f}
            ok = c["route"] == r.method and c["bound"]["sign_patterns"] == r.evidence["sign_patterns"] and \
                degs == {sum(c["bound"]["m"])}
            return ok, "%d sign patterns (%s); form degree of every term %s = sum_a m_a = %d (BOUNDARY.md section 4)" \
                % (c["bound"]["sign_patterns"], c["bound"]["eliminations"], sorted(degs), sum(c["bound"]["m"]))
        run("c1 cost boundary %s: sign patterns and form degree sum m_a" % name, b)


def c1():
    c1_sparsity()
    c1_boundary()
    c1_cost()


# ============================================================================ 11 cost of the exact non-SP routes

def cost_nonsp():
    """s08 Prop. 'Cost of exact non-series-parallel evaluation' (subject/fast/COST.md): cost_estimate bound of the
    route 'exact-attempts' against the numerator of the route (LaplaceBulkPolynomial = attempt 1, word inserted)."""
    from evaluate import cost_estimate, _NON_SP_EXACT, LaplaceBulkPolynomial, ESCALATION_OPTIONS
    from htk.series import series_chains
    from htk.bulk_kernels import _scalar_components
    cb = _load("htk_fast_cost_bound", REPO / "subject/fast/cost_bound.py")
    rng = random.Random(SEED + 31)

    def numerator_sizes(G, H, T, lam, word):
        bp = LaplaceBulkPolynomial(G, lam, H=H, T=T, **ESCALATION_OPTIONS)
        num, power = bp.inserted(word)
        n, N = G.loops, G.ne
        k = F(n + H) + F(T, 2) + len(word) - power
        chains = series_chains(G)
        of = {x: i for i, ch in enumerate(chains) for x in ch.edges}
        exps = [tuple(int(x) for x in ex[:N]) for ex in num.to_dict()]
        betas = set()
        for ex in exps:
            bb = [0] * len(chains)
            for e, a in enumerate(ex):
                bb[of[e]] += a
            betas.add(tuple(bb))
        _, coeffs, _, _ = _scalar_components(bp, tuple(word))
        return dict(k=k, exps=exps, betas=betas, terms=len(exps), alphas=len(coeffs),
                    degs=sorted({sum(ex) for ex in exps}), edge=max((max(ex) for ex in exps), default=0),
                    chain=max((max(bb) for bb in betas), default=0), chains=chains)

    cases = [("D2n3-1", 2, 0, 0), ("D2n3-1", 2, 0, 1), ("D3n3-2", 3, 0, 0), ("D3n3-2", 3, 0, 2),
             ("D2n4-1", 2, 0, 0), ("D2n4-2", 2, 0, 0), ("D2n4-3", 2, 0, 0), ("D2n4-5", 2, 0, 1),
             ("D2n4-3", 1, 1, 0), ("D2n4-5", 1, 1, 1)]
    for gid, H, T, wl in cases:
        def f(gid=gid, H=H, T=T, wl=wl):
            G = atlas_graph(gid)
            n, N = G.loops, G.ne
            lam = rand_rows(rng, G.nv - 1, H)
            word = [(rng.randrange(N), rng.randrange(H)) for _ in range(wl)]
            c = cost_estimate(G.edges, H, T, lam, word=word)
            b = c["bound"]
            s = numerator_sizes(G, H, T, lam, word)
            k = s["k"]
            if k.denominator != 1 or k < 0:
                return False, "U-division exponent k = %s" % k
            k = int(k)
            ref = cb.apriori(G, H, T, k=k, wl=wl)
            rk, kap = cb.matroid_tables(cb.chain_structure(G)[2])
            m = len(s["chains"])
            slack = min([(n - k + wl) * rk[S] - kap[S] - sum(bb[i] for i in range(m) if S >> i & 1)
                         for bb in s["betas"] for S in range(1, 1 << m)] or [0])
            ok = c["route"] == "exact-attempts" and s["degs"] in ([], [ref["degree"]]) \
                and s["edge"] <= ref["edge_degree_max"] and s["chain"] <= ref["chain_degree_max"] and slack >= 0 \
                and s["terms"] <= ref["monomials"] <= b["monomials"] and s["alphas"] <= len(s["betas"]) \
                and len(s["betas"]) <= ref["alpha"] <= b["exponent_vectors"] \
                and b["exponent_vectors"] <= b["exponent_vectors_chain"] <= b["exponent_vectors_power"] \
                and b["core_edges"] <= b["core_edges_max"] and b["numerator_degree"] == ref["degree"] + n * k
            return ok, "k=%d: degree %s = %d; edge/chain degree %d/%d <= %d; matroid slack %d >= 0; monomials %d <= " \
                "%d (k) <= %d (a priori); alpha %d (nonzero %d) <= |B| %d (k) <= %d (a priori) <= chain %d <= " \
                "n^m %d; previous %s" % (
                    k, s["degs"], ref["degree"], s["edge"], s["chain"], ref["chain_degree_max"], slack, s["terms"],
                    ref["monomials"], b["monomials"], len(s["betas"]), s["alphas"], ref["alpha"],
                    b["exponent_vectors"], b["exponent_vectors_chain"], b["exponent_vectors_power"],
                    b["previous_bound"]["exponent_vectors_s07"])
        run("cost non-SP %s (H,T)=(%d,%d) |w|=%d: numerator degree, support, exponent vectors <= bound"
            % (gid, H, T, wl), f)

    def sharp():
        e, lam, want = computed_entry("C0879")
        G = Graph(e["graph"]["nv"], [tuple(x) for x in e["graph"]["edges"]])
        c = cost_estimate(G.edges, e["H"], e["T"], lam)
        s = numerator_sizes(G, e["H"], e["T"], lam, [])
        b = c["bound"]
        ok = s["k"] == 0 and s["terms"] == b["monomials"] and len(s["betas"]) == s["alphas"] == b["exponent_vectors"]
        return ok, "C0879 %s (6,0), K4 core, chains %s: monomials %d = bound %d; alpha %d = |B| %d (chain %d, " \
            "previous %d)" % (e["id"], b["chain_lengths"], s["terms"], b["monomials"], s["alphas"],
                              b["exponent_vectors"], b["exponent_vectors_chain"],
                              b["previous_bound"]["exponent_vectors_s07"])
    run("cost non-SP sharpness: values_computed C0879 attains both bounds", sharp, limit=300)

    def monotone():
        out = []
        for gid, H, T in [("D2n3-1", 2, 0), ("D2n4-1", 2, 0), ("D2n4-3", 2, 0), ("D2n4-5", 1, 1), ("D3n3-2", 3, 0)]:
            G = atlas_graph(gid)
            n = G.loops
            seq = [cb.apriori(G, H, T, k=k) for k in range(n)]
            a = [x["alpha"] for x in seq]
            mo = [x["monomials"] for x in seq]
            if any(a[i + 1] > a[i] or mo[i + 1] > mo[i] for i in range(n - 1)):
                return False, "%s: not monotone %s %s" % (gid, a, mo)
            out.append("%s %s" % (gid, a))
        return True, "|B(k)| nonincreasing in k: " + "; ".join(out)
    run("cost non-SP a priori: |B(k)|, monomial bound nonincreasing in k (k = 0 worst case)", monotone)

    def height():
        from math import lcm, log10
        out = []
        for gid, H, T in [("D2n3-1", 2, 0), ("D3n3-2", 3, 0), ("D2n4-1", 2, 0), ("D2n4-3", 1, 1), ("D3n2-1", 2, 1)]:
            G = atlas_graph(gid)
            n, N = G.loops, G.ne
            for _ in range(5):                                       # a zero numerator (e.g. lambda_v = 0) is redrawn
                lam = rand_rows(rng, G.nv - 1, H)
                bp = LaplaceBulkPolynomial(G, lam, H=H, T=T, **ESCALATION_OPTIONS)
                if bp.numerator:
                    break
            k = int(F(n + H) + F(T, 2) - bp.power)
            scale = 1
            for row in lam:
                for x in row:
                    scale = lcm(scale, F(x).denominator)
            f = bp.numerator * bp.U ** k * scale ** (H * n)
            norm = sum(abs(F(str(c))) for c in f.to_dict().values())
            rows = [[int(scale * F(x)) for x in row] for row in lam]
            rows.append([-sum(r[a] for r in rows) for a in range(H)])
            Cinf = max(abs(int(x)) for row in G.cycle_matrix() for x in row)
            u = n * Cinf + F(sum(abs(x) for row in rows for x in row), 2) + T
            dfac = 1
            for j in range(n - 1, 0, -2):
                dfac *= j
            bound = (F(dfac, 2 ** (n // 2)) if T else 1) * u ** (2 * N) * (N * Cinf * u) ** (n * n - 1)
            if norm.denominator != 1 or not 0 < norm <= bound:
                return False, "%s (%d,%d): ||f||_1 = %s, bound %s" % (gid, H, T, norm, bound)
            out.append("%s(%d,%d) k=%d: 10^%.1f <= 10^%.1f" % (gid, H, T, k, log10(norm), log10(bound)))
        return True, "||U^k P scale^(Hn)||_1 integral, <= (n-1)!!^T 2^(-nT/2) u^(2N) (N|C| u)^(n^2-1): " + "; ".join(out)
    run("cost non-SP height of the linear-minor numerator f = U^k P (integral sources)", height)

    def flats():
        out = []
        for gid in ("D2n3-1", "D2n4-1", "D2n4-2", "D2n4-3", "D3n3-2"):
            G = atlas_graph(gid)
            n = G.loops
            _, lengths, cols, _ = cb.chain_structure(G)
            rk, kap = cb.matroid_tables(cols)
            fl = cb.connected_flats(rk, kap, len(cols))
            for k in range(n):
                f_ = [(n - k) * rk[S] - kap[S] if S else 0 for S in range(len(rk))]
                d = n * n - 1 - n * k
                a = cb.matroid_count(lengths, f_, d, n - 1 - k, flats=fl)
                z = cb.matroid_count(lengths, f_, d, n - 1 - k, flats=list(range(1, len(rk))))
                if a != z:
                    return False, "%s k=%d: connected flats %s, all subsets %s" % (gid, k, a, z)
            out.append("%s: %d flats of %d sets" % (gid, len(fl), len(rk) - 1))
        return True, "|B| over connected flats = over all chain sets: " + "; ".join(out)
    run("cost non-SP: constraint reduction to connected flats (count unchanged)", flats)

    def five():
        e, lam, want = computed_entry("C0036")
        G = Graph(e["graph"]["nv"], [tuple(x) for x in e["graph"]["edges"]])
        t0 = time.time()
        c = cost_estimate(G.edges, e["H"], e["T"], lam)
        dt = time.time() - t0
        b = c["bound"]
        ok = c["route"] == "exact-attempts" and dt < 30 and b["numerator_degree"] == 24 and \
            b["exponent_vectors"] <= b["exponent_vectors_chain"] <= 5 ** b["core_edges"] and b["core_edges"] <= 12
        return ok, "C0036 %s (2,0) n=5: %.2f s; d=%d, m=%d, |B| %s, chain %d, previous %d" % (
            e["id"], dt, b["numerator_degree"], b["core_edges"], b["exponent_vectors_matroid"],
            b["exponent_vectors_chain"], b["previous_bound"]["exponent_vectors_s07"])
    run("cost non-SP n=5: cost_estimate is graph data only (C0036)", five)


# ============================================================================ 12 second review (REVIEW2.md)

def _fast():
    if str(REPO / "subject/fast") not in sys.path:
        sys.path.insert(0, str(REPO / "subject/fast"))
    import fast
    return fast


def _graph_json(gid):
    g = next(x for x in json.loads((REPO / "subject/atlas/graphs.json").read_text())["graphs"] if x["id"] == gid)
    return Graph(g["nv"], [tuple(e) for e in g["edges"]])


def _exc(fn):
    try:
        return None, fn()
    except Exception as e:  # noqa: BLE001
        return e, None


def _same(a, b):
    a = {k: F(v) for k, v in a.items() if v}
    b = {k: F(v) for k, v in b.items() if v}
    return a == b


# D3n4-67 (3,0), sources of review2 sweep H / bug09_case_t0.py
D3N4_67_LAM = [[F(x) for x in r] for r in [['4/3', '-1', '-3'], ['2', '-1/2', '-1/3'], ['2', '1/2', '-3/2'],
               ['-3', '3/2', '-2'], ['-6', '-2', '2'], ['2', '2', '3/2'], ['2', '-5/2', '5/3'], ['1', '-1', '-3'],
               ['5/3', '-5/3', '4/3']]]


# fast before the fix, graphs.json and relabelled (review2/bug09.log) = evaluate scalar-periods on the relabelled graph
# (review2/sweep_H.log); evaluate on the graphs.json labelling with default arguments: series after 196 s
D3N4_67_VALUE = {"1": F(-885198419787064199, 4936942338048000), "z3": F(19275710653193, 95234227200)}


def review2():
    """REVIEW2.md findings 1-9: one test per reproducer (review2/bugNN.py) and the fixes of section 'Fixes'."""
    from evaluate import cost_estimate, _run_guarded, check_bulk_inputs
    fast = _fast()
    import t1mod
    tri, lam3 = polygon(3).edges, [[1, 2], [3, 4]]

    # ---- 1: series-parallel, T=1, n=6: periods-first branch -> sp (bug01)
    def b1():
        E = [(0, 1)] * 7
        want = evaluate(E, 0, 1, None).value
        got, sp = fast.evaluate_fast(E, 0, 1, None), fast.evaluate_fast(E, 0, 1, None, route="sp")
        return got == sp == want == {"pi^3": F(1)}, "banana (0,1)^7 (0,1): evaluate %s, fast %s [%s], fast sp %s" % (
            fstr(want), fstr(got), fast.LAST.get("route"), fstr(sp))
    run("review2 #1 fast SP graph T=1 n=6 (bug01): default = route sp = evaluate = pi^3", b1)
    run("review2 #1 fast non-SP T=1 n=6 (D2n6-335 at (1,1)) -> NotImplementedError",
        expect_raises(NotImplementedError, "n in {2, 4}",
                      lambda: fast.evaluate_fast(_graph_json("D2n6-335").edges, 1, 1, [[1]] * 7)))

    # ---- 2: sources validated before the sparsity-zero route (bug02)
    def b2():
        dbl = [(0, 1), (0, 1), (0, 2), (2, 3), (3, 4), (4, 5), (5, 1)]
        out, ok = [], True
        for name, l_dbl, l_tri in [("None", None, None), ("float rows", [[0.5, 1.0, 0.0]] * 5, [[0.5, 1.0], [1, 2]]),
                                   ("2 rows", [[1, 0, 0]] * 2, [[1, 0]]), ("nv unbalanced rows", [[1, 0, 0]] * 6,
                                                                           [[1, 0]] * 3)]:
            e1, r1 = _exc(lambda: evaluate(dbl, 3, 0, l_dbl))
            e2, _ = _exc(lambda: evaluate(tri, 2, 0, l_tri))
            ok &= e1 is not None and type(e1) is type(e2) and isinstance(e1, (ValueError, TypeError))
            out.append("%s: %s / %s" % (name, type(e1).__name__ if e1 else "value", type(e2).__name__ if e2 else "value"))
        good = evaluate(dbl, 3, 0, [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [0, 1, 1]])
        ok &= good.method == "sparsity-zero" and good.value == {}
        return ok, "non-admissible (3,0) / C_3 (2,0): %s; valid sources: %s %s" % ("; ".join(out), good.method,
                                                                                  fstr(good.value))
    run("review2 #2 invalid sources on a non-admissible graph (bug02): same rejection as on C_3, before sparsity-zero",
        b2)

    # ---- 3: non-integer word slots (bug03)
    def b3():
        out, ok = [], True
        for w in ([(0.7, 0)], [(1, 1.9)], {(F(1, 2), 0): 1}, [(True, 0)]):
            e, _ = _exc(lambda: evaluate(tri, 2, 0, lam3, word=w))
            ok &= isinstance(e, ValueError) and "integer" in str(e)
            out.append("%s -> %s" % (w, type(e).__name__ if e else "value"))
        a = evaluate(tri, 2, 0, lam3, word=[(1, 1)]).value
        b = evaluate(tri, 2, 0, lam3, word=[(F(1), 1.0)]).value
        ok &= a == b == {"1": F(-10, 3)}
        return ok, "%s; integral slots (1,1) = (Fraction(1), 1.0): %s" % ("; ".join(out), fstr(a))
    run("review2 #3 non-integer word slots (bug03) -> ValueError; integral values unchanged", b3)

    # ---- 4: power-0 word = empty word on every route (bug04)
    def b4():
        bd = {"t": [1], "eta": 1, "vertices": [1]}
        a = evaluate([(0, 1)], 1, 1, [[2]], boundary=bd).value
        b = evaluate([(0, 1)], 1, 1, [[2]], word={(0, 0): 0}, boundary=bd).value
        c = fast.evaluate_fast(tri, 2, 0, lam3, word={(0, 0): 0})
        d = fast.evaluate_fast(tri, 2, 0, lam3)
        e = evaluate(tri, 2, 0, lam3, word={(0, 0): 0}).value
        err, _ = _exc(lambda: evaluate([(0, 1)], 1, 1, [[2]], word={(0, 0): 1}, boundary=bd))
        ok = a == b and c == d == e and isinstance(err, UnsupportedCase) and "current word" in str(err)
        return ok, "boundary word {(0,0):0} = None: %s; fast {(0,0):0} = fast None = evaluate: %s; power 1 at the " \
            "boundary: %s" % (a == b, fstr(c), type(err).__name__)
    run("review2 #4 word {(0,0): 0} (bug04): boundary route and fast = no word", b4)

    # ---- 5: fast validation = evaluate (bug05)
    def b5():
        out, ok = [], True
        for name, args in [("dict, unbalanced root", (tri, 2, 0, {0: [1, 2], 1: [3, 4], 2: [0, 0]})),
                           ("float 0.1", (tri, 2, 0, [[0.1, 1], [3, 4]])),
                           ("lam at H=0", ([(0, 1)] * 3, 0, 1, [[5]])),
                           ("lam None at H=2", (tri, 2, 0, None)),
                           ("dict vertex outside", (tri, 2, 0, {5: [1, 2]}))]:
            e1, _ = _exc(lambda: evaluate(*args))
            e2, _ = _exc(lambda: fast.evaluate_fast(*args))
            ok &= e1 is not None and type(e1) is type(e2)
            out.append("%s: %s / %s" % (name, type(e1).__name__ if e1 else "value", type(e2).__name__ if e2 else "value"))
        v = fast.evaluate_fast(tri, 2, 0, [[F(1, 10), 1], [3, 4]])
        ok &= v == {"1": F(-13, 10)} and fast.check_bulk_inputs is check_bulk_inputs
        return ok, "evaluate / fast: %s; lam 1/10: %s" % ("; ".join(out), fstr(v))
    run("review2 #5 fast source validation (bug05) = evaluate (shared check_bulk_inputs)", b5)

    # ---- 6: cost_estimate rejects what evaluate rejects (bug06, sweep G)
    def b6():
        th = [(0, 1)] * 3
        cases = [((([(0, 1), (1, 2)], 1, 0, [[1], [2]])), {}),
                 ((([(0, 1), (2, 3), (2, 3)], 1, 0, [[1], [2], [3]])), {}),
                 (((th, 0, 1, None)), dict(cutoffs=(2, 14), method="oracle")),
                 (((tri, 2, 0, lam3)), dict(kappa=[[1], [2]])),
                 (((tri, 2, 0, lam3)), dict(method="bogus")),
                 (((tri, 2, 0, lam3)), dict(boundary={"t": [1, 1, 1], "eta": 1}, method="series")),
                 (((tri, 2, 0, lam3)), dict(word=[(0, 2)])),
                 (((tri, 2, 0, lam3)), dict(word=[(0.5, 0)])),
                 (((polygon(4).edges, 1, 2, [[1], [0], [2]])), dict(method="oracle")),
                 (((th, 0, 1, None)), dict(method="oracle", kappa=[[1]])),
                 (((th, 0, 1, None)), dict(rss_limit=0)),
                 ((([(0, 1), (1, 2), (2, 3)], 2, 1, None)), dict(fixed=[0, 3], word={"hol": (0, 1, 1, 0),
                                                                                       "bar": (0, 0, 0, 0)})),
                 ((([(0, 1)], 1, 1, [[2]])), dict(word={(0, 0): 1}, boundary={"t": [1], "eta": 1, "vertices": [1]}))]
        out, ok = [], True
        for a, kw in cases:
            ec, c = _exc(lambda: cost_estimate(*a, **kw))
            ee, _ = _exc(lambda: evaluate(*a, **kw))
            ok &= ec is not None and type(ec) is type(ee)
            out.append("%s/%s" % (type(ec).__name__ if ec else "route %s" % c["route"], type(ee).__name__ if ee else "value"))
        for a, kw in [(((tri, 2, 0, lam3)), {}), ((([(0, 1)], 1, 1, [[2]])), dict(word={(0, 0): 0}))]:
            c, r = cost_estimate(*a, **kw), evaluate(*a, **kw)
            ok &= c["route"] == r.method
            out.append("%s=%s" % (c["route"], r.method))
        return ok, "; ".join(out)
    run("review2 #6 cost_estimate vs evaluate (bug06, sweep G): 13 rejected inputs, same exception class; 2 routes",
        b6)

    # ---- 7: T=1 non-SP degenerate sources (bug07)
    def b7():
        cases = [("D2n4-1", 1, [[F(0)]] * 5, True), ("D2n4-5", 1, [[F(0)], [F(1, 3)], [F(0)], [F(0)], [F(0)]], True),
                 ("D2n4-5", 1, [[F(0)], [F(0)], [F(3, 2)], [F(0)], [F(-3, 2)]], True),
                 ("D2n4-12", 1, [[F(1)], [F(0)], [F(0)], [F(0)], [F(0)]], True),
                 ("D3n4-2", 2, [[F(0), F(v + 1, 2)] for v in range(9)], False)]
        out, ok = [], True
        for gid, H, lam, with_eval in cases:
            G = atlas_graph(gid)
            got = fast.evaluate_fast(G.edges, H, 1, lam)
            route = fast.LAST.get("route")
            want = evaluate(G.edges, H, 1, lam).value if with_eval else {}
            ok &= got == want == {} and route == "periods" and "t1mod_error" in fast.LAST
            out.append("%s (%d,1): %s [%s]" % (gid, H, fstr(got), route))
        return ok, "; ".join(out) + " (= evaluate; D3n4-2: one zero component, K = 0 by homogeneity)"
    run("review2 #7 T=1 non-SP degenerate sources (bug07): t1mod ArithmeticError -> polarization 1.5 = evaluate = 0",
        b7)

    # ---- 8: T=1 non-SP, large rational sources (bug08)
    def b8():
        E = atlas_graph("D2n4-1").edges
        qs = [1000000000039, 1000000000061, 1000000000063, 1000000000091, 1000000000121]
        nums = [12345678901234567890123456789012345678901, -98765432109876543210987654321098765432109,
                31415926535897932384626433832795028841971, -27182818284590452353602874713526624977572,
                16180339887498948482045868343656381177203]
        lam = [[F(a, q)] for a, q in zip(nums, qs)]
        ev = evaluate(E, 1, 1, lam).value
        sym = fast.evaluate_fast(E, 1, 1, lam, route="symbolic")
        t0 = time.time()
        got = fast.evaluate_fast(E, 1, 1, lam)
        dt = time.time() - t0
        return _same(got, ev) and _same(sym, ev) and fast.LAST.get("route") == "periods", \
            "prism (1,1), |a| ~ 1e40, q ~ 1e12: fast = evaluate = symbolic: %s, route %s, %.1f s, t1mod: %s" % (
                _same(got, ev), fast.LAST.get("route"), dt, fast.LAST.get("t1mod_error", "-")[:70])
    run("review2 #8 T=1 large rational sources (bug08): t1mod past the prime cap -> polarization = evaluate", b8)

    def b8r():
        rng = random.Random(SEED + 41)
        ps, M = [], 1
        gen = t1mod._primes()
        while len(ps) < 50:
            ps.append(next(gen))
        for p in ps:
            M *= p
        out = []
        for _ in range(5):
            num, den = rng.randrange(-2 ** 560, 2 ** 560), rng.randrange(1, 2 ** 560)
            x = F(num, den)
            a = x.numerator * pow(x.denominator, -1, M) % M
            out.append(t1mod._ratrec(a, M) == x)
        return all(out) and M > 2 ** 1200, "M = product of 50 primes (%d bits), 5 rationals of 560-bit height: %s" % (
            M.bit_length(), out)
    run("review2 #8 t1mod._ratrec exact Wang bound (isqrt) beyond 2^1024 (bug08 OverflowError)", b8r)

    # ---- 9: labelling-independent determinant cost (bug09)
    def relabellings(G, lam_full, D, count, seed):
        rng = random.Random(seed)
        out = [(G, lam_full, 1, "graphs.json")]
        for k in range(count):
            G2, lam2, _, eps, _ = transport(G, lam_full, [], D, rng)
            out.append((G2, lam2, eps, "relabelling %d" % (k + 1)))
        return out

    def guarded_fast(G, H, T, lam):
        def job():
            t0 = time.time()
            v = fast.evaluate_fast(G.edges, H, T, lam)
            return v, time.time() - t0, dict(fast.NUMERATOR_BASIS), fast.LAST.get("route")
        return _run_guarded(job, 1200, 240)

    def b9_t0():
        G = atlas_graph("D3n4-67")
        lam = D3N4_67_LAM + [[-sum(r[a] for r in D3N4_67_LAM) for a in range(3)]]
        want = D3N4_67_VALUE
        rows, ok = [], True
        for G2, lam2, eps, name in relabellings(G, lam, 3, 5, SEED + 42):
            st, pay, info = guarded_fast(G2, 3, 0, lam2)
            if st != "ok":
                ok = False
                rows.append("%s: %s %s" % (name, st, pay))
                continue
            v, dt, basis, route = pay
            good = _same(v, scaled(want, eps))
            ok &= good and dt < 5 and info["peak_mb"] < 600
            rows.append("%s: %.2f s, %d MB, est %.3g (default %.3g), = eps K %s" % (
                name, dt, info["peak_mb"], basis["estimate"], basis["default_estimate"], good))
        return ok, "%s" % "; ".join(rows)
    run("review2 #9 D3n4-67 (3,0) (bug09; graphs.json labelling was 150 s / 1.5 GB): 6 labellings < 5 s, < 600 MB, "
        "= eps * value before the fix (review2/bug09.log)", b9_t0, limit=900)

    def b9_t1():
        e, lam, want = computed_entry("C0329")
        G = Graph(e["graph"]["nv"], [tuple(x) for x in e["graph"]["edges"]])
        full = lam + [[-sum(r[a] for r in lam) for a in range(2)]]
        rows, ok = [], True
        for G2, lam2, eps, name in relabellings(G, full, 3, 3, SEED + 43):
            st, pay, info = guarded_fast(G2, 2, 1, lam2)
            if st != "ok":
                ok = False
                rows.append("%s: %s %s" % (name, st, pay))
                continue
            v, dt, basis, route = pay
            good = _same(v, scaled(want, eps))
            ok &= good and dt < 30 and info["peak_mb"] < 800
            rows.append("%s: %s %.1f s, %d MB, est %.3g (default %.3g), = stored %s" % (
                name, route, dt, info["peak_mb"], basis["estimate"], basis["default_estimate"], good))
        return ok, "; ".join(rows)
    run("review2 #9 C0329 (D3n4-183, (2,1)) polarization (bug09: seed 5 killed at 150 s): 4 labellings < 30 s, "
        "< 800 MB, = stored", b9_t1, limit=900)

    def b9_basis():
        out, ok = [], True
        for gid, H, T in [("D3n4-67", 3, 0), ("D2n4-1", 2, 0), ("D3n4-183", 2, 1)]:
            G = atlas_graph(gid)
            rng = random.Random(SEED + 44)
            lam = D3N4_67_LAM if gid == "D3n4-67" else rand_rows(rng, G.nv - 1, H)
            n, N = G.loops, G.ne
            base = [[int(x * 6) for x in r] for r in lam]
            if T:
                base = [r + [v] for r, v in zip(base, G.incidence()[0])]
            src = base + [[-sum(r[a] for r in base) for a in range(len(base[0]))]]
            Mk = fast._minor_bounds(G)
            ref, same, sizes, tried = None, 0, set(), 0           # sizes: bases used
            while len(sizes) < 6 and tried < 200:      # 6 bases of a priori estimate <= 10^7 (fast._det_estimate)
                tried += 1
                eo = list(range(N))
                rng.shuffle(eo)
                tree, co = fast._kruskal(G, eo), list(range(n))
                rng.shuffle(co)
                if (tuple(tree), tuple(co)) in sizes:
                    continue
                C = fast._cycle_basis(G, tree, co)
                flow = [[int(x) for x in row] for row in fast.tree_flow(G, src, tree=tree)]
                f = fast.linear_minor_forms(C, src, flow, n, N)[0]
                if fast._det_estimate([[len(v) for v in row] for row in f], Mk, 10 ** 7) > 10 ** 7:
                    continue
                P, den = fast.linear_minor(C, src, flow, n, N)
                ref = ref or (P, den)
                same += P * ref[1] == ref[0] * den
                sizes.add((tuple(tree), tuple(co)))
            ok &= same == len(sizes) == 6 and len(ref[0]) > 0
            out.append("%s (%d,%d): %d bases (of %d drawn), P/den equal %d, %d terms" % (
                gid, H, T, len(sizes), tried, same, len(ref[0])))
        return ok, "; ".join(out)
    run("review2 #9 linear minor P/den independent of the cycle basis (spanning tree, cycle order)", b9_basis)

    def b9_fallback():
        G = atlas_graph("D3n4-67")
        base = [[int(x * 6) for x in r] for r in D3N4_67_LAM]
        src = base + [[-sum(r[a] for r in base) for a in range(3)]]
        rng = random.Random(SEED + 46)
        eo = list(range(G.ne))
        rng.shuffle(eo)
        tree = fast._kruskal(G, eo)
        C = fast._cycle_basis(G, tree, list(range(G.loops)))
        flow = [[int(x) for x in row] for row in fast.tree_flow(G, src, tree=tree)]
        M = fast.linear_minor_matrix(C, src, flow, G.loops, G.ne)[0]
        one = fast._ctx(G.ne).constant(1)
        blk = max(fast._blocks(M)[1], key=len)
        ref = fast._det(blk, one)
        saved = fast.DET_MAX_TERMS, fast.DET_MAX_RSS_MB, fast.DET_MIN_GROWTH_MB, fast.LAPLACE_MAX_MASKS
        n0 = fast.STATS["det-fallback"]
        try:
            fast.DET_MAX_TERMS = 50                                      # Laplace over budget -> Bareiss
            a = fast._det(blk, one)
            fa = fast.STATS["det-fallback"] - n0
            fast.DET_MAX_TERMS = saved[0]
            fast.DET_MAX_RSS_MB, fast.DET_MIN_GROWTH_MB, fast.LAPLACE_MAX_MASKS = -1, -10 ** 9, 0  # Bareiss first, over budget
            b = fast._det(blk, one)
            fb = fast.STATS["det-fallback"] - n0 - fa
            fast.DET_MAX_TERMS = 50                                      # both over budget
            e, _ = _exc(lambda: fast._det(blk, one))
            fast.DET_MAX_TERMS = 1000
            fast.DET_MAX_RSS_MB, fast.DET_MIN_GROWTH_MB, fast.LAPLACE_MAX_MASKS = saved[1:]
            e2, _ = _exc(lambda: fast._det(M, one, fast._minor_bounds(G)))   # block product over budget
        finally:
            fast.DET_MAX_TERMS, fast.DET_MAX_RSS_MB, fast.DET_MIN_GROWTH_MB, fast.LAPLACE_MAX_MASKS = saved
        ok = a == ref and b == ref and fa == 1 and fb == 1 and isinstance(e, fast.DeterminantBudget) \
            and isinstance(e2, fast.DeterminantBudget) and "product" in str(e2) and len(ref) > 50
        return ok, "block %dx%d, det %d terms: Laplace->Bareiss %s (%d), Bareiss->Laplace %s (%d); both: %s; " \
            "product: %s" % (len(blk), len(blk), len(ref), a == ref, fa, b == ref, fb, str(e)[:110], str(e2)[:90])
    run("review2 #9 determinant budget: route fallback and DeterminantBudget (no guard kill)", b9_fallback)

    def b9_heavy():
        G = _graph_json("D2n6-335")
        rng = random.Random(SEED + 45)
        lam = rand_rows(rng, G.nv - 1, 2)
        st, pay, info = _run_guarded(lambda: _exc(lambda: fast.evaluate_fast(G.edges, 2, 0, lam))[0], 1200, 120)
        ok = st == "ok" and isinstance(pay, fast.DeterminantBudget) and info["seconds"] < 60
        return ok, "D2n6-335 (2,0) n=6: %s %s (%.1f s, %d MB)" % (st, str(pay)[:130], info["seconds"], info["peak_mb"])
    run("review2 #9 D2n6-335 (2,0) n=6: numerator above DET_MAX_TERMS -> DeterminantBudget before the product", b9_heavy)


GROUPS = ("closed", "atlas", "t1", "kappa", "t2", "defects", "series", "errors", "review", "c1", "cost", "review2")


def main():
    """python3 tests.py [--quick] [--groups g1,g2,...]  (default: all of GROUPS)."""
    quick = "--quick" in sys.argv
    groups = GROUPS
    if "--groups" in sys.argv:
        groups = tuple(sys.argv[sys.argv.index("--groups") + 1].split(","))
        unknown = set(groups) - set(GROUPS)
        if unknown:
            sys.exit("unknown groups %s; known %s" % (sorted(unknown), GROUPS))
    table = {"closed": closed_forms, "atlas": lambda: atlas(1 if quick else 3), "t1": t_one,
             "kappa": bulk_fourier, "t2": t_two, "defects": defects, "series": series, "errors": errors,
             "review": review, "c1": c1, "cost": cost_nonsp, "review2": review2}
    t0 = time.time()
    print("# evaluator tests, seed %d, python %s, groups %s" % (SEED, sys.version.split()[0], ",".join(groups)),
          flush=True)
    for g in groups:
        table[g]()
    npass = sum(ok for _, ok in RESULTS)
    nfail = len(RESULTS) - npass
    print("# summary: %d tests, %d PASS, %d FAIL, %.1f s" % (len(RESULTS), npass, nfail, time.time() - t0))
    sys.exit(0 if nfail == 0 else 1)


if __name__ == "__main__":
    main()
