"""Profile the reviewed evaluator's exact route on 3 entries per heavy class.

python3 profile_old.py [--classes ...] > profile_old.log
Stage timers (monkeypatched, htk unchanged): BulkPolynomial construction (determinants),
check_at, _scalar_components (Fraction collapse), period worker (subprocess: lookup),
sp_reduce construction, SP density, SP integration. cProfile top functions per entry.
Same polynomial recipe as subject/evaluator attempt 1 (LaplaceBulkPolynomial, budget 1),
in process (no fork), so stage times add up to the htk call.
"""
import cProfile
import io
import json
import pstats
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "code"))

import htk.bulk_kernels as BK  # noqa: E402
import htk.spred as SPR  # noqa: E402
from htk.graph import Graph  # noqa: E402
from htk.topological_polynomial import BulkPolynomial  # noqa: E402

LAPLACE_MAX = 8


class LaplaceBulkPolynomial(BulkPolynomial):
    """Copy of subject/evaluator/evaluate.py LaplaceBulkPolynomial (that folder is being edited)."""

    def determinant(self, matrix):
        rows = [list(r) for r in matrix]
        size = len(rows)
        if size == 0 or size > LAPLACE_MAX:
            return super().determinant(matrix)
        terms = {0: self.context.constant(1)}
        for row in rows:
            nxt = {}
            for mask, minor in terms.items():
                for j, value in enumerate(row):
                    if mask >> j & 1 or not value:
                        continue
                    new = mask | (1 << j)
                    signed = value * minor
                    if (mask >> (j + 1)).bit_count() % 2:
                        signed = -signed
                    nxt[new] = self._bounded(nxt[new] + signed) if new in nxt else signed
            terms = nxt
            self._buffer(terms.values())
        return terms.get((1 << size) - 1, self.context.constant(0))


TIMES = {}


def timed(name, fn):
    def wrapper(*a, **k):
        t = time.perf_counter()
        try:
            return fn(*a, **k)
        finally:
            TIMES[name] = TIMES.get(name, 0.0) + time.perf_counter() - t
    return wrapper


class TimedLaplace(LaplaceBulkPolynomial):
    def __init__(self, *a, **k):
        t = time.perf_counter()
        super().__init__(*a, **k)
        TIMES["BulkPolynomial (dets, U-division, identities)"] = TIMES.get(
            "BulkPolynomial (dets, U-division, identities)", 0) + time.perf_counter() - t
        TIMES["numerator terms"] = len(self.numerator)


BK.BulkPolynomial = TimedLaplace
TimedLaplace.check_at = timed("check_at (control at one t)", TimedLaplace.check_at)
TimedLaplace.check_polynomial_identities = timed("  of which identity checks", TimedLaplace.check_polynomial_identities)
TimedLaplace.determinant = timed("  of which determinants", TimedLaplace.determinant)
BK._scalar_components = timed("_scalar_components (chain Beta collapse, Fraction)", BK._scalar_components)
BK._BulkPeriodWorker.__init__ = timed("period worker start (subprocess + imports)", BK._BulkPeriodWorker.__init__)
BK._BulkPeriodWorker.integrate = timed("period worker integrate (lookup)", BK._BulkPeriodWorker.integrate)
SPR.SPReduction.__init__ = timed("sp_reduce (plan + reconstruct)", SPR.SPReduction.__init__)
SPR.SPReduction.density = timed("SP density (local dets / rho, + selfcheck)", SPR.SPReduction.density)
SPR.SPReduction.selfcheck = timed("  of which SP selfcheck", SPR.SPReduction.selfcheck)
SPR.RatioDensity.integrate = timed("SP Dirichlet integration", SPR.RatioDensity.integrate)
BK.sp_reduce = SPR.sp_reduce


def pick():
    rows = [json.loads(L) for L in (REPO / "subject/evaluator/review_scan.jsonl").read_text().splitlines() if L]
    comp = {e["vid"]: e for e in json.loads((REPO / "subject/atlas/values_computed.json").read_text())["values"]}
    last = {r["vid"]: r for r in rows if r["vid"] in comp}
    out = []
    for cls in [(1, 4, "scalar-periods"), (0, 3, "scalar-periods"), (0, 4, "scalar-periods"),
                (1, 4, "series-parallel"), (0, 3, "series-parallel")]:
        rs = sorted([r for r in last.values() if (r["T"], r["n"], r.get("method")) == cls], key=lambda r: r["wall"])
        # low, median, upper quartile (the slowest (1,4) entries exceed 150 s each)
        idx = [len(rs) // 8, len(rs) // 2, (3 * len(rs)) // 4]
        if cls[2] == "scalar-periods" and cls[:2] == (1, 4):
            idx = [0, 6, 7]
        for i in idx:
            out.append((cls, last[rs[i]["vid"]]["wall"], comp[rs[i]["vid"]]))
    return out


def main():
    wanted = sys.argv[1:]
    for cls, old_wall, e in pick():
        if wanted and e["vid"] not in wanted:
            continue
        TIMES.clear()
        G = Graph(e["graph"]["nv"], e["graph"]["edges"])
        lam = [[F(x) for x in row] for row in e["sources"][:-1]]
        pr = cProfile.Profile()
        t = time.perf_counter()
        pr.enable()
        v = BK.evaluate_bulk(G, lam, H=e["H"], T=e["T"], word=(), route="auto", period_timeout=600,
                             polynomial_options={"max_terms": 10_000_000, "max_total_terms": 40_000_000,
                                                 "max_minors": 1_000_000})
        pr.disable()
        wall = time.perf_counter() - t
        got = {k: F(x) for k, x in v.coefficients.items()} if hasattr(v, "coefficients") else None
        want = {k: F(x) for k, x in e["value"].items()}
        print("== %s %s H=%d T=%d n=%d N=%d class=%s route=%s wall=%.2f s (review_scan %.2f s) match=%s" % (
            e["vid"], e["id"], e["H"], e["T"], len(e["graph"]["edges"]) - e["graph"]["nv"] + 1,
            len(e["graph"]["edges"]), cls, getattr(v, "route", None), wall, old_wall, got == want))
        for k, x in TIMES.items():
            print("   %-55s %s" % (k, ("%.3f s  %5.1f%%" % (x, 100 * x / wall)) if isinstance(x, float) else x))
        s = io.StringIO()
        pstats.Stats(pr, stream=s).sort_stats("tottime").print_stats(8)
        print("\n".join("   | " + L for L in s.getvalue().splitlines()[6:20] if L.strip()))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
