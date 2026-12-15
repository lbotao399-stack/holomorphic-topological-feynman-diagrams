"""Kernel-level check of Y0REACH.md (T = 0): K_Gamma(lambda; 0) through the legal S, P, Y0 sequence of the
decision procedure (polynomial density of Proposition prop:reach-identities, eq. eq:reach-kernel, Gamma' = one
edge, integrated over the product of simplices) vs subject/evaluator/evaluate.py (read-only), exact.

Control: the sourceless condition dropped (Y0 map, no transfer, at a sourced degree-3 vertex), on (Gamma, W)
outside R(W): wrong kernel (and Kirchhoff fails pointwise).

Run from the repo root under the guard:
  PATH=/Users/libotao/MinerU/.venv/bin:$PATH PYTHONPATH=$HOME/Library/Python/3.13/lib/python/site-packages:code \
  python3 subject/atlas/guard.py --rss 1500 --wall 1200 -- python3 subject/foundations/reach/y0_kernel.py [part]
part: pos1 (= pos) | pos2 | zero | ctrl | all.  Output: reach/y0_kernel.log (pos1), reach/y0_kernel_pos2.log
(pos2), reach/y0_kernel_zero.log (zero), reach/y0_kernel_ctrl.log (ctrl).
"""
import itertools
import os
import random
import signal
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from y0_lib import REPO, brute_simple, decide, load_atlas, mask_of, masks, replay  # noqa: E402

sys.path.insert(0, os.path.join(REPO, "code"))
sys.path.insert(0, os.path.join(REPO, "explore", "circuit-general", "atlas"))
sys.path.insert(0, os.path.join(REPO, "subject", "evaluator"))
from htk.graph import Graph  # noqa: E402
from polyreduce import Elimination, FullReduction, _is_zero  # noqa: E402
from evaluate import evaluate  # noqa: E402

LOG = None
TIME_CAP = 10
BUDGET = 900


class Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise Timeout()


def out(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def sources_on(nv, W, H, rng):
    """lambda_v (v < root) with support W, sum over all vertices zero, generic integers."""
    root = nv - 1
    Ws = sorted(W)
    lam = {v: [0] * H for v in range(nv)}
    free = [v for v in Ws if v != root] if root in Ws else Ws[:-1]
    for v in free:
        while True:
            x = [rng.randint(-4, 4) for _ in range(H)]
            if any(x):
                break
        lam[v] = x
    last = root if root in Ws else Ws[-1]
    lam[last] = [-sum(lam[v][i] for v in free) for i in range(H)]
    if not any(lam[last]):
        lam[free[0]] = [a + 1 for a in lam[free[0]]]
        lam[last] = [-sum(lam[v][i] for v in free) for i in range(H)]
    assert all(any(lam[v]) for v in Ws)
    assert all(sum(lam[v][i] for v in range(nv)) == 0 for i in range(H))
    return [lam[v] for v in range(nv - 1)]


def kernel_moves(nv, E, H, lam, plan, rng, drop=False):
    G = Graph(nv, E)
    red = FullReduction(G, plan)
    if drop:
        red.el.__class__ = DropY
    pts = 0
    kirchhoff = True
    for _ in range(2):
        xi = red.random_point(rng)
        try:
            g, b, _ = red.check_point(lam, xi)
            pts += int(g == b)
        except AssertionError:
            kirchhoff = False
    dens = red.poly_density(lam)
    return red.integrate(dens), pts, kirchhoff


class DropY(Elimination):
    """Control: Y0 map at every degree-3 elimination, the source of the eliminated vertex dropped."""

    def sources(self, lam0, bv, tall, zero, polynomial=False):
        lam = {v: list(x) for v, x in lam0.items()}
        lamv = {}
        for i, st in enumerate(self.steps):
            if st.kind == "S":
                lv = lam.pop(st.v)
                lamv[i] = lv
                u, w = st.nbrs
                a1, a2 = bv[st.block[0]], bv[st.block[1]]
                lam[u] = [x + a2 * y for x, y in zip(lam[u], lv)]
                lam[w] = [x + a1 * y for x, y in zip(lam[w], lv)]
            elif st.kind == "Y":
                lv = lam.pop(st.v)
                lamv[i] = [y * 0 for y in lv]
        self._lamv = lamv
        return lam


def ev_value(nv, E, H, lam, fast=False):
    """evaluate(method='exact') in the evaluator's guarded child process. fast: wall 30 s, period timeout 20 s,
    returns (None, t) when no exact route applies; else falls back to method='auto'."""
    from evaluate import UnsupportedCase
    err = None
    for attempt in range(3):
        try:
            t = time.time()
            try:
                if fast:
                    r = evaluate(E, H, 0, lam, method="exact", rss_limit=1000, wall_limit=30, period_timeout=20)
                else:
                    r = evaluate(E, H, 0, lam, method="exact", rss_limit=1200, wall_limit=150)
            except UnsupportedCase:
                if fast:
                    return None, time.time() - t
                r = evaluate(E, H, 0, lam, rss_limit=1200, wall_limit=150)
            return r, time.time() - t
        except Exception as e:  # noqa: BLE001  transient errors while the evaluator is being edited
            err = e
            time.sleep(2)
    raise err


def enclosure(r, K):
    """certified rational enclosure of width 1e-6 (series kinds)."""
    lo, hi = r.enclose(Fr(1, 10 ** 6))
    return lo <= K <= hi, "[%.10g, %.10g]" % (lo, hi)


def fmt(v):
    return " + ".join("%s*%s" % (q, k) for k, q in sorted(v.items())) or "0"


def plan_of(nv, E, W, order):
    return replay(nv, masks(nv, E), W, order[:nv - 2])


def in_part(g, part):
    """part 1: (2,3), (2,4), (2,5) graphs D2n5-1..D2n5-34; part 2: D2n5-35.., (3,4), (4,3)."""
    key = (g["D"], g["n"])
    late = key in ((3, 4), (4, 3)) or (key == (2, 5) and int(g["id"].split("-")[1]) >= 35)
    return late == (part == 2)


def cases_pos(A, rng_lam, log, budget, part=1):
    """Yields (graph, W, lam, plan, K_moves, ...): Gamma not SP (every legal sequence uses Y0), T = 0, H = D,
    Gamma in R(W), |W| >= H + 1; per graph the first candidate W (smallest |W| first, then W = bivalent) whose
    evaluator value is exact and nonzero and whose polynomial density finishes within TIME_CAP seconds.
    log: 'series' (evaluator: certified series only), 'sparsity' (graph: exact 0 by tightness), 'slow' (density
    over TIME_CAP), 'zero' ((id, W, K_moves == 0) for exact zero values); selection stops after budget seconds."""
    rng = random.Random(20261214)
    want = {(2, 3): 1, (2, 4): 8, (2, 5): 20, (3, 4): 4, (4, 3): 2}
    count = {k: 0 for k in want}
    t0 = time.time()
    fam = list(want)
    for g in sorted(A["graphs"], key=lambda g: fam.index((g["D"], g["n"])) if (g["D"], g["n"]) in want else 99):
        key = (g["D"], g["n"])
        if key not in want or g["sp"] or count[key] >= want[key]:
            continue
        if not in_part(g, part):
            continue
        if time.time() - t0 > budget:
            return
        nv, E, H = g["nv"], [tuple(e) for e in g["edges"]], g["D"]
        adj = masks(nv, E)
        biv = mask_of(v for v in range(nv) if adj[v].bit_count() == 2)
        cands = []
        per = 12 if key == (2, 4) else 6
        for k in range(H + 1, min(nv, H + 4) + 1):
            subs = list(itertools.combinations(range(nv), k))
            rng.shuffle(subs)
            cands += [("|W|=%d" % k, mask_of(s)) for s in subs[:per]]
        if biv.bit_count() >= H + 1:
            cands.append(("biv", biv))
        tries = 0
        for name, W in cands:
            ok, R = decide(nv, E, W)
            if not ok:
                continue
            tries += 1
            if tries > (20 if key == (2, 4) else 5):
                break
            lam = sources_on(nv, [v for v in range(nv) if (W >> v) & 1], H, rng_lam)
            plan = plan_of(nv, E, W, R.order())
            r, te = ev_value(nv, E, H, lam, fast=True)
            if r is None or r.value is None:
                log["series"].append((g["id"], name))
                continue
            if r.method == "sparsity-zero":
                log["sparsity"].append(g["id"])
                break
            val = {k: v for k, v in r.value.items() if v != 0}
            t = time.time()
            signal.signal(signal.SIGALRM, _alarm)
            signal.alarm(TIME_CAP)
            try:
                K, pts, kir = kernel_moves(nv, E, H, lam, plan, random.Random(3))
            except Timeout:
                log["slow"].append((g["id"], name))
                continue
            finally:
                signal.alarm(0)
            tm = time.time() - t
            if not val:
                log["zero"].append((g["id"], name, K == 0))
                continue
            count[key] += 1
            yield g, name, W, lam, plan, K, pts, kir, tm, r, te
            break


def cases_ctrl(A):
    """(graph, W) outside R(W), reducible when Y is allowed at sourced vertices (graph level control)."""
    sel = []
    ids = {g["id"]: g for g in A["graphs"]}
    for g in A["graphs"]:
        if (g["D"], g["n"]) == (3, 3) and not g["sp"]:
            nv, E = g["nv"], [tuple(e) for e in g["edges"]]
            adj = masks(nv, E)
            biv = mask_of(v for v in range(nv) if adj[v].bit_count() == 2)
            if not decide(nv, E, biv)[0]:
                sel.append((g, "biv", biv))
    for g in A["graphs"]:
        if (g["D"], g["n"]) == (2, 4) and not g["sp"]:
            nv = g["nv"]
            sel.append((g, "V", (1 << nv) - 1))
    for gid in ("D2n3-1", "D2n3-2", "D2n3-3"):
        g = ids.get(gid)
        if g and not g["sp"]:
            sel.append((g, "V", (1 << g["nv"]) - 1))
    return sel


def run_pos(part=1):
    global LOG
    LOG = open(os.path.join(HERE, "y0_kernel.log" if part == 1 else "y0_kernel_pos2.log"), "w")
    A = load_atlas()
    out("== kernel level, T = 0, H = D: K via the legal S/P/Y0 sequence of the decision procedure vs evaluate()")
    out("   (per non-SP graph: first W in R(W), |W| >= H+1, with K != 0 and polynomial density within %ds;"
        " pointwise: density = htk.brute at 2 points)" % TIME_CAP)
    ok_n = tot = n_exact = 0
    graphs = set()
    log = {"series": [], "sparsity": [], "slow": [], "zero": []}
    for g, name, W, lam, plan, K, pts, kir, tm, r, te in cases_pos(A, random.Random(7), log, BUDGET, part):
        nv, E, H = g["nv"], [tuple(e) for e in g["edges"]], g["D"]
        nY = sum(1 for k, _ in plan if k == "Y")
        val = {k: v for k, v in r.value.items() if v != 0}
        same = (r.kind == "exact") and (val == {"1": K})
        shown, verdict = fmt(val), ("EQUAL" if same else "DIFFERENT")
        n_exact += 1
        tot += 1
        ok_n += int(same)
        graphs.add(g["id"])
        out("%-10s W=%-5s %-18s plan %s (#Y0 %d) | moves K = %s [pointwise %d/2, Kirchhoff %s, %.1fs] | "
            "evaluate %s (%s) = %s [%.1fs] | %s"
            % (g["id"], name, str(sorted(v for v in range(nv) if (W >> v) & 1)), plan, nY, K, pts, kir, tm,
               r.method, r.kind, shown, te, verdict))
    out("graphs skipped (evaluator: exact 0 by tightness, sparsity-zero): %d %s" % (len(log["sparsity"]),
                                                                                     log["sparsity"]))
    out("candidates skipped (evaluator: no exact value within 30 s): %d %s" % (len(log["series"]), log["series"]))
    out("candidates skipped (polynomial density > %ds): %d %s" % (TIME_CAP, len(log["slow"]), log["slow"]))
    out("candidates with exact value 0: %d, K_moves = 0 on %d" % (len(log["zero"]),
                                                                  sum(1 for z in log["zero"] if z[2])))
    out("summary: %d/%d exact EQUAL, all K != 0, %d graphs, every case non-SP (Y0 used)" % (ok_n, tot, len(graphs)))


def run_zero():
    """Graphs with exact value 0 (evaluator, exact): K via the legal
    S/P/Y0 sequence vs 0; per non-SP graph the first W in R(W) with |W| >= H+1 and density within 15 s."""
    global LOG
    LOG = open(os.path.join(HERE, "y0_kernel_zero.log"), "w")
    A = load_atlas()
    out("== kernel level, T = 0, H = D, value 0: K via the legal S/P/Y0 sequence vs evaluate() (exact 0)")
    want = {(3, 3): 6, (4, 3): 6, (3, 4): 6, (5, 3): 4}
    count = {k: 0 for k in want}
    rng, rng_lam = random.Random(20261215), random.Random(8)
    ok_n = tot = 0
    slow = []
    t0 = time.time()
    for g in A["graphs"]:
        key = (g["D"], g["n"])
        if key not in want or g["sp"] or count[key] >= want[key] or time.time() - t0 > 600:
            continue
        nv, E, H = g["nv"], [tuple(e) for e in g["edges"]], g["D"]
        cands = []
        for k in range(H + 1, min(nv, H + 3) + 1):
            subs = list(itertools.combinations(range(nv), k))
            rng.shuffle(subs)
            cands += [mask_of(c) for c in subs[:8]]
        for W in cands:
            ok, R = decide(nv, E, W)
            if not ok:
                continue
            lam = sources_on(nv, [v for v in range(nv) if (W >> v) & 1], H, rng_lam)
            plan = plan_of(nv, E, W, R.order())
            r, te = ev_value(nv, E, H, lam, fast=True)
            if r is None or r.value is None:
                continue
            t = time.time()
            signal.signal(signal.SIGALRM, _alarm)
            signal.alarm(15)
            try:
                K, pts, kir = kernel_moves(nv, E, H, lam, plan, random.Random(3))
            except Timeout:
                slow.append(g["id"])
                break
            finally:
                signal.alarm(0)
            val = {k: v for k, v in r.value.items() if v != 0}
            same = (r.kind == "exact") and (val == ({"1": K} if K != 0 else {}))
            nY = sum(1 for k, _ in plan if k == "Y")
            tot += 1
            ok_n += int(same)
            count[key] += 1
            out("%-10s W=%-18s plan %s (#Y0 %d) | moves K = %s [pointwise %d/2, Kirchhoff %s, %.1fs] | evaluate %s "
                "(%s) = %s | %s" % (g["id"], str(sorted(v for v in range(nv) if (W >> v) & 1)), plan, nY, K, pts,
                                    kir, time.time() - t, r.method, r.kind, fmt(val), "EQUAL" if same else "DIFFERENT"))
            break
    out("graphs skipped (density > 15 s): %s" % slow)
    out("summary: %d/%d equal (value 0), %d graphs, every case non-SP (Y0 used)" % (ok_n, tot, tot))


def run_ctrl():
    global LOG
    LOG = open(os.path.join(HERE, "y0_kernel_ctrl.log"), "w")
    A = load_atlas()
    rng = random.Random(11)
    out("== control: sourceless condition dropped (Y0 map at sourced degree-3 vertices), (Gamma, W) not in R(W)")
    wrong = tot = 0
    for g, name, W in cases_ctrl(A):
        nv, E, H = g["nv"], [tuple(e) for e in g["edges"]], g["D"]
        adj = masks(nv, E)
        assert not decide(nv, E, W)[0]
        okc, _, path = brute_simple(nv, adj, W, y0_unsourced=False, want_path=True)
        assert okc
        lam = sources_on(nv, [v for v in range(nv) if (W >> v) & 1], H, rng)
        K, pts, kir = kernel_moves(nv, E, H, lam, path, random.Random(3), drop=True)
        r, te = ev_value(nv, E, H, lam)
        if r.value is not None:
            val = {k: v for k, v in r.value.items() if v != 0}
            same = (r.kind == "exact") and (val == ({"1": K} if K != 0 else {}))
            shown = fmt(val)
        else:
            same, shown = enclosure(r, K)
        tot += 1
        wrong += int(not same)
        out("%-10s W=%-3s plan %s | dropped-source K = %s [pointwise %d/2, Kirchhoff %s] | evaluate %s (%s) = %s "
            "[%.1fs] | %s" % (g["id"], name, path, K, pts, kir, r.method, r.kind, shown, te,
                              "EQUAL" if same else "WRONG"))
    out("summary: %d/%d wrong without the sourceless condition" % (wrong, tot))


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    if part in ("all", "pos", "pos1"):
        run_pos(1)
    if part in ("all", "pos2"):
        run_pos(2)
    if part in ("all", "zero"):
        run_zero()
    if part in ("all", "ctrl"):
        run_ctrl()
