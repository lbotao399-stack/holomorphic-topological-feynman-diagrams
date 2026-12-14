"""values_computed.json: bare kernels K_htk(lambda; 0) of canonical graphs, computed with htk (kappa = 0, no current word).

python3 build_values_computed.py run --shard K/S [--budget SEC] [--wall SEC] [--classes D2n4,...] [--groups 0,1,...]
        tasks (id, T) of SCOPE, by priority group (priority()), every S-th task of each group from K on;
        one guarded subprocess per stage; records appended to
        values_computed_work/shard-K-of-S[-gGROUPS].jsonl (resumable; a task killed by the remaining budget is retried)
        --cpu C: RLIMIT_CPU C s per stage; --retry-killed: redo stages killed at a smaller wall / CPU limit;
        --sp-fallback: primary route="periods" for series-parallel tasks whose auto primary failed;
        --complete-checks: redo deferred or killed second routes
python3 build_values_computed.py assemble
        values_computed.json and build_values_computed.log from values_computed.json (if present) + values_computed_work/
python3 build_values_computed.py --worker ID T STAGE
        one stage, one JSON line on stdout; STAGE in primary, periods, plan, transport, transport-periods,
        transport-fixroot, brute-zero

Graph: Graph(nv, edges) of graphs.json (canonical labels and orientation u < v, edge order = certificate), root nv-1.
Sources (README, Computed values):  lambda_v^a = ((v+2)^(a+1) mod 23) - 11,  v = 0..nv-2,  a = 0..H-1;
                                    lambda_{nv-1} = -sum_v lambda_v.
(H, T) = (D, 0) and (D-1, 1); kappa = 0; word = ().

primary    htk.bulk_kernels.evaluate_bulk(G, lambda, H=H, T=T, polynomial_options=POLY), with LaplaceBulkPolynomial:
           BulkPolynomial whose polynomial determinants of size <= 8 use the row-by-row Laplace (minor) expansion
           instead of fraction-free Bareiss elimination (same exact polynomial; Bareiss intermediates of the
           8 x 8 linear minor at n = 3 exceed 10^7 terms for H >= 5).
second routes (all that apply are recorded):
  periods     evaluate_bulk(..., route="periods"): global polynomial numerator + exact scalar periods,
              no series-parallel reduction            [primary route series-parallel or complete source polynomial]
  plan        htk.spred.sp_reduce(G, D, prefer=other).integrate(lambda, T, check=2), other chain-move plan
              preference than evaluate_bulk           [series-parallel, if periods gives no exact value]
  transport   evaluate_bulk on G' = G relabelled by pi, edge order sigma, edges R reversed (seeded by id, T),
              lambda'_{pi v} = lambda_v; expected K[G'] = sgn(pi)^D sgn(sigma)^(D+1) (-1)^(D|R|) K[G]
              (CONVENTIONS.md 2.2)                     [all other primary routes; complete source polynomial
                                                        if periods gives no exact value]
  transport-periods  transport with route="periods"   [primary = periods fallback]
  transport-fixroot  transport with pi(root) = root (seed transport-fixroot-{id}-T{T})   [transport without exact value]
  brute-zero  htk.brute.density(G, t, lambda, T=1) = 0 at three rational t   [T = 1, odd n]
  stored      det_sum polynomial of values.json (same id, H, T, support = all vertices), at the transported
              sources: K[can](lambda) = sign_to_canonical * to_htk * value(lambda_src), lambda_src[v] = lambda[l(v)]
Labels: BulkKernelValue labels, sqrtpi^(2k) -> pi^k.
Priority groups (priority()): 0 T=1 odd n; 1 T=0 except non-SP (3,4), (2,5); 2 T=0 non-SP (3,4); 3 T=1 even n, (D,n) != (3,4);
  4 T=1 SP (3,4); 5 T=1 non-SP (3,4), attempted only if the T=0 primary of the graph has a value (else recorded
  not-attempted); 6 T=0 non-SP (2,5).
Runs (build_values_computed.log, jobs): each job under guard.py --rss 3000 --wall 1200, --budget 1100;
  stage limits RSS 2850 MB, --wall 120 / 400 / 1000 s, --cpu 120 / 150 / 200 / 300 s (per job: jobs; per stage:
  wall_limit, cpu_limit in the records).
"""
import argparse
import json
import os
import random
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import atlas_lib as A  # noqa: E402

REPO = A.REPO
FLINT = Path.home() / "Library/Python/3.13/lib/python/site-packages"
WORK = HERE / "values_computed_work"
OUT = HERE / "values_computed.json"
LOGFILE = HERE / "build_values_computed.log"
DATE = "2026-12-14"
SCOPE = [(2, 1), (2, 2), (2, 3), (2, 4), (2, 5), (3, 1), (3, 2), (3, 3), (3, 4), (4, 3), (5, 3), (6, 3)]
POLY = {"max_terms": 10_000_000, "max_total_terms": 40_000_000}
LAPLACE_MAX = 8
RSS_STAGE = 2850
HTK_NORM = ("htk K_Gamma(lambda;0), code/htk/CONVENTIONS.md §2: Graph(nv, edges) with the listed edge order "
            "and orientation, root = nv-1, full balanced vertex sources")
SOURCE_RULE = "lambda_v^a = ((v+2)^(a+1) mod 23) - 11 (v = 0..nv-2, a = 0..H-1), lambda_{nv-1} = -sum_v lambda_v"


# ---------------------------------------------------------------------- definitions shared with validate_computed.py

def sources_rule(nv, H):
    lam = [[pow(v + 2, a + 1, 23) - 11 for a in range(H)] for v in range(nv - 1)]
    lam.append([-sum(r[a] for r in lam) for a in range(H)])
    return lam


def norm_label(label):
    if label.startswith("sqrtpi^") and label[7:].isdigit() and int(label[7:]) % 2 == 0:
        k = int(label[7:]) // 2
        return "1" if k == 0 else "pi^%d" % k
    return label


def norm_value(coeffs):
    out = {}
    for k, v in coeffs.items():
        key = norm_label(k)
        out[key] = out.get(key, F(0)) + F(v)
    return {k: v for k, v in out.items() if v}


def qstr(d):
    return {k: str(F(v)) for k, v in sorted(d.items())}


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


def install_laplace():
    """Replace htk.bulk_kernels.BulkPolynomial by LaplaceBulkPolynomial (this process only)."""
    import htk.bulk_kernels as BK
    from htk.topological_polynomial import BulkPolynomial

    class LaplaceBulkPolynomial(BulkPolynomial):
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

    BK.BulkPolynomial = LaplaceBulkPolynomial
    return BK


def transport_data(gid, T, nv, ne, D, fixroot=False):
    rng = random.Random(("transport-fixroot-%s-T%d" if fixroot else "transport-%s-T%d") % (gid, T))
    while True:
        pi = list(range(nv))
        if fixroot:
            head = pi[:nv - 1]
            rng.shuffle(head)
            pi = head + [nv - 1]
            if pi != list(range(nv)):
                break
        else:
            rng.shuffle(pi)
            if pi[nv - 1] != nv - 1:
                break
    sigma = list(range(ne))
    rng.shuffle(sigma)
    rev = sorted(j for j in range(ne) if rng.random() < 0.5)
    eps = perm_sign(pi) ** D * perm_sign(sigma) ** (D + 1) * (-1) ** (D * len(rev))
    return pi, sigma, rev, eps


def graph_record(gid):
    G = json.loads((HERE / "graphs.json").read_text())
    return next(g for g in G["graphs"] if g["id"] == gid)


# ---------------------------------------------------------------------- worker (one stage, own process)

def worker(gid, T, stage):
    if os.environ.get("ATLAS_STAGE_CPU"):
        import resource
        c = int(os.environ["ATLAS_STAGE_CPU"])
        resource.setrlimit(resource.RLIMIT_CPU, (c, c + 30))
    sys.path.insert(0, str(REPO / "code"))
    from htk.graph import Graph
    from htk import brute
    BK = install_laplace()
    g = graph_record(gid)
    D, nv = g["D"], g["nv"]
    H = D - T
    G = Graph(nv, [tuple(e) for e in g["edges"]])
    lam = sources_rule(nv, H)
    t0 = time.time()
    res = dict(stage=stage)
    if stage in ("primary", "periods", "transport", "transport-periods", "transport-fixroot"):
        if stage.startswith("transport"):
            pi, sigma, rev, eps = transport_data(gid, T, nv, G.ne, D, fixroot=stage == "transport-fixroot")
            G2 = G.relabel(pi).permute_edges(sigma).reverse_edges(rev)
            lam2 = [None] * nv
            for v in range(nv):
                lam2[pi[v]] = lam[v]
            v = BK.evaluate_bulk(G2, lam2, H=H, T=T, polynomial_options=POLY,
                                 route="periods" if stage == "transport-periods" else "auto")
            res.update(pi=pi, sigma=sigma, reversed=rev, eps=eps)
        else:
            v = BK.evaluate_bulk(G, lam, H=H, T=T, polynomial_options=POLY,
                                 route="periods" if stage == "periods" else "auto")
        if isinstance(v, BK.BulkKernelValue):
            val = norm_value(v.coefficients)
            if stage.startswith("transport"):
                val = {k: eps * x for k, x in val.items()}
            ev = {k: x for k, x in v.evidence.items() if isinstance(x, (str, int, bool)) and not isinstance(x, tuple)}
            res.update(status="ok", route=v.route, value=qstr(val), evidence=ev)
        else:
            res.update(status="novalue", route=type(v).__name__, reason=str(getattr(v, "reason", ""))[:200])
    elif stage == "plan":
        from htk.spred import sp_reduce
        prefer = "large"
        red = sp_reduce(G, D=D, prefer=prefer)
        base = sp_reduce(G, D=D)
        r = red.integrate(lam, T=T, check=2)
        if hasattr(r, "c"):
            val = {"1" if not k else "pi^%d" % k: F(x) for k, x in r.c.items()}
        else:
            val = {"1": F(r)}
        res.update(status="ok", route="sp_reduce prefer=%s" % prefer, value=qstr(norm_value(val)),
                   plan_differs=red.describe().split("\n", 1)[1] != base.describe().split("\n", 1)[1])
    elif stage == "brute-zero":
        rng = random.Random("brute-%s-T%d" % (gid, T))
        coeffs = []
        for _ in range(3):
            t = [F(rng.randint(1, 30), rng.randint(1, 30)) for _ in range(G.ne)]
            coeffs.append(brute.density(G, t, lam, T=T).coeff)
        res.update(status="ok", route="brute.density T=1", value={} if all(c == 0 for c in coeffs) else {"density": str(coeffs[0])})
    else:
        raise ValueError(stage)
    res["seconds"] = round(time.time() - t0, 2)
    print(json.dumps(res), flush=True)


# ---------------------------------------------------------------------- driver

def run_stage(gid, T, stage, wall, cpu=None):
    cmd = [sys.executable, str(HERE / "guard.py"), "--rss", str(RSS_STAGE), "--wall", str(int(wall)), "--",
           sys.executable, str(Path(__file__).resolve()), "--worker", gid, str(T), stage]
    env = dict(os.environ)
    parts = [str(FLINT), str(REPO / "code")] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])
    env["PYTHONPATH"] = ":".join(parts)
    if cpu:
        env["ATLAS_STAGE_CPU"] = str(int(cpu))
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=str(HERE))
    lines = [L for L in p.stdout.splitlines() if L.startswith("{")]
    guard = [L for L in p.stderr.splitlines() if L.startswith("GUARD")]
    peak = None
    if guard:
        import re
        m = re.search(r"rss (\d+) MB", guard[-1])
        peak = int(m.group(1)) if m else None
    if lines:
        r = json.loads(lines[-1])
        r["peak_mb"] = peak
        r["wall"] = round(time.time() - t0, 1)
        return r
    tail = (p.stderr.strip().splitlines() or ["?"])
    kill = any("GUARD KILL" in L for L in tail)
    if cpu and any(L.startswith("GUARD: exit -24") for L in tail):
        return dict(stage=stage, status="killed", detail="CPU limit %d s (SIGXCPU)" % cpu, peak_mb=peak,
                    wall=round(time.time() - t0, 1), wall_limit=int(wall), cpu_limit=int(cpu))
    err = next((L for L in reversed(tail) if not L.startswith("GUARD")), tail[-1])
    return dict(stage=stage, status="killed" if kill else "error", detail=(tail[-1] if kill else err)[:200],
                peak_mb=peak, wall=round(time.time() - t0, 1), wall_limit=int(wall),
                **({"cpu_limit": int(cpu)} if cpu else {}), **({"rss_limit": RSS_STAGE} if RSS_STAGE != 2850 else {}))


def scope_tasks(classes=None):
    G = json.loads((HERE / "graphs.json").read_text())
    out = []
    for g in G["graphs"]:
        if (g["D"], g["n"]) in SCOPE and (classes is None or "D%dn%d" % (g["D"], g["n"]) in classes):
            for T in (0, 1):
                out.append((g["D"], g["n"], int(g["id"].split("-")[1]), T, g["id"], g["sp"]))
    out.sort(key=lambda t: (t[0], t[1], t[3], t[2]))
    return out


def load_cache():
    recs = {}
    if OUT.exists():
        data = json.loads(OUT.read_text())
        for e in data["values"]:
            recs[(e["id"], e["T"])] = record_from_entry(e)
        for s in data["skipped"]:
            recs[(s["id"], s["T"])] = s["record"]
    if WORK.exists():
        for f in sorted(WORK.glob("shard-*.jsonl")):
            for L in f.read_text().splitlines():
                try:
                    r = json.loads(L)
                except ValueError:
                    continue
                key = (r["id"], r["T"])
                if key not in recs or r.get("finished", 0) >= recs[key].get("finished", 0):
                    recs[key] = r
    return recs


def stored_polynomials():
    V = json.loads((HERE / "values.json").read_text())["values"]
    out = {}
    for e in V:
        if e["kind"] == "det_sum" and len(e["support"]) == e["graph"]["nv"]:
            out.setdefault((e["id"], e["H"], e["T"]), []).append(e)
    return out


def stored_check(entry, lam):
    import validate as VAL
    lam_src = [[F(x) for x in lam[entry["to_canonical"][v]]] for v in range(entry["graph"]["nv"])]
    val = VAL.det_sum_value(entry, lam_src)
    c = F(entry.get("to_htk", 1)) * entry["sign_to_canonical"]
    return {k: c * x for k, x in val.items() if x}


def second_plan(primary, T, n):
    route = primary.get("route")
    if T == 1 and n % 2:
        return ["brute-zero"]
    if primary.get("stage") == "periods":
        return ["transport-periods"]
    if route == "series-parallel":
        return ["periods", "plan"]
    if route == "complete source polynomial":
        return ["periods", "transport", "transport-fixroot"]
    return ["transport", "transport-fixroot"]


def do_task(gid, T, D, n, sp, wall, deadline, stored, defer=False, cpu=None):
    rec = dict(id=gid, T=T, D=D, n=n, H=D - T, sp=sp, stages=[])
    left = deadline - time.time()
    w = min(wall, left)
    if w < 30:
        return None
    p = run_stage(gid, T, "primary", w, cpu)
    if cut_by_budget(p, w, wall):
        return None
    rec["stages"].append(p)
    rec["primary"] = p
    if p["status"] != "ok" and sp:
        rec = sp_fallback(rec, wall, deadline, cpu)
        if rec is None:
            return None
        p = rec["primary"]
    if p["status"] != "ok":
        return rec
    if defer:
        rec["deferred"] = True
        rec["checks"] = stored_checks(rec, stored)
        return rec
    return run_checks(rec, wall, deadline, stored, cpu)


def sp_fallback(rec, wall, deadline, cpu=None):
    """Series-parallel graph whose auto (series-parallel) primary failed: route='periods' as primary."""
    w = min(wall, deadline - time.time())
    if w < 30:
        return None
    q = run_stage(rec["id"], rec["T"], "periods", w, cpu)
    if cut_by_budget(q, w, wall):
        return None
    first = rec["primary"]
    q["fallback_from"] = dict(status=first["status"], detail=first.get("reason") or first.get("detail") or first.get("route"))
    return dict(rec, stages=rec["stages"] + [q], primary=q)


def stored_checks(rec, stored):
    gid, T, D, n = rec["id"], rec["T"], rec["D"], rec["n"]
    want = {k: F(v) for k, v in rec["primary"]["value"].items()}
    lam = sources_rule(graph_nv(D, n), D - T)
    out = []
    for e in stored.get((gid, D - T, T), []):
        got = stored_check(e, lam)
        out.append(dict(method="stored", vid=e["vid"], family=e["family"], agree=got == want,
                        **({"computed": qstr(got)} if got != want else {})))
    return out


def run_checks(rec, wall, deadline, stored, cpu=None):
    """Engine second route (first applicable stage with an exact value) + stored polynomials; None if cut by the budget."""
    gid, T, n, p = rec["id"], rec["T"], rec["n"], rec["primary"]
    want = {k: F(v) for k, v in p["value"].items()}
    checks, stages = [], list(rec["stages"])
    prior = {c["method"]: c for c in rec.get("checks", [])}
    for stage in second_plan(p, T, n):
        last = next((x for x in reversed(rec["stages"]) if x.get("stage") == stage), None)
        if prior.get(stage, {}).get("status") == "novalue" or (
                prior.get(stage, {}).get("status") == "killed" and last is not None
                and not needs_retry(last, argparse.Namespace(cpu=cpu, wall=wall))):
            checks.append(prior[stage])
            continue
        left = deadline - time.time()
        w = min(wall, left)
        if w < 30:
            return None
        s = run_stage(gid, T, stage, w, cpu)
        if cut_by_budget(s, w, wall):
            return None
        stages.append(s)
        if s["status"] == "ok":
            got = {k: F(v) for k, v in s["value"].items()}
            checks.append(dict(method=stage, route=s.get("route"), agree=got == want, seconds=s.get("seconds"),
                               **({"computed": s["value"]} if got != want else {}),
                               **({"plan_differs": s["plan_differs"]} if "plan_differs" in s else {}),
                               **({"eps": s["eps"]} if "eps" in s else {})))
            break
        checks.append(dict(method=stage, agree=None, status=s["status"],
                           detail=s.get("reason") or s.get("detail") or s.get("route")))
    rec = dict(rec, stages=stages, checks=checks + stored_checks(rec, stored))
    rec.pop("deferred", None)
    return rec


def graph_nv(D, n):
    return (D - 1) * n + 2


def cut_by_budget(res, w, wall):
    """Wall kill at a limit reduced by the job budget: not recorded, retried by a later job."""
    return (res["status"] == "killed" and "GUARD KILL" in res.get("detail", "") and not killed_by_rss(res)
            and w < wall)


def needs_retry(p, args):
    if p["status"] != "killed" or killed_by_rss(p):
        return False
    if "SIGXCPU" in p.get("detail", ""):
        return bool(args.cpu) and p.get("cpu_limit", 0) < args.cpu
    return p.get("wall_limit", 0) < args.wall


def needs_checks(r, args):
    """Deferred engine second route, or one killed at a smaller CPU or wall limit than this run's."""
    if r["primary"]["status"] != "ok":
        return False
    if r.get("deferred"):
        return True
    engine = [c for c in r.get("checks", []) if c["method"] != "stored"]
    if any(c["agree"] is not None for c in engine):
        return False
    if any(c["method"] == "transport" and c.get("status") == "novalue" for c in engine) and not any(
            c["method"] == "transport-fixroot" for c in engine):
        return True
    for c in engine:
        st = next((x for x in reversed(r["stages"]) if x.get("stage") == c["method"]), {})
        if c.get("status") == "killed" and needs_retry(dict(st, status="killed"), args):
            return True
    return False


def killed_by_rss(p):
    import re
    m = re.search(r"GUARD KILL: rss (\d+) MB", p.get("detail", ""))
    return bool(m) and int(m.group(1)) >= p.get("rss_limit", 2850)


def priority(D, n, T, sp):
    """Order of work (cheap classes first); every shard takes every S-th task of each group."""
    if T == 1 and n % 2:
        return 0
    if T == 0 and (sp or (D, n) not in ((3, 4), (2, 5))):
        return 1
    if T == 0 and (D, n) == (3, 4):
        return 2
    if T == 1 and (D, n) != (3, 4):
        return 3
    if T == 1 and sp:
        return 4
    if T == 1:
        return 5
    return 6


def not_attempted_reason(r0):
    return ("T=0 primary of this graph: %s (%s); T=1 gaussian_minor = 169 linear minors with "
            "H+1 = 3 source components, the size of the T=0 linear minor" % (
                r0["primary"]["status"], r0["primary"].get("reason") or r0["primary"].get("detail")))


def cmd_run(args):
    global RSS_STAGE
    if args.stage_rss:
        RSS_STAGE = args.stage_rss
    shard, nshard = map(int, args.shard.split("/"))
    WORK.mkdir(exist_ok=True)
    out = WORK / ("shard-%d-of-%d%s.jsonl" % (shard, nshard, "-g" + args.groups.replace(",", "") if args.groups else ""))
    classes = set(args.classes.split(",")) if args.classes else None
    groups = {}
    for t in scope_tasks(classes):
        groups.setdefault(priority(t[0], t[1], t[3], t[5]), []).append(t)
    tasks = []
    only = {int(x) for x in args.groups.split(",")} if args.groups else None
    for pr in sorted(groups):
        if only is not None and pr not in only:
            continue
        random.Random(20261214 + pr).shuffle(groups[pr])
        tasks.extend(t for i, t in enumerate(groups[pr]) if i % nshard == shard)
    cache = load_cache()
    done = set(cache)
    for key, r in cache.items():
        if r["primary"]["status"] == "not-attempted" and cache.get((key[0], 0), {}).get(
                "primary", {}).get("status") == "ok":
            done.discard(key)
    if args.retry_killed:
        for key, r in cache.items():
            p = r["primary"]
            if needs_retry(p, args):
                done.discard(key)
    stored = stored_polynomials()
    t0 = time.time()
    deadline = t0 + args.budget
    n_done = 0
    defer = {int(x) for x in args.defer.split(",")} if args.defer else set()
    for D, n, k, T, gid, sp in tasks:
        if args.sp_fallback:
            r = cache.get((gid, T))
            if r is None or not sp or r["primary"]["status"] == "ok" or "fallback_from" in r["primary"]:
                continue
            rec = sp_fallback(r, args.wall, deadline, args.cpu)
            if rec is not None and rec["primary"]["status"] == "ok":
                rec = run_checks(rec, args.wall, deadline, stored, args.cpu)
        elif args.complete_checks:
            r = cache.get((gid, T))
            if r is None or not needs_checks(r, args):
                continue
            rec = run_checks(r, args.wall, deadline, stored, args.cpu)
        elif (gid, T) in done:
            continue
        elif priority(D, n, T, sp) == 5:
            r0 = cache.get((gid, 0))
            if r0 is None:
                continue
            if r0["primary"]["status"] != "ok":
                rec = dict(id=gid, T=T, D=D, n=n, H=D - T, sp=sp, stages=[], checks=[], primary=dict(
                    stage="primary", status="not-attempted", reason=not_attempted_reason(r0)))
            else:
                rec = do_task(gid, T, D, n, sp, args.wall, deadline, stored, defer=priority(D, n, T, sp) in defer,
                              cpu=args.cpu)
        else:
            rec = do_task(gid, T, D, n, sp, args.wall, deadline, stored, defer=priority(D, n, T, sp) in defer,
                          cpu=args.cpu)
        if rec is None:
            break
        rec["finished"] = round(time.time(), 1)
        with open(out, "a") as f:
            f.write(json.dumps(rec) + "\n")
        n_done += 1
        p = rec["primary"]
        print("%s T=%d %s %s %s" % (gid, T, p["status"], p.get("route"),
                                    " ".join("%s:%s" % (c["method"], c["agree"]) for c in rec.get("checks", []))), flush=True)
    cache = load_cache()
    left = sum(1 for D, n, k, T, gid, sp in tasks if (gid, T) not in cache or (
        args.complete_checks and needs_checks(cache[(gid, T)], args)) or (
        args.retry_killed and needs_retry(cache[(gid, T)]["primary"], args)))
    with open(WORK / "jobs.jsonl", "a") as f:
        f.write(json.dumps(dict(shard=args.shard, classes=args.classes, groups=args.groups, stage_wall=args.wall, stage_cpu=args.cpu, stage_rss=RSS_STAGE, start=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t0)),
                                seconds=round(time.time() - t0, 1), tasks_done=n_done, tasks_left=left)) + "\n")
    print("shard %s: %d tasks done, %d left, %.0fs" % (args.shard, n_done, left, time.time() - t0), flush=True)


# ---------------------------------------------------------------------- assemble

def entry_from(rec, g):
    p = rec["primary"]
    H, T = rec["H"], rec["T"]
    checks = rec.get("checks", [])
    engine = [c for c in checks if c["method"] != "stored" and c["agree"] is not None]
    agreed = [c for c in checks if c["agree"]]
    checked = any(c["agree"] is not None for c in checks)
    agree = checked and all(c["agree"] is not False for c in checks)
    status = "[cmp; chk %s]" % "+".join(c["method"] for c in agreed) if agree else (
        "[cmp; DISAGREE]" if checked else "[cmp; unchecked]")
    method = "evaluate_bulk route=%s (LaplaceBulkPolynomial, polynomial_options %s)" % (p["route"], POLY)
    if p.get("stage") == "periods":
        method += "; evaluate_bulk(route='periods') after the auto series-parallel route failed: %s" % (
            p["fallback_from"]["detail"])
    return dict(
        id=g["id"], family="computed-bare-T%d" % T, H=H, T=T,
        graph=dict(nv=g["nv"], edges=g["edges"]), to_canonical=list(range(g["nv"])), sign_to_canonical=1,
        kind="fixed", sources=[[str(x) for x in row] for row in sources_rule(g["nv"], H)],
        value=p["value"],
        normalization="H=%d, T=%d, kappa=0, no current word; sources: %s; %s" % (H, T, SOURCE_RULE, HTK_NORM),
        to_htk=1,
        provenance=dict(file="subject/atlas/build_values_computed.py", lines=worker_lines(), section="README.md, values_computed.json",
                        status=status, script="subject/atlas/build_values_computed.py --worker %s %d %s" % (
                            g["id"], T, p.get("stage", "primary")),
                        date=DATE, method=method, normalization="htk K", evidence=p.get("evidence", {}),
                        route=p["route"], second_route=dict(checked=checked, agree=agree,
                                                             engine_checked=bool(engine), checks=checks),
                        seconds=p.get("seconds"), wall=p.get("wall"), peak_mb=p.get("peak_mb"),
                        **({"fallback_from": p["fallback_from"]} if "fallback_from" in p else {}),
                        stages=[[st["stage"], st.get("status"), st.get("wall"), st.get("peak_mb")] for st in rec["stages"]]),
    )


def worker_lines():
    text = Path(__file__).read_text().splitlines()
    a = next(i for i, L in enumerate(text, 1) if L.startswith("def worker("))
    b = next(i for i, L in enumerate(text, 1) if i > a and L.startswith("def "))
    return "%d-%d (worker)" % (a, b - 2)


def record_from_entry(e):
    pv = e["provenance"]
    g = graph_record_cached(e["id"])
    primary = dict(stage="periods" if "fallback_from" in pv else "primary", status="ok", route=pv["route"],
                   value=e["value"], evidence=pv["evidence"], seconds=pv["seconds"], wall=pv["wall"], peak_mb=pv["peak_mb"])
    if "fallback_from" in pv:
        primary["fallback_from"] = pv["fallback_from"]
    stages = [dict(stage=a, status=b, wall=c, peak_mb=d) for a, b, c, d in pv["stages"]]
    stages[1 if "fallback_from" in pv else 0] = primary
    return dict(id=e["id"], T=e["T"], D=g["D"], n=g["n"], H=e["H"], sp=g["sp"], stages=stages, primary=primary,
                checks=pv["second_route"]["checks"])


_GRAPHS = {}


def graph_record_cached(gid):
    if not _GRAPHS:
        _GRAPHS.update({g["id"]: g for g in json.loads((HERE / "graphs.json").read_text())["graphs"]})
    return _GRAPHS[gid]


def cmd_assemble(args):
    G = json.loads((HERE / "graphs.json").read_text())
    byid = {g["id"]: g for g in G["graphs"]}
    recs = load_cache()
    tasks = scope_tasks()
    values, skipped, missing = [], [], []
    for D, n, k, T, gid, sp in tasks:
        r = recs.get((gid, T))
        if r is None:
            missing.append((gid, T))
            continue
        if r["primary"]["status"] == "ok":
            values.append(entry_from(r, byid[gid]))
        else:
            p = r["primary"]
            if p["status"] == "not-attempted" and (gid, 0) in recs:
                p = dict(p, reason=not_attempted_reason(recs[(gid, 0)]))
                r = dict(r, primary=p)
            skipped.append(dict(id=gid, T=T, H=D - T, status=p["status"],
                                reason=p.get("reason") or p.get("detail") or p.get("route"),
                                peak_mb=p.get("peak_mb"), wall=p.get("wall"), record=r))
    for i, e in enumerate(values):
        e["vid"] = "C%04d" % i
    with open(OUT, "w") as f:
        f.write("{\n")
        f.write('"schema": "see README.md (values.json entry schema; Computed values)",\n')
        f.write('"skipped": [\n' + ",\n".join(json.dumps(s, separators=(",", ":")) for s in skipped) + "\n],\n")
        f.write('"values": [\n')
        f.write(",\n".join(json.dumps(e, separators=(",", ":")) for e in values))
        f.write("\n]\n}\n")
    # ------------------------------------------------------------------ log
    L = []
    L.append("build_values_computed.py assemble  %s" % DATE)
    L.append("python %s; sources: %s" % (sys.version.split()[0], SOURCE_RULE))
    L.append("polynomial_options %s; Laplace determinant for size <= %d; stage RSS limit %d MB (rss_limit of the stage if lower)" % (POLY, LAPLACE_MAX, RSS_STAGE))
    L.append("== jobs")
    jobs = WORK / "jobs.jsonl"
    if jobs.exists():
        L.extend(jobs.read_text().splitlines())
    L.append("== entries")
    for e in values:
        pv = e["provenance"]
        ch = " ".join("%s:%s" % (c["method"], {True: "agree", False: "DISAGREE", None: c.get("status")}[c["agree"]])
                      for c in pv["second_route"]["checks"])
        L.append("%s %-10s T=%d H=%d %-28s %6.1fs %5sMB value=%s  checks: %s" % (
            e["vid"], e["id"], e["T"], e["H"], pv["route"],
            pv["seconds"] or 0, pv["peak_mb"], json.dumps(e["value"], separators=(",", ":")), ch or "-"))
    L.append("== skipped")
    for s in skipped:
        L.append("SKIP %-10s T=%d H=%d %s: %s (peak %s MB, %s s)" % (s["id"], s["T"], s["H"], s["status"], s["reason"], s["peak_mb"], s["wall"]))
    for gid, T in missing:
        L.append("MISSING %s T=%d (not run)" % (gid, T))
    L.append("== coverage (IDs with values / graphs)")
    L.append("D n T graphs values checked agree disagree skipped")
    tot = [0] * 6
    for D, n in SCOPE:
        for T in (0, 1):
            ids = [t for t in tasks if (t[0], t[1], t[3]) == (D, n, T)]
            vs = [e for e in values if e["T"] == T and byid[e["id"]]["D"] == D and byid[e["id"]]["n"] == n]
            ck = [e for e in vs if e["provenance"]["second_route"]["checked"]]
            ag = [e for e in vs if e["provenance"]["second_route"]["agree"]]
            dis = [e for e in vs if any(c["agree"] is False for c in e["provenance"]["second_route"]["checks"])]
            sk = [s for s in skipped if s["T"] == T and byid[s["id"]]["D"] == D and byid[s["id"]]["n"] == n]
            row = [len(ids), len(vs), len(ck), len(ag), len(dis), len(sk)]
            tot = [a + b for a, b in zip(tot, row)]
            L.append("%d %d %d %d %d %d %d %d %d" % (D, n, T, *row))
    L.append("all       %d %d %d %d %d %d" % tuple(tot))
    cpu = sum(st.get("wall", 0) or 0 for D, n, k, T, gid, sp in tasks if (gid, T) in recs for st in recs[(gid, T)]["stages"])
    L.append("stage wall time total %.0f s" % cpu)
    LOGFILE.write_text("\n".join(L) + "\n")
    print("\n".join(L[-(len(SCOPE) * 2 + 4):]))


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--worker":
        worker(sys.argv[2], int(sys.argv[3]), sys.argv[4])
        return
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--shard", default="0/1")
    r.add_argument("--budget", type=float, default=1100)
    r.add_argument("--wall", type=float, default=400)
    r.add_argument("--classes")
    r.add_argument("--groups", help="priority groups (see priority()), e.g. 0,1,2")
    r.add_argument("--retry-killed", action="store_true", help="rerun primaries killed at a wall limit below --wall")
    r.add_argument("--cpu", type=int, help="CPU-time limit per stage (RLIMIT_CPU); --wall then only bounds wall time")
    r.add_argument("--defer", help="priority groups whose engine second route is postponed (record deferred)")
    r.add_argument("--complete-checks", action="store_true", help="run the postponed second routes")
    r.add_argument("--stage-rss", type=int, help="stage RSS limit (MB), default RSS_STAGE")
    r.add_argument("--sp-fallback", action="store_true", help="route='periods' primary for SP graphs whose primary failed")
    sub.add_parser("assemble")
    args = ap.parse_args()
    {"run": cmd_run, "assemble": cmd_assemble}[args.cmd](args)


if __name__ == "__main__":
    main()
