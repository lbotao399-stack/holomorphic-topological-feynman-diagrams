"""Independent recomputation of a fixed-seed sample of values.json and of the graph counts.

python3 validate.py [--per-family K] [--seed S] [--jobs J] [--timeout SEC]     (writes validate.log)

Counts: htk.catalog.enumerate_tight (|V| <= 8), results/graph_counts.txt, explore/circuit-general/atlas/REPORT.md §2,
        fresh skeleton enumeration (atlas_lib) = stored certificates, certificate idempotence, htk admissibility.
Values: entry -> sources (stored, or seeded random integers on the support) ->
        evaluate_bulk(Graph(nv, edges), sources, H, T) == stored value, and
        evaluate_bulk(canonical graph, transported sources) == sign_to_canonical * stored value.
Each evaluation runs in its own process under guard.py (RSS <= 2500 MB, wall <= timeout).
"""
import argparse
import json
import random
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import atlas_lib as A  # noqa: E402

FLINT = Path.home() / "Library/Python/3.13/lib/python/site-packages"
LOG = []


def out(*args):
    line = " ".join(str(a) for a in args)
    print(line, flush=True)
    LOG.append(line)


# ---------------------------------------------------------------------- exact helpers

def det(M):
    M = [list(r) for r in M]
    n, s = len(M), F(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return F(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            s = -s
        s *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f:
                for k in range(c, n):
                    M[r][k] -= f * M[c][k]
    return s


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
            M = [[cols[j][i] for j in range(len(cols))] for i in range(len(cols[0]))]
            assert len(M) == len(M[0])
            prod *= det(M)
        for k, c in term["coeff"].items():
            total[k] = total.get(k, F(0)) + F(c) * prod
    return {k: v for k, v in total.items() if v}


def sources_for(entry, rng):
    H, nv = entry["H"], entry["graph"]["nv"]
    if entry["kind"] == "fixed":
        return [[F(x) for x in row] for row in entry["sources"]]
    lam = [[F(0)] * H for _ in range(nv)]
    sup = entry["support"]
    for v in sup[:-1]:
        lam[v] = [F(rng.randint(-4, 4)) for _ in range(H)]
    lam[sup[-1]] = [-sum(lam[v][a] for v in sup[:-1]) for a in range(H)]
    return lam


def expected(entry, lam):
    """stored value converted to htk normalization (factor to_htk)."""
    c = entry.get("to_htk", 1)
    if entry["kind"] == "fixed":
        return {k: c * F(v) for k, v in entry["value"].items() if F(v)}
    return {k: c * v for k, v in det_sum_value(entry, lam).items()}


# ---------------------------------------------------------------------- one entry (worker process)

def one(vid, seed):
    sys.path.insert(0, str(A.REPO / "code"))
    from htk.graph import Graph
    from htk.bulk_kernels import evaluate_bulk, BulkKernelValue
    entry = next(e for e in json.loads((HERE / "values.json").read_text())["values"] if e["vid"] == vid)
    rng = random.Random("%s-%s" % (seed, vid))
    lam = sources_for(entry, rng)
    want = expected(entry, lam)
    nv, edges, H, T = entry["graph"]["nv"], entry["graph"]["edges"], entry["H"], entry["T"]
    res = dict(vid=vid)
    t = time.time()
    lab, sign = entry["to_canonical"], entry["sign_to_canonical"]
    g = next(x for x in json.loads((HERE / "graphs.json").read_text())["graphs"] if x["id"] == entry["id"])
    lam2 = [None] * nv
    for old, new in enumerate(lab):
        lam2[new] = lam[old]
    v = evaluate_bulk(Graph(nv, edges), lam, H=H, T=T)
    if not isinstance(v, BulkKernelValue):
        # PASS-CAN: source graph not exactly evaluable by htk, canonical graph agrees with sign * value
        v2 = evaluate_bulk(Graph(nv, g["edges"]), lam2, H=H, T=T)
        if not isinstance(v2, BulkKernelValue):
            res.update(status="NOVALUE", detail="%s on source and canonical graph" % type(v).__name__)
            print(json.dumps(res))
            return
        got2 = {k: F(x) for k, x in v2.coefficients.items() if x}
        res.update(route=v2.route, source_graph=None, canonical_graph=got2 == {k: sign * x for k, x in want.items()},
                   value={k: str(x) for k, x in want.items()}, computed={k: str(sign * x) for k, x in got2.items()},
                   seconds=round(time.time() - t, 1))
        res["status"] = "PASS-CAN" if res["canonical_graph"] else "FAIL"
        print(json.dumps(res))
        return
    got = {k: F(x) for k, x in v.coefficients.items() if x}
    res["route"] = v.route
    res["source_graph"] = got == want
    v2 = evaluate_bulk(Graph(nv, g["edges"]), lam2, H=H, T=T)
    got2 = {k: F(x) for k, x in v2.coefficients.items() if x} if isinstance(v2, BulkKernelValue) else None
    res["canonical_graph"] = got2 == {k: sign * x for k, x in want.items()} if got2 is not None else None
    if not res["canonical_graph"]:
        res["canonical_detail"] = ({k: str(x) for k, x in got2.items()} if got2 is not None else type(v2).__name__)
    # PASS: source and canonical graph agree; PASS-SRC: source agrees, canonical graph not exactly evaluable by htk
    if res["source_graph"] and res["canonical_graph"]:
        res["status"] = "PASS"
    elif res["source_graph"] and res["canonical_graph"] is None:
        res["status"] = "PASS-SRC"
    else:
        res["status"] = "FAIL"
    res["value"] = {k: str(x) for k, x in want.items()}
    res["computed"] = {k: str(x) for k, x in got.items()}
    res["seconds"] = round(time.time() - t, 1)
    print(json.dumps(res))


def run_one(vid, seed, timeout):
    cmd = [sys.executable, str(HERE / "guard.py"), "--rss", "2000", "--wall", str(timeout), "--",
           sys.executable, str(HERE / "validate.py"), "--one", vid, "--seed", str(seed)]
    env = dict(__import__("os").environ)
    env["PYTHONPATH"] = str(FLINT) + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    lines = [L for L in p.stdout.splitlines() if L.startswith("{")]
    if lines:
        return json.loads(lines[-1])
    tail = (p.stderr.strip().splitlines() or ["?"])[-1]
    return dict(vid=vid, status="SKIP" if "GUARD KILL" in p.stderr else "ERROR", detail=tail[:160])


# ---------------------------------------------------------------------- counts

def check_counts(G):
    sys.path.insert(0, str(A.REPO / "code"))
    from htk import catalog
    import build_graphs as BG
    ok = True
    counts = G["counts"]
    ref = BG.parse_counts()
    census = BG.ref_atlas_census()
    stored = {}
    for g in G["graphs"]:
        stored.setdefault((g["D"], g["n"]), []).append(tuple(map(tuple, g["edges"])))
    for (D, n), certs in sorted(stored.items()):
        nv = (D - 1) * n + 2
        lines = []
        fresh = [r["edges"] for r in A.enumerate_admissible(D, n)]
        lines.append(("re-enumeration = stored IDs (order and edges)", fresh == certs))
        ids = [g["id"] for g in G["graphs"] if (g["D"], g["n"]) == (D, n)]
        lines.append(("IDs D%dn%d-1..%d" % (D, n, len(ids)), ids == ["D%dn%d-%d" % (D, n, k) for k in range(1, len(ids) + 1)]))
        rng = random.Random(7 * D + n)
        sample = rng.sample(certs, min(25, len(certs)))
        lines.append(("certificate idempotent (25 sampled)", all(A.canon(nv, list(c))[0] == c for c in sample)))
        lines.append(("htk _check_admissible (25 sampled)", all(A.branch_check(D, nv, list(c)) for c in sample)))
        if nv <= 8:
            old = catalog.enumerate_tight(D, n)
            lines.append(("htk.catalog.enumerate_tight count %d" % len(old), len(old) == len(certs)))
        if (D, n) in ref:
            c = counts["D%dn%d" % (D, n)]
            lines.append(("results/graph_counts.txt total=%d SP=%d" % (ref[(D, n)]["total"], ref[(D, n)]["SP"]),
                          all(ref[(D, n)][k] == c[k] for k in ref[(D, n)] if k in c)))
        if (D, n) in census:
            c = counts["D%dn%d" % (D, n)]
            lines.append(("atlas/REPORT.md §2 graphs=%d SP=%d" % census[(D, n)], census[(D, n)] == (c["total"], c["SP"])))
        for name, good in lines:
            out("%s  counts D=%d n=%d: %s" % ("PASS" if good else "FAIL", D, n, name))
            ok &= good
    return ok


# ---------------------------------------------------------------------- cross-file consistency (no htk)

def check_cross(V):
    """catalogue.json fixed values = full_ward polynomials at the catalogue source (same catalog graph)."""
    res = []
    polys = [e for e in V if e["family"] == "full_ward-C2-n4"]
    fixed = [e for e in V if e["family"] == "catalogue-C2-n4"]
    for f in fixed:
        p = next(e for e in polys if e["id"] == f["id"])
        lam = [[F(x) for x in row] for row in f["sources"]]
        # transport the catalogue source to the polynomial's labelling through the canonical labels
        lam_c = [None] * len(lam)
        for old, new in enumerate(f["to_canonical"]):
            lam_c[new] = lam[old]
        lam_p = [lam_c[new] for new in p["to_canonical"]]
        val = det_sum_value(p, lam_p)
        want = {k: F(v) for k, v in f["value"].items()}
        s = f["sign_to_canonical"] * p["sign_to_canonical"]
        good = val == {k: s * v for k, v in want.items()}
        res.append(good)
        out("%s  cross %s %s: full_ward polynomial at catalogue source = catalogue.json value %s" %
            ("PASS" if good else "FAIL", f["vid"], f["id"], {k: str(v) for k, v in want.items()}))
    return all(res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--one")
    ap.add_argument("--seed", type=int, default=20261214)
    ap.add_argument("--per-family", type=int, default=6)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--timeout", type=int, default=300)
    ap.add_argument("--budget", type=int, default=1000, help="no new evaluation starts after this many seconds")
    args = ap.parse_args()
    if args.one:
        one(args.one, args.seed)
        return
    t0 = time.time()
    G = json.loads((HERE / "graphs.json").read_text())
    V = json.loads((HERE / "values.json").read_text())["values"]
    out("validate.py seed=%d per-family=%d jobs=%d timeout=%ds budget=%ds" % (args.seed, args.per_family, args.jobs, args.timeout, args.budget))
    out("== counts")
    ok_counts = check_counts(G)
    out("== cross-file")
    ok_cross = check_cross(V)
    out("== values (evaluate_bulk on source graph and on canonical graph)")
    rng = random.Random(args.seed)
    fams = {}
    for e in V:
        fams.setdefault(e["family"], []).append(e)
    sample = []
    for fam in sorted(fams):
        es = fams[fam]
        sample.extend(rng.sample(es, min(args.per_family, len(es))))
    def job(e):
        if time.time() - t0 > args.budget:
            return dict(vid=e["vid"], status="NOTRUN", detail="budget %ds exhausted" % args.budget)
        return run_one(e["vid"], args.seed, args.timeout)

    with ThreadPoolExecutor(args.jobs) as ex:
        results = list(ex.map(job, sample))
    tally = {}
    for e, r in zip(sample, results):
        st = r["status"]
        tally[st] = tally.get(st, 0) + 1
        if st in ("PASS", "PASS-SRC", "PASS-CAN", "FAIL"):
            out("%s  %s %-8s %-22s H=%d T=%d %s source=%s canonical=%s route=%s %ss value=%s computed=%s%s" % (
                st, e["vid"], e["id"], e["family"], e["H"], e["T"], e["kind"], r["source_graph"], r["canonical_graph"],
                r.get("route"), r.get("seconds"), r["value"], r["computed"],
                " canonical: %s" % r["canonical_detail"] if "canonical_detail" in r else ""))
        else:
            out("%s  %s %-8s %-22s H=%d T=%d %s %s" % (st, e["vid"], e["id"], e["family"], e["H"], e["T"], e["kind"], r.get("detail", "")))
    out("== summary")
    out("counts: %s; cross-file: %s; values: %s; %.0fs" % ("PASS" if ok_counts else "FAIL", "PASS" if ok_cross else "FAIL",
                                                           " ".join("%s=%d" % kv for kv in sorted(tally.items())), time.time() - t0))
    (HERE / "validate.log").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
