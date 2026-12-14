"""Validator of values_computed.json (writes validate_computed.log).

python3 validate_computed.py [--per-class K] [--seed S] [--timeout SEC] [--budget SEC]
python3 validate_computed.py --one VID [--seed S]

All entries (no htk): id in graphs.json and in SCOPE; graph = graphs.json edges; to_canonical = identity, sign 1, kind fixed;
  sources = sources_rule(nv, H) (README, Computed values), balanced; H + T = D; family; provenance (script, date, method,
  normalization htk K); labels; T = 1, odd n -> value {}; recorded second-route checks agree; vids.
Sample (seed, K entries per (D, n, T)): in one guarded process per entry (RSS <= 2850 MB, wall <= timeout)
  (a) evaluate_bulk(Graph(nv, edges), sources, H, T) == value,
  (b) evaluate_bulk(G', lambda') == eps * value, G' = G relabelled / edge-permuted / edges reversed with the validator seed
      ("validate-{seed}-{vid}", independent of the builder's transport), eps = sgn(pi)^D sgn(sigma)^(D+1) (-1)^(D|R|).
  Engine configuration as in build_values_computed.py (LaplaceBulkPolynomial, polynomial_options POLY; route='periods'
  for entries whose provenance has fallback_from).
"""
import argparse
import json
import random
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build_values_computed as B  # noqa: E402

LOG = []
LABELS = {"1", "z3", "z5", "z3*z3"}


def out(*args):
    line = " ".join(str(a) for a in args)
    print(line, flush=True)
    LOG.append(line)


def label_ok(k):
    if k in LABELS:
        return True
    for p in ("pi^", "sqrtpi^"):
        if k.startswith(p) and k[len(p):].isdigit():
            return not (p == "sqrtpi^" and int(k[len(p):]) % 2 == 0)
    return False


def one(vid, seed):
    sys.path.insert(0, str(B.REPO / "code"))
    from htk.graph import Graph
    BK = B.install_laplace()
    e = next(x for x in json.loads((HERE / "values_computed.json").read_text())["values"] if x["vid"] == vid)
    nv, H, T = e["graph"]["nv"], e["H"], e["T"]
    D = H + T
    G = Graph(nv, [tuple(x) for x in e["graph"]["edges"]])
    lam = [[F(x) for x in row] for row in e["sources"]]
    want = {k: F(v) for k, v in e["value"].items()}
    res = dict(vid=vid)
    t = time.time()
    route = "periods" if "fallback_from" in e["provenance"] else "auto"
    v = BK.evaluate_bulk(G, lam, H=H, T=T, polynomial_options=B.POLY, route=route)
    if isinstance(v, BK.BulkKernelValue):
        got = B.norm_value(v.coefficients)
        res.update(a=got == want, a_route=v.route, a_value=B.qstr(got))
    else:
        res.update(a=None, a_route=type(v).__name__)
    res["a_seconds"] = round(time.time() - t, 1)
    print(json.dumps(res), flush=True)
    rng = random.Random("validate-%s-%s" % (seed, vid))
    pi = list(range(nv))
    while pi[nv - 1] == nv - 1:
        rng.shuffle(pi)
    sigma = list(range(G.ne))
    rng.shuffle(sigma)
    rev = [j for j in range(G.ne) if rng.random() < 0.5]
    eps = B.perm_sign(pi) ** D * B.perm_sign(sigma) ** (D + 1) * (-1) ** (D * len(rev))
    G2 = G.relabel(pi).permute_edges(sigma).reverse_edges(rev)
    lam2 = [None] * nv
    for x in range(nv):
        lam2[pi[x]] = lam[x]
    t = time.time()
    v2 = BK.evaluate_bulk(G2, lam2, H=H, T=T, polynomial_options=B.POLY, route=route)
    if isinstance(v2, BK.BulkKernelValue):
        got2 = {k: eps * x for k, x in B.norm_value(v2.coefficients).items()}
        res.update(b=got2 == want, b_route=v2.route, b_value=B.qstr(got2), eps=eps)
    else:
        res.update(b=None, b_route=type(v2).__name__)
    res["b_seconds"] = round(time.time() - t, 1)
    print(json.dumps(res), flush=True)


def run_one(vid, seed, timeout):
    import os
    cmd = [sys.executable, str(HERE / "guard.py"), "--rss", str(B.RSS_STAGE), "--wall", str(timeout), "--",
           sys.executable, str(HERE / "validate_computed.py"), "--one", vid, "--seed", str(seed)]
    env = dict(os.environ)
    env["PYTHONPATH"] = ":".join([str(B.FLINT), str(B.REPO / "code")] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    lines = [L for L in p.stdout.splitlines() if L.startswith("{")]
    r = json.loads(lines[-1]) if lines else dict(vid=vid)
    if "b" not in r:
        tail = (p.stderr.strip().splitlines() or ["?"])[-1]
        r["killed"] = tail[:160]
    return r


def structural(data, G):
    byid = {g["id"]: g for g in G["graphs"]}
    bad = []
    vids = [e["vid"] for e in data["values"]]
    if vids != ["C%04d" % i for i in range(len(vids))]:
        bad.append(("vids", "not C0000.. in order"))
    seen = set()
    for e in data["values"]:
        g = byid.get(e["id"])
        pv = e["provenance"]
        n = g["n"] if g else None
        checks = [
            ("id in graphs.json", g is not None),
            ("(D,n) in scope", g is not None and (g["D"], g["n"]) in B.SCOPE),
            ("H+T=D", g is not None and e["H"] + e["T"] == g["D"] and e["T"] in (0, 1)),
            ("unique (id,T)", (e["id"], e["T"]) not in seen),
            ("graph = graphs.json", g is not None and e["graph"] == dict(nv=g["nv"], edges=g["edges"])),
            ("identity transport", e["to_canonical"] == list(range(e["graph"]["nv"])) and e["sign_to_canonical"] == 1),
            ("kind fixed, to_htk 1", e["kind"] == "fixed" and e["to_htk"] == 1),
            ("family", e["family"] == "computed-bare-T%d" % e["T"]),
            ("sources = rule", e["sources"] == [[str(x) for x in r] for r in B.sources_rule(e["graph"]["nv"], e["H"])]),
            ("balanced", all(sum(F(r[a]) for r in e["sources"]) == 0 for a in range(e["H"]))),
            ("provenance", pv.get("script", "").startswith("subject/atlas/build_values_computed.py") and pv.get("date") == B.DATE
             and pv.get("normalization") == "htk K" and pv.get("method", "").startswith("evaluate_bulk")),
            ("labels", all(label_ok(k) for k in e["value"]) and all(F(v) != 0 for v in e["value"].values())),
            ("T=1 odd n -> 0", not (e["T"] == 1 and n is not None and n % 2) or e["value"] == {}),
            ("recorded checks agree", all(c["agree"] is not False for c in pv["second_route"]["checks"])),
        ]
        seen.add((e["id"], e["T"]))
        for name, good in checks:
            if not good:
                bad.append((e["vid"], name))
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--one")
    ap.add_argument("--seed", type=int, default=20261214)
    ap.add_argument("--per-class", type=int, default=2)
    ap.add_argument("--timeout", type=int, default=300)
    ap.add_argument("--budget", type=int, default=1000)
    args = ap.parse_args()
    if args.one:
        one(args.one, args.seed)
        return
    t0 = time.time()
    G = json.loads((HERE / "graphs.json").read_text())
    data = json.loads((HERE / "values_computed.json").read_text())
    V = data["values"]
    byid = {g["id"]: g for g in G["graphs"]}
    out("validate_computed.py seed=%d per-class=%d timeout=%ds budget=%ds" % (args.seed, args.per_class, args.timeout, args.budget))
    out("== structure (%d entries, %d skipped)" % (len(V), len(data["skipped"])))
    bad = structural(data, G)
    for vid, name in bad:
        out("FAIL  structure %s: %s" % (vid, name))
    out("%s  structure: %d entries x 14 checks, %d failures" % ("PASS" if not bad else "FAIL", len(V), len(bad)))
    out("== coverage (IDs with values / graphs)")
    cov_ok = True
    for D, n in B.SCOPE:
        for T in (0, 1):
            ng = sum(1 for g in G["graphs"] if (g["D"], g["n"]) == (D, n))
            nvals = len({e["id"] for e in V if e["T"] == T and (byid[e["id"]]["D"], byid[e["id"]]["n"]) == (D, n)})
            nskip = sum(1 for s in data["skipped"] if s["T"] == T and (byid[s["id"]]["D"], byid[s["id"]]["n"]) == (D, n))
            good = nvals + nskip == ng
            cov_ok &= good
            out("%s  D=%d n=%d T=%d: %d/%d values, %d skipped" % ("PASS" if good else "FAIL", D, n, T, nvals, ng, nskip))
    out("== sample (a) stored graph, (b) validator transport")
    rng = random.Random(args.seed)
    classes = {}
    for e in V:
        g = byid[e["id"]]
        classes.setdefault((g["D"], g["n"], e["T"]), []).append(e)
    sample = []
    for key in sorted(classes):
        es = classes[key]
        sample.extend(rng.sample(es, min(args.per_class, len(es))))
    tally = {}
    for e in sample:
        if time.time() - t0 > args.budget:
            st = "NOTRUN"
            out("NOTRUN %s %s T=%d (budget)" % (e["vid"], e["id"], e["T"]))
        else:
            r = run_one(e["vid"], args.seed, args.timeout)
            a, b = r.get("a"), r.get("b")
            if a is False or b is False:
                st = "FAIL"
            elif a and b:
                st = "PASS"
            elif a:
                st = "PASS-A"
            else:
                st = "SKIP"
            out("%-6s %s %-10s T=%d H=%d (a) %s %s %ss (b) %s %s %ss value=%s%s" % (
                st, e["vid"], e["id"], e["T"], e["H"], a, r.get("a_route"), r.get("a_seconds"), b, r.get("b_route"),
                r.get("b_seconds"), json.dumps(e["value"], separators=(",", ":")),
                " killed: %s" % r["killed"] if "killed" in r else ""))
        tally[st] = tally.get(st, 0) + 1
    out("== summary")
    out("structure: %s; coverage: %s; sample: %s; %.0fs" % ("PASS" if not bad else "FAIL", "PASS" if cov_ok else "FAIL",
                                                          " ".join("%s=%d" % kv for kv in sorted(tally.items())), time.time() - t0))
    (HERE / "validate_computed.log").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
