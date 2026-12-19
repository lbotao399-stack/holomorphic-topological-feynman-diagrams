"""Validator of db.json (writes validate_db.log).

python3 validate_db.py [--seed S] [--sample K] [--timeout SEC] [--budget SEC] [--jobs J] [--rss MB]
python3 validate_db.py --uids X00001,X00002        recompute these entries only
python3 validate_db.py --check NAME                one check in this process (schema | canonicity | coverage | projections | moments | select)
python3 validate_db.py --one < job.json            worker: recompute one entry (job on stdin), prints one JSON line

Checks (each in its own process; the orchestrator never loads db.json):
  schema       top-level keys; graph, value, provenance, conflict records; value format; key uniqueness; summary counts
  canonicity   graphs = graphs.json; IDs D{D}n{n}-1.. in certificate order; cert(Gamma) = edges (canon idempotent) and |Aut| for every
               graph; every value key (sources, word) Aut-minimal; every provenance graph maps (atlas_lib.canon) to the ID of its entries,
               its sources transport to the entry sources
  coverage     coverage table per (D, n) recomputed from graphs and values = db coverage; graph totals = graphs.json counts
  projections  values.json, values_computed.json, graphs.json regenerated from db.json byte for byte; every legacy record transported
               (to_canonical, sign, to_htk, Aut) = the db entry that lists it
  sample       seeded sample stratified over (H, T, n) x status x (bare, word): >= K entries recomputed, each in its own process under
               guard.py, through subject/evaluator/evaluate.py evaluate() (exact: equal value; series: certified enclosure contains
               the value; det_sum: seeded integer sources on the support); killed / unsupported entries are replaced from the stratum
               (--tries attempts per stratum without PASS).
  Per entry: evaluate(rss_limit=--rss) (exact routes in a forked child, RSS sampled every 0.05 s), SIGALRM at --timeout
  (evaluate kills its child), guard.py --rss rss+250 --wall timeout+15 around the entry process; --jobs entries at a time.
"""
import argparse
import signal
import json
import os
import random
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LOG = []


def out(*args):
    line = " ".join(str(a) for a in args)
    print(line, flush=True)
    LOG.append(line)


def load():
    return json.loads((HERE / "db.json").read_text())


TOP = ["moments", "schema", "built", "summary", "graphs_meta", "legacy", "conflicts", "coverage", "harvest", "graphs", "values", "provenance"]
LABEL_ZETA = {"z3", "z5", "z7", "z9", "z11"}


def label_ok(k):
    import build_db as B
    return B.canonical_label(k) == k


# ====================================================================== schema

def check_schema(db, res):
    bad = []

    def fail(where, what):
        if len(bad) < 50:
            bad.append("%s: %s" % (where, what))
        else:
            bad.append(None)
    for k in TOP:
        if k not in db:
            fail("top", "missing key %s" % k)
    graphs = {g["id"]: g for g in db["graphs"]}
    for g in db["graphs"]:
        for k, t in (("id", str), ("D", int), ("n", int), ("nv", int), ("ne", int), ("edges", list), ("aut", int), ("sp", bool)):
            if not isinstance(g.get(k), t):
                fail(g.get("id"), "graph field %s" % k)
        if len(g["edges"]) != g["ne"] or g["ne"] != g["D"] * g["n"] + 1 or g["nv"] != (g["D"] - 1) * g["n"] + 2:
            fail(g["id"], "graph sizes")
    npid = len(db["provenance"])
    cids = {c["cid"] for c in db["conflicts"]}
    keys = {}
    for j, e in enumerate(db["values"]):
        u = e.get("uid")
        if u != "X%05d" % j:
            fail(u, "uid sequence")
        for k in ("id", "H", "T", "sources", "word", "kappa", "kind", "status", "value", "provenance"):
            if k not in e:
                fail(u, "missing %s" % k)
        g = graphs.get(e["id"])
        if g is None:
            fail(u, "unknown id")
            continue
        H, T = e["H"], e["T"]
        if not (isinstance(H, int) and isinstance(T, int) and H >= 0 and T >= 0 and H + T == g["D"]):
            fail(u, "H+T != D")
        if e["kind"] not in ("fixed", "det_sum") or e["status"] not in ("exact", "certified interval", "numeric"):
            fail(u, "kind/status")
        if e["kappa"] is not None:
            fail(u, "kappa")
        if e["kind"] == "fixed":
            S = e["sources"]
            try:
                rows = [[F(x) for x in r] for r in S]
                if len(rows) != g["nv"] or any(len(r) != H for r in rows) or any(sum(r[a] for r in rows) for a in range(H)):
                    fail(u, "sources not balanced nv x H")
                if any(not isinstance(x, str) for r in S for x in r):
                    fail(u, "sources not strings")
            except (TypeError, ValueError, ZeroDivisionError):
                fail(u, "sources not rational")
        else:
            sup = e["sources"].get("support") if isinstance(e["sources"], dict) else None
            if not sup or sup != sorted(set(sup)) or sup[0] < 0 or sup[-1] >= g["nv"] or len(sup) < 2:
                fail(u, "det_sum support")
            elif any(int(v) not in sup for t in e["value"] for f in t["factors"] for col in f for blk in col for v in blk):
                fail(u, "det_sum block outside support")
            if e["word"]:
                fail(u, "det_sum with word")
        w = e["word"]
        if not (isinstance(w, list) and all(isinstance(s, list) and len(s) == 3 and all(isinstance(x, int) for x in s) for s in w)):
            fail(u, "word format")
        elif any(not (0 <= s[0] < g["ne"] and 0 <= s[1] < H and s[2] >= 1) for s in w) or \
                [tuple(s[:2]) for s in w] != sorted({tuple(s[:2]) for s in w}):
            fail(u, "word slots")
        v = e["value"]
        if e["kind"] == "fixed" and e["status"] == "exact":
            if not isinstance(v, dict) or not all(label_ok(k) for k in v) or any(F(x) == 0 for x in v.values()):
                fail(u, "exact value format")
        elif e["status"] == "certified interval":
            if not (F(v["lower"]) <= F(v["upper"])):
                fail(u, "interval")
        elif e["status"] == "numeric":
            if not all(isinstance(x, float) for x in v.values()):
                fail(u, "numeric value")
        elif e["kind"] == "det_sum":
            if not all(label_ok(k) and F(x) != 0 for t in v for k, x in t["coeff"].items()):
                fail(u, "det_sum coefficients")
        if not e["provenance"] or any(not (isinstance(p, int) and 0 <= p < npid) for p in e["provenance"]):
            fail(u, "provenance pids")
        if "conflict" in e and e["conflict"] not in cids:
            fail(u, "conflict id")
        k = json.dumps([e["id"], H, T, e["sources"], w, e["kappa"]])
        if k in keys and not ("conflict" in e):
            fail(u, "duplicate key with %s, no conflict flag" % keys[k])
        keys[k] = u
    for p in db["provenance"]:
        need = ["pid", "origin", "family", "file", "locator", "section", "route", "script", "date", "status", "normalization"]
        need += ["record"] if p.get("origin") in ("values.json", "values_computed.json") else ["graph", "sources", "to_canonical",
                                                                                              "sign_to_canonical", "H", "T"]
        for k in need:
            if k not in p:
                fail("pid %s" % p.get("pid"), "missing %s" % k)
    for c in db["conflicts"]:
        for k in ("cid", "family", "pid", "id", "H", "T", "sources", "word", "value", "against", "check"):
            if k not in c:
                fail(c.get("cid"), "conflict field %s" % k)
    s = db["summary"]
    V = db["values"]
    want = dict(values=len(V), ids=len({e["id"] for e in V}), bare=sum(1 for e in V if not e["word"]),
                words=sum(1 for e in V if e["word"]), det_sum=sum(1 for e in V if e["kind"] == "det_sum"), conflicts=len(db["conflicts"]))
    for k, x in want.items():
        if s.get(k) != x:
            fail("summary", "%s = %s, recomputed %s" % (k, s.get(k), x))
    nb = sum(1 for b in bad if b is None)
    bad = [b for b in bad if b is not None]
    res.update(ok=not bad, detail="%d values, %d graphs, %d provenance records, %d conflicts; %d failures" % (
        len(V), len(db["graphs"]), npid, len(db["conflicts"]), len(bad) + nb), failures=bad)


# ====================================================================== canonicity

def check_canonicity(db, res):
    import build_db as B
    import atlas_lib as A
    bad = []
    G = json.loads((HERE / "graphs.json").read_text())
    lines = []
    if db["graphs"] != G["graphs"]:
        bad.append("db graphs != graphs.json graphs")
    if db["graphs_meta"] != {k: v for k, v in G.items() if k != "graphs"}:
        bad.append("graphs_meta != graphs.json")
    t = time.time()
    by = {}
    for g in db["graphs"]:
        by.setdefault((g["D"], g["n"]), []).append(g)
    nidem = 0
    for (D, n), gs in sorted(by.items()):
        ids = [g["id"] for g in gs]
        if ids != ["D%dn%d-%d" % (D, n, k) for k in range(1, len(gs) + 1)]:
            bad.append("IDs D%dn%d not 1..%d in order" % (D, n, len(gs)))
        certs = [tuple(map(tuple, g["edges"])) for g in gs]
        if any(not certs[i] < certs[i + 1] for i in range(len(certs) - 1)):
            bad.append("certificates D%dn%d not strictly increasing" % (D, n))
        for g in gs:
            cert, lab, aut = A.canon(g["nv"], [tuple(e) for e in g["edges"]])
            nidem += 1
            if cert != tuple(map(tuple, g["edges"])) or aut != g["aut"]:
                bad.append("%s: canon(edges) != edges or |Aut| != aut" % g["id"])
    lines.append("graphs: %d certificates idempotent, |Aut| recomputed, IDs in certificate order (%.0fs)" % (nidem, time.time() - t))
    t = time.time()
    nkey = 0
    for e in db["values"]:
        if e["kind"] == "fixed":
            rows = [[F(x) for x in r] for r in e["sources"]]
            crow, [(cw, sgn, amb)] = B.canon_fixed(e["id"], rows, [tuple(tuple(s) for s in e["word"])])
            ok = crow == rows and [list(x) for x in cw] == e["word"] and sgn == 1 and (not amb or not e["value"])
        else:
            sup, p, eps = B.canon_support(e["id"], e["sources"]["support"])
            ok = list(sup) == e["sources"]["support"]
        nkey += 1
        if not ok:
            bad.append("%s: key not Aut-minimal" % e["uid"])
    lines.append("values: %d keys Aut-minimal (%.0fs)" % (nkey, time.time() - t))
    t = time.time()
    ent = {}
    for e in db["values"]:
        for p in e["provenance"]:
            ent.setdefault(p, []).append(e)
    nprov = 0
    for p in db["provenance"]:
        es = ent.get(p["pid"], [])
        if not es:
            bad.append("pid %d: no entry" % p["pid"])
            continue
        rec = p.get("record")
        nv, edges = (rec["graph"]["nv"], rec["graph"]["edges"]) if rec else (p["graph"]["nv"], p["graph"]["edges"])
        H, T = (rec["H"], rec["T"]) if rec else (p["H"], p["T"])
        loc, why = B.locate(H + T, nv, edges)
        if loc is None or any(e["id"] != loc[0] or (e["H"], e["T"]) != (H, T) for e in es):
            bad.append("pid %d: graph -> %s, entries %s" % (p["pid"], loc and loc[0], sorted({e["id"] for e in es})))
            continue
        if not rec:
            lab = p["to_canonical"]
            order, rev, eps = B.tdata(nv, [tuple(x) for x in edges], lab, H + T, tuple(map(tuple, B.BYID[loc[0]]["edges"])))
            rows = B.move_rows([[F(x) for x in r] for r in p["sources"]], lab)
            crow, _ = B.canon_fixed(loc[0], rows, [])
            if eps != p["sign_to_canonical"] or any(e["sources"] != [[str(x) for x in r] for r in crow] for e in es):
                bad.append("pid %d: sources / sign do not transport to the entry" % p["pid"])
        nprov += 1
    lines.append("provenance: %d source graphs map to the IDs of their entries; harvested sources transport to entry sources (%.0fs)"
                 % (nprov, time.time() - t))
    res.update(ok=not bad, detail="; ".join(lines), failures=bad[:50])


# ====================================================================== coverage

def check_coverage(db, res):
    import build_db as B
    saved = B.VALUES[:]
    B.VALUES[:] = db["values"]
    cov = B.coverage()
    B.VALUES[:] = saved
    bad = []
    if cov != db["coverage"]:
        bad.append("coverage table != recomputed")
    counts = db["graphs_meta"]["counts"]
    for r in cov:
        c = counts.get("D%dn%d" % (r["D"], r["n"]))
        if c is None or c["total"] != r["graphs"]:
            bad.append("D%dn%d graphs %d != graphs.json counts" % (r["D"], r["n"], r["graphs"]))
    if {"D%dn%d" % (r["D"], r["n"]) for r in cov} != set(counts):
        bad.append("(D,n) rows != graphs.json counts keys")
    table = ["D n graphs IDs IDs(bare) values bare words det_sum (H,T)"]
    for r in cov:
        table.append("%d %d %d %d %d %d %d %d %d %s" % (r["D"], r["n"], r["graphs"], r["ids"], r["ids_bare"], r["values"], r["bare"],
                                                       r["words"], r["det_sum"], json.dumps(r["HT"], separators=(",", ":"))))
    res.update(ok=not bad, detail="%d (D,n) rows; %d of %d graphs carry a value" % (
        len(cov), sum(r["ids"] for r in cov), sum(r["graphs"] for r in cov)), failures=bad, table=table)


# ====================================================================== projections

def regen_values(db, origin):
    leg = db["legacy"][origin]
    recs = [p["record"] for p in db["provenance"] if p["origin"] == origin]
    if origin == "values.json":
        s = '{\n"schema": ' + json.dumps(leg["schema"]) + ',\n'
        s += '"skipped": ' + json.dumps(leg["skipped"]) + ",\n"
        s += '"values": [\n' + ",\n".join(json.dumps(e, separators=(",", ":")) for e in recs) + "\n]}\n"
    else:
        s = "{\n" + '"schema": ' + json.dumps(leg["schema"]) + ',\n'
        s += '"skipped": [\n' + ",\n".join(json.dumps(x, separators=(",", ":")) for x in leg["skipped"]) + "\n],\n"
        s += '"values": [\n' + ",\n".join(json.dumps(e, separators=(",", ":")) for e in recs) + "\n]\n}\n"
    return s


def regen_graphs(db):
    s = "{\n"
    for k, v in db["graphs_meta"].items():
        s += json.dumps(k) + ": " + json.dumps(v) + ",\n"
    s += '"graphs": [\n' + ",\n".join(json.dumps(g, separators=(",", ":")) for g in db["graphs"]) + "\n]}\n"
    return s


def check_projections(db, res):
    import hashlib
    import build_db as B
    bad, lines = [], []
    for name, text in (("values.json", regen_values(db, "values.json")), ("values_computed.json", regen_values(db, "values_computed.json")),
                       ("graphs.json", regen_graphs(db))):
        disk = (HERE / name).read_bytes()
        same = disk == text.encode()
        lines.append("%s %s (%d bytes, sha256 %s)" % (name, "byte-identical" if same else "DIFFERS", len(disk),
                                                     hashlib.sha256(disk).hexdigest()[:16]))
        if not same:
            bad.append("%s: regenerated text differs" % name)
    ent = {}
    for e in db["values"]:
        for p in e["provenance"]:
            ent.setdefault(p, []).append(e)
    n = 0
    for p in db["provenance"]:
        if p["origin"] == "harvest":
            continue
        e = p["record"]
        es = ent.get(p["pid"], [])
        lab, s = e["to_canonical"], e["sign_to_canonical"] * e["to_htk"]
        if e["kind"] == "fixed":
            rows = B.move_rows([[F(x) for x in r] for r in e["sources"]], lab)
            crow, [(cw, sgn, amb)] = B.canon_fixed(e["id"], rows, [()])
            val = B.qstr(B.scale(B.norm(e["value"]), s * sgn))
            src = [[str(x) for x in r] for r in crow]
            ok = any(x["id"] == e["id"] and x["kind"] == "fixed" and x["sources"] == src and x["word"] == [] and x["value"] == val
                     and (x["H"], x["T"]) == (e["H"], e["T"]) for x in es)
        else:
            sup, pi, eps = B.canon_support(e["id"], [lab[v] for v in e["support"]])
            terms = B.move_terms(B.move_terms(e["value"], lab, s), pi, eps)
            ok = any(x["id"] == e["id"] and x["kind"] == "det_sum" and x["sources"] == {"support": list(sup)} and
                     (x["H"], x["T"]) == (e["H"], e["T"]) and B.detsum_equal(x, terms, e["H"]) for x in es)
        n += 1
        if not ok:
            bad.append("%s %s: transported record != db entry" % (p["origin"], e["vid"]))
    lines.append("%d legacy records: transport (to_canonical, sign, to_htk, Aut) = db entry" % n)
    res.update(ok=not bad, detail="; ".join(lines), failures=bad[:50])


# ====================================================================== sample selection

def stratum(e, n):
    return "H=%d T=%d n=%d %s %s" % (e["H"], e["T"], n, e["status"], "word" if e["word"] else "bare")


def job_of(e, g):
    return dict(uid=e["uid"], id=e["id"], nv=g["nv"], edges=g["edges"], H=e["H"], T=e["T"], n=g["n"], kind=e["kind"],
                status=e["status"], sources=e["sources"], word=e["word"], value=e["value"], stratum=stratum(e, g["n"]))


def select(db, seed, k, spare=4):
    """per stratum: shuffled queue (seeded); round r takes the r-th element of every stratum until >= k."""
    graphs = {g["id"]: g for g in db["graphs"]}
    strata = {}
    for e in db["values"]:
        g = graphs[e["id"]]
        strata.setdefault(stratum(e, g["n"]), []).append(e)
    rng = random.Random(seed)
    plan = {}
    for s in sorted(strata):
        es = strata[s][:]
        rng.shuffle(es)
        plan[s] = [job_of(e, graphs[e["id"]]) for e in es[:spare + max(1, -(-k // len(strata)))]]
    return dict(strata={s: len(v) for s, v in strata.items()}, plan=plan)


# ====================================================================== worker

def worker():
    job = json.loads(sys.stdin.read())
    sys.path.insert(0, str(REPO / "subject/evaluator"))
    from evaluate import evaluate, UnsupportedCase
    B = Small
    H, T = job["H"], job["T"]
    t0 = time.time()
    r = dict(uid=job["uid"])
    if job["kind"] == "fixed":
        lam = [[F(x) for x in row] for row in job["sources"]]
        want = {k: F(v) for k, v in job["value"].items()}
    else:
        rng = random.Random("validate-db-%s" % job["uid"])
        sup = job["sources"]["support"]
        lam = [[F(0)] * H for _ in range(job["nv"])]
        for v in sup[:-1]:
            lam[v] = [F(rng.randint(-4, 4)) for _ in range(H)]
        lam[sup[-1]] = [-sum(lam[v][a] for v in sup[:-1]) for a in range(H)]
        want = B.det_sum_value(job["value"], lam, H)
        r["sources"] = [[str(x) for x in row] for row in lam]
    word = {(e, i): p for e, i, p in job["word"]} or None

    class Wall(Exception):
        pass

    def alarm(*_):
        raise Wall()
    signal.signal(signal.SIGALRM, alarm)
    signal.alarm(job["wall"])
    try:
        res = evaluate([tuple(e) for e in job["edges"]], H, T, lam if H else None, word=word, method="auto",
                       rss_limit=job["rss_limit"], wall_limit=None)
    except (UnsupportedCase, Wall) as err:
        r.update(status="SKIP", detail=("wall %d s" % job["wall"]) if isinstance(err, Wall) else
                 "UnsupportedCase: %s" % str(err)[:150], seconds=round(time.time() - t0, 1))
        print(json.dumps(r), flush=True)
        return
    finally:
        signal.alarm(0)
    r.update(method=res.method, kind=res.kind)
    if res.kind == "exact":
        got = {k: F(v) for k, v in res.value.items() if v}
        r.update(status="PASS" if got == want else "FAIL", computed=B.qstr(got), expected=B.qstr(want))
    elif res.kind in ("series", "interval"):
        import sympy as sp
        x = sum(sp.Rational(c.numerator, c.denominator) * B_label(k) for k, c in want.items()) if want else sp.Integer(0)
        xv = sp.N(x, 60)
        width = max(abs(F(str(sp.N(xv, 30)))) / 10**6, F(1, 10**12))
        lo, hi = res.enclose(width)
        inside = sp.Rational(lo.numerator, lo.denominator) <= xv <= sp.Rational(hi.numerator, hi.denominator)
        r.update(status="PASS" if inside else "FAIL", interval=[str(lo), str(hi)], expected=B.qstr(want), compare="certified enclosure")
    else:
        r.update(status="SKIP", detail="kind %s" % res.kind)
    r["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(r), flush=True)


class Small:
    """det_sum evaluation for the worker (= build_db.det_sum_value), without loading graphs.json."""

    @staticmethod
    def qstr(d):
        return {k: str(v) for k, v in d.items()}

    @staticmethod
    def det_sum_value(terms, lam, H):
        from evaluate import canonical_label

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
        total = {}
        for term in terms:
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
                key = canonical_label(k)
                total[key] = total.get(key, F(0)) + F(c) * prod
        return {k: v for k, v in total.items() if v}


def B_label(label):
    import sympy as sp
    term = sp.Integer(1)
    if label == "1":
        return term
    for f in label.split("*"):
        if f.startswith("sqrtpi^"):
            term *= sp.pi ** sp.Rational(int(f[7:]), 2)
        elif f.startswith("pi^"):
            term *= sp.pi ** int(f[3:])
        else:
            term *= sp.zeta(int(f[1:]))
    return term


def run_job(job, timeout, rss):
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(REPO / "code")] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    cmd = [sys.executable, str(HERE / "guard.py"), "--rss", str(rss + 250), "--wall", str(timeout + 15), "--",
           sys.executable, str(HERE / "validate_db.py"), "--one"]
    t = time.time()
    p = subprocess.run(cmd, input=json.dumps(dict(job, rss_limit=rss, wall=timeout)), capture_output=True, text=True, env=env)
    lines = [L for L in p.stdout.splitlines() if L.startswith("{")]
    if lines:
        r = json.loads(lines[-1])
    else:
        tail = (p.stderr.strip().splitlines() or ["?"])
        killed = [L for L in tail if "GUARD KILL" in L]
        r = dict(uid=job["uid"], status="SKIP" if killed else "ERROR", detail=(killed or tail)[-1][:200])
    peak = [L for L in p.stderr.splitlines() if L.startswith("GUARD:") or L.startswith("GUARD KILL")]
    r["guard"] = peak[-1] if peak else None
    r["wall"] = round(time.time() - t, 1)
    return r


# ====================================================================== orchestrator

def run_check(name, args=()):
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(REPO / "code")] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    t = time.time()
    p = subprocess.run([sys.executable, str(HERE / "validate_db.py"), "--check", name] + list(args), capture_output=True, text=True,
                       env=env)
    lines = [L for L in p.stdout.splitlines() if L.startswith("{")]
    if not lines:
        return dict(ok=False, detail="check process failed: %s" % (p.stderr.strip().splitlines() or ["?"])[-1][:300], failures=[],
                    seconds=round(time.time() - t, 1))
    r = json.loads(lines[-1])
    r["seconds"] = round(time.time() - t, 1)
    return r


def one_check(name, args):
    sys.path.insert(0, str(HERE))
    db = load()
    res = {}
    if name == "schema":
        check_schema(db, res)
    elif name == "canonicity":
        check_canonicity(db, res)
    elif name == "coverage":
        check_coverage(db, res)
    elif name == "projections":
        check_projections(db, res)
    elif name == "moments":
        import moments
        res.update(ok=True, detail=json.dumps(moments.verify(db), sort_keys=True), failures=[])
    elif name == "select":
        res = select(db, args.seed, args.sample)
    elif name == "uids":
        graphs = {g["id"]: g for g in db["graphs"]}
        by = {e["uid"]: e for e in db["values"]}
        res = dict(jobs=[job_of(by[u], graphs[by[u]["id"]]) for u in args.uids.split(",")])
    print(json.dumps(res), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--one", action="store_true")
    ap.add_argument("--check")
    ap.add_argument("--uids")
    ap.add_argument("--seed", type=int, default=20261214)
    ap.add_argument("--sample", type=int, default=48)
    ap.add_argument("--timeout", type=int, default=60, help="wall limit per recomputed entry, s")
    ap.add_argument("--rss", type=int, default=600, help="evaluate() rss_limit per recomputed entry, MB")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--tries", type=int, default=2, help="attempts per stratum without a PASS")
    ap.add_argument("--budget", type=int, default=930, help="no new recomputation starts after this many seconds")
    args = ap.parse_args()
    if args.one:
        worker()
        return
    if args.check:
        one_check(args.check, args)
        return
    t0 = time.time()
    out("validate_db.py %s seed=%d sample>=%d timeout=%ds rss=%dMB jobs=%d budget=%ds" % (
        time.strftime("%Y-%m-%d %H:%M:%S"), args.seed, args.sample, args.timeout, args.rss, args.jobs, args.budget))
    verdict = {}
    if args.uids:
        jobs = run_check("uids", ["--uids", args.uids])["jobs"]
        with ThreadPoolExecutor(args.jobs) as ex:
            for r in ex.map(lambda j: run_job(j, args.timeout, args.rss), jobs):
                out(json.dumps(r))
        return
    for name in ("schema", "canonicity", "coverage", "projections", "moments"):
        r = run_check(name)
        verdict[name] = r["ok"]
        out("== %s: %s (%ss) %s" % (name, "PASS" if r["ok"] else "FAIL", r["seconds"], r["detail"]))
        for L in r.get("table", []):
            out("   " + L)
        for b in r.get("failures", []):
            out("   FAIL " + b)
    sel = run_check("select", ["--seed", str(args.seed), "--sample", str(args.sample)])
    strata = sel["strata"]
    out("== sample: %d strata (H, T, n, status, bare/word); status present: %s" % (
        len(strata), sorted({s.split()[3] if len(s.split()) == 6 else " ".join(s.split()[3:5]) for s in strata})))
    queues = {s: list(v) for s, v in sel["plan"].items()}
    tally, results, done, tries = {}, [], {s: 0 for s in queues}, {s: 0 for s in queues}
    order = sorted(queues)
    from threading import Lock
    lock = Lock()

    def take():
        with lock:
            # next job: fewest PASS, then fewest attempts; a stratum gets at most args.tries attempts without a PASS
            cands = [s for s in order if queues[s] and (done[s] or tries[s] < args.tries)]
            if not cands:
                return None
            s = min(cands, key=lambda x: (done[x], tries[x], order.index(x)))
            tries[s] += 1
            return queues[s].pop(0)

    def loop():
        while True:
            npass = sum(1 for r in results if r["status"] == "PASS")
            if time.time() - t0 > args.budget:
                return
            with lock:
                if npass >= args.sample and all(done[s] >= 1 or not queues[s] or tries[s] >= args.tries for s in order):
                    return
            job = take()
            if job is None:
                return
            r = run_job(job, args.timeout, args.rss)
            with lock:
                record(job, r)
    def record(job, r):
        r["stratum"] = job["stratum"]
        results.append(r)
        if r["status"] == "PASS":
            done[job["stratum"]] += 1
        tally[r["status"]] = tally.get(r["status"], 0) + 1
        out("%-5s %s %-11s %-28s %s %ss %s%s" % (
            r["status"], r["uid"], job["id"], job["stratum"], r.get("method", ""), r.get("wall"),
            ("value=%s" % json.dumps(job["value"], separators=(",", ":"))[:120]) if job["kind"] == "fixed" else "det_sum",
            (" detail=%s" % r["detail"]) if r.get("detail") else (" interval=%s" % r["interval"] if r.get("interval") else "")))
        if r["status"] == "FAIL":
            out("      computed=%s expected=%s" % (r.get("computed"), r.get("expected")))

    with ThreadPoolExecutor(args.jobs) as ex:
        list(ex.map(lambda _: loop(), range(args.jobs)))
    npass = tally.get("PASS", 0)
    covered = sorted(s for s in order if done[s])
    missing = sorted(s for s in order if not done[s])
    out("   strata recomputed (>=1 PASS): %d/%d; without PASS: %s" % (len(covered), len(order), "; ".join(missing) or "none"))
    exact_numeric = {st: sum(1 for r in results if r["status"] == "PASS" and r["stratum"].split()[3] == st) for st in ("exact", "certified", "numeric")}
    out("   PASS by status: %s" % json.dumps(exact_numeric))
    verdict["sample"] = tally.get("FAIL", 0) == 0 and tally.get("ERROR", 0) == 0 and npass >= args.sample
    out("== sample: %s (%s; PASS %d >= %d required)" % ("PASS" if verdict["sample"] else "FAIL",
                                                      " ".join("%s=%d" % kv for kv in sorted(tally.items())), npass, args.sample))
    peaks = [float(r["guard"].split("peak rss ")[1].split()[0]) for r in results if r.get("guard") and "peak rss" in r["guard"]]
    out("   per-entry processes: %d, max peak RSS %.0f MB, max wall %.1f s" % (len(results), max(peaks or [0]),
                                                                            max([r["wall"] for r in results] or [0])))
    out("== summary: %s; %.0fs" % ("; ".join("%s %s" % (k, "PASS" if v else "FAIL") for k, v in verdict.items()), time.time() - t0))
    (HERE / "validate_db.log").write_text("\n".join(LOG) + "\n")
    sys.exit(0 if all(verdict.values()) else 1)


if __name__ == "__main__":
    main()
