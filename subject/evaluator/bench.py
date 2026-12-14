"""Cost of evaluate() per dispatch method and loop number.

python3 bench.py --slice a:b   cases a..b-1 -> bench.jsonl (append)
python3 bench.py               bench.jsonl -> bench.log (table), bench.json

Each case runs in its own process (python3 bench.py --case JSON); wall = evaluate() (+ requested
enclosure) only, imports excluded; RSS = max(ru_maxrss self, ru_maxrss children) of that process.
Cases under 5 s are repeated 3 times (median).  Table: per (method, n) the median of the case
medians and the largest peak RSS.
"""
import json
import random
import resource
import statistics
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
SEED = 20261214
CASE_TIMEOUT = 600


def enc(x):
    if isinstance(x, (list, tuple)):
        return [enc(y) for y in x]
    if isinstance(x, dict):
        return {str(k): enc(v) for k, v in x.items()}
    if isinstance(x, F):
        return str(x)
    return x


def dec_rows(rows):
    return None if rows is None else [[F(x) for x in row] for row in rows]


def one(spec):
    from evaluate import evaluate
    import evaluate as ev  # noqa: F401
    base = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    word = spec.get("word")
    if isinstance(word, list):
        word = [tuple(w) for w in word]
    kw = dict(kappa=dec_rows(spec.get("kappa")), word=word, fixed=spec.get("fixed"),
              method=spec.get("method", "auto"))
    for key in ("period_timeout", "max_cells", "polynomial_budget"):
        if key in spec:
            kw[key] = spec[key]
    if spec.get("cutoffs") is not None:
        kw["cutoffs"] = tuple(None if c is None else F(c) for c in spec["cutoffs"])
    if spec.get("width") is not None:
        kw["width"] = F(spec["width"])
    def cpu():
        a, b = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
        return a.ru_utime + a.ru_stime + b.ru_utime + b.ru_stime
    c0 = cpu()
    t = time.perf_counter()
    status = "ok"
    try:
        r = evaluate(spec["edges"], spec["H"], spec["T"], dec_rows(spec.get("lam")), **kw)
        if spec.get("post") == "interval0":
            r.series.interval(0, bits=96)
        method, kind = r.method, r.kind
        cells = r.evidence.get("enclosure", {}).get("cells") or r.evidence.get("enclosure", {}).get("evaluations")
    except Exception as e:  # noqa: BLE001
        method, kind, cells, status = spec.get("expect", "?"), "error", None, "%s: %s" % (type(e).__name__, e)
    wall = time.perf_counter() - t
    cpu_s = cpu() - c0
    if spec.get("polynomial_budget", 1) != 1:
        method += " (polynomial_budget=%d)" % spec["polynomial_budget"]
    mb = 1 << 20 if sys.platform == "darwin" else 1 << 10
    print(json.dumps(dict(method=method, kind=kind, wall=wall, cpu=cpu_s, cells=cells, status=status,
                          rss=max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                                  resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / mb,
                          rss_import=base / mb)))


def cases():
    from evaluate import REPO
    from htk.graph import polygon, theta
    from htk import catalog
    import tests
    out = []
    rng = random.Random(SEED)
    V = json.loads((REPO / "subject/atlas/values.json").read_text())["values"]
    groups = {}
    for e in V:
        if e["vid"] not in tests.EXCLUDED:
            groups.setdefault((e["H"] + e["T"], len(e["graph"]["edges"]) - e["graph"]["nv"] + 1, e["T"]), []).append(e)
    for key in sorted(groups):
        es = groups[key]
        for e in rng.sample(es, min(6 if key[1] >= 3 else 3, len(es))):
            lam, _ = tests.atlas_case(e)
            out.append(dict(tag="atlas %s %s" % (e["vid"], e["id"]), edges=e["graph"]["edges"], H=e["H"], T=e["T"],
                            lam=enc(lam)))
    # (H,T) = (1,1), n = 4: all 13 graphs of D2n4
    for G in catalog.tight_graphs(2, 4):
        lam = [[F(rng.randint(-5, 5))] for _ in range(G.nv - 1)]
        out.append(dict(tag="D2n4 (1,1) %s" % (G.edges,), edges=G.edges, H=1, T=1, lam=enc(lam)))
    # K33 at kappa != 0
    d = json.loads((REPO / "explore/circuit-general/composite-topological-response/integrated.json").read_text())
    for i in (0, 1):
        out.append(dict(tag="K33 kappa word %d" % i, edges=d["edges"], H=1, T=1,
                        lam=[[x] for x in d["samples"][0]["sources"]], kappa=[[2], [-1], [3], [1], [-2]],
                        word=[[i - 1, 0]] if i else None))
    # local vanishing
    for H, T, m in [(0, 2, 3), (1, 2, 4), (2, 3, 6)]:
        out.append(dict(tag="polygon C_%d (%d,%d)" % (m, H, T), edges=polygon(m).edges, H=H, T=T,
                        lam=[[1] * H for _ in range(m - 1)] if H else None, kappa=[[1] * T for _ in range(m - 1)]))
    for D, H in [(3, 1), (4, 2)]:
        for pqr, G, _ in catalog.theta_graphs(D)[:2]:
            out.append(dict(tag="theta%s (%d,%d)" % (pqr, H, D - H), edges=G.edges, H=H, T=D - H,
                            lam=[[v + 1] * H for v in range(G.nv - 1)] if H else None))
    tet = [(0, 4), (1, 4), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    out.append(dict(tag="tetrahedron (1,1)", edges=tet, H=1, T=1, lam=[[1], [2], [-1], [-3]],
                    kappa=[[2], [1], [0], [2]]))
    # holomorphic cube series: enclosure width w
    G2 = theta(1, 2, 2)[0]
    for tag, edges, H, lam, w in [("C_3 (2,0)", polygon(3).edges, 2, [[1, 0], [0, 1]], "1/2"),
                                  ("C_3 (2,0)", polygon(3).edges, 2, [[1, 0], [0, 1]], "1/10"),
                                  ("theta(1,2,2) (2,0)", G2.edges, 2, [[1, 0], [0, 1], [1, 1]], "1/2"),
                                  ("tetrahedron (2,0)", tet, 2, [[1, 0], [0, 1], [1, 1], [2, -1]], "1/2")]:
        out.append(dict(tag="%s width %s" % (tag, w), edges=edges, H=H, T=0, lam=lam, method="series", width=w,
                        max_cells=400000, expect="holomorphic-cube-series"))
    # cube series construction only (auto; polynomial budget exceeded)
    for vid in ("V0603", "V0598", "V0659", "V0660"):
        e = next(x for x in V if x["vid"] == vid)
        out.append(dict(tag="atlas %s %s (construction)" % (vid, e["id"]), edges=e["graph"]["edges"], H=e["H"],
                        T=0, lam=e["sources"]))
    # exact values that need polynomial_budget = 6
    for vid in ("V0750", "V0535"):
        e = next(x for x in V if x["vid"] == vid)
        lam, _ = tests.atlas_case(e)
        out.append(dict(tag="atlas %s %s polynomial_budget=6" % (vid, e["id"]), edges=e["graph"]["edges"],
                        H=e["H"], T=e["T"], lam=enc(lam), polynomial_budget=6))
    # local Fourier circuit (T = 1): theta(1,1,1) enclosure
    for w in ("64", "16", "8"):
        out.append(dict(tag="theta(1,1,1) (0,1) width %s" % w, edges=theta(1, 1, 1)[0].edges, H=0, T=1,
                        method="series", width=w, expect="local-fourier-circuit"))
    # Fourier heat boundary
    out.append(dict(tag="bigon (0,1) eps=2 L=14 width 1/100", edges=[(0, 1), (1, 0)], H=0, T=1, kappa=[[1]],
                    cutoffs=["2", "14"], width="1/100"))
    out.append(dict(tag="bigon (0,1) eps=2 L=inf width 1/8", edges=[(0, 1), (1, 0)], H=0, T=1, kappa=[[1]],
                    cutoffs=["2", None], width="1/8"))
    rows = json.loads((REPO / "explore/circuit-general/bulk-fourier-api/checks.json").read_text())[
        "nonzero_complete_boundaries"]
    for row in rows:
        out.append(dict(tag="archived boundary (%d,%d) interval(0)" % (row["H"], row["T"]), edges=row["edges"],
                        H=row["H"], T=row["T"], lam=row["sources"], kappa=row["momenta"], word=row["word"],
                        cutoffs=[row["epsilon"], row["upper_cutoff"]], post="interval0"))
    # defects
    for hol, bar, tan in [((0, 1, 1, 0), (0, 0, 0, 0), (1, 0)), ((3, 0, 0, 3), (1, 1, 1, 1), (2, 2)),
                          ((2, 2, 2, 2), (1, 2, 2, 1), (3, 3))]:
        out.append(dict(tag="gauge box %s %s %s" % (hol, bar, tan), edges=[(0, 1), (1, 2), (2, 3)], H=3, T=0,
                        word={"hol": hol, "bar": bar, "tangent": tan}, fixed=[0, 3]))
    for m in range(1, 10):
        edges = [(i, i + 1) for i in range(m)] + [(i, m + 1 + i) for i in range(m + 1)]
        k = [[0, 0] for _ in range(m + 1)]
        for _ in range(4):
            k[rng.randrange(m + 1)][rng.randrange(2)] += 1
        total = (m + sum(x[0] for x in k), m + sum(x[1] for x in k))
        r_ = [rng.randrange(j + 1) for j in total]
        out.append(dict(tag="ordered fan m=%d" % m, edges=edges, H=3, T=0, fixed=[m + 1 + i for i in range(m + 1)],
                        word={"r": r_, "t": [total[0] - r_[0], total[1] - r_[1]], "outputs": k}))
    # oracle
    for tag, edges, H, T, lam in [("C_3 (2,0)", polygon(3).edges, 2, 0, [[1, 0], [0, 1]]),
                                  ("theta(1,2,2) (2,0)", G2.edges, 2, 0, [[1, 0], [0, 1], [1, 1]]),
                                  ("theta(1,1,1) (0,1)", theta(1, 1, 1)[0].edges, 0, 1, None),
                                  ("tetrahedron (2,0)", tet, 2, 0, [[1, 0], [0, 1], [1, 1], [2, -1]])]:
        out.append(dict(tag="oracle " + tag, edges=edges, H=H, T=T, lam=lam, method="oracle",
                        expect="oracle-lattice"))
    for c in out:
        c["edges"] = [list(e) for e in c["edges"]]
        c["n"] = len(c["edges"]) - (1 + max(max(e) for e in c["edges"])) + 1
        if c.get("fixed"):
            c["n"] = len(c["fixed"]) - 1
    return out


def run_slice(a, b):
    """Cases a..b-1 -> appended to bench.jsonl."""
    import os
    for idx, c in enumerate(cases()[a:b], start=a):
        runs = []
        load = os.getloadavg()[0]
        for rep in range(3):
            try:
                p = subprocess.run([sys.executable, str(HERE / "bench.py"), "--case", json.dumps(enc(c))],
                                   capture_output=True, text=True, timeout=CASE_TIMEOUT)
            except subprocess.TimeoutExpired:
                runs.append(dict(method=c.get("expect", "?"), kind="timeout", wall=None, rss=None,
                                 status="wall > %d s" % CASE_TIMEOUT))
                break
            line = [x for x in p.stdout.splitlines() if x.startswith("{")]
            if not line:
                runs.append(dict(method=c.get("expect", "?"), kind="crash", wall=None, rss=None,
                                 status=p.stderr[-200:]))
                break
            runs.append(json.loads(line[-1]))
            if runs[-1]["wall"] > 5 or runs[-1]["kind"] == "error":
                break
        walls = [r["wall"] for r in runs if r["wall"] is not None]
        cpus = [r["cpu"] for r in runs if r.get("cpu") is not None]
        row = dict(index=idx, tag=c["tag"], n=c["n"], H=c["H"], T=c["T"], method=runs[0]["method"],
                   kind=runs[0]["kind"], status=runs[0]["status"],
                   wall=statistics.median(walls) if walls else None, cpu=statistics.median(cpus) if cpus else None,
                   rss=max((r["rss"] for r in runs if r.get("rss")), default=None),
                   rss_import=runs[0].get("rss_import"), cells=runs[0].get("cells"), repeats=len(runs),
                   load=load)
        with open(HERE / "bench.jsonl", "a") as f:
            f.write(json.dumps(row) + "\n")
        print(fmt(row), flush=True)


def fmt(row):
    return "%-40s n=%d (H,T)=(%d,%d) %-8s wall=%s cpu=%s rss=%s cells=%s load=%.0f %s | %s" % (
        row["method"], row["n"], row["H"], row["T"], row["kind"],
        "%.3fs" % row["wall"] if row["wall"] is not None else "-",
        "%.3fs" % row["cpu"] if row["cpu"] is not None else "-",
        "%.0fMB" % row["rss"] if row["rss"] else "-", row["cells"], row["load"], row["status"], row["tag"])


def write_table():
    rows = {}
    for line in (HERE / "bench.jsonl").read_text().splitlines():
        r = json.loads(line)
        rows[r["index"]] = r
    rows = [rows[k] for k in sorted(rows)]
    log = [fmt(r) for r in rows]
    table = {}
    for r in rows:
        if r["wall"] is not None and r["kind"] != "error":
            table.setdefault((r["method"], r["kind"], r["T"], r["n"]), []).append(r)
    log += ["", "| method | kind | T | n | cases | median wall [s] | max wall [s] | median CPU [s] | peak RSS [MB] |",
            "|---|---|---|---|---|---|---|---|---|"]
    for (m, k, T, n), rs in sorted(table.items()):
        log.append("| %s | %s | %d | %d | %d | %.3f | %.3f | %.3f | %.0f |" % (
            m, k, T, n, len(rs), statistics.median(r["wall"] for r in rs), max(r["wall"] for r in rs),
            statistics.median(r["cpu"] for r in rs), max(r["rss"] for r in rs)))
    log += ["", "cases %d; error/killed %d; load average (1 min) at case start: median %.1f, max %.1f (%d cores); "
            "import-only RSS median %.0f MB" % (
                len(rows), sum(r["kind"] in ("error", "crash", "timeout", "killed") for r in rows),
                statistics.median(r["load"] for r in rows), max(r["load"] for r in rows),
                __import__("os").cpu_count(), statistics.median(r["rss_import"] for r in rows if r.get("rss_import")))]
    (HERE / "bench.log").write_text("\n".join(log) + "\n")
    (HERE / "bench.json").write_text(json.dumps(rows, indent=1) + "\n")
    print("\n".join(log[len(rows):]))


def main():
    if "--case" in sys.argv:
        one(json.loads(sys.argv[sys.argv.index("--case") + 1]))
    elif "--slice" in sys.argv:
        a, b = sys.argv[sys.argv.index("--slice") + 1].split(":")
        run_slice(int(a), int(b) if b else None)
    elif "--count" in sys.argv:
        print(len(cases()))
    else:
        write_table()


if __name__ == "__main__":
    main()
