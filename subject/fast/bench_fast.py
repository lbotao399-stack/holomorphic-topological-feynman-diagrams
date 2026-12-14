"""Benchmark of fast.evaluate_fast on the 1039 C-entries (n <= 4) of subject/atlas/values_computed.json.

python3 bench_fast.py [--only VID ...] [--log bench_fast.log]

One process, entries in vid order.  Times: time.perf_counter around each evaluate_fast call;
setup = imports + period-module load (before the first entry); total = process wall from start.
Equality: canonical labels (subject/evaluator canonical_label), exact Fractions, against the stored
value.  Baseline per entry: the 'wall' field of subject/evaluator/review_scan.jsonl.
"""
import collections
import json
import sys
import time

T_START = time.perf_counter()
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import fast  # noqa: E402

fast._worker()
T_SETUP = time.perf_counter() - T_START


def reduce_core(edges):
    """Series/parallel reduction of the multigraph; remaining simple core edge list (empty: SP)."""
    E = [tuple(e) for e in edges]
    changed = True
    while changed:
        changed = False
        E2 = [e for e in E if e[0] != e[1]]
        if len(E2) != len(E):
            E, changed = E2, True
        seen = {}
        for i, (a, b) in enumerate(E):
            k = (min(a, b), max(a, b))
            if k in seen:
                E.pop(i)
                changed = True
                break
            seen[k] = i
        if changed:
            continue
        deg = collections.Counter()
        for a, b in E:
            deg[a] += 1
            deg[b] += 1
        for v, dv in deg.items():
            if dv == 2:
                inc = [i for i, (a, b) in enumerate(E) if v in (a, b)]
                (a1, b1), (a2, b2) = E[inc[0]], E[inc[1]]
                u = a1 if b1 == v else b1
                w = a2 if b2 == v else b2
                E = [e for i, e in enumerate(E) if i not in inc] + [(u, w)]
                changed = True
                break
            if dv == 1:
                E = [e for e in E if v not in e]
                changed = True
                break
    return E


def core_name(E):
    if not E:
        return "SP"
    import networkx as nx
    G = nx.Graph()
    G.add_edges_from(E)
    v, e = G.number_of_nodes(), G.number_of_edges()
    if (v, e) == (4, 6):
        return "K4"
    if (v, e) == (5, 8):
        return "W4"
    if (v, e) == (6, 9):
        return "K33" if nx.is_bipartite(G) else "prism"
    return "core%d_%d" % (v, e)


def main():
    args = sys.argv[1:]
    log = HERE / "bench_fast.log"
    only = None
    if "--log" in args:
        i = args.index("--log")
        log = Path(args[i + 1])
        del args[i:i + 2]
    if "--only" in args:
        only = set(args[args.index("--only") + 1:])
    values = json.load(open(REPO / "subject/atlas/values_computed.json"))["values"]
    scan = {}
    for line in open(REPO / "subject/evaluator/review_scan.jsonl"):
        r = json.loads(line)
        scan[r["vid"]] = r
    entries = []
    for e in values:
        nv, ed = e["graph"]["nv"], e["graph"]["edges"]
        n = len(ed) - nv + 1
        if not e["vid"].startswith("C") or n > 4 or e["vid"] not in scan:
            continue
        if only and e["vid"] not in only:
            continue
        entries.append((e, n))
    entries.sort(key=lambda x: x[0]["vid"])
    rows, ok = [], 0
    out = open(log, "w")
    out.write("# bench_fast: %d entries; setup %.3f s (imports + period module)\n" % (len(entries), T_SETUP))
    out.write("# vid id T n H class match t_fast_s t_old_s route\n")
    for e, n in entries:
        old = scan[e["vid"]]
        key = (e["T"], n, e["H"], old["method"], core_name(reduce_core(e["graph"]["edges"])))
        want = fast._canonical(e["value"])
        t0 = time.perf_counter()
        try:
            got = fast.evaluate_fast(e["graph"]["edges"], e["H"], e["T"], e["sources"])
            err = None
        except Exception as ex:  # recorded as a mismatch
            got, err = None, "%s: %s" % (type(ex).__name__, str(ex)[:120])
        dt = time.perf_counter() - t0
        match = got == want
        ok += match
        rows.append((key, dt, old["wall"], match))
        out.write("%s %s %d %d %d %s %s %.4f %.2f %s%s\n" % (
            e["vid"], e["id"], e["T"], n, e["H"], "/".join(map(str, key[3:])), "OK" if match else "MISMATCH",
            dt, old["wall"], fast.LAST.get("route"), "" if err is None else " " + err))
        out.flush()
    total = time.perf_counter() - T_START
    per = collections.defaultdict(lambda: [0, 0.0, 0.0, 0])
    for key, dt, wall, match in rows:
        p = per[key]
        p[0] += 1
        p[1] += dt
        p[2] += wall
        p[3] += match
    out.write("\n# per class: T n H method core | count | match | old wall s | fast s | speedup\n")
    for key in sorted(per, key=lambda k: -per[k][2]):
        c, f, w, m = per[key]
        out.write("%s | %d | %d | %.2f | %.3f | %s\n" % (" ".join(map(str, key)), c, m, w, f,
                                                       "%.1f" % (w / f) if f > 0 else "-"))
    sum_fast = sum(r[1] for r in rows)
    sum_old = sum(r[2] for r in rows)
    out.write("\n# equality %d/%d\n" % (ok, len(rows)))
    out.write("# old wall sum %.2f s; fast sum over entries %.3f s; setup %.3f s; process total %.3f s\n"
              % (sum_old, sum_fast, T_SETUP, total))
    out.write("# speedup without setup %.1f; with setup (process total) %.1f\n"
              % (sum_old / sum_fast if sum_fast else 0, sum_old / total))
    out.close()
    print(open(log).read().split("\n# per class")[1])


if __name__ == "__main__":
    main()
