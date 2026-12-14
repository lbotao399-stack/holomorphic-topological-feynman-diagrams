"""evaluate() on atlas entries with stored exact values, one forked process per entry.

python3 review_scan.py [--out F] [--nmax 4] [--vids C0174,V0444,..] [--shard K/S] [--budget S] [--evaluator DIR]
        entries of ../atlas/values_computed.json with n <= nmax (or the listed vids; V.... = values.json,
        sources of tests.atlas_case), default arguments of evaluate(); appends to F (default
        review_scan.jsonl), skips vids already in F
python3 review_scan.py --summary   review_scan_before.jsonl, review_scan.jsonl -> review_scan.log

--evaluator DIR: import evaluate.py from DIR (review_scan_before.jsonl: DIR holding
`git show 8e7677d:subject/evaluator/evaluate.py`, the pre-review evaluator).
Entry process tree killed above --entry-rss MB (default 1900) or --entry-wall s (default 900).
"""
import argparse
import json
import os
import signal
import statistics
import sys
import time
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def tree_rss_mb(pid):
    import subprocess
    out = subprocess.run(["ps", "-A", "-o", "pid=,ppid=,rss="], capture_output=True, text=True).stdout
    kids, rss = {}, {}
    for line in out.split("\n"):
        p = line.split()
        if len(p) == 3:
            kids.setdefault(int(p[1]), []).append(int(p[0]))
            rss[int(p[0])] = int(p[2])
    total, stack = 0, [pid]
    while stack:
        p = stack.pop()
        total += rss.get(p, 0)
        stack.extend(kids.get(p, []))
    return total / 1024


def entries(args):
    out = []
    computed = json.loads((REPO / "subject/atlas/values_computed.json").read_text())["values"]
    if args.vids:
        want = args.vids.split(",")
        stored = json.loads((REPO / "subject/atlas/values.json").read_text())["values"]
        index = {e["vid"]: e for e in computed + stored}
        return [index[v] for v in want]
    for e in computed:
        n = len(e["graph"]["edges"]) - e["graph"]["nv"] + 1
        if n <= args.nmax:
            out.append(e)
    return out


def case(e):
    """(edges, H, T, lam, want) with want = stored value in htk normalization, canonical labels."""
    from evaluate import canonical_label
    if e["vid"].startswith("C"):
        lam = [[F(x) for x in row] for row in e["sources"][:-1]]
        want = {}
        for k, v in e["value"].items():
            want[canonical_label(k)] = want.get(canonical_label(k), F(0)) + F(v)
        want = {k: v for k, v in want.items() if v}
    else:
        sys.argv = sys.argv[:1]
        sys.path.insert(0, str(HERE))
        import tests
        lam, want = tests.atlas_case(e)
    return e["graph"]["edges"], e["H"], e["T"], lam, want


def child(e, path):
    t = time.time()
    rec = {}
    try:
        from evaluate import evaluate
        edges, H, T, lam, want = case(e)
        r = evaluate(edges, H, T, lam)
        rec.update(method=r.method, kind=r.kind, route=str(r.route), reason=r.evidence.get("reason"),
                   match=None if r.value is None else r.value == want,
                   guard=[{k: g.get(k) for k in ("route", "stage", "status", "peak_mb", "seconds")}
                          for g in r.evidence.get("guard", [])])
    except Exception as ex:  # noqa: BLE001
        rec.update(error="%s: %s" % (type(ex).__name__, str(ex)[:300]))
    rec["wall"] = round(time.time() - t, 2)
    Path(path).write_text(json.dumps(rec, default=str))


def run(args):
    if args.evaluator:
        sys.path.insert(0, str(Path(args.evaluator).resolve()))
    else:
        sys.path.insert(0, str(HERE))
    import evaluate as ev
    out = Path(args.out)
    done = set()
    if out.exists():
        done = {json.loads(L)["vid"] for L in out.read_text().splitlines() if L.strip()}
    todo = [e for e in entries(args) if e["vid"] not in done]
    if args.shard:
        k, s = map(int, args.shard.split("/"))
        todo = todo[k::s]
    print("# %d entries to run, evaluator %s" % (len(todo), ev.__file__), flush=True)
    tmp = str(out) + ".child.%d" % os.getpid()
    t0 = time.time()
    for e in todo:
        if time.time() - t0 > args.budget:
            print("# budget %s s reached" % args.budget, flush=True)
            break
        if os.path.exists(tmp):
            os.remove(tmp)
        sys.stdout.flush()
        pid = os.fork()
        if pid == 0:
            try:
                os.setpgid(0, 0)
                child(e, tmp)
            finally:
                os._exit(0)
        t, peak, killed = time.time(), 0.0, None
        while not os.waitpid(pid, os.WNOHANG)[0]:
            mb = tree_rss_mb(pid)
            peak = max(peak, mb)
            if mb > args.entry_rss or time.time() - t > args.entry_wall:
                killed = "entry process tree: rss %.0f MB, wall %.0f s" % (mb, time.time() - t)
                try:
                    os.killpg(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                os.waitpid(pid, 0)
                break
            time.sleep(0.2)
        n = len(e["graph"]["edges"]) - e["graph"]["nv"] + 1
        rec = dict(vid=e["vid"], id=e["id"], H=e["H"], T=e["T"], n=n,
                   stored_route=e.get("provenance", {}).get("route"))
        if killed:
            rec["killed"] = killed
        elif os.path.exists(tmp):
            rec.update(json.loads(Path(tmp).read_text()))
        else:
            rec["error"] = "entry process ended without output"
        rec["peak_mb"] = round(peak)
        rec["elapsed"] = round(time.time() - t, 2)
        with open(out, "a") as f:
            f.write(json.dumps(rec, default=str) + "\n")
        print(status(rec), rec["vid"], rec["id"], rec["H"], rec["T"], rec.get("method"), rec["peak_mb"],
              rec["elapsed"], rec.get("killed") or rec.get("error") or "", flush=True)
    if os.path.exists(tmp):
        os.remove(tmp)


def status(r):
    if r.get("killed"):
        return "killed"
    if r.get("error"):
        return "error"
    if r.get("kind") == "exact":
        return "exact=" if r.get("match") else "exact!="
    return "series"


def summary():
    L = []
    files = [("before", HERE / "review_scan_before.jsonl"), ("after", HERE / "review_scan.jsonl")]
    rows = {}
    for tag, path in files:
        rows[tag] = [json.loads(x) for x in path.read_text().splitlines() if x.strip()] if path.exists() else []
    L.append("# evaluate() on ../atlas/values_computed.json entries with n <= 4 (default arguments; sources[:-1])")
    L.append("# before: pre-review evaluate.py (git 8e7677d); after: this directory")
    L.append("# status: exact= (exact, equals stored value), exact!= (exact, differs), series (no exact value),")
    L.append("#         killed (entry process tree > 1700/1900 MB), error")
    L.append("")
    L.append("class (D n T) | entries | before: exact= series killed error | after: exact= exact!= series "
             "killed error | after: median / max wall s, max peak MB")
    classes = defaultdict(lambda: {"before": [], "after": []})
    for tag in ("before", "after"):
        for r in rows[tag]:
            if r["vid"].startswith("C"):
                classes[(r["H"] + r["T"], r["n"], r["T"])][tag].append(r)
    for key in sorted(classes):
        b, a = classes[key]["before"], classes[key]["after"]
        cnt = lambda rs, s: sum(status(r) == s for r in rs)  # noqa: E731
        walls = [r["elapsed"] for r in a] or [0]
        L.append("D%d n%d T%d | %d | %d %d %d %d | %d %d %d %d %d | %.2f / %.2f, %d" % (
            key[0], key[1], key[2], max(len(a), len(b)), cnt(b, "exact="), cnt(b, "series"), cnt(b, "killed"),
            cnt(b, "error"), cnt(a, "exact="), cnt(a, "exact!="), cnt(a, "series"), cnt(a, "killed"),
            cnt(a, "error"), statistics.median(walls), max(walls), max([r["peak_mb"] for r in a] or [0])))
    for tag in ("before", "after"):
        rs = [r for r in rows[tag] if r["vid"].startswith("C")]
        L.append("total %s: %d entries, exact= %d, exact!= %d, series %d, killed %d, error %d" % (
            tag, len(rs), *(sum(status(r) == s for r in rs) for s in ("exact=", "exact!=", "series", "killed",
                                                                        "error"))))
    L.append("")
    L.append("# before: not exact (vid id H T: status, peak MB, wall s, reason)")
    for r in rows["before"]:
        if status(r) != "exact=":
            L.append("%s %s %d %d: %s, %d MB, %.1f s, %s" % (r["vid"], r["id"], r["H"], r["T"], status(r),
                                                          r["peak_mb"], r["elapsed"],
                                                          r.get("killed") or r.get("reason") or r.get("error")))
    L.append("")
    L.append("# after: entries not exact= or with peak > 1000 MB or wall > 60 s; attempts (route, stage, status, MB, s)")
    for r in rows["after"]:
        if status(r) != "exact=" or r["peak_mb"] > 1000 or r["elapsed"] > 60:
            L.append("%s %s %d %d: %s, %s, %d MB, %.1f s; %s" % (
                r["vid"], r["id"], r["H"], r["T"], status(r), r.get("method"), r["peak_mb"], r["elapsed"],
                [(g["route"], g["stage"], g["status"], g["peak_mb"], g["seconds"]) for g in r.get("guard", [])]
                or r.get("killed") or r.get("error")))
    others = [r for r in rows["after"] if not r["vid"].startswith("C")]
    if others:
        L.append("")
        L.append("# values.json entries (sources of tests.atlas_case)")
        for r in others:
            L.append("%s %s %d %d n=%d: %s, %s, %d MB, %.1f s; %s" % (
                r["vid"], r["id"], r["H"], r["T"], r["n"], status(r), r.get("method"), r["peak_mb"], r["elapsed"],
                [(g["route"], g["stage"], g["status"], g["peak_mb"], g["seconds"]) for g in r.get("guard", [])]
                or r.get("killed") or r.get("error")))
    (HERE / "review_scan.log").write_text("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "review_scan.jsonl"))
    ap.add_argument("--nmax", type=int, default=4)
    ap.add_argument("--vids")
    ap.add_argument("--shard")
    ap.add_argument("--budget", type=float, default=1100)
    ap.add_argument("--entry-rss", type=float, default=1900)
    ap.add_argument("--entry-wall", type=float, default=900)
    ap.add_argument("--evaluator")
    ap.add_argument("--summary", action="store_true")
    args = ap.parse_args()
    if args.summary:
        summary()
    else:
        run(args)


if __name__ == "__main__":
    main()
