"""Recompute sample entries of the four heavy strata that validate_db.py could not reach at 60 s (writes validate_heavy.log).

Strata (H, T, n, status, bare/word): (2,0,6,exact,bare), (2,0,6,exact,word), (3,0,5,exact,bare), (3,0,5,exact,word).
Selection: validate_db.select(seed 20261214), the first K entries of each stratum queue (same order as validate_db.py).
bare: subject/fast evaluate_fast (exact); word: validate_db.py --one (evaluate(), method auto).
Each entry in its own guard.py process (--rss RSS+250, --wall WALL+15); one entry at a time.

python3 validate_heavy.py [--k 3] [--wall 1100] [--rss 1800] [--strata bare|word|...]   (--strata: comma-separated
                                                     substrings of the stratum names; strata not run keep no status)
python3 validate_heavy.py --one-fast < job.json     worker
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
REPO = HERE.parents[1]
FLINT = Path.home() / "Library/Python/3.13/lib/python/site-packages"
HEAVY = ["H=2 T=0 n=6 exact bare", "H=2 T=0 n=6 exact word", "H=3 T=0 n=5 exact bare", "H=3 T=0 n=5 exact word"]
LOG = []


def out(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def worker_fast():
    job = json.loads(sys.stdin.read())
    sys.path.insert(0, str(REPO / "subject/evaluator"))
    sys.path.insert(0, str(REPO / "subject/fast"))
    sys.path.insert(0, str(HERE))
    import validate_db as V
    from fast import evaluate_fast, LAST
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
        want = V.Small.det_sum_value(job["value"], lam, H)
        r["sources"] = [[str(x) for x in row] for row in lam]
    got = evaluate_fast([tuple(e) for e in job["edges"]], H, T, lam)
    got = {k: F(v) for k, v in got.items() if v}
    want = {k: v for k, v in want.items() if v}
    r.update(method="fast:" + str(LAST.get("route")), status="PASS" if got == want else "FAIL",
             computed=V.Small.qstr(got), expected=V.Small.qstr(want), seconds=round(time.time() - t0, 1))
    print(json.dumps(r), flush=True)


def run(job, wall, rss, fast):
    env = dict(os.environ)
    env["PYTHONPATH"] = ":".join([str(FLINT), str(REPO / "code")] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    tail = [str(HERE / "validate_heavy.py"), "--one-fast"] if fast else [str(HERE / "validate_db.py"), "--one"]
    cmd = [sys.executable, str(HERE / "guard.py"), "--rss", str(rss + 250), "--wall", str(wall + 15), "--", sys.executable] + tail
    t = time.time()
    p = subprocess.run(cmd, input=json.dumps(dict(job, rss_limit=rss, wall=wall)), capture_output=True, text=True, env=env)
    lines = [L for L in p.stdout.splitlines() if L.startswith("{")]
    if lines:
        r = json.loads(lines[-1])
    else:
        err = p.stderr.strip().splitlines() or ["?"]
        killed = [L for L in err if "GUARD KILL" in L]
        exc = [L for L in err if not L.startswith("GUARD")] or err
        r = dict(uid=job["uid"], status="SKIP" if killed else "ERROR", detail=(killed or exc)[-1][:200])
    g = [L for L in p.stderr.splitlines() if L.startswith("GUARD")]
    r["guard"] = g[-1] if g else None
    r["wall"] = round(time.time() - t, 1)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--one-fast", action="store_true")
    ap.add_argument("--k", type=int, default=3)
    ap.add_argument("--wall", type=int, default=1100)
    ap.add_argument("--rss", type=int, default=1800)
    ap.add_argument("--seed", type=int, default=20261214)
    ap.add_argument("--strata", default=None)
    ap.add_argument("--log", default="validate_heavy.log")
    a = ap.parse_args()
    if a.one_fast:
        return worker_fast()
    sys.path.insert(0, str(HERE))
    import validate_db as V
    db = V.load()
    sel = V.select(db, a.seed, 50)
    strata = [s for s in HEAVY if a.strata is None or any(x in s for x in a.strata.split(","))]
    plans = {s: sel["plan"][s][:a.k] for s in strata}
    del db, sel
    out("== heavy strata: seed %d, first %d entries per stratum queue (validate_db.select order); wall %d s, rss %d MB%s" % (
        a.seed, a.k, a.wall, a.rss, "" if a.strata is None else "; strata %s" % a.strata))
    tally = {}
    for s in strata:
        for job in plans[s]:
            fast = s.endswith("bare")
            r = run(job, a.wall, a.rss, fast)
            tally.setdefault(s, []).append(r["status"])
            out("%-26s %s %-8s %-5s %s %s | %s%s" % (s, job["uid"], job["kind"], r["status"], r.get("method", "-"),
                                                   "%.1f s" % r["wall"], r.get("guard") or "",
                                                   " | " + r["detail"] if r.get("detail") else ""))
            if r["status"] == "FAIL":
                out("   computed", json.dumps(r.get("computed"))[:300])
                out("   expected", json.dumps(r.get("expected"))[:300])
    for s in strata:
        out("== %-26s %s" % (s, " ".join(tally.get(s, []))))
    npass = sum(v.count("PASS") for v in tally.values())
    nfail = sum(v.count("FAIL") for v in tally.values())
    out("== total PASS %d, FAIL %d, other %d; strata with a PASS: %d/%d" % (
        npass, nfail, sum(len(v) for v in tally.values()) - npass - nfail, sum(1 for v in tally.values() if "PASS" in v),
        len(strata)))
    (HERE / a.log).write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
