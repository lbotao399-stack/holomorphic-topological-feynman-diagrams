"""Fixed full-stratum regression. Exits nonzero for any failed or missing check."""

from collections import Counter
import os
from pathlib import Path
import subprocess
import sys

import moments
import validate_db as V

HERE = Path(__file__).resolve().parent
# Fixed successful sample from the original randomized 46-stratum run,
# plus one bare and one marked integral from (3,0,5).
SMALL = (
    774,
    776,
    780,
    33130,
    33054,
    892,
    0,
    33191,
    21618,
    21623,
    21731,
    21653,
    21743,
    22227,
    22658,
    221,
    909,
    6,
    936,
    1060,
    908,
    911,
    921,
    12636,
    534,
    15226,
    9,
    33021,
    1161,
    2,
    23,
    1132,
    21236,
    13,
    1386,
    3,
    26,
    1215,
    10957,
    19,
    1874,
    4,
    32,
    1662,
    26433,
    5,
    782,
    33113,
    21405,
    314,
    27789,
)


def second_jobs(db, graphs):
    for j in (8284, 662, 461, 13366):
        v = db["values"][j]
        g = graphs[v["id"]]
        block = next(b for b in db["moments"]["blocks"] if b["bare"] == v["uid"])
        matrix = moments.Matrix(g, v, block)
        for u, w in [((0, 0), (1, 1)), ((0, 0), (0, 0))]:
            value = matrix.get(u, w)
            if not value:
                raise ArithmeticError((v["uid"], u, w))
            key = [
                list(slot) + [power] for slot, power in sorted(Counter((u, w)).items())
            ]
            name = f"M{j:05d}" + ("-cross" if u != w else "-square")
            yield V.job_of(
                dict(
                    v, uid=name, word=key, value={k: str(c) for k, c in value.items()}
                ),
                g,
            )


def check_integrals(db):
    graphs = {g["id"]: g for g in db["graphs"]}

    def job(i):
        e = db["values"][i]
        return V.job_of(e, graphs[e["id"]])

    seen = set()
    sample = list(second_jobs(db, graphs)) + [job(i) for i in SMALL]
    for item in sample:
        r = V.run_job(item, timeout=180, rss=825)
        if r.get("status") != "PASS" or r.get("kind") != "exact":
            raise ArithmeticError((item["uid"], r))
        print(item["uid"], item["id"], item["stratum"], r["method"], "PASS", flush=True)
        seen.add(item["stratum"])
    # Separate process. Never count its strata if the worker fails.
    subprocess.run(
        [sys.executable, "-u", str(HERE / "six.py")],
        check=True,
        env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
    )
    heavy = [32831] + list(range(32903, 32921))
    seen.update(job(i)["stratum"] for i in heavy)
    required = set(V.select(db, 20261214, 50)["strata"])
    if seen != required or len(required) != 50:
        raise AssertionError((required - seen, seen - required))
    print(
        "all",
        len(seen),
        "strata,",
        len(SMALL) + len(heavy),
        "individual entries and",
        len(sample) - len(SMALL),
        "matrix entries, exact",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    for task in ("schema", "canonicity", "coverage", "projections", "moments"):
        r = V.run_check(task)
        if not r["ok"]:
            raise ArithmeticError(r)
        print(task, r["detail"], "PASS", flush=True)
    check_integrals(V.load())
