"""Directed integrated rank prices on both nonplanar five-loop cores."""

from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import combinations
import argparse
import json
import sys
import subprocess
import networkx as nx

import rank_prices as pr

here = Path(__file__).resolve().parent
targets = {0: (0, 6, 8), 2: (0, 2)}
probes = pr.directions[:2] + [(1, i, 0) for i in (1, 4, 9, 16, 25, 36, 64, 100, 256)]


def graph(g):
    edges = {
        "0": "05 06 07 15 16 17 23 24 27 34 36 45",
        "2": "05 06 07 14 16 17 23 25 27 34 36 45",
    }[str(g)]
    edges = [tuple(map(int, e)) for e in edges.split()]
    cotrees = [
        s
        for s in combinations(range(12), 5)
        if nx.is_tree(nx.Graph([e for i, e in enumerate(edges) if i not in s]))
    ]
    assert len(cotrees) == {0: 363, 2: 392}[g]
    C = []
    cycles = {
        0: ("342", "54270", "63270", "5170", "6170"),
        2: ("5270", "63270", "14327", "5432", "6170"),
    }[g]
    for string in cycles:
        c = list(map(int, string))
        E = set(zip(c, c[1:] + c[:1]))
        assert all(tuple(sorted(e)) in edges for e in E)
        C.extend(int(e in E) - int(e[::-1] in E) for e in edges)
    return [len(cotrees)], [k for s in cotrees for k in s], C, edges


def build(base, g):
    n, tr, C, F = graph(g)
    ratio = pr.normalization()
    payload = [
        *n,
        *tr,
        *C,
        *[u for e in F for u in e],
        ratio.numerator,
        ratio.denominator,
    ]
    (base / "data").write_text(" ".join(map(str, payload)))
    (base / "data.probes").write_text("".join("%d %d %d\n" % tuple(r) for r in probes))
    pr.star_bl.tables(base / "table")
    pre, sep, _ = (here / "gaussian.cpp").read_text().partition("\nint main(")
    assert sep and "bool verify(" in pre
    driver = (here / "rank_prices.cpp").read_text()
    assert "assert(n == 384 || n == 336);" in driver
    driver = driver.replace(
        "assert(n == 384 || n == 336);", "assert(n == 363 || n == 392);"
    )
    driver = driver.replace(
        '#include "riesz.cpp"', '#include "riesz.cpp"\n#include "primal_prices.hpp"'
    )
    i = driver.index("  Matrix g =")
    j = driver.index("  int r = (z %", i)
    driver = (
        driver[:i] + "  int z=first(a,t,cube,mode);\n  assert(z!=fail);\n" + driver[j:]
    )
    driver = driver.replace("U key = row[0];", "U key = row[0]; assert(row[3] == 0);")
    (base / "price.cpp").write_text(pre + "\n" + driver)
    subprocess.run(
        [
            "g++",
            "-O3",
            "-ffp-contract=off",
            "-march=native",
            "-std=c++17",
            "-DMESH_AFFINITY",
            "-DMESH_GEOMETRIC",
            "-I",
            here,
            base / "price.cpp",
            "-lgmpxx",
            "-lgmp",
            "-o",
            base / "price",
        ],
        check=True,
    )


def certify(records):
    info = json.loads((here / "nonplanar_merge.json").read_text())
    out = pr.certified(list(records.values()), probes)
    out["streams"] = {}
    for key, rec in records.items():
        ref = info[key]
        assert ref["denominator"] == pr.denominator
        assert rec["rows"] == rec["used"] == ref["merged"]["rows"]
        assert rec["sha256"] == ref["merged"]["sha256"]
        assert len(rec["prices"]) == len(probes)
        for a, b, c, d in rec["prices"]:
            assert 0 <= a <= c and 0 <= b <= d
        out["streams"][key] = dict(
            stream=rec, bounds12=[pr.compact(r, 10**12) for r in pr.totals([rec])]
        )
    out["bounds12"] = [pr.compact(r, 10**12) for r in out["intervals"]]
    out["cores"] = {
        g: [
            pr.compact(r, 10**12)
            for r in pr.totals([v for k, v in records.items() if k.startswith(f"{g}:")])
        ]
        for g in targets
        if all(f"{g}:{d}" in records for d in targets[g])
    }
    return out


def main(folder, only):
    records = {}
    for g, group in targets.items():
        jobs = [d for d in group if only is None or f"{g}:{d}" in only]
        if not jobs:
            continue
        with TemporaryDirectory() as tmp:
            base = Path(tmp)
            build(base, g)
            for d in jobs:
                print(g, d, file=sys.stderr, flush=True)
                records[f"{g}:{d}"] = pr.run(
                    base, folder / f"np-{g}-{d}.zst", d, mode=0
                )
    return certify(records)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument(
        "--only", nargs="+", choices=[f"{g}:{d}" for g in targets for d in targets[g]]
    )
    args = p.parse_args()
    print(json.dumps(main(args.folder, args.only), indent=2))
