"""Bounds on the residual rank powers of the complete two-star face."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
import json, subprocess, sys

import prism_lower as P
from prism import LINKS, pi_bounds

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "cartan"))
from star_bl import tables


def run():
    a = json.loads((here / "prism_lower.json").read_text())
    weights = P.face()[1]
    terms = [tuple(v) for v in a["remaining"]]
    solved = {tuple(t["powers"]) for t in a["terms"]}
    assert len(terms) == len(set(terms)) == 41 and set(terms) == set(weights) - solved
    data = (
        " ".join(str(k) for e in LINKS for k in e)
        + "\n"
        + "\n".join(" ".join(map(str, v)) for v in terms)
        + "\n"
    )
    with TemporaryDirectory() as tmp:
        f = Path(tmp)
        tables(f / "table")
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-DMESH_AFFINITY",
                "-DMESH_GEOMETRIC",
                str(here / "prism_bound.cpp"),
                "-o",
                str(f / "cap"),
            ],
            check=True,
        )
        rows = subprocess.check_output(
            [f / "cap", f / "table"], input=data, text=True
        ).splitlines()
    l, u = pi_bounds()
    low, hi = Counter(), Counter()
    for v, row in zip(terms, rows, strict=True):
        m, k = map(int, row.split())
        cap = Q(m) * Q(2) ** k / l**3
        for j, p in weights[v].items():
            low[j] += min(p * cap, 0)
            hi[j] += max(p * cap, 0)
    N = 10**40
    out = []
    for j, part in zip((2, 4, 6), a["floor40"], strict=True):
        out.append([part + N * low[j] // 1, part + 1 - (-N * hi[j] // 1)])
    assert out[1][0] > 0 and out[2][1] < 0
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
