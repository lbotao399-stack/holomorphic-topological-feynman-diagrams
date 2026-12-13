"""Check ordinary coordinates before and after the single-negative extension."""

from collections import Counter
from fractions import Fraction
from math import comb
from hashlib import sha256
from pathlib import Path
import json
import blocks


def audit(module):
    counts = Counter()
    digest = sha256()

    def add(rows):
        digest.update((repr(rows) + "\n").encode())

    # The inter-anchor degrees test several sets of cuts. They need not
    # describe full periods. We are testing matrices and pivot order.
    for neg, n in sorted(module.DB):
        stage = module.phase(neg, n)
        coords = list(module.keys(neg, 1, n))
        add((neg, n, stage, coords))
        counts.update(dict(stages=1, coordinates=len(coords)))
        for d in ((2, 1, 1, 1, 1, 1), (-1, 1, 1, 1, 4, 2), (4, 0, 2, 3, -2, 1)):
            opts = list(module.options(neg, n, d))
            add((d, opts))
            counts["option_lists"] += 1
            for k in opts:
                row = module.condensed(neg, n, d, k, stage)
                add(row)
                counts["auxiliary_systems"] += 1
                if row:
                    counts["rows"] += len(row)
            active, solver, defect = module.factor(neg, 1, n, d)
            add((active, solver.pivots, solver.back, defect))
            counts["pivots"] += len(solver.pivots)
            counts["quotient_coordinates"] += defect
        module.factor.cache_clear()
        module.rows.cache_clear()
    return dict(**counts, sha256=digest.hexdigest())


def period(p):
    """Check the archived assembly and a strict rational enclosure."""
    check = Counter({k: Fraction(v) for k, v in p["two_point"].items()})
    check.update({k: Fraction(v) for k, v in p["plane_channels"].items()})
    ans = {k: Fraction(v) for k, v in p["channels"].items()}
    assert {k: v for k, v in check.items() if v} == ans and not p["integral"][
        "diagonal_terms"
    ]
    assert sum(p["sectors"].values()) == p["terminal_terms"] == 6516590
    assert sum(r["terms"] for r in p["bins"]) == p["scalar_terms"] == 318226
    bounds = {"1": (Fraction(1), Fraction(1))}
    for s in (3, 5, 7):
        c = 1 - Fraction(1, 2 ** (s - 1))
        lower = (
            sum(
                Fraction((-1) ** j * comb(i, j), 2 ** (i + 1) * (j + 1) ** s)
                for i in range(128)
                for j in range(i + 1)
            )
            / c
        )
        bounds[f"z{s}"] = (lower, lower + 1 / (c * 2**128))
    bounds["z3*z3"] = tuple(x * x for x in bounds["z3"])
    lower = sum(min(v * u for u in bounds[k]) for k, v in ans.items())
    upper = sum(max(v * u for u in bounds[k]) for k, v in ans.items())
    assert 48693529449263510 < 10**28 * lower < 10**28 * upper < 48693529449263511


if __name__ == "__main__":
    period(json.loads(Path(__file__).with_name("401.json").read_text()))
    result = audit(blocks)
    assert result == json.loads(Path(__file__).with_suffix(".json").read_text())
    print(json.dumps(result, sort_keys=True, indent=2))
