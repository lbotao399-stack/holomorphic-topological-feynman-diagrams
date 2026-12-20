"""Join the two bracket minors to the three-plus-six graph and curvature tests."""

import json
import sys
from fractions import Fraction
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
INTEGRATION = (
    HERE.parents[3] / "collaboration" / "current_complex" / "mixed_integration"
)
sys.path.insert(0, str(INTEGRATION))


def comparison():
    from six_conserving_nodes import fixture, verify_exact

    profile = json.loads((HERE.parent / "bounds.json").read_text())["B20"]["profiles"]
    rows = {v["m"]: v for v in json.loads((HERE.parent / "orbit.json").read_text())}
    upper = rows[10]["degree_zero"]
    for m in (10, 11):
        raw = sum(v for q, b, w, v in profile if q == m - 5 and b == 0 and len(w) == m)
        with (HERE / f"minor{m}.txt").open() as f:
            length, n, d = map(int, f.readline().split())
        assert m == length
        assert raw - rows[m]["degree_zero"] == d
        assert rows[m - 1]["degree_zero"] >= n - d
        print("length", m, "before conservation", raw, "discarded", d, "gain", n - d)
        upper -= n - d
    assert upper == 1
    print("upper bound on H^15 at weight 15", upper)

    cycle = json.loads((HERE.parents[1] / "result.json").read_text())["cycles"][0]
    weights = fixture()[2]
    assert len(weights) == cycle["assignments"] == 60
    value = []
    for j in range(2):
        term = sum(w * t[j] for (w, _), t in zip(weights, cycle["terms"], strict=True))
        assert term == cycle["weighted"][j]
        value.append(Fraction(term, cycle["table_denominator"]))
    curvature = 7 * factorial(3) * factorial(6) * factorial(2) * sum(value)
    assert curvature == cycle["third_order_value"] == 252 * 24**3
    print("compositions", *value, "mixed bracket", curvature)
    graph = -verify_exact(INTEGRATION / "six_conserving_shapes") / 4096
    ratio = -graph / curvature
    assert ratio == Fraction(1, 1024 * 24**3)
    print("pi^10 lambda^3/(g hbar^2)", ratio)
    for s in range(5):
        w = 1 + 2 * s
        assert 2 * (22 + s) - 2 * 9 - w == 25
        assert 2 * (23 + s) - 2 * 10 - w == 25
        print("graph g power", s + 1, "form count", w, "primitive derivatives", 22 + s)


if __name__ == "__main__":
    comparison()
