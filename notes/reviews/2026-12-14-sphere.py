"""S^3 triangle in the second-kind Chebyshev basis, all-integer recurrence."""

from fractions import Fraction
from math import comb
from pathlib import Path
import json


def triangle(g):
    # U_n coefficient of cos(theta/2)^(2g) with denominator 4^g.
    c = [comb(2 * g, g + n) for n in range(g + 3)]
    s = a = 0
    for n in range(g + 1):
        d = c[n] + c[n + 1]
        s += d
        assert (g + 1) * (c[n] - c[n + 2]) == (n + 1) * (d + c[n + 1] + c[n + 2])
        a += Fraction((c[n] - c[n + 2]) * s, n + 1)
    assert s == 4**g
    q = 4 * (g + 1) * a / s**2
    assert q == 4
    return int(q)


if __name__ == "__main__":
    p = (
        Path(__file__).resolve().parents[2]
        / "explore/five-d-cs-costello/order-six/cartan/sphere.json"
    )
    data = json.loads(p.read_text())
    values = [triangle(g) for g in range(201)]
    assert values[:13] == list(map(int, data["triangle_factors"]))
    counts = {i: 0 for i in range(43, 48)}
    total = 0
    for i, j, num in data["profiles"]:
        counts[i] += num
        total += num * 12 * (2**j)
    assert sum(counts.values()) == 1293 and total == data["common_series"]
    print(
        json.dumps(
            dict(
                cases=len(values), angular_factor=values[0], counts=counts, total=total
            ),
            indent=2,
        )
    )
