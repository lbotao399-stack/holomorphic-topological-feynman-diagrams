"""Core 28 joint layers via a single full 19-segment evaluation per label."""

from fractions import Fraction
from pathlib import Path
import runpy, json, sys
from math import prod, factorial

here = Path(__file__).resolve().parent
root = here.parents[1] / "explore/five-d-cs-costello/order-six/paired-extra"
sys.path.insert(0, str(root))
import edge_layer as e

evaluate = runpy.run_path(str(here / "2026-12-14-stars.py"))["evaluate"]
s = (6, 7, 9, 10, 13, 14)
base = 2**512
pt = [1 + ((2 * i + 5) % 7) for i in range(15)]
d = 4389396480000


def control(i, w):
    sample = [z * (base if j in s else 1) for j, z in enumerate(pt)]
    row = evaluate(i, w, ([0] * 15, 0), sample)
    v = sum(Fraction(t) for _, t in row["face"]) * d
    assert v.denominator == 1
    high = round(v / base**24)
    low = round(v / base**23) - base * high
    return [str(Fraction(x, d)) for x in [high, low]]


def run():
    # Clear denominators and certify base extraction by interpolation.
    bound = 25 * factorial(26) * d * 3**14 * 15 * (1104 * 175**6) ** 5 * 175**4
    assert 2 * bound < base - 1
    L = [v for v in e.LABELS if e.GRAPHS[v[0]]["core"] == 28]
    c = e.Core(e.endpoints(176))
    P = e.panel(c, L)
    assert all(8 * data[2] == d for data in P[-1].values())
    layers = e.layer(c, P, P[-1])
    rows = []
    for (i, w), (a, b, _) in layers.items():
        expected = [
            str(sum(t * prod(x**n for x, n in zip(pt, k)) for k, t in v.items()))
            for v in [a, b]
        ]
        actual = control(i, w)
        assert actual == expected
        rows.append([i, w, *actual])
    return dict(bit_bound=bound.bit_length(), base_power=512, rows=rows)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
