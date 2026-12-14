"""Independent checks of the two limiting currents and all core-28 moments."""

import json
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
before = import_module("2026-12-14-stars")
dual = import_module("2026-12-14-star-periods")
folder = here.parents[1] / "explore/five-d-cs-costello/order-six/paired-extra"
sys.path.insert(0, str(folder))
import extreme as e


def evaluate(graph, word, weights, floor, point):
    d = before.evaluate(graph, word, (weights, floor), point)
    assert d["bound"] >= floor and len(d.get("face", ())) <= 1
    return sum(Fraction(q) for _, q in d.get("face", ()))


def compare():
    d = json.loads((folder / "extreme.json").read_text())
    moments = []
    for (a, b, c), row in d["moments"]:
        values = list(map(str, dual.J(a, b, c)))
        assert row == values and values[1] == "0"
        moments.append([[a, b, c], values])
    L = [v for v in e.LABELS if e.GRAPHS[v[0]]["core"] == 28]
    c = e.Core(e.endpoints(176))
    P = e.panel(c, L)
    result = {}
    for j, star in enumerate(((6, 7, 14), (9, 10, 13))):
        e.lines.clear()
        e.combine.cache_clear()
        e.const.cache_clear()
        u, indices = e.circuits(c, P, star)
        v = [(2 * i + 5 + j) % 7 + 1 for i in range(15)]
        w = [-int(i in star) for i in range(15)]
        table = []
        for op, a, b in e.lines:
            if op == "k":
                z = a
            elif op == "v":
                z = v[a]
            elif op == "+":
                z = table[a] + table[b]
            else:
                assert op == "*"
                z = table[a] * table[b]
            table.append(int(z))
        entries = []
        for (g, t), (lo, hi, k, f) in sorted(indices.items()):
            q = Fraction(table[k], table[u] ** 6 * v[14] * f)
            assert q == evaluate(g, t, w, -13, v)
            entries.append((g, list(t), str(q)))
        assert len(entries) == 6
        result[str(star)] = entries
    return dict(
        controls=result,
        moments=len(moments),
        sha256=sha256(json.dumps(moments, separators=(",", ":")).encode()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
