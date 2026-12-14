"""Exterior square on graph 112 by dual histogram and Euler reductions."""

from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
import json, sys
import numpy as np


def boundary(path):
    w = __import__("2026-12-13-twistor-wheels")
    x = json.loads((path / "boundary.json").read_text())
    assert x["edges"] == [
        [1, 4],
        [2, 5],
        [3, 4],
        [3, 6],
        [4, 7],
        [5, 6],
        [5, 7],
        [1, 3],
        [2, 3],
        [1, 2],
    ]
    assert len(x["terms"]) == 81622
    total = defaultdict(Q)
    for j in range(0, 81622, 4096):
        e, c = zip(*x["terms"][j : j + 4096])
        X = np.array(e, dtype=np.int64).T
        assert X.min() > 0 and X.max() <= 8 and np.all(X.sum(0) == 36)
        key, v = w.scalar(
            X, [(False, 3, 5), (False, 4, 6)], [9, 1, 11, 0], [8, 10, 2, 7]
        )
        for h, b, a in zip(key, v, c):
            total[int(h)] += Q(a) * int(b)
    ans = [Q(0)] * 4
    for h, m in total.items():
        if not m:
            continue
        for j, a in enumerate(w.evaluate(h)):
            ans[j] += m * a / 5040**2
    assert ans[3] == 0
    return dict(
        histograms=len(total), channels=dict(zip(["1", "z3", "z5"], map(str, ans)))
    )


def interior(path):
    u = __import__("2026-12-13-cube298-euler")
    master, _ = u.u.signed.cascade.calibration()
    u.enlarge(*master)
    rows = json.loads((path / "xx.plane.json").read_text())
    z = u.u.base.integrate(rows, master, "contact112")
    basis, value = u.translate(z.pop("channels"))
    assert basis == value and z["rows"] == 14212
    return dict(**z, channels=value)


def join(bd, inside):
    expected = json.loads(
        (
            Path(__file__).resolve().parents[2]
            / "explore/circuit-general/bulk3-angular/chain_boundary.json"
        ).read_bytes()
    )
    assert bd["channels"] == expected["boundary"]["channels"]
    assert inside["channels"] == expected["interior"]["channels"]
    z = {
        key: str(Q(5, 84) * (8 * Q(inside["channels"][key]) - Q(u)))
        for key, u in bd["channels"].items()
    }
    assert expected["square"] == z
    return dict(boundary=bd, interior=inside, square=z)


if __name__ == "__main__":
    p = Path(sys.argv[1])
    print(json.dumps(join(boundary(p), interior(p)), indent=2))
