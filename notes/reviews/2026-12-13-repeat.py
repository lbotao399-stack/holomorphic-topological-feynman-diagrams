"""Exact checks on the uneliminated determinant over three angular coordinates."""

import sys
from pathlib import Path
import json

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "explore/five-d-cs-costello/order-six/cartan"
    ),
)
import repeat

u = __import__("2026-12-13-signed64")
Q = u.Q
from math import prod
from itertools import product
from struct import iter_unpack

table = (9, 7, 2, 18, 27, 36, 18, 13, 10, 11, 23, 31, 29)


def direct(m, y):
    ans = 0
    for a, b, c in product(u.nodes, repeat=3):
        t = {
            (0, 3): a,
            (1, 3): 9 - a,
            (1, 7): 7,
            (2, 6): 2,
            (3, 5): 11,
            (5, 7): 23,
            (5, 6): 31,
            (1, 5): 29,
        }
        scale = 1
        for q, r, h, z, k, i, j, e, n in [
            (2, 3, 13, 9, b, 0, 2, 4, (3, 6)),
            (36 // y, 18 // y, 10, y, y * c // 9, 1, 2, 8, (7, 6)),
        ]:
            S = z + q + r
            for x, w in zip([i, j, *n], [k, z - k, q, r]):
                t[tuple(sorted((x, e)))] = S * w
            t[tuple(sorted(n))] = h - q * r
            scale *= S**8
        A = repeat.target(m, [t[x] for x in repeat.edges])
        ans += u.weights[a] * u.weights[b] * u.weights[c] * Q(9 * A, scale)
    return ans


def read(m, j):
    pow = [[x**k for k in range(31)] for x in table]
    path = Path(sys.argv[1]) / f"chord{m}{j}.bin"
    return Q(
        sum(
            t[-1] * prod(pow[i][n] for i, n in enumerate(t[:13]))
            for t in iter_unpack("<13Bq", path.read_bytes())
        ),
        2520**3,
    )


checks = []
for m in (1, 2):
    r = [direct(m, y) for y in (9, 18)]
    w0, w1 = [read(m, j) for j in (0, 1)]
    assert r == [w0 + y * y * w1 for y in (9, 18)]
    checks.append(
        dict(
            motion=m, coefficients=list(map(str, (w0, w1))), averages=list(map(str, r))
        )
    )
print(json.dumps(dict(table=table, checks=checks), indent=1))
