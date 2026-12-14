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
import pentagon as ring
import subprocess

u = __import__("2026-12-13-signed64")
Q = u.Q
from math import prod
from itertools import product
from struct import iter_unpack

table = (13, 7, 2, 18, 27, 36, 18, 13, 10, 11, 23, 31, 9)


def direct(m, y):
    ans = 0
    for a, b, c in product(u.nodes, repeat=3):
        t = {
            (0, 4): 13,
            (2, 8): 7,
            (1, 5): 2,
            (0, 6): a,
            (2, 6): 9 - a,
            (4, 6): 11,
            (6, 8): 23,
            (5, 6): 31,
        }
        scale = 1
        for q, r, h, z, k, i, j, e, n in [
            (2, 3, 13, 9, b, 0, 1, 3, (4, 5)),
            (36 // y, 18 // y, 10, y, y * c // 9, 2, 1, 7, (8, 5)),
        ]:
            S = z + q + r
            for x, w in zip([i, j, *n], [k, z - k, q, r]):
                t[tuple(sorted((x, e)))] = S * w
            t[tuple(sorted(n))] = h - q * r
            scale *= S**8
        A = ring.target(m, [t[x] for x in ring.edges])
        ans += u.weights[a] * u.weights[b] * u.weights[c] * Q(9 * A, scale)
    return ans


def read(m, j):
    pow = [[x**k for k in range(31)] for x in table]
    path = Path(sys.argv[1]) / f"chord{m}{j}.zst"
    total = 0
    with subprocess.Popen(["zstd", "-dc", str(path)], stdout=subprocess.PIPE) as proc:
        while block := proc.stdout.read(21 * 4096):
            assert len(block) % 21 == 0
            total += sum(
                t[-1] * prod(pow[i][n] for i, n in enumerate(t[:13]))
                for t in iter_unpack("<13Bq", block)
            )
        assert proc.wait() == 0
    return Q(total, 2520**3)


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
