"""Independent one-mark specialization of the sixth obstruction."""

import json
from pathlib import Path
import sys

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "explore/physics/3d-induced-level")
)

from pure_three_rank import add, poles, basis, op
from pure_three_four_complete import fast2, elimination, q4
from pure_bound import word
from flint import fmpq
from math import comb, perm


def four_noghost(m, q):
    out = {}
    if any(i == 5 for i, d in m):
        return out
    r = m.count((0, 0))
    for i in [1, 2]:
        word(out, ((i + 2, 2), (i, 2)) + m[5:], -fmpq(perm(r, 5), 180) * q[i - 1] ** 5)
    return out


def curl(v, q):
    out = {}
    for m, c in v.items():
        if any(i == 5 or (i == 0 and d) for i, d in m):
            continue
        marks = [(i - 2, d) for i, d in m if i in [3, 4]]
        base = tuple((i, d) for i, d in m if i in [1, 2])
        assert len(marks) == 2
        for (i, d), (l, e) in [marks, marks[::-1]]:
            coef = (
                c
                * (1 if i == l else -1)
                * (1 if (i, d) == marks[0] else -1)
                / fmpq(q[i - 1] * q[l - 1])
            )
            for j in range(d):
                scalar = tuple(
                    sorted(
                        base
                        + (((3 - i, j),) if j else ())
                        + (((3 - l, e),) if e else ())
                    )
                )
                if max(poles(scalar)) < -2:
                    add(out, (d - j, scalar), coef * comb(d, j))
    return out


def verify(q):
    A = list(basis(8, 7, True))
    B = list(basis(6, 9, False))
    T = {}
    for m in B:
        v = {(0, k): c for k, c in op(m, q, False).items()}
        if m[-1][0] != 5:
            for k, c in curl(fast2(m, q), q).items():
                v[2, k] = c
        elimination(T, v)
    for m in A:
        v = {(1, k): c for k, c in op(m, q, False).items()}
        v.update({(0, k): c for k, c in fast2(m, q).items()})
        v.update({(2, k): c for k, c in curl(four_noghost(m, q), q).items()})
        elimination(T, v)
    m = ((0, 0),) * 10 + ((1, 1), (2, 1), (5, 3))
    v = {(1, k): c for k, c in fast2(m, q).items()}
    v.update({(0, k): c for k, c in q4(m, q).items()})

    before = len(T)
    elimination(T, v)
    assert before == 399 - int(q[1] == -2) and len(T) == before + 1
    return dict(charges=q, homogeneous=before, extended=len(T))


if __name__ == "__main__":
    print(json.dumps([verify((1, b)) for b in [2, -2, 3]], indent=2))
