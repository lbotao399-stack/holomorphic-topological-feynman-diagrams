"""Finish all complete six-point sectors, then compare every retained split."""

from functools import cache
import json
from reduce import ZERO, canonical, solve
from complete import HERE, audit, step
import bond, direct, spoke


def exterior(p):
    assert min(p[4:]) >= 0 and min(p[:4]) >= -3
    if not p[14]:
        return bond.period(p)
    if not min(p[4:6]):
        if p.count(0) >= 2:
            return direct.terminal(p)
        return direct.basis()[p]
    if not min(p[6:14]):
        return spoke.period(p)
    return None


@cache
def interior():
    # Solve the large blocks separately to keep the live working sets disjoint.
    spoke.basis()
    direct.basis()
    bond.basis()
    b = solve(HERE / "interior.txt", exterior)
    assert len(b) == 42807
    return b


@cache
def period(p):
    if p[14] < 0:
        move, row = step(p)
        return combine(row)
    v = exterior(p)
    return v if v is not None else interior()[p]


def combine(row):
    out = [ZERO] * 10
    for p, c in row:
        for i, v in enumerate(period(canonical(p))):
            out[i] += c * v
    return tuple(out)


def scalar_values():
    cases, _, stats = audit()
    interior()
    result = {}
    for v, rows in cases.items():
        for k, row in rows:
            a = combine(row.items())
            assert result.setdefault(v, a) == a, (v, k, result[v], a)
    return result, stats


if __name__ == "__main__":
    vals, stats = scalar_values()
    for p, row in vals.items():
        print(json.dumps([p, list(map(str, row))], separators=(",", ":")))
