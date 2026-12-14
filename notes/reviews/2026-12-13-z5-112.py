"""Graph 112 from inverse trees, grounded currents and opposite-polarization minors."""

from importlib import import_module
from itertools import combinations
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as M
import sys, json

u = import_module("2026-12-13-z5-extra")
m = u.m
slots = [15, 16, 17, 21, 22, 23, 33, 34, 35, 36, 37, 38, 45, 46]
pair = ["00", "01", "11"]
u.SLOTS[112] = slots
u.diff.selected = lambda i: pair


def geometry(first, pairs, expected):
    K = u.vector(first["bare"])
    X = [[u.vector(v) for v in e] for e in first["currents"]]
    assert K[0] and K[3:] == [0, 0]
    for t in range(3):
        assert X[13][t] == [z - int(t == 2) * k for z, k in zip(X[15][t], K)]
        assert X[14][t] == [-z + k for z, k in zip(X[15][t], K)]
    assert X[15][2] == [Q(3, 8) * k for k in K]
    high = [i for i, e in enumerate(X) if any(z for v in e for z in v[3:])]
    assert high == expected["high"]
    W = M([v[3:] for e in X for v in e])
    assert W.rank() == 1 and all(not any(v[3:]) for e in X for v in e[1:])
    a, b = X[high[0]][0][3:]
    assert a / b == Q(expected["ratio"])
    # Test all triples of columns at six directions, retaining K as one of the rows.
    low = [i for i in range(16) if i not in high]

    def determinant(i, j, p, q):
        def response(k):
            return [s + p * t + q * v for s, t, v in zip(*X[k])][:3]

        return M([K[:3], response(i), response(j)]).det()

    def cert(S):
        return M(
            [
                [determinant(i, j, p, q) for i, j in combinations(S, 2)]
                for p in range(3)
                for q in range(3 - p)
            ]
        ).det()

    valid = [list(S) for S in combinations(low, 4) if cert(S)]
    assert expected["basis"] in valid
    C, D, E = [u.vector(row["euler"]["channels"])[3:] for row in pairs]
    A = [(b * v - a * w) / b for v, w in (C, D, E)]
    assert E == [0, 0] and list(map(str, A)) == expected["transverse"]
    assert -A[0] / (2 * A[1]) == Q(1572727, 1133462)
    return dict(
        supports=len(valid),
        basis=valid[-1],
        determinant=str(cert(valid[-1])),
        transverse=list(map(str, A)),
    )


def check(primary, quadratic):
    Q112 = json.loads((m.base.BULK / "z5_112.json").read_bytes())
    c = u.check(112, *primary)
    chart, planes = quadratic
    for slot, i, raw, p in zip(pair, Q112["rows"], chart["slots"], planes, strict=True):
        assert slot == i["slot"] == raw["slot"] == p["slot"]
        assert i["scalar_sha256"] == raw["digest"] and i["plane_sha256"] == p["digest"]
        assert p["euler"]["channels"] == i["channels"]
    first = json.loads((m.base.BULK / "current_112.json").read_bytes())
    return dict(
        primary=c,
        square=dict(chart=chart, planes=planes),
        geometry=geometry(first, planes, Q112),
    )


def run(root):
    f = root / "htf112"
    q = root / "htfsq112"
    bank = m.base.calibrate()
    return check(
        (m.verify_scalar(f, 112, slots), [m.verify_one(f, s, bank) for s in slots]),
        (u.diff.verify_scalar(q, 112), [m.verify_one(q, s, bank) for s in pair]),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1))
