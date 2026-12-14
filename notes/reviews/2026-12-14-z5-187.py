"""Direct rank comparisons in the reflection decomposition on 187."""

from importlib import import_module
from itertools import combinations
from flint import fmpq_mat as M
import sys, json

p = import_module("2026-12-14-z5-path")
p.slots[187] = [17, 32, 36, 37, 38]


def parameters():
    d = p.read(187)
    P = M([[0, 0, 1], [2, 0, -1], [0, 2, -1]])
    R = [(P * M([p.coeff(y) for y in e])).tolist() for e in d["currents"]]
    W = M([p.coeff(d["bare"])] + [R[i][0] for i in (0, 1, 7)] + [R[0][1]]).inv()
    rows = []
    _, _, b0 = (M(R[0]) * W).tolist()
    c = b0[-1]
    assert any(b0[1:4])
    for e in R:
        t, a, b = (M(e) * W).tolist()
        assert not t[-1] and not any(a[1:4]) and b[1:] == [a[-1] * z for z in b0[1:]]
        rows.append([t[0], a[0], b[0], *t[1:4], a[-1]])
    assert M(rows).rank() == 7
    return rows, c


def count():
    R, c = parameters()

    def mask(v, I):
        return M([[x[j] for j in I] for x in v]).rank()

    def check(v):
        r = mask(v, [3, 4, 5, 6])
        if r < 4:
            return 0
        if mask(v, [1, 2, 6]) < 3:
            return 1
        if mask(v, range(1, 7)) < len(v):
            return 2
        if M(list(v) + [[0, 1, c, 0, 0, 0, 0]]).rank() > len(v):
            return 1
        assert mask(v, [0, 3, 4, 5, 6]) == 4 and len(v) == 6
        return 3 if mask(v, [0, 3, 4, 5]) == 4 else 4

    table = []
    classes = {}
    for n in range(4, 17):
        a = b = f = 0
        for I in combinations(range(16), n):
            v = p.space([R[j] for j in I])
            if v not in classes:
                classes[v] = check(v)
            q = classes[v]
            if q:
                a += 1
                b += q in (2, 3)
                f += p.padded(187, I)
        table.append([n, a, b, f])
    test = json.loads((p.d / "directions187.json").read_bytes())
    assert table == test["counts"] and str(c) == test["slope"]
    return dict(
        slope=str(c),
        all=len(classes),
        isolated=[list(classes.values()).count(j) for j in [3, 4]],
        table=table,
    )


def run(root):
    f = root / "htf187"
    S = p.slots[187]
    if "--reuse" in sys.argv:
        first = p.z.reuse(f, S)
    else:
        bank = p.m.base.calibrate()
        first = p.u.verify_scalar(f, 187, p.slots), [
            p.u.verify_one(f, i, bank) for i in S
        ]
    return dict(integrals=p.tensor(187, first, True), supports=count())


if __name__ == "__main__":
    print(json.dumps(run(p.z.Archive(sys.argv[1])), indent=1))
