"""Alternate cofactor, signed transfer and square recovery tests at both ends."""

from importlib import import_module
import json, sys
from pathlib import Path
from flint import fmpq_mat as M, fmpz_mat as Z, nmod_poly as P

u = import_module("2026-12-13-z5-extra")
g, m, d = u.geom, u.m, u.diff
SLOTS = {
    156: [21, 22, 23, 33, 34, 35, 36, 37, 38, 42, 43, 44, 46, 47],
    157: [30, 31, 32, 33, 34, 35, 36, 37, 38, 42, 43, 44, 46, 47],
    149: [21, 22, 23, 36, 37, 38, 39, 40, 41, 42, 43, 44, 46, 47],
}
u.SLOTS.update(SLOTS)


def square_slots(i):
    a, b = m.base.DATA[i]["edges"][15]
    assert (a, b) in ((8, 9), (10, 11))
    return ["11", "12", "22"] if a == 8 else ["00", "01", "11"]


d.selected = square_slots


def syzygy(i, h):
    data = json.loads((m.base.BULK / f"current_{i}.json").read_bytes())
    K = u.vector(data["bare"])

    def trim(v):
        w = u.vector(v)
        return [K[0] * w[j] - w[0] * K[j] for j in range(1, 5)]

    A = []
    I = []
    for j in range(15, -1, -1):
        r = g.primitive(z for w in data["currents"][j] for z in trim(w))
        if Z(A + [r]).rank() > len(A):
            A.append(r)
            I.append(j)
    assert len(A) == 5 and Z(g.minors(A, 3, 4)).rank() == 10
    state = g.algebra(g.minors(A, 4, 4), 4)
    for p in u.sp.primerange(3, 1000):
        poly = P([int(a % p) for a in state["polynomial"]], p)
        if poly.degree() == 10 and [f.degree() for f, n in poly.factor()[1]] == [10]:
            break
    else:
        raise AssertionError()
    U, V, T = [M([w[k : k + 4] for w in A]) for k in [0, 4, 8]]
    if square_slots(i)[0] == "11":
        U, V, T = V, T, U - V
    assert T.rank() == 4
    Y = (T.transpose() * T).inv() * T.transpose()
    L = M([[int(a == b) for a in range(5)] for b in range(5)]) - T * Y
    assert not (L * T).rank() and L.rank() == 1
    l = M([next(r for r in L.tolist() if any(r))])
    rows = [g.primitive(r.entries()) for r in (l * U, l * U * Y * U)]
    test = u.first_minor(rows + [g.primitive(trim(h))])
    z = [0] * 4
    a = [
        g.primitive(v)
        for r, s in zip(U.tolist(), T.tolist())
        for v in (r + s + z, z + r + s)
    ]
    q = u.first_minor(a + [g.primitive(trim(h)) + z + z])
    return dict(basis=I, real=state["real"], prime=p, test=test, binary=q)


def verify(i, first, square, reference):
    c = u.check(i, *first)
    chart, plane = square
    slot = square_slots(i)[0]
    assert i == reference["index"] == chart["index"]
    rec = reference["integral"]
    assert slot == rec["slot"] == plane["slot"] == chart["slots"][0]["slot"]
    assert rec["scalar_sha256"] == chart["slots"][0]["digest"]
    assert rec["plane_sha256"] == plane["digest"]
    assert rec["channels"] == plane["euler"]["channels"]
    return dict(
        index=i,
        first=c,
        square=dict(chart=chart, plane=plane),
        rank=syzygy(i, rec["channels"]),
    )


def run(root):
    proof = json.loads((m.base.BULK / "z5_end_square.json").read_bytes())["records"]
    bank = m.base.calibrate()
    for i, r in zip(SLOTS, proof, strict=True):
        f = root / f"htf{i}"
        q = root / f"htfsq{i}"
        first = m.verify_scalar(f, i, SLOTS[i]), [
            m.verify_one(f, j, bank) for j in SLOTS[i]
        ]
        square = d.verify_scalar(q, i), m.verify_one(q, square_slots(i)[0], bank)
        yield verify(i, first, square, r)


if __name__ == "__main__":
    print(json.dumps(list(run(Path(sys.argv[1]))), indent=1))
