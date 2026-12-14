"""Second-moment inverse chart and Euler checks after a first-tensor verification."""

from importlib import import_module
import sys, json

r = import_module("2026-12-14-z5-reflection")
z = import_module("2026-12-13-z5-extension")
m = r.m
g, u = z.e.g, z.e.u
from flint import fmpq_mat as M, fmpz_mat as Z, nmod_poly as P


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
    if (a := m.base.DATA[i]["edges"][15][0]) == 8:
        U, V, T = V, T, U - V
    elif a == 9:
        U, V, T = U, T, V - T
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


def test(i, root):
    h = root / f"htfsq{i}"
    k = "11" if m.base.DATA[i]["edges"][15][0] == 8 else "00"
    if "--reuse" in sys.argv:
        chart, values = z.reuse(h, [k])
        plane = values[0]
    else:
        old, slots, selected = m.inverse, r.SLOTS[i], z.e.d.selected
        try:
            r.SLOTS[i] = [k]
            z.e.d.selected = lambda j: [k]
            m.inverse = lambda j, t, v: z.e.d.inverse(j, t)
            chart = r.verify_scalar(h, i)
            plane = r.one(h, k, m.base.calibrate(), m.routes[i]["core"])
        finally:
            m.inverse, r.SLOTS[i], z.e.d.selected = old, slots, selected
    ref = json.loads((m.base.BULK / f"unit_{i}.json").read_bytes())
    rec = ref["integral"]
    assert ref["forest"]["index"] == chart["index"] == i
    assert rec["slot"] == chart["slots"][0]["slot"] == plane["slot"] == k
    assert rec["scalar_sha256"] == chart["slots"][0]["digest"]
    assert rec["plane_sha256"] == plane["digest"]
    assert rec["channels"] == plane["euler"]["channels"]
    return dict(chart=chart, plane=plane, rank=syzygy(i, rec["channels"]))


if __name__ == "__main__":
    print(json.dumps(test(int(sys.argv[2]), z.Archive(sys.argv[1])), indent=1))
