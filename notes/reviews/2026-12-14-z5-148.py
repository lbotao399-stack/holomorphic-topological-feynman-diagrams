"""Direct verification of the terminal dipole on 148."""

import json, sys
from importlib import import_module
from flint import nmod_poly

z = import_module("2026-12-13-z5-extension")
m = z.m
i = 148
slots = [21, 22, 23, 30, 31, 32, 36, 37, 38, 42, 43, 44, 46, 47]
z.e.u.SLOTS[i] = slots
z.e.d.selected = lambda i: ["11"]


def certificates(A):
    data = json.loads((m.base.BULK / "current_148.json").read_bytes())
    k = z.e.u.vector(data["bare"])

    def trim(v):
        w = z.e.u.vector(v)
        return [k[0] * w[j] - w[0] * k[j] for j in range(1, 5)]

    r = z.e.g
    matrix = [r.primitive(z for w in data["currents"][j] for z in trim(w)) for j in A]
    P = r.algebra(r.minors(matrix, 4, 4), 4)["polynomial"]
    result = {}
    for p in range(3, 600, 2):
        if not z.e.u.sp.isprime(p):
            continue
        M = nmod_poly([int(v % p) for v in P], p)
        if M.degree() != 10 or M.gcd(M.derivative()).degree() != 0:
            continue
        a = tuple(sorted(f.degree() for f, e in M.factor()[1]))
        if a in ((1, 9), (10,), (2, 3, 5)) and a not in result.values():
            result[p] = a
        if len(result) == 3:
            return result
    raise AssertionError()


def run(root):
    f = root / "htf148"
    g = root / "htfsq148"
    if "--reuse" in sys.argv:
        first = z.reuse(f, slots)
        chart, planes = z.reuse(g, ["11"])
        square = chart, planes[0]
    else:
        bank = m.base.calibrate()
        first = m.verify_scalar(f, i, slots), [m.verify_one(f, j, bank) for j in slots]
        square = z.e.d.verify_scalar(g, i), m.verify_one(g, "11", bank)
    doc = z.finish(i, first, square)
    doc["frobenius"] = certificates(doc["rank"]["basis"])
    return doc


if __name__ == "__main__":
    print(json.dumps(run(z.Archive(sys.argv[1])), indent=1))
