"""Original-chart checks for the three side subdivisions."""

from importlib import import_module
from collections import Counter
from functools import cache
from itertools import combinations
from math import prod, comb, factorial
from pathlib import Path
import gzip, json, sys

q = import_module("2026-12-13-z5-nonincident")
Q, Matrix, path, m, base, g, high = q.Q, q.Matrix, q.path, q.m, q.base, q.g, q.high
Series, check = high.Series, high.check
slots = {
    185: (15, 16, 17, 21, 22, 23, 30, 31, 32, 42, 43, 44, 45, 46),
    170: (18, 19, 20, 33, 34, 35, 36, 37, 38, 42, 43, 44, 46, 47),
    84: (18, 19, 20, 21, 22, 23, 36, 37, 38, 39, 40, 41, 45, 46),
}
q.routes.update(
    {
        r["index"]: r["route"]
        for r in json.loads((base.BULK / "path_bare.json").read_bytes())["rows"]
        if r["index"] in slots
    }
)
m.routes.update(q.routes)


def verify_scalar(folder, index):
    return q.verify_scalar(folder, index, slots)


# The fixed-product Mellin calculation in current195, with independently
# reflected settings for the second path on the V7_0 terminal.
def ladder(q, setting):
    """Differentiate the Gegenbauer sum at fixed product, on the raw two paths."""
    x, y, L, V, F, G, K, _, _ = map(Q, setting)
    u = Series([0, 1], prec=q - 1)
    root = (x - y) * (((x + y + u) ** 2 - 4 * x * y) / (x - y) ** 2).sqrt()
    z, b = (x + y + u + root) / 2, (x + y + u - root) / 2
    constants = [None, -V, (F - L * V) / 2]
    constants.extend([(G + L * constants[-1]) / 2])
    constants.extend([(K + 3 * L * constants[3] - L**2 * constants[2] / 2) / 6, Q(19)])

    def polylogs(z, hol):
        seq = [z / (1 - z)]
        for j in range(1, 6):
            seq.append(
                (seq[-1] * z.derivative() / z).integral() + (constants[j] if hol else 0)
            )
        return seq

    left, right = polylogs(z, True), polylogs(b, False)

    @cache
    def shifted(h, n):
        def one(z, sequence):
            mul = z**h if h >= 0 else 1 / z ** (-h)
            return mul * (sequence[n - 1] + h * sequence[n])

        val = (one(z, left) - one(b, right)) / root
        check(val.prec == q - 1, "Taylor order")
        return val[q - 2] * factorial(q - 2)

    @cache
    def path_value(a, b, c, d, e):
        # The three intervals are read starting at the moving endpoint.
        poles = []
        last = 0
        for exponent, other in ((c, e), (b, d), (a, 0)):
            poles.extend(range(last + exponent - (q - 1), last + 1))
            last += exponent + other - q
        check(max(poles) - min(poles) < q - 1, "Mellin strip")
        terms = {}
        for n, k in Counter(poles).items():
            laurent = Series([1], prec=3)
            for v in poles:
                if v != n:
                    laurent /= Series([n - v, 1], prec=3)
            for j in range(k):
                if laurent[j]:
                    terms[n, k - j] = laurent[j]
        ans = Q(0)
        for (p, i), cp in terms.items():
            for (r, j), cr in terms.items():
                for h in range(i):
                    n = i + j - 1 - h
                    ans += (
                        cp
                        * cr
                        * (-1) ** (len(poles) + j)
                        * (x * y) ** (-p)
                        * (-L) ** h
                        * comb(n - 1, j - 1)
                        * shifted(p - r, n)
                        / factorial(h)
                    )
        return ans

    return path_value


def verify_one(folder, slot, bank):
    def get(k):
        return json.loads((folder / f"{slot}.{k}.json").read_bytes())

    rec = get("scalar")
    if rec["target"] == "V7_2":
        del rec
        return q.verify_one(folder, slot, bank)
    assert rec["target"] == "V7_0"
    d, plane = get("done"), get("plane")
    assert (
        m.digest(sorted(plane)) == d["plane_sha256"]
        and m.digest(rec) == d["scalar_sha256"]
    )
    assert len(plane) == d["plane_rows"] and not d["diagonal_terms"]
    order, flip = path.LAYOUT["V7_0"]
    assert flip
    values = []
    for setting in path.SETTINGS:
        x, y, L, V, F, G, K, r, t = map(Q, setting)
        first = ladder(9, setting)
        other = ladder(9, (1 - x, 1 - y, V, L, -F, r, t, 0, 0))
        val = 0
        for a, c in rec["terms"]:
            p = [9 - a[k] for k in order]
            gamma = prod(
                factorial(8 - h if j in (0, 1, 2, 5, 6, 7) else h - 1)
                for j, h in enumerate(p)
            )
            val += c * gamma * first(*p[:5]) * other(*p[5:10]) / (x * y) ** p[10]
        val *= Q((x - y) ** 16, factorial(16) * rec["denominator"])
        letters = dict(G=G, K=K, g=r, k=t)
        actual = sum(
            Q(c)
            * x**i
            * (x - 1) ** j
            * y**a
            * (y - 1) ** b
            / (x - y) ** u
            * F**n
            * L**s
            * V**h
            * prod(letters[l] for l in f)
            for i, j, a, b, u, n, s, h, f, c in plane
        )
        assert val == actual
        values.append(str(val))
    answer = path.euler(bank, plane, dict(index=slot, channels=d["channels"]))
    return dict(
        slot=slot,
        rows=len(plane),
        digest=d["plane_sha256"],
        angular=values,
        euler=answer,
    )


def assemble(i, chart, parts):
    return q.assemble(i, chart, parts, slots)


class Archive:
    """Read individual checkpoints either as saved JSON or gzip JSON."""

    def __init__(self, p):
        self.p = p

    def __truediv__(self, name):
        return Archive(self.p / name)

    def read_bytes(self):
        if self.p.is_file():
            return self.p.read_bytes()
        with gzip.open(str(self.p) + ".gz", "rb") as fp:
            return fp.read()


def replay(root, i, cache):
    folder = Archive(root / f"htf{i}")
    if cache:

        def saved(name):
            return json.loads((cache / (name + ".json")).read_bytes())

        for j in slots[i]:
            d = json.loads((folder / f"{j}.done.json").read_bytes())
            assert d == next(r for r in g.load(i)["integrals"] if r["slot"] == j)
            scalar = json.loads((folder / f"{j}.scalar.json").read_bytes())
            assert m.digest(scalar) == d["scalar_sha256"]
            del scalar
            plane = json.loads((folder / f"{j}.plane.json").read_bytes())
            assert m.digest(sorted(plane)) == d["plane_sha256"]
        return assemble(i, saved(str(i)), [saved(f"{i}-{j}") for j in slots[i]])
    bank = base.calibrate()
    return assemble(
        i, verify_scalar(folder, i), [verify_one(folder, j, bank) for j in slots[i]]
    )


if __name__ == "__main__":
    from argparse import ArgumentParser

    p = ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument(
        "--cached",
        type=Path,
        help="Rebind existing chart and Euler results to every archived input and tensor.",
    )
    args = p.parse_args()
    print(json.dumps([replay(args.root, i, args.cached) for i in slots], indent=1))
