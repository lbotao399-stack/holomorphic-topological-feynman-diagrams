"""Reflected three-link tests using angular Taylor series at fixed product."""

from importlib import import_module
from math import prod
from itertools import combinations
from hashlib import sha256
import json, sys, re

u = import_module("2026-12-13-z5-nonincident")
m = u.m
SLOTS = {}
Q = m.Q
SLOTS[196] = [12, 13, 14, 30, 31, 32, 33, 34, 35, 36, 37, 38, 45, 46]
SLOTS[109] = [18, 19, 20, 33, 34, 35, 36, 37, 38, 42, 43, 44, 45, 46]
SLOTS[154] = [21, 22, 23, 36, 37, 38, 39, 40, 41, 42, 43, 44, 46, 47]
m.routes.update(
    {
        d["index"]: d["route"]
        for d in json.load(open(m.base.BULK / "path_bare.json"))["rows"]
    }
)
SLOTS[152] = [21, 22, 23, 36, 37, 38, 39, 40, 41, 42, 43, 44, 46, 47]
SLOTS[81] = [18, 19, 20, 21, 22, 23, 36, 37, 38, 42, 43, 44, 45, 46]
Path = import_module("2026-12-13-z5-extension").Archive


class Stream:
    def __init__(self, path, n):
        self.path = path
        self.n = n

    def __iter__(self):
        line = self.path.read_bytes()
        n = 0
        for match in re.finditer(rb"\[\[([1-8](?:,[1-8]){9,10})\],(-?\d+)\]", line):
            n += 1
            yield bytes(x - 48 for x in match[1][::2]), int(match[2])
        assert n == self.n


def readrec(folder, s, T):
    path = folder / f"{s}.scalar.json"
    left, b = path.read_bytes().split(b'"terms":[')
    b, right = b.rsplit(b'],"denominator":')
    rec = json.loads(left + b'"terms":[],"denominator":' + right)
    assert rec["q"] == 9 and list(map(tuple, rec["core_edges"])) == T
    head = json.dumps(rec, sort_keys=True, separators=(",", ":")).encode()
    left, right = head.split(b'"terms":[]')
    digest = sha256(left + b'"terms":[' + b + b"]" + right).hexdigest()
    meta = json.loads((folder / f"{s}.meta.json").read_bytes())
    assert meta["scalar_sha256"] == digest
    rec["terms"] = Stream(path, meta["scalar_terms"])
    return rec, digest


def verify_scalar(folder, index):
    route = m.routes[index]
    T = m.path.CORES[route["core"]]
    nv = len({x for e in T for x in e})
    charts = [
        m.inverse(index, times[: len(T)], SLOTS[index]) for times in m.path.POINTS
    ]

    def compare(times, rec):
        R = [None] * len(T)
        for j, k in enumerate(route["target_slot"]):
            R[k] = times[j]
        inc = m.Matrix(m.base.incidence(T, list(range(nv))))
        scaled = m.Matrix([[v / Q(r) for v in row] for row, r in zip(inc.tolist(), R)])
        U = (inc.transpose() * scaled).det() * prod(R)
        top = sum(c * prod(t**i for t, i in zip(R, a)) for a, c in rec["terms"])
        return Q(top, rec["denominator"]) / U**9

    tests = []
    for n in range(3, nv):
        for S in combinations(range(nv), n):
            edges = [i for i, (a, b) in enumerate(T) if a in S and b in S]
            if len(edges) >= n and m.nx.is_connected(m.nx.Graph(T).subgraph(S)):
                tests.append((edges, 9 * (len(edges) - n + 1)))
    out = []
    for s in SLOTS[index]:
        rec, digest = readrec(folder, s, T)
        margin = min(
            sum(a[i] for i in edges) - bound
            for a, _ in rec["terms"]
            for edges, bound in tests
        )
        assert margin > 0
        vals = [compare(t, rec) for t in m.path.POINTS]
        assert vals == [v[s] for v, n in charts]
        out.append(
            dict(
                slot=s,
                charts=list(map(str, vals)),
                minimum=margin,
                terms=rec["terms"].n,
                digest=digest,
            )
        )
        del rec

    return dict(
        index=index, solves=sum(c for v, c in charts), cuts=len(tests), slots=out
    )


from flint import fmpq_series as Series
from collections import Counter
from functools import cache
from math import factorial, comb

check = m.base.check


@cache
def radial(q, x, y, L, V, F, G, K):
    """Differentiate the Gegenbauer sum at fixed product, on the raw two paths."""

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


def angular(q, rec, plane, setting):
    x, y, L, V, F, G, K, g, k = map(Q, setting)
    first = radial(q, x, y, L, V, F, G, K)
    second = radial(q, 1 - x, 1 - y, V, L, -F, g, k)
    v = Q(0)
    order = (6, 4, 5, 1, 0, 3, 9, 7, 8, 10, 2)
    for a, c in rec["terms"]:
        b = [q - a[j] for j in order]
        gamma = prod(
            factorial(q - 1 - h if j in (0, 1, 2, 5, 6, 7) else h - 1)
            for j, h in enumerate(b)
        )
        v += c * gamma * first(*b[:5]) * second(*b[5:10]) / (x * y) ** b[10]
    v *= Q((-((x - y) ** 2)) ** (q - 1), factorial(2 * q - 2) * rec["denominator"])
    letters = dict(G=G, K=K, g=g, k=k)
    actual = sum(
        Q(c)
        * x**i
        * (x - 1) ** j
        * y**a
        * (y - 1) ** d
        / (x - y) ** r
        * F**n
        * L**s
        * V**t
        * prod(letters[l] for l in f)
        for i, j, a, d, r, n, s, t, f, c in plane
    )
    check(v == actual, (q, setting, v, actual))
    return str(actual)


def one(f, slot, bank, core):
    row = json.loads((f / f"{slot}.done.json").read_bytes())
    plane = json.loads((f / f"{slot}.plane.json").read_bytes())
    rec, digest = readrec(f, slot, m.path.CORES[core])
    assert (
        m.digest(sorted(plane)) == row["plane_sha256"]
        and digest == row["scalar_sha256"]
        and len(plane) == row["plane_rows"]
    )

    def evaluate(p):
        if core == "V7_0":
            return angular(9, rec, plane, p)
        if core == "Z5":
            return m.angular(rec, plane, p)
        assert core == "V7_2"
        return u.high.angular(
            9,
            dict(
                terms=((list(a) + [8], c) for a, c in rec["terms"]),
                denominator=rec["denominator"],
            ),
            plane,
            p,
        )

    values = [evaluate(p) for p in m.path.SETTINGS]
    del rec
    answer = m.path.euler(bank, plane, dict(index=slot, channels=row["channels"]))
    return dict(
        slot=slot,
        rows=len(plane),
        digest=row["plane_sha256"],
        angular=values,
        euler=answer,
    )


def run(root, indices):
    bank = None if "--reuse" in sys.argv else m.base.calibrate()
    for i in indices:
        f = root / f"htf{i}"
        if bank is None:
            chart, parts = import_module("2026-12-13-z5-extension").reuse(f, SLOTS[i])
        else:
            chart = verify_scalar(f, i)
            parts = [one(f, s, bank, m.routes[i]["core"]) for s in SLOTS[i]]
        yield u.assemble(i, chart, parts, slots=SLOTS)
        radial.cache_clear()


if __name__ == "__main__":
    indices = [int(x) for x in sys.argv[2:] if x.isdigit()] or [81, 196]
    print(json.dumps(list(run(Path(sys.argv[1]), indices)), sort_keys=True, indent=1))
