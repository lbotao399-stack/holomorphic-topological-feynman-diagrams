"""Direct exterior products in the original charge variables on five labels."""

from collections import Counter
from itertools import combinations, product
from importlib import import_module
from math import gcd, lcm, isqrt
import json
from flint import fmpq as Q, fmpz_mat as Z, nmod_poly as N

w = import_module("2026-12-13-w5-support")
labels = {3, 4, 7, 14, 15}


def primitive(v):
    den = lcm(*(int(z.q) for z in v))
    r = [int(z * den) for z in v]
    g = gcd(*r)
    assert g
    return [a // g for a in r]


def rows(data, S, m):
    # Homogeneous degree m forms, dehomogenized at last charge one.
    vec = {}
    for j in S:
        t = primitive([Q(s) for v in data["all_currents"][j] for s in v[:m]])
        vec[j] = [t[k * m : (k + 1) * m] for k in range(3)]
    for K in combinations(S, m):
        d = Counter()
        for z in product(range(3), repeat=m):
            d[z.count(0), z.count(1)] += int(Z([vec[j][a] for j, a in zip(K, z)]).det())
        r = [d[i, j] for j in range(m + 1) for i in range(m + 1 - j)]
        g = gcd(*r)
        assert g
        yield [a // g for a in r]


def no_root(R, p, m):
    assert 2 <= p and all(p % k for k in range(2, isqrt(p) + 1))

    def line(y, z):
        for v in R:
            f = [0] * (m + 1)
            for (i, j), u in zip(
                ((i, j) for j in range(m + 1) for i in range(m + 1 - j)), v
            ):
                f[i] += u * y**j * z ** (m - i - j)
            yield N([u % p for u in f], p)

    for y, z in [(y, 1) for y in range(p)] + [(1, 0)]:
        # Common roots on this affine line over the prime field.
        x = N([0, 1], p)
        g = x**p - x
        for f in line(y, z):
            g = g.gcd(f)
            if not g.degree():
                break
        assert not g.degree()
    assert any(v[m] % p for v in R)
    return p * p + p + 1


def run():
    charts, _, _ = w.inputs()
    levels = {i: d + 1 for i, d, _, _ in charts}
    proof = w.w.read(w.FIRST / "five_spokes.json")["records"]
    raw = {
        g["index"]: g
        for name in ("wheels", "wheel_r25", "wheel_r35", "prior")
        for g in w.w.read(w.FIRST / (name + ".json"))
    }
    tests = Counter()
    count = 0
    trace = []
    for i, _, _, P in proof:
        m = levels.pop(i)
        S = P["subset"]
        assert set(S) <= labels and len(S) == len(set(S))
        R = list(rows(raw[i], S, m))
        p = P.get("prime")
        if p is None:
            assert len(S) == m + 2 and Z(R).det()
            tests["span"] += 1
        else:
            assert len(S) == m + 1
            count += no_root(R, p, m)
            tests["local"] += 1
        trace.append([i, p, R])
    assert not levels
    return dict(tests=tests, projective=count, digest=w.w.digest(trace))


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
