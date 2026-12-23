"""Profiles and low positive-field fibre tests on the conic."""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, combinations, product
from pathlib import Path
from runpy import run_path

profiles = run_path(str(Path(__file__).with_name("one-depth.py")))["profiles"]


def fields(kind):
    # tuples (cost, p, k, type)
    for p, k in product(range(4), range(9)):
        c = 3 * p + k - 1
        if 1 <= c <= 7 and (kind in ("cusp", "tangent") or k == 0):
            yield (c, p, k, "Z")
        if kind in ("transverse", "tangent") and 1 <= c + 1 <= 7:
            yield (c + 1, p, k, "Y")


@cache
def choices(kind, q):
    return [ts for ts in combinations(fields(kind), q) if sum(t[0] for t in ts) <= 7]


def fits(cs, slots):
    return not (Counter(t[0] for t in slots) - Counter(cs))


counts = Counter()
for k, cs, f, b, sigma in profiles():
    if k < 3 or not 2 <= sigma <= 4:
        continue
    counts[k] += 1
    cost = sum(cs)
    assert (k == 3 and cost <= 7) or (k == 4 and cost <= 6) or (k == 5 and cost == 5)
    for v in fields("smooth"):
        if v[0] in cs:
            assert cost - v[0] + 2 * (k - 1) < 11
    assert not any(fits(cs, p) for p in choices("smooth", 2))
    for kind in ("transverse", "cusp"):
        assert not any(fits(cs, p) for p in choices(kind, 4))
        for ts in choices(kind, 3):
            if not fits(cs, ts):
                continue
            if kind == "cusp":
                r = [t for t in ts if not t[1] and cs.count(t[0]) == sum(s[0] == t[0] for s in ts)]
                assert r and all(t[2] <= 5 for t in r)
            if kind == "transverse":
                assert any(t[3] == "Y" and t[1] == 0 for t in ts)
                if k == 4:
                    assert cs == (1, 1, 2, 2)
                    assert sorted(ts) == [(1, 0, 1, "Y"), (2, 0, 2, "Y"), (2, 1, 0, "Z")]
                if all(t[3] == "Y" for t in ts):
                    m = sum(t[1] for t in ts)
                    assert k == 3 and 6 <= cost <= 7 and m <= 1
                    assert 2 * cost - 14 - 2 * m > -5
    for p in choices("tangent", 4):
        if fits(cs, p):
            assert cs == (1, 1, 2, 2)
            assert (1, 0, 2, "Z") in p and (1, 0, 1, "Y") in p
    assert not any(fits(cs, p) for p in choices("tangent", 5))
print("additional profiles by slot count", *[counts[k] for k in range(3, 6)])
print("transverse three-current triples")
for ts in choices("transverse", 3):
    c = sum(t[0] for t in ts)
    if c <= 7 and all(t[3] == "Y" for t in ts):
        m = sum(t[1] for t in ts)
        print(sorted((t[1], t[2]) for t in ts), "cost", c, "minimum", 2 * c - 14 - 2 * m)
