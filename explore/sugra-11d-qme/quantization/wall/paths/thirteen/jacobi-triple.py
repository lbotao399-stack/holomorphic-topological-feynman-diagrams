"""Gauge degrees and graded signs for the coupled ordered Jacobi comparison."""

from collections import Counter
from itertools import product


def cohomology():
    def profiles(q):
        for x, b, c, r in product(range(6), range(11), range(2), range(q // 4 + 1)):
            rem = q - x - 3 * b - 5 * c - 4 * r
            if rem >= 0 and rem % 2 == 0:
                yield x, b, c, rem // 2, r

    for q in range(20, 25):
        high = [
            (2 * (s + r) + x + b + c + l, x, b, c, s, r, l)
            for x, b, c, s, r in profiles(q + 1)
            for l in range(x + b + c - 6)
            if (x + b + c - l) % 2
        ]
        normal = [
            (b, c, s, r)
            for x, b, c, s, r in profiles(q)
            if x == 0 and (b + c) % 2 and 2 * (s + r) + b + c >= 21
        ]
        at = [v for v in high if v[0] == 21]
        assert max(high)[0] <= 21 and all(b + c > 0 for _, x, b, c, s, r, l in at)
        assert normal == ([(1, 0, 10, 0)] if q == 23 else [])
        print(q, "max high", max(high)[0], "at 21", at, "normal", normal)
    for pos in (21, 17):
        assert all(pos - 2 * i > 0 and (pos - 2 * i) % 2 for i in range(pos // 2 + 1))
    tests = []
    for q in (19, 18, 17):
        horizon = q - 16
        gauge = list(range(q + 5, q + 4 - horizon, -1))
        obstruction = q + 9 - 26
        assert all(20 <= v <= 24 for v in gauge)
        assert 0 <= obstruction <= 2 and obstruction + 1 == horizon
        tests.append(("J,Z", q, gauge, obstruction))
    for q in (15, 14):
        horizon = q - 13
        gauge = list(range(q + 8, q + 7 - horizon, -1))
        obstruction = q + 12 - 26
        assert all(20 <= v <= 24 for v in gauge)
        assert 0 <= obstruction <= 2 and obstruction + 1 == horizon
        tests.append(("Y,R", q, gauge, obstruction))
    for test in tests:
        print(*test)


# c, t denote the ordered C and Theta, p the second pure derivative,
# s the first spin derivative, u and v the first pure derivative and
# ordinary beta. g is the paired G, h the shifted beta and b the hexagon.
# f is the full finite-residue contraction, x its high discrepancy.
# a denotes the shifted tree and w its commutator with the differential.
odd = set("ctpsuvghbfayr")
rules = {
    "b": {},
    "g": {},
    "h": {},
    "f": {"x": 1},
    "a": {"w": 1},
    "p": {"bs": -1, "ub": -1},
    "s": {"gh": -1, "vb": -1},
    "c": {"j": -1, "bt": -1, "pf": -1},
    "t": {"T": 1},
    "j": {"bsf": 1, "bT": 1},
}
# The Leibniz rules s and p are used on full spinor inputs only.
# The terms containing 'ub' and 'vb' vanish on the two tested inputs.
zero = ("bg", "bf", "bx", "px", "bsx")


def clean(terms):
    return {
        w: n
        for w, n in terms.items()
        if n and not any(pat in w for pat in zero)
    }


def d(terms):
    out = Counter()
    for w, n in terms.items():
        for i, key in enumerate(w):
            for replacement, coeff in rules.get(key, {}).items():
                out[w[:i] + replacement + w[i + 1 :]] += coeff * n
            if key in odd:
                n = -n
    return clean(out)


def add(*args):
    out = Counter()
    for expr in args:
        out.update(expr)
    return clean(out)


def left(prefix, expr, sign=1):
    return {prefix + key: val * sign for key, val in expr.items()}


def check():
    for letter in "fgbhacjt":
        assert d(d({letter: 1})) == {}, letter
    for letter in "ps":
        for spin in "fx":
            assert d(d({letter + spin: 1})) == {}
    assert add(d({"sx": 1}), {"ghx": 1}) == {}
    assert add(d({"hx": 1})) == {}
    p = {"pf": 1}
    e = {"sf": 1, "ga": 1}
    z = {"hf": 1, "w": 1}
    x = {"x": 1}
    for move in (False, True):
        if move:
            p = add(p, d({"c": 1}), {"bt": 1})
            e = add(e, d({"t": 1}))
            assert p == {"j": -1}
        assert add(d(p), left("b", e)) == {}
        assert add(d(e), left("g", z), left("s", x)) == {}
        assert add(d(z), left("h", x)) == {}
        assert d(x) == {}
        print("coupled map", p, e, z, x)

    # V denotes the combined final entry. k is its odd contact.
    odd.add("k")
    zeroes = {"P": {"bE": -1}, "E": {"kV": -1}, "V": {}}
    rules.update(zeroes)
    rules.update({"J": {"k": 1}, "Z": {"bJ": 1}, "y": {"E": 1, "JV": 1}})
    zero_before = clean({"bk": 1})
    assert zero_before == {"bk": 1}
    assert d(d({"y": 1})) == {}
    rules["r"] = {"P": 1, "by": -1, "ZV": -1}
    assert d(d({"r": 1})) == {}
    print("closed corrected projection", rules["r"])
    # For an adjusted input u in rows five and six, D u = -a.
    # r and y are odd, and the zero-vector part of r vanishes at q=14.
    print("source signs at six", "E+JV=dY-Ya", "P-BY-ZV=dR-Ra")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    cohomology()
    check()
