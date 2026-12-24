"""Ambient skew degrees and signs for the seventh-row tree."""

from collections import Counter
from itertools import product


def check_degrees():
    def symbols(q):
        for x, b, c, r in product(range(6), range(11), range(2), range(q // 4 + 1)):
            left = q - x - 3 * b - 5 * c - 4 * r
            if left >= 0 and not left % 2:
                yield x, b, c, left // 2, r

    for q in range(20, 24):
        high = [
            2 * (s + r) + x + b + c + l
            for x, b, c, s, r in symbols(q + 1)
            for l in range(x + b + c - 6)
            if (x + b + c - l) % 2
        ]
        normal = [
            (b, c, s, r)
            for x, b, c, s, r in symbols(q)
            if x == 0 and (b + c) % 2 and 2 * (s + r) + b + c >= 21
        ]
        assert max(high) < 21
        assert normal == ([(1, 0, 10, 0)] if q == 23 else [])
        print(
            "gauge", q, "discarded maximum", max(high), "remaining at level 21", normal
        )


# Odd operators A (also on paired sections), B, G. J, Z are the
# initial even homotopies, j,z the new ones. n is the comparison.
# x denotes transport, b and g denote one-site contacts.
# (r,e,c) is the row at five, (P,V,D) the row at six.
rules = {
    "b": {"xB": -1, "Bx": -1},
    "g": {"xG": -1, "Gx": -1},
    "i": {"g": 1, "xj": -1, "jx": 1},
    "r": {"Be": -1},
    "e": {"Gc": -1},
    "t": {"e": 1, "jc": 1},
    "J": {"G": 1},
    "j": {"G": 1},
    "Z": {"BJ": 1},
    "z": {"Bj": 1},
    "n": {"AJ": 1, "jA": -1},
    "p": {"Bv": -1},
    "v": {"Gm": -1},
    "P": {"BV": -1, "Ap": -1, "be": -1, "xr": -1},
    "V": {"GD": -1, "Av": -1, "gc": -1, "xe": -1},
    "D": {"Am": -1, "xc": -1},
    "u": {"v": 1, "Jm": 1},
    "U": {"V": 1, "Au": -1, "jD": 1, "nm": -1, "ic": 1, "xt": -1},
}


def normalize(terms):
    result = Counter()
    for word, scale in terms.items():
        while "BA" in word or "GA" in word:
            for s in ("B", "G"):
                if s + "A" in word:
                    word = word.replace(s + "A", "A" + s, 1)
                    scale = -scale
        if "bG" in word:
            word = word.replace("bG", "Bg")
            scale = -scale
        if "BG" not in word:
            result[word] += scale
    return {w: i for w, i in result.items() if i}


def differential(terms):
    result = Counter()
    for w, s in terms.items():
        for i, a in enumerate(w):
            for v, k in rules.get(a, {}).items():
                result[w[:i] + v + w[i + 1 :]] += s * k
            if a in "ABGbgx":
                s = -s
    return normalize(result)


def main():
    check_degrees()
    for a, terms in rules.items():
        assert not differential(terms), a
    print("square", len(rules), "operators and entries")
    assert not differential({"zA": 1, "AZ": -1, "Bn": -1})
    assert not differential({"BjD": 1, "zAm": -1, "zxc": -1})
    print("operator signs", "zA-AZ-Bn", "BjD-zAm-zxc")
    # Gauge boundaries from pure degree 25 have zero projection.
    boundary = differential({"P": 1, "BU": -1, "bt": -1})
    assert boundary == {
        "xr": -1,
        "xBt": 1,
        "Ap": -1,
        "ABu": 1,
        "BjD": 1,
        "Bnm": -1,
        "Bic": 1,
        "bjc": 1,
    }
    # Substitute BjD=zAm+zxc and Bic+bjc=xzc-zxc.
    terms = Counter(boundary)
    terms.update({"BjD": -1, "zAm": 1, "zxc": 1})
    terms.update({"Bic": -1, "bjc": -1, "xzc": 1, "zxc": -1})
    terms.update({"zAm": -1, "AZm": 1, "Bnm": 1})
    assert normalize(terms) == {
        "xr": -1,
        "xBt": 1,
        "xzc": 1,
        "Ap": -1,
        "ABu": 1,
        "AZm": 1,
    }
    print("projected boundary at six", boundary)
    print("minus transport at five minus tree at seven", normalize(terms))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
