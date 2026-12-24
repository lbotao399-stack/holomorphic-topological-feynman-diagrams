"""The forcing in the coupled wall source without its fifth solution."""

from collections import Counter


def d(words, rules, odd):
    result = Counter()
    for w, n in words.items():
        for i, letter in enumerate(w):
            for sub, a in rules.get(letter, {}).items():
                result[w[:i] + sub + w[i+1:]] += n * a
            if letter in odd:
                n = -n
    return clean(result)


def clean(words):
    return {w: n for w, n in words.items() if n and not any(
            excluded in w for excluded in ("BG", "Bg", "Bh", "Bx"))}


def add(*words):
    terms = Counter()
    for expr in words:
        terms.update(expr)
    return clean(terms)


def pref(prefix, expr, sign=1):
    return {prefix + w: sign * n for w, n in expr.items()}


def source():
    # Work in the old ambient quotient. S and p are the spinor and
    # pure earlier sources, a the adjusted shifted source. D is the old
    # paired residual, U and E the spinor primitive and old residual.
    odd = set("BG")
    rules = {
        "S": {"Ga": -1}, "p": {"BS": -1},
        "J": {"G": 1}, "Z": {"BJ": 1},
        "b": {"S": -1, "Ja": -1},
        "c": {"p": -1, "Za": 1, "Bb": -1},
        "u": {"a": -1, "D": 1},
        "k": {"S": -1, "Gu": -1, "E": 1},
        "l": {"p": -1, "Bk": -1, "P": 1},
        "P": {"BE": -1}, "E": {"GD": -1},
        "U": {"E": 1, "JD": 1},
        "w": {"k": 1, "Ju": 1, "b": -1, "U": -1},
        "m": {"l": 1, "Zu": -1, "Bw": -1, "c": -1, "L": -1},
        "L": {"P": 1, "BU": -1, "ZD": -1},
    }
    for key, image in rules.items():
        assert d(image, rules, odd) == {}, key
    print("old source square", len(rules), "rows")
    # All grades of the old spinor source, including its high error.
    # g is the all-grade G. Below seven there is no old D or E.
    high_rules = {"g": {"x": 1}, "u": {"a": -1}, "S": {"s": 1}}
    high = {"gu": 1, "S": 1}
    delta = add(pref("", d(high, high_rules, set("g")), -1), {"xu": 1})
    assert delta == {"s": -1, "ga": -1}
    print("full fourth slot", delta)
    # A,M,N act on the old m,u,w entries of the residual.
    p = add({"Ac": 1, "AL": 1}, pref("M", rules["u"]), {"MD": -1})
    e = add({"Ab": 1, "AU": 1}, pref("N", rules["u"]))
    assert add(p, {"AL": -1}) == {"Ac": 1, "Ma": -1}
    assert add(e, {"AU": -1, "ND": -1}) == {"Ab": 1, "Na": -1}
    print("old lowered remainder", add(p, {"AL": -1}),
          add(e, {"AU": -1, "ND": -1}))


def indices():
    for h in range(6, 9):
        q = 21 - h
        assert 13 <= q <= 15
        assert q + 9 - 22 == 8 - h
        assert q + 5 - (9 - h) == 17
        print("old a", h, "q", q, "sites", 8 - h)
    for h in range(4, 7):
        assert 17 <= 24 - h <= 20
        print("old w", h, "spin", 24 - h, "pure", 28 - h)
    for h in range(7):
        assert 28 - h >= 22 and ((28 - h == 22) == (h == 6))
    lifted = tuple(degree - 5 for degree in (28, 24, 20, 25, 23, 27))
    residual = tuple(q + 1 for q in lifted)
    assert lifted == (23, 19, 15, 20, 18, 22)
    assert residual[-2:] == (19, 23)
    print("fifth inverse", residual, "->", lifted)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions")
    source()
    indices()
