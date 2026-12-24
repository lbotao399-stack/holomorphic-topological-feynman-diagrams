"""Word checks on the independent fifth input, with the high term retained."""

from collections import Counter


def clean(words):
    terms = Counter()
    for w, n in words.items():
        # B and p annihilate a high input. h b is the shifted bracket
        # on the pure bracket, and G/g both have zero subsequent B.
        if any(v in w for v in ("Bg", "BG", "BX", "Bx", "pX", "px", "hb")):
            continue
        terms[w] += n
    return {k: n for k, n in terms.items() if n}


def total(*args):
    terms = Counter()
    for expr in args:
        terms.update(expr)
    return clean(terms)


def left(prefix, expr, sign=1):
    return {prefix + w: sign * n for w, n in expr.items()}


def graded(words, rules, odd):
    out = Counter()
    for word, coeff in words.items():
        for i, key in enumerate(word):
            for replacement, count in rules.get(key, {}).items():
                out[word[:i] + replacement + word[i + 1:]] += coeff * count
            if key in odd:
                coeff = -coeff
    return clean(out)


def contact():
    # l,k,u are even projections on the old tuple, X is odd.
    # T is d(theta), W the commutator of the shifted tree a.
    # p, s, t and b denote the second pure, first spin, first pure
    # contacts and the bracket. h is the shifted bracket.
    odd = set("XBgGtpshbacy")
    rules = {
        "l": {"Bk": -1}, "k": {"gu": -1, "X": 1}, "X": {"xu": 1},
        "g": {"x": 1}, "t": {"Bb": -1}, "p": {"tB": -1, "Bs": -1},
        "s": {"bB": -1, "Gh": -1}, "a": {"W": 1},
        "c": {"j": -1, "By": -1, "pg": -1},
        "j": {"Bsg": 1, "BT": 1}, "y": {"T": 1},
    }
    d = lambda expr: graded(expr, rules, odd)
    for letter in "lkuX":
        assert d(d({letter: 1})) == {}
    p = {"tl": 1, "pk": 1, "cu": 1}
    e = {"bl": 1, "sk": 1, "yu": 1}
    v = {"hk": 1, "au": 1}
    high = {"X": 1}
    P = total(d(p), left("B", e))
    E = total(d(e), left("G", v), left("s", high))
    V = total(d(v), left("h", high))
    VX = d(high)
    assert P == {"ju": -1}
    assert E == {"sgu": 1, "Gau": 1, "Tu": 1}
    assert V == {"hgu": 1, "Wu": 1}
    assert VX == {"xu": 1}
    print("coupled derivative", P, E, V, VX)
    # J,Z on the paired slot and K,L on the shifted high slot.
    rules.update({
        "J": {"G": 1}, "K": {"s": 1, "Jh": 1},
        "Z": {"BJ": 1}, "L": {"BK": 1, "Zh": 1},
        "Y": total(E, left("J", V), left("K", VX)),
        "R": total(P, {"BY": -1}, left("Z", V, -1), left("L", VX, -1)),
    })
    odd.update("YR")
    p1 = total(p, left("Z", v, -1), left("L", high, -1), {"R": -1})
    e1 = total(e, left("J", v), left("K", high), {"Y": -1})
    assert total(d(p1), left("B", e1)) == {}
    assert d(e1) == {}
    assert d(d({"R": 1})) == {} and d(d({"Y": 1})) == {}
    print("corrected operator square", "passed")


def lowering():
    # The old homotopies J_o,Z_o are O,H. New J,Z are on four
    # spinors alone. The distinct symbols i,f,n,q count site cuts
    # on O,H, and N,M on the transport variation, respectively.
    odd = set("ABamwifnqgG")
    rules = {
        "m": {"l": 1, "Hu": -1, "Bw": -1},
        "w": {"k": 1, "Ou": 1},
        "k": {"gu": -1}, "l": {"Bk": -1},
        "O": {"g": 1}, "H": {"BO": 1},
        "A": {"C": 1},
        "N": {"AO": 1, "Ja": -1, "i": -1, "n": -1},
        "M": {"Za": 1, "AH": -1, "BN": -1, "f": 1, "q": -1},
    }
    d = lambda expr: graded(expr, rules, odd)
    for letter in "mw":
        assert d(d({letter: 1})) == {}
    spin = {"Aw": 1, "Nu": 1}
    pure = {"Am": 1, "Mu": 1}
    a = total(d(spin), {"Ak": 1, "Jau": 1})
    b = total(d(pure), left("B", spin), {"Al": 1, "Zau": -1})
    assert a == {"Cw": 1, "iu": -1, "nu": -1}
    assert b == {"Cm": 1, "ABw": 1, "BAw": 1, "fu": 1, "qu": -1}
    print("nonlowering remainders", a, b)
    # For the ambiguity w=d_g y, m=By+z with C z=0, the pure
    # correction equals B C y modulo d_g of the site cut on y.
    assert d({"AB": 1, "BA": 1}) == {"CB": 1, "BC": -1}
    assert 17 + (5 - 1) + 4 < 26
    print("old primitive ambiguity", "zero in the point image")


def ranges():
    for family, spin_gain, pure_gain, min_spin, max_spin, degree in (
        ("old J,Z", 5, 9, 17, 20, 22),
        ("new J,Z on lowered input", 9, 13, 21, 24, 26),
        ("comparison N,M", 8, 12, 21, 24, 26),
    ):
        for q in (15, 14, 13):
            t = q + pure_gain - degree
            spin = [q + spin_gain - i for i in range(t + 2)]
            assert all(min_spin <= g <= max_spin for g in spin)
            assert -1 <= t <= 2
            print(family, q, "spin", spin, "pure", t)
    for n, q in ((12, 23), (11, 19), (10, 15)):
        gain = 13 - n
        assert gain >= 1 and q > 4
        print("input", n, q, "minimum base weight", 10 * gain)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions")
    contact()
    lowering()
    ranges()
