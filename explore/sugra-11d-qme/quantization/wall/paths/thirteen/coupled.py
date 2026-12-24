"""Graded identities of the thirteenth wall system, including its old rows."""

from collections import Counter


def total(*args):
    terms = Counter()
    for arg in args:
        terms.update(arg)
    return {w: n for w, n in terms.items() if n}


def pref(prefix, words, sign=1):
    return {prefix + w: sign * n for w, n in words.items()}


def test_raw():
    # A denotes the seventh lowering tree on a spinor residual.
    # h, v and b are the shifted bracket, ordinary bracket and pure hexagon.
    # G is the odd paired contraction in the quotient, g the all-grade one.
    # The independent old inputs use p,s,P,S for p,s,p',s' of the note.
    # dS denotes d applied to s', W the full first derivative on a pure input.
    # R is the old spin residual through six. At seven only E survives the cut.
    raw = total(
        {"vP": 1},                          # -beta(dL+P1 K)
        {"Wp": 1, "ts": 1, "tgu": 1, "tR": -1, "AE": -1, "Ghk": -1},
        {"GdQ": -1, "dS": 1, "Tu": 1, "ya": 1},
    )
    D = {"dQ": 1, "hk": 1, "mu": 1, "b": 1}
    target = {"tgu": 1, "Gmu": 1, "Tu": 1, "vP": 1, "Wp": 1, "ts": 1,
              "dS": 1, "ya": 1, "Gb": 1, "AE": -1}
    assert total(raw, pref("G", D), {"tR": 1}) == target
    print("spinor", target)
    # k is the full K2, r the old pure bracket beta K0, C its gauge image.
    dk = {"R": 1, "r": -1, "s": -1, "gu": -1}
    du = {"a": -1, "7": 1}
    # Rotation h after r vanishes. w denotes the tree anticommutator.
    pair = total(pref("h", dk, -1), {"hr": -1, "wu": 1, "db": 1},
                 pref("m", du, -1), {"hR": 1})
    assert pair == {"hgu": 1, "wu": 1, "hs": 1, "ma": 1, "db": 1, "m7": -1}
    high = total({"vp": 1, "ds": 1, "xu": 1}, pref("g", du, -1), {"g7": 1})
    assert high == {"xu": 1, "vp": 1, "ds": 1, "ga": 1}
    print("paired", pair, "high", high)


def word_check():
    # Raw rows p,e,d. u is the adjusted ordered input and a its old source.
    # o,l,k are the old pure, spin and paired errors, m the old pure primitive.
    # A is the lowering tree, H its shifted version. O and L are the
    # old J and Z, j and z the augmented ones. B denotes the spin hexagon.
    # G denotes the augmented contraction, g the old one. U is the old spin
    # primitive. New Y and R are odd. The letters P,E,V denote the even map.
    odd = set("ABGHgYR")
    rules = {
        "u": {"a": -1, "k": 1},
        "p": {"Be": -1, "Pu": 1, "Ao": -1},
        "e": {"Gd": -1, "Eu": 1, "f": 1, "Al": -1},
        "d": {"Vu": 1, "v": 1, "Hk": -1},
        "o": {"Bl": -1},
        "l": {"gk": -1},
        "P": {"BE": -1}, "E": {"GV": -1},
        "f": {"Ea": 1, "Gv": -1}, "v": {"Va": 1},
        "j": {"G": 1}, "z": {"Bj": 1},
        "Y": {"E": 1, "jV": 1}, "R": {"P": 1, "BY": -1, "zV": -1},
        "U": {"l": 1, "Ok": 1}, "O": {"g": 1}, "L": {"BO": 1},
        "m": {"o": 1, "BU": -1, "Lk": -1},
        "N": {"AO": 1, "jH": -1},
    }

    def reduce_terms(words):
        # Identities in the projected equation. The old k has seven vectors.
        out = Counter()
        for w, n in words.items():
            if any(s in w for s in ("BG", "Bg", "Pk", "Ek", "Vk", "Yk", "Rk")):
                continue
            if "Bf" in w:
                w = w.replace("Bf", "Pa")
            if "BA" in w:
                w, n = w.replace("BA", "AB"), -n
            if "GH" in w:
                w, n = w.replace("GH", "Ag"), -n
            if "zH" in w:
                out[w.replace("zH", "AL")] += n
                w = w.replace("zH", "BN")
            out[w] += n
        return total(out)

    def d(words):
        terms = Counter()
        for w, n in words.items():
            for i, key in enumerate(w):
                for replacement, coeff in rules.get(key, {}).items():
                    terms[w[:i] + replacement + w[i + 1 :]] += n * coeff
                if key in odd:
                    n = -n
        return reduce_terms(terms)

    for letter in rules:
        assert d(d({letter: 1})) == {}, (letter, d(d({letter: 1})))
    assert d({"Bf": 1}) == d({"Pa": 1})
    assert d({"zH": 1}) == d({"AL": 1, "BN": 1})
    print("square and comparisons", len(rules), "rows")
    star_e = {"e": 1, "jd": 1, "Yu": -1, "AU": -1, "Nk": -1}
    star_p = {"p": 1, "zd": -1, "Ru": -1, "Am": -1}
    star_d = d(star_e)
    star_r = reduce_terms(total(d(star_p), pref("B", star_e)))
    assert star_d == {"f": 1, "jv": 1, "Ya": -1}
    assert star_r == {"zv": -1, "Ra": -1}
    assert d(star_d) == {} and reduce_terms(total(d(star_r), pref("B", star_d))) == {}
    print("corrected differentiated", star_d, star_r)
    rules["w"] = {"W": 1}
    assert d({"jw": 1}) == {"Gw": 1, "jW": 1}
    assert reduce_terms(total(d({"zw": -1}), {"Bjw": 1})) == {"zW": -1}
    print("independent lower b change", "passed")


def degrees():
    # Highest available changes for each operator equation.
    for label, total_grade, start_h, threshold, spin_gain in (
        ("Vnew", 23, 4, 17, 5), ("v", 24, 5, 17, 5),
        ("u", 20, 5, 14, 8), ("a", 21, 6, 14, 8)
    ):
        entries = []
        for h in range(start_h, 7):
            q = total_grade - h
            used = 6 - h
            pure = q - threshold
            spin = pure + 1
            assert used <= pure
            assert 21 <= q + spin_gain - spin <= q + spin_gain <= 24
            entries.append((h, q, used, pure, spin))
        print(label, "h, q, needed, pure, spin", entries)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions")
    test_raw()
    word_check()
    degrees()
