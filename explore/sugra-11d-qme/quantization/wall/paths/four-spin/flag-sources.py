"""Vector polarizations of the ninth coefficients. No colour simplification."""

from math import comb


def labels():
    # Name, original vector count, minimum spin pairs.
    rows = (
        ("P8", 8, 0),
        ("P10", 10, 0),
        ("Z7", 7, 1),
        ("Z9", 9, 1),
        ("C6", 6, 2),
        ("M8", 8, 2),
        ("Delta8", 8, 2),
        ("Y5", 5, 3),
        ("Y7", 7, 3),
    )
    out = []
    for name, h, j in rows:
        for r in range(4 - j):
            i = h - r
            if i <= 7:
                out.append((name, h, j, r, i))
    return out


def retained():
    print("ninth input, flags, assigned count, maximum added metric pairs")
    for name, h, j, r, i in labels():
        if r == 3:
            assert name in ("P8", "P10")
            continue
        assert 5 <= i <= 7 and r <= 2
        print(name, r, i, 3 - j - r)


def first():
    # At assignment four on J, dJ uses terms at assignment five.
    # Every H coefficient starts at five, hence no explicit X can be added.
    # A single inserted V replaces an old cut when counting the output.
    hits = set()
    for name, x, j, u, i in labels():
        if i != 5:
            continue
        for h_spin in range(3):
            for r in range(3 - h_spin):
                h = 4 + r
                # The input with metric completions has spin count s.
                for s in range(j, 4 - u):
                    # First tree: one old cut, at most two new spin metrics,
                    # zero/two/four new vector flags on the two leaves.
                    for grav in range(3):
                        for spin in range(3 - grav):
                            if (s + spin, x - 1 + 2 * grav, u - 1 + 2 * grav) == (
                                h_spin,
                                h + 1,
                                r,
                            ) and u:
                                hits.add((h_spin, h, r, name, u, "tree", grav, spin))
                    # Curvature tree uses four new vector flags.
                    assert u == 0 or u - 1 + 4 > r
                    # First loop: at most one spin pair lost.
                    for v in range(6):
                        if s <= h_spin + 1 and (x + v, u + v) == (h + 1, r):
                            hits.add((h_spin, h, r, name, u, "loop", v, 0))
    expected = {
        (0, 6, 2, "P8", 3, "tree", 0, 0),
        (0, 6, 2, "Z7", 2, "loop", 0, 0),
        (1, 5, 1, "Z7", 2, "tree", 0, 0),
        (1, 5, 1, "C6", 1, "loop", 0, 0),
        (2, 4, 0, "C6", 1, "tree", 0, 0),
        (2, 4, 0, "Y5", 0, "loop", 0, 0),
    }
    assert hits == expected
    print("i=4 before metric projection: J pairs, h, r, input, old flags, cut")
    for hit in sorted(hits):
        print(*hit[:-2])


def higher():
    # Through i=4: h+1=5+r on K, h=4 on the last pure insertion.
    # T_2 can lower by at most one and cannot lower when losing a pair.
    # T_3 can lower by at most two, by at most one when losing one
    # pair and by zero when losing two pairs.
    for name, x, j, u, i in labels():
        for spin in range(2):
            for r in range(2 - spin):
                drop = j - spin
                if drop <= 1:
                    assert x - (1 if drop <= 0 else 0) > 5 + r
        if j <= 2:
            assert x - (2 - j) > 4
    print("i<=4 direct T2 on H in K, T3 on H in pure: empty")


def shift():
    # Rebase twice and compare to one combined shift. Then commute a
    # Taylor derivative with rebasing, in ordinary Taylor coefficients.
    count = 0
    for s in range(4):
        for r in range(s + 1):
            for a in range(s - r + 1):
                assert comb(s, r + a) * comb(r + a, r) == comb(s, r) * comb(s - r, a)
                count += 1
            if r < s:
                assert (r + 1) * comb(s, r + 1) == s * comb(s - 1, r)
    print("two shifts:", count, "Taylor coefficients; derivative commutes through 3")


if __name__ == "__main__":
    retained()
    first()
    higher()
    shift()
