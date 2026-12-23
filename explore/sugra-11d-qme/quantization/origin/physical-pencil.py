"""Degree and filtered identities for the physical exceptional pencil test."""

from collections import Counter
from itertools import product


def modes(n):
    return [j - 2 for j in range(3, 23) for i in range(j + 1) if (2 * i - j) % n == 0]


def rows(t, n):
    weights = modes(n)
    for r in range(t + 2):
        w = 2 * (t - r)
        relative = {14: [9], 8: [7], 0: [0, 4], -2: [2]}.get(w, [])
        planar = sorted(set(relative + [j + 3 for j in relative]))
        for h in range(1 + 2 * r):
            minimum = sum(weights[:h])
            if minimum > 2 * r:
                break
            for a in [0, 3] if n == 2 else [0, 1]:
                j = 2 + 2 * r - h - a
                if j in planar:
                    yield (r, j, h, a, 2 * r - minimum)


def differential():
    # Q D_J = -D_J Q, Q D_K = -D_K Q - D_J^2.
    # a = Qh, b' = b - D_J h.
    def deriv(s):
        if not s:
            return Counter({"q": 1})
        if s.startswith("q"):
            return Counter()
        if s.startswith("j"):
            return Counter({"j" + k: -v for k, v in deriv(s[1:]).items()})
        if s.startswith("k"):
            a = Counter({"k" + k: -v for k, v in deriv(s[1:]).items()})
            a["jj" + s[1:]] -= 1
            return a
        raise AssertionError

    assert deriv("j") == Counter({"jq": -1})
    test = deriv("k")
    test.update({"jj": 1, "kq": 1})
    assert not any(test.values())
    print("Q(b-Jh)=0 and Jb+Ka=J(b-Jh)-QKh checked")


def main():
    differential()
    # Puncture dimensions needed only as upper bounds.
    for t, rel, degrees in [(7, [9], [15]), (9, [], [17, 18]), (11, [9], [20, 23])]:
        possible = {n + a - t for n, a in product(rel, [0, 7, 9, 16])}
        assert not any(d in possible or d - 1 in possible for d in degrees)
        print(
            "T", t, "puncture degrees", sorted(possible), "support comparison", degrees
        )
    for t in [7, 9]:
        for n in [2, 3]:
            results = list(rows(t, n))
            print("T", t, "N", n, "(R, plane, U, z, unused normal weight)", results)
            for r, j, h, a, extra in results:
                if t == 7:
                    if r == 7:
                        assert (n, j, h, a, extra) == (2, 7, 6, 3, 0)
                    else:
                        assert r == 3 and j == 7 and h + a == 1
                        if a:
                            assert n == 3 and a == 1
                else:
                    assert r == 5 and (j, h + a) in ((7, 5), (10, 2))
                    assert j > 9 or h + a - 1 > 2
    assert 2 * 9 + 3 * 8 == 42
    assert 2 * 9 + 1 + 2 * 8 == 35
    print("normal scalar projection w=9 r=1 -> r=0")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    main()
