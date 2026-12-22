"""Point pole and companion weights at determinant order nine."""

from itertools import combinations


def test(s, p):
    for a in range(max(0, p - 2), min(p, 3) + 1):
        marks = {sum(w) + (5 if p - a == 2 else 0) for w in combinations((-1, 1, 3), a)}
        limit = (34 - 2 * s - p + a) // 2
        degrees = set()
        survivors = set()
        for n in range(limit + 1):
            k = 3 * n - a
            if k < 0:
                continue
            for R in range(limit + 1 - n):
                M = 11 + 2 * n - a - R
                A = 34 - 2 * s - p + a - 2 * n - 2 * R
                assert A >= 0
                assert 3 * (M + R) - 2 * (k + 3) + a == 27
                assert A - 2 * M + 2 * (k + 3) + p - a == 18 - 2 * s
                A2 = (A + 1) // 2
                for ell in range(A + R + 1):
                    for w in sorted(marks):
                        N = 9 + k + w + 3 * R - 4 * ell - A2 - (72 - 5 * s)
                        terms = [
                            (u, v)
                            for u in range(N // 4 + 1)
                            for v in range(N // 6 + 1)
                            if 4 * u + 6 * v == N
                        ]
                        if not terms:
                            continue
                        assert len(terms) == 1
                        assert N in (0, 4, 6)
                        degrees.add(N)
                        if R > ell:
                            continue
                        for m in range(max(ell, int(R > 0)), A + R + 1):
                            d = R + m + 1
                            assert n >= 8 and d <= 3 and n - 1 >= 2 * d
                            survivors.add((n, R))
        print("s,p,a", s, p, a, "degrees", sorted(degrees), "poles", sorted(survivors))


if __name__ == "__main__":
    assert __debug__
    for s in range(1, 8):
        for p in range(6):
            test(s, p)
