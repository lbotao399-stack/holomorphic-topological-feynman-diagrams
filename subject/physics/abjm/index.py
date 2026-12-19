"""Rank-one localization index and the independent free-jet character."""

from collections import Counter


def jets(bound):
    # Three charges: relative gauge, SU(2)_A and SU(2)_B Cartans.
    # Retain separate parity counts, in particular the unsigned character.
    states = [Counter() for _ in range(bound + 1)]
    states[0][(0, 0, 0, 0)] = 1
    for j in range(bound // 4 + 1):
        for q, a, b in ((1, 1, 0), (1, -1, 0), (-1, 0, 1), (-1, 0, -1)):
            for fermion in (0, 1):
                w = 4 * j + 1 + 2 * fermion
                sign = (-1) ** fermion
                degrees = range(bound, w - 1, -1) if fermion else range(w, bound + 1)
                for d in degrees:
                    for (p, u, v, f), c in states[d - w].items():
                        states[d][
                            p + sign * q, u + sign * a, v + sign * b, f ^ fermion
                        ] += c
    return states


def localization(bound):
    # Logarithmic derivative of Kim (2.30)-(2.32) at equal flux.
    # n A_n = sum_{s<=n} [t^s] (t d/dt log I) A_{n-s}, t = sqrt(x).
    derivative = [Counter() for _ in range(bound + 1)]
    for r in range(1, bound + 1):
        for j in range(bound // (4 * r) + 1):
            for p in (-1, 1):
                for flavour in (-r, r):
                    for a, b, lowest, sign in (
                        (flavour, 0, 1, 1) if p == 1 else (0, flavour, 1, 1),
                        (0, flavour, 3, -1) if p == 1 else (flavour, 0, 3, -1),
                    ):
                        w = 4 * j + lowest
                        if w * r <= bound:
                            derivative[w * r][p * r, a, b] += sign * w
    result = [{(0, 0, 0): 1}]
    for n in range(1, bound + 1):
        terms = Counter()
        for s in range(1, n + 1):
            for (p, a, b), weight in derivative[s].items():
                for (q, u, v), c in result[n - s].items():
                    terms[p + q, a + u, b + v] += weight * c
        assert all(value % n == 0 for value in terms.values())
        result.append({key: c // n for key, c in terms.items() if c})
    return result


def test(bound):
    states = jets(bound)
    loc = localization(bound)
    refined = 0
    for d, table in enumerate(states):
        signed = Counter()
        for (q, a, b, f), v in table.items():
            signed[q, a, b] += (-1) ** f * v
        assert {key: v for key, v in signed.items() if v} == loc[d]
        refined += len(signed)
        if d <= 14 and d % 2 == 0:
            by_parity = [
                sum(v for (p, _, _, f), v in table.items() if p == 0 and f == sgn)
                for sgn in (0, 1)
            ]
            print(
                "4J",
                d,
                "zero flux, even odd",
                *by_parity,
                "signed",
                by_parity[0] - by_parity[1],
            )
            assert sum(by_parity) == [1, 4, 17, 52, 135, 324, 730, 1552][d // 2]
            assert by_parity[0] - by_parity[1] == [1, 4, 1, 4, 7, -12, 26, -16][d // 2]
    print(
        "through 4J",
        bound,
        "distinct refined weights",
        refined,
        "all signed coefficients equal",
    )
    # Independent integrals over the two U(1)'s. A monomial of
    # relative weight p contributes iff k n_1 = p = k n_2.
    for k in (1, -2, 3, 4, 5, 7):
        index = []
        for d in range(bound + 1):
            pairs = Counter()
            for (p, a, b), v in loc[d].items():
                if p % k == 0:
                    pairs[p // k, p // k] += v
            root_filter = sum(
                (-1) ** f * v for (p, _, _, f), v in states[d].items() if p % k == 0
            )
            assert sum(pairs.values()) == root_filter
            index.append(root_filter)
        print("k", k, "index, 4J=0..12", *index[:13])
        first = abs(k)
        plus = sum(c for (p, _, _, f), c in states[first].items() if p == k)
        assert plus == first + 1
        # First charged scalar pair, two flux signs.
        assert index[first] - sum(
            v for (p, _, _), v in loc[first].items() if p == 0
        ) == 2 * (first + 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    test(24)
