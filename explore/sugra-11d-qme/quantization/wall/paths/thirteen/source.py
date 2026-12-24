"""Counts for the twelfth spin equation and signs in the pure comparison."""

from collections import Counter
from itertools import combinations_with_replacement


def backgrounds(n):
    if n == 0:
        yield ()
    choices = [(i, w) for i in range(1, n + 1) for w in (0, 1) if (i, w) != (1, 1)]
    for k in range(1, n + 1):
        for bg in combinations_with_replacement(choices, k):
            if sum(i for i, _ in bg) == n:
                yield bg


def loss(step, loop, old, new):
    remove = max(old - new, 0)
    if not loop:
        return None if remove else 1
    limits = []
    for bg in backgrounds(step - loop):
        positive = sum(w == 0 for _, w in bg)
        for b in range(positive, 5 * loop + 2):
            if not bg and b:
                continue
            if remove and (remove > loop or (b and remove == loop)):
                continue
            # A positive spinor loss on an open forest is impossible.
            if b and loop == 1 and remove:
                continue
            j = b if b < 5 or not positive else b + loop
            for k in range(max(1, 2 * remove), loop + 2):
                limits.append(min(k - 2 * remove, j - 2 * (b - positive)))
    return max(limits, default=None)


def candidates(step, new, h, first):
    answer = []
    for old, start in enumerate(first):
        levels = {}
        for loop in range(step + 1):
            bound = loss(step, loop, old, new)
            if bound is not None:
                for x in range(start, h + bound + 1):
                    levels.setdefault(x, []).append(loop)
        answer.append(levels)
    return answer


def support():
    first = (8, 7, 6, 5, 0)
    for new, final in ((0, 4), (1, 3), (2, 2)):
        for step in range(1, final + 1):
            row = candidates(step, new, 6, (0,) * 5)
            limits = tuple(max(entry, default=None) for entry in row)
            print("new spinors", 2 * new, "order", step, "old vector limits", limits)
            if new == 1:
                assert (
                    limits
                    == {
                        1: (7, 7, 6, None, None),
                        2: (7, 7, 6, None, None),
                        3: (8, 8, 7, 6, None),
                    }[step]
                )
            if new == 2:
                assert (
                    limits
                    == {
                        1: (7, 7, 7, 6, None),
                        2: (7, 7, 7, 6, None),
                    }[step]
                )
        assert not any(candidates(final, new, 4, first))
        for h in (5, 6):
            row = candidates(final, new, h, first)
            print("H9 at", h, "new spinors", 2 * new, "by input and loop", row)
            if h == 5:
                assert (
                    row
                    == {
                        0: [{}, {}, {}, {}, {}],
                        1: [{}, {7: [1]}, {6: [2]}, {5: [3]}, {}],
                        2: [{}, {}, {6: [0, 1]}, {5: [2]}, {}],
                    }[new]
                )
            elif new == 1:
                assert row == [
                    {8: [1]},
                    {7: [0, 1, 2], 8: [1]},
                    {6: [1, 2, 3], 7: [2]},
                    {5: [3], 6: [3]},
                    {},
                ]
            elif new == 0:
                assert row == [{8: [1, 2]}, {7: [2, 3]}, {6: [3, 4]}, {}, {}]
        # For each one-order lowering at h = 6 the incoming error has
        # the same spinor count or two fewer. The latter lower error is zero.
        assert loss(1, 1, new, new) == 0
        assert loss(1, 0, new, new) == 1
        assert loss(1, 0, new + 1, new) is None
    # Old seventh-vector errors cannot enter their two- or three-loop
    # pure contacts. Each displayed maximal vector count is checked above.
    assert max(candidates(2, 0, 6, (0, 0))[1]) == 6
    assert max(candidates(3, 0, 6, (0, 0, 0))[2]) == 6


def paired_cycles():
    rows = []
    for k in (4, 5):
        trivalent = 8 - k
        bivalent = 17 - trivalent
        for left in range(1, trivalent):
            for right in range(1, trivalent - left + 1):
                if min(left, right) < 2:
                    continue
                assert k == 4 and left == right == 2
                for first in range(bivalent + 1):
                    for second in range(bivalent - first + 1):
                        if min(first + left + 1, second + right + 1) >= 8:
                            rows.append((first, second, bivalent - first - second))
    assert len(rows) == 10
    print("possible double volume site counts on two returns and their links", rows)


def signs():
    # P_i is the i-th pure contact on a pure coefficient, Q_i that on one
    # spin pair. C and theta take the ordered four-spinor term. Unfold the
    # derivative of P_1(L), P_2(K), P_3(J), C(F), P_4(H) separately.
    residual = Counter()

    def add(sign, *terms):
        for term in terms:
            residual[term] += sign

    add(-1, "P1 dL", "B deltaL")
    add(-1, "P2 dK", "Q2 deltaK", "P1 P1K", "B S1K")
    add(-1, "P3 dJ", "Q3 deltaJ", "P1 P2J", "B S2J", "P2 P1J", "Q2 S1J")
    add(1, "omegaJ")
    add(-1, "B theta", "Q2 GF", "Jacobi")
    add(1, "C a")  # C of the pole and C of the old D7 vanish here.
    add(1, "omegaH")
    add(-1, "P3 P1H", "Q3 S1H", "P2 P2H", "Q2 S2H", "P1 P3H", "B S3H")
    # B E with B G = 0.
    add(1, "B deltaL", "B S1K", "B odd", "B S2J", "B theta", "B S3H")
    # The previous seventh equation, and the vanishing lower equations.
    add(1, "P1 dL", "P1 P1K", "P1 P2J", "P1 P3H")
    add(1, "P2 dK", "P2 P1J", "P2 P2H")
    add(1, "Q2 deltaK", "Q2 S1J", "Q2 S2H", "Q2 GF")
    add(-1, "Q2 V")
    add(1, "P3 dJ", "Q3 deltaJ", "P3 P1H", "Q3 S1H")
    expected = {
        "B odd": 1,
        "omegaJ": 1,
        "omegaH": 1,
        "C a": 1,
        "Jacobi": -1,
        "Q2 V": -1,
    }
    assert residual == Counter(expected)
    print("through six", expected)
    add(-1, "omegaJ", "omegaH", "C a")
    add(1, "Q2 V")
    assert residual == Counter({"B odd": 1, "Jacobi": -1})
    print("through five", {k: v for k, v in residual.items() if v})


if __name__ == "__main__":
    support()
    paired_cycles()
    signs()
