"""Bookkeeping in the order-eleven Bianchi identities with one insertion."""

from math import comb

assert __debug__


def profiles():
    for n in (9, 10, 11):
        defects = []
        for m in range(13):
            w = 2 * n + 1 - m
            h = m + 4 - w
            if min(h, w) < 0:
                continue
            assert h % 2 == 1 and h + 2 * w == 2 * n + 5
            assert h + w == m + 4
            assert 2 * (5 * n + h - w) - 2 * (h + w) - w == 5 * (m - 1)
            defects.append((h, w, m, h + 5, 5 * (m - 3)))
        if n == 11:
            assert defects == [
                (1, 13, 10, 6, 35),
                (3, 12, 11, 8, 40),
                (5, 11, 12, 10, 45),
            ]
            for _, w, _, ordinary_h, principal in defects[:2]:
                p = principal // 5
                assert ordinary_h <= 7 or (
                    ordinary_h == 8 and w <= p + 6 and (w - p) % 2 == 0
                )
            # Ordered vertex choices for the two cubic interactions, before
            # any graph symmetry quotient or vanishing of numerator factors.
            assert 3 * 7 + (22 - 7) - 25 == 11
            print("Four-loop cubic choices before symmetry", comb(22, 7))
        print(n, "h w m ordinary-h P", defects)


def contact():
    # At fixed output filter keep all permutations and all uncut slots.
    for n in (9, 10):
        length = 2 * n + 4
        for x in range(length + 1):
            for r in range(3):
                if x:
                    h, q = x - 1 + 2 * r, length - x + 4 - 2 * r
                    assert h + q == 2 * (n + 1) + 5
                    assert h > 6 or x <= 7
            for r in range(6):
                if length - x >= 2:
                    h, q = x + r, length - x - 2 + 5 - r
                    assert h + q == 2 * (n + 1) + 5
                    assert h > 6 or x <= 6
        for w in range(n + 3):
            h = length - 2 * w
            assert h + w - 3 + w == 2 * n + 1
            for r in range(w + 1):
                assert h + 2 * r + 2 * (w - r) == length
    # The one-loop lower bulk insertion with b bulk vertices has at most b
    # internal bulk-to-bulk edges. Bound only, not a realizability assertion.
    assert min(9 + 2 * (b - 1) - b for b in range(1, 28)) == 8
    print("T through 6 requires at most 7 tree and 6 loop vectors")
    print("R10 outside the solved range leaves at least 8 vectors")
    print("Wall degrees", [(n, 2 * n + 4, 5 * n) for n in (9, 10, 11)])


profiles()
contact()
