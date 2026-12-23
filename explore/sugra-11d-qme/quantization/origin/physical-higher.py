"""Fixed-slice degree rows and the two local rank tests for orders nine and ten."""

import sys
from itertools import combinations, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from resonances import check, dimensions


def local_rows(t, n, f):
    weights = [
        d - 2 for d in range(3, 2 * t + 5) for i in range(d + 1) if (2 * i - d) % n == 0
    ]
    planar = {-2: [2], 0: [0, 4], 8: [7], 14: [9], 22: [9], 28: [11]}
    found = set()
    for r in range(t + 2):
        w = 2 * (t - r)
        jmax = 5 - f + 2 * r
        if jmax < 0:
            continue
        assert w <= 28
        relative = planar.get(w, [])
        for h in range(2 * r + 1):
            if len(weights) < h or sum(weights[:h]) > 2 * r:
                break
            for a in (0, 3) if n == 2 else (0, 1):
                j = jmax - h - a
                if j in relative or j - 3 in relative:
                    found.add((r, j, h, a))
    return found


def support(k, f):
    for j in range(k - 4, k + 1):
        t = 2 * j - 3
        d = t + 11 - f + int(j == k)
        assert d - 5 >= 8
        print("T", t, "projected degree", d, "integrated", d - 5)
        # Lifting an input uses surjectivity at d and injectivity at d+1.
        # Both require only the puncture in degree d. At the residual
        # use injectivity at d to identify the supported projection.
        q = d - int(j == k)
        if t in (7, 11):
            assert q not in {9 + a - t for a in [0, 7, 9, 16]}
        elif t in (9, 13):
            pass
        else:
            assert q > 18
    group_degrees = {sum(c) for n in range(5) for c in combinations((3, 5, 7, 9), n)}
    assert not any(x + y == 7 for x, y in product(group_degrees - {0}, repeat=2))
    # A contact or tree term at k with two nonrelative corrections must
    # be exactly the self-bracket at order ten.
    assert {
        (i, j, r)
        for i, j, r in product(range(5, k + 1), range(5, k + 1), range(k // 3 + 1))
        if i + j + 3 * r <= k
    } == ({(5, 5, 0)} if k == 10 else set())


def proof_rows(k, f):
    support(k, f)
    t0 = 2 * k - 11
    all_inputs = [set() for _ in range(4)]
    for n in range(2, k - 5):
        for j in range(4):
            t = t0 + 2 * j
            found = local_rows(t, n, f)
            all_inputs[j].update((t - r, w, h + a) for r, w, h, a in found)
            if j == 0:
                assert {(r, w, h, a) for r, w, h, a in found if a != 1} == (
                    {(t - 4, 7, 1, 0), (t, 7, 6, 3)} if n == 2 else {(t - 4, 7, 1, 0)}
                )
            if j == 1:
                for r, w, h, a in sorted(found):
                    assert r == t - 4
                    if w == 10:
                        assert h + a == 2
                    else:
                        assert w == 7 and h + a == 5
                        if h == 2:
                            assert n == 2 and a == 3
                        else:
                            assert h in (4, 5)
    for j, rows in enumerate(all_inputs):
        print("P", j, "(T-R,n,h+a)", sorted(rows))
    assert all_inputs == [
        {(4, 7, 1), (0, 7, 9)},
        {(4, 10, 2), (4, 7, 5)},
        {(7, 9, 1), (4, 10, 6), (4, 7, 9)},
        {(7, 12, 2), (7, 9, 5), (4, 10, 10)},
    ]
    # Second frame projection at the collision
    target = local_rows(t0 + 2, 2, f + 3)
    print("secondary global P1", sorted(target))
    assert {(r, j, h) for r, j, h, a in target if not a} == {(t0 - 2, 7, 2)}
    assert t0 + 2 - 2 * (t0 - 2) - 1 < 0
    assert 3 * ((t0 - 2) + t0 + 2 - 2 * (t0 - 2) - 1) == 9
    before = local_rows(t0, 2, f + 4)
    print("secondary antecedents", sorted(before))
    assert {(r, j, h) for r, j, h, a in before if a < 2} == {(t0, 7, 5)}
    assert all(a in (0, 3) for _, _, _, a in before)
    print("final target (R,n,h,a)", (2 * k - 14, 9, 2, 0))
    assert 2 * k - 14 == t0 - 3


def special():
    # The one remaining P0 case at T=9 uses ker H in degree seven.
    assert dimensions(2, 9, 7)[1][7] == 0
    assert check(2, 9, 6) == (3, 3)
    # Ordinary normal cohomology at h is the sum of ker H at h and h+1.
    for r, n, h in [
        (5, 2, 5),
        (5, 3, 4),
        (5, 3, 5),
        (7, 2, 5),
        (7, 3, 4),
        (7, 3, 5),
        (7, 4, 4),
        (7, 4, 5),
    ]:
        toric = dimensions(n, r, h + 1)[1]
        assert toric[h] == toric[h + 1] == 0
        for d in (h - 1, h):
            assert len(set(check(n, r, d))) == 1


def selection():
    # A word has one fewer homotopy than operators.
    for source, weights in ((1, [8]), (2, [14, 8]), (3, [14, 8])):
        total = 4 - source
        patterns = [
            c
            for j in range(1, total + 1)
            for c in product(range(1, total + 1), repeat=j)
            if sum(c) == total
        ]
        print("P", source, "operator words", patterns)
        for pattern in patterns:
            if pattern == (3,):
                # To decrease n by one but lower R, at most two of the
                # three differential slots can hit planar letters.
                assert source == 1
                assert max(1, 2) < 22 - weights[0]
                continue
            count = len(pattern)
            assert all(k in (1, 2) for k in pattern)
            if source == 1:
                increase = count - 2
                assert increase <= 1
                if increase == 1:
                    assert pattern == (1, 1, 1)
                    assert (3 * (22 - 8) - 12) // 2 > count - 1
            if source == 2:
                assert 6 - (2 * count - 1) > 2
                assert count <= 2
                if count == 2:
                    assert pattern == (1, 1)
                    assert (3 * (22 - 14) - 12) // 2 > count - 1
            if source == 3:
                assert 5 - count > 2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    proof_rows(9, 3)
    proof_rows(10, 7)
    special()
    selection()
