"""Two consecutive changes of bulk coefficients and the spectral projections."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doubles import nilpotent
from resonances import check
from vertical import rank, words


def local_rows(t, n, frame):
    weights = [
        j - 2 for j in range(3, 2 * t + 5) for i in range(j + 1) if (2 * i - j) % n == 0
    ]
    upper = {-2: [2], 0: [0, 4], 8: [7], 14: [9], 22: [9], 28: [11]}
    found = []
    for r in range(t + 2):
        w = 2 * (t - r)
        jmax = 5 - frame + 2 * r
        if jmax < 0:
            continue
        assert w <= 28
        relative = upper.get(w, [])
        for h in range(2 * r + 1):
            if len(weights) < h or sum(weights[:h]) > 2 * r:
                break
            for a in (0, 3) if n == 2 else (0, 1):
                j = jmax - h - a
                if j in relative or j - 3 in relative:
                    found.append((r, j, h, a))
    return found


def controller():
    for k, frame, spectra in [(9, 3, [2, 3]), (10, 7, [2, 3, 4])]:
        print("order", k, "frame", frame)
        for i in (k - 2, k - 1, k):
            t = 2 * i - 3
            degree = 2 * i + 8 + int(i == k) - frame
            print("T", t, "projected degree", degree, "integrated", degree - 5)
            assert degree - 5 >= 8
            assert degree - (t + int(i == k)) == 11 - frame
            if t == 11:
                assert degree - 1 > 14
            elif t == 13:
                pass  # planar weight 26 has no cohomology
            else:
                assert t >= 15 and degree - 1 >= 18
                if degree - 1 == 18:
                    assert t == 15
                    modes = [(i, j - i) for j in (1, 3, 4, 5) for i in range(j + 1)]
                    assert len(modes) == 17 and sum(i + j - 2 for i, j in modes) == 30
                    assert (4, 4) not in modes and (5, 0) in modes and (0, 5) in modes
                    print("top weight-30 chain has quintic-pair boundary", 5 * 5)
        t = 2 * k - 7
        for n in spectra:
            A = local_rows(t, n, frame)
            B = local_rows(t + 2, n, frame)
            print("N", n, "A (R,n,h,a)", A)
            print("N", n, "B (R,n,h,a)", B)
            for r, j, h, a in A:
                if r == t - 4:
                    assert 3 * r + 3 * (t - 2 * r - 1) > 0 and t - 2 * r - 1 < 0
                else:
                    assert r == t - 7 and j == 9 and h + a == 1
                    if a:
                        assert a == 1 and n != 2
                    elif t == 13:
                        assert t - 2 * r - 1 == 0 and (3 * r, t + 11 - frame - j) == (
                            18,
                            8,
                        )
                    else:
                        assert (t, r, h, a) == (11, 4, 1, 0)
            for _, j, h, a in B:
                assert j > 9 or (j == 9 and h + a == 5)
                assert j > 9 or h + a - 1 > 2
            target_r = 2 * k - 3 - 11
            assert 6 + 2 * target_r - frame - 2 == 9


def extra_vertical():
    print("R=4 h=1 signed count, dimension, ranks")
    for s, expected in enumerate([(16, 68), (230, 622)]):
        x = rank(3, s, 4)
        y = rank(4, s, 4)
        dim = len(words(3, s, 4))
        assert x + y == dim and (x, y) == expected
        print(s, dim, x, y)
    for m in [2, 3]:
        for f in [0, 1]:
            q = 4 + m + 1 - f
            sc = 2 * m - 1 - q
            assert sc < 0
            if m <= 2 - f:
                assert sc == -4 and sc + 1 < 0
        q = m - 3
        degree = 11 - 2 * 4 + 1 - 2 * m + 3 * q
        print("length", m, "pole bound", q, "degree", degree)
        assert degree < 0
    nilpotent(4, 1)
    assert len(set(check(3, 4, 1))) == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    controller()
    extra_vertical()
