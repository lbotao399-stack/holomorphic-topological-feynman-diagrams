"""Linear closed pencils, the five equations and the two weight filtrations."""

from itertools import combinations

import sympy as sp


def linear_pencils():
    axes = range(5)
    pairs = list(combinations(axes, 2))
    columns = [(i, jk) for i in axes for jk in pairs]
    # Column (i,(j,k)) represents x^i dx^j wedge dx^k.
    derivative = sp.zeros(10, 50)
    for i, (j, k) in columns:
        if i in (j, k):
            continue
        row = list(combinations(axes, 3)).index(tuple(sorted((i, j, k))))
        derivative[row, columns.index((i, (j, k)))] = (-1) ** ((i > j) + (i > k))
    closed = sp.Matrix.hstack(*derivative.nullspace())
    assert closed.shape == (50, 40)
    assert derivative * closed == sp.zeros(10, 40)
    evaluation = [closed[10 * i : 10 * (i + 1), :] for i in axes]
    assert all(m.rank() == 10 for m in evaluation)
    print(
        "linear two-forms 50 closed 40 directional ranks",
        *(m.rank() for m in evaluation),
    )
    # Representatives of both nonzero skew ranks under a change of frame.
    for rank in (2, 4):
        p = sp.zeros(1, 10)
        for j in range(0, rank, 2):
            p[0, pairs.index((j, j + 1))] = 1
        equations = sp.Matrix.vstack(*(p * m for m in evaluation))
        assert equations.rank() == 5
        print("dual rank", rank, "equations on the pencil", equations.rank())
    # For any fixed nonzero p the five equations reduce to coordinates a_i.
    # Check the degreewise Koszul contraction in the two generators a_i, theta_i.
    for even in range(28):
        for odd in range(2):
            # d=a d/dtheta, H=theta d/da on a^even theta^odd.
            assert even * (1 - odd) + (even + 1) * odd == even + odd


def degrees():
    spatial = []
    for k in range(6):
        codimension = 10 + (10 - k if k < 5 else 0)
        spatial.append(codimension + k)
    assert spatial == [20] * 5 + [15]
    print("support degree lower bounds by rank", *spatial)
    support = {}
    for b in range(26):
        for x in range(13):
            y = 12 + b - x
            if y < 0 or 2 * x + y > 25 - b or (25 - b - y) % 2:
                continue
            w = y - 10 - b
            assert x == 2 - w and 2 * b <= 11 + w
            support[w] = (x, b)
    assert sorted(support.items()) == [
        (2 * i - 9, (11 - 2 * i, i + 1)) for i in range(6)
    ]
    print(
        "support (w, positive vectors, maximum b)",
        *[(w, *support[w]) for w in sorted(support)],
    )
    remaining = []
    for w in range(1, 18, 2):
        h = 17 - w
        if h > (8 if w <= 9 else 7):
            remaining.append(w)
    assert remaining == [1, 3, 5, 7]
    print("polynomial counts still to test", *remaining)


def scaling():
    for w in range(1, 10, 2):
        k = (5 + w) // 2
        assert 8 * (k + 1) - 5 * w - 9 == 19 - w
        possible = []
        for r in range(7):
            for m in range(1, 17):
                assert 2 * (k + 1) - 2 * w + 2 * (k - r - m) + 2 * m == 12 - 2 * r
                cleared = k - r - m + 3 * (1 + r + m) - 3 * r
                assert cleared == k + 3 - r + 2 * m
                if r >= 5:
                    assert 6 > cleared - 2 * m
                    assert 4 * (r - 1) + 2 * (m - r) > cleared
            if r <= 4:
                for ell in range(6):
                    if 3 * r - 4 * ell - (6 - r) >= 19 - w:
                        possible.append((r, ell))
        assert possible == ([(4, 0)] if w == 9 else [])
        print(
            "form count", w, "companion exponent", 19 - w, "surviving (R,l)", possible
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    linear_pencils()
    degrees()
    scaling()
