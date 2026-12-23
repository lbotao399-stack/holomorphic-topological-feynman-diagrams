"""Rank and pole tests with three distinct costs and two sextics."""

from itertools import product
from pathlib import Path
from runpy import run_path

src = run_path(str(Path(__file__).with_name("one-block.py")))
build, rank, matrix, pars = [src[k] for k in ("build", "rank", "matrix", "pars")]
a, b, c, A, B, C, L, P, J = pars
cut = dict.fromkeys((a, b, A, B, L, P), 0)
R = matrix(6).xreplace(cut)
for row in range(12, 18):
    assert matrix(6)[row, 2] == 0
    for ex, t in src["Poly"](matrix(6)[row, 3], *pars).terms():
        if t:
            assert sum(ex[i] for i in (0, 1, 3, 4, 6, 7)) >= 2
assert R[:, 2:].is_zero_matrix
assert all(R[i, j] == 0 for i in range(18) for j in range(2) if i % 3 != 2)
assert R[17, 1] == -(c**3) / 5 and R[14, 1] == -31 * C * c**2 / 30
assert (R[17, 1] * C**8 / c - R[14, 1] * 6 * C**7 / 31).expand() == 0
print("third entries of the two sextic columns")
for j in range(6):
    print(j + 1, R[3 * j + 2, 0], R[3 * j + 2, 1])
poles = []
regular_max = 0
for d, p in ((3, 0), (3, 1), (2, 1), (1, 1)):
    for j, r, t, w, frame in product(
        range(1, d + 4), range(3), (0, 1), (2, 3, 4), (0, 1)
    ):
        h = 10 + t - (12 - 3 * p - j)
        W = 5 + frame + w
        for n in range(h // 2 + 1):
            m = h - 2 * n
            twice = W + 3 + 4 * p - 4 + r - 2 * (m + n)
            if twice % 2:
                continue
            power = twice // 2
            if frame and power < 0:
                assert j >= 5
                if r == 2:
                    poles.append((d, p, j, t, w, power, m, n))
            if j >= 5 and r < 2:
                lifted = W + 2 * max(0, -power, 1 if W < 8 else 0)
                assert 8 <= lifted <= 13
                regular_max = max(regular_max, lifted)
assert poles == [(3, 1, 6, 1, 3, -1, 8, 0)]
print("third position", poles, "largest regular W", regular_max)
for prime in (1009, 1013):
    build.__globals__["prime"] = prime
    print("prime", prime)
    for partial in (4, 5):
        print(
            "profile 1233",
            "full" if partial == 4 else "omitted",
            "H W dimension rank projected dimension",
        )
        top = build((1, 2, 3, 3), partial=partial)
        for h, W in product((10, 11), range(8, 11 if partial == 4 else 14)):
            rank(top, h, W, partial=partial)
