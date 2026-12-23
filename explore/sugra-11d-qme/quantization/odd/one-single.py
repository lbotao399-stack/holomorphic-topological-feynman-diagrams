"""Highest weights for a single ordinary slot, from length three on."""
from pathlib import Path
from runpy import run_path

mp = run_path(str(Path(__file__).with_name("one-image.py")))["mp"]
print("sigma n f a b missing_E missing_D derivative radial")
for n, f, expected in (
    (4, 2, (0, 0, 6, [0])),
    (5, 1, (1, 1, 22, [0, 0])),
    (6, 0, (0, 0, 20, [1, 0])),
    (6, 1, (0, 0, 1, [0, 0])),
    (7, 0, (0, 0, 1, [0, 0])),
    (8, 0, (0, 0, 0, [0, 0, 0])),
):
    b = 8 - n - 2 * f
    a = 15 - n - f
    sigma = 5 - f - b
    assert 3 * a + n - 2 * b - f == 29
    e = mp(a, b - 1, (7 + f, 8, 8, 8), n)
    d = mp(a + 1, b - 1, (7 + f, 8, 8, 8), n - 3)
    h = mp(a - 1, b, (7 + f, 7, 7, 5), n) - mp(
        a - 1, b - 1, (7 + f, 7, 7, 7), n
    )
    radial = []
    for r in range((n - 2) // 3 + 1):
        k = 11 - n + 3 * r
        radial.append(
            mp(a + 1 + r, b, (7 + f, 7, 7, k), 0)
            - mp(a + 1 + r, b - 1, (7 + f, 7, 7, k + 2), 0)
        )
    print(sigma, n, f, a, b, e, d, h, radial)
    assert (e, d, h, radial) == expected
middle = mp(10, 0, (9, 8, 8, 8), 3)
print("fifth determinant middle", middle)
assert middle == 3
