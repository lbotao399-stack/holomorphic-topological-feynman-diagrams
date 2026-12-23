"""Two ordinary slots after the first pair of quartics."""
from pathlib import Path
from runpy import run_path

source = run_path(str(Path(__file__).with_name("one-image.py")))
mp, mon, vec = (source[k] for k in ("mp", "mon", "vec"))


def product(a, b, w, n, m):
    if b < 0 or sorted(w, reverse=True) != list(w):
        return 0
    result = 0
    for p in mon(n):
        z = vec(w, p, -1)
        if all(z[i] >= w[i + 1] for i in range(3)):
            result += mp(a, b, z, m)
    return result


def pair(a, b, w, n, m):
    if n != m:
        return product(a, b, w, n, m)
    return sum(
        (-1) ** j * product(a, b, w, j, 2 * n - j)
        for j in range(2 * (n // 2) + 1)
    )


print("n m f a b E D_n D_m derivative radial_n radial_m")
for n, m, f, expected in (
    (4, 4, 1, (5, 2, 2, 127, 2, 2)),
    (4, 5, 0, (0, 0, 0, 293, 1, 0)),
    (4, 5, 1, (0, 0, 0, 26, 0, 0)),
    (4, 6, 0, (0, 0, 0, 42, 0, 0)),
    (4, 7, 0, (0, 0, 0, 1, 0, 0)),
    (5, 5, 0, (0, 0, 0, 26, 0, 0)),
    (5, 6, 0, (0, 0, 0, 3, 0, 0)),
):
    b = 11 - n - m - 2 * f
    a = 17 - n - m - f
    assert 3 * a + n + m - 2 * b - f == 29
    shifted = (7 + f, 8, 8, 8)
    e = pair(a, b - 1, shifted, n, m)
    dn = product(a + 1, b - 1, shifted, n - 3, m)
    dm = product(a + 1, b - 1, shifted, m - 3, n)
    deriv = pair(a - 1, b, (7 + f, 7, 7, 5), n, m) - pair(
        a - 1, b - 1, (7 + f, 7, 7, 7), n, m
    )

    def radial(k, other, a=a, b=b, f=f):
        # Top moving-field coefficient; lower ones follow by differentiation.
        r = (k - 2) // 3
        z = 11 - k + 3 * r
        return mp(a + 1 + r, b, (7 + f, 7, 7, z), other) - mp(
            a + 1 + r, b - 1, (7 + f, 7, 7, z + 2), other
        )

    result = (e, dn, dm, deriv, radial(n, m), radial(m, n))
    print(n, m, f, a, b, *result)
    assert result == expected
middle = product(9, 0, (9, 8, 8, 8), 2, 4)
print("missing component middle", middle)
assert middle == 12
