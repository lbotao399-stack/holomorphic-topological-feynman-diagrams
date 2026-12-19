"""Certified real action of the finite two-matrix integrand on the paired cut.

Uses python-flint Arb balls for the inverse cumulative and the exact sinh/cosh
determinants. No local kernel, fluctuation determinant or contour measure here.
"""

from flint import arb, acb, ctx


def discrete_action(scale):
    # k=3s, n_0=5, N=9s^3 so Y=6s, x_*=9s exactly.
    k, m, n = 3 * scale, 5, 9 * scale**3
    Y, a = 6 * scale, 9 * scale
    assert 4 * Y**3 - 3 * k * k * Y == k**3 + 3 * m * m * n
    pi = arb.pi()
    mu = pi * acb(arb(a * Y) / 2, -arb(a * a) / 6) / m
    imag = acb(0, 1)

    def ordinate(x):
        return (
            x
            * (2 * a * a - x * x)
            / (3 * (a * Y + (a * a * k * k + (a * a - x * x) ** 2 / 3).sqrt()))
        )

    def cumulative(x):
        y = ordinate(x)
        return (6 * a * Y * x + 2 * a * a * y - 3 * x * x * y + y**3) / (24 * m * m)

    assert cumulative(arb(a)).contains(arb(n) / 2)

    def point(x):
        y = ordinate(x)
        z = pi * acb(x, y) / m
        rho = (mu + imag * m * z**2 / (4 * pi)) / (2 * pi**2)
        assert rho.real > 0
        delta = k * z / (4 * pi * rho)
        assert abs(delta.real - delta.imag * rho.imag / rho.real) < pi
        return z, delta

    positive = []
    for j in range(n // 2):
        target = arb(n - 1 - 2 * j) / 2
        lo, hi = arb(0), arb(a)
        for _ in range(105):
            mid = (lo + hi) / 2
            value = cumulative(mid)
            if value < target:
                lo = mid
            else:
                assert value > target
                hi = mid
        x = lo.union(hi)
        assert cumulative(x).contains(target)
        positive.append(point(x))
    points = (
        [(-z, -d) for z, d in positive]
        + ([point(arb(0))] if n % 2 else [])
        + positive[::-1]
    )
    assert len(points) == n
    cs = arb(0)
    pairs = arb(1)
    previous = []
    for z, d in points:
        left, right = z + imag * d / 2, z - imag * d / 2
        cs += ((k + m) * left**2 - k * right**2).imag / (4 * pi)
        # Cross-diagonal matter determinant.
        pairs *= abs(2 * (d / 2).cos())
        # Divide i,j pair by exp(z_i-z_j)/2 before multiplication.
        # This cancels between the two cosh and two sinh factors.
        w = z.exp()
        c, t = (d / 2).cos(), (d / 2).sin()
        group = arb(1)
        for old, u, v in previous:
            q = old / w
            center = 1 + q * q - 2 * q * t * v
            offset = 2 * q * c * u
            group *= abs((center + offset) / (center - offset))
        pairs *= group
        previous.append((w, c, t))
    assert pairs.is_finite() and pairs > 0
    action = cs + 2 * pairs.log()
    if scale == 1:
        # Direct double product, without the trigonometric simplification.
        direct = arb(1)
        for i, (z, d) in enumerate(points):
            for j, (w, b) in enumerate(points):
                direct *= abs(2 * ((z - w + imag * (d + b) / 2) / 2).cosh())
                if i > j:
                    for sign in (1, -1):
                        direct /= abs(
                            2 * ((z - w + sign * imag * (d - b) / 2) / 2).sinh()
                        )
        assert direct.overlaps(pairs)
    prediction = pi * a**3 * (4 * Y**2 + k**2) / (30 * m**3)
    return n, action / prediction


def bounds(value):
    scale = 10**8
    n = int((scale * value).lower().floor().unique_fmpz())
    assert n < value * scale < n + 1
    return n, n + 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    ctx.prec = 160
    print("k=3s n0=5 N=9s^3. Strict bounds on 10^8 Re(action)/F_grav.")
    for scale in range(1, 7):
        n, ratio = discrete_action(scale)
        print("s", scale, "N", n, *bounds(ratio), flush=True)
