"""Enclose the charge sum on the two elliptic orbits, keeping both signs."""

from collections import Counter
from math import gcd, isqrt

from flint import acb, arb, ctx

R = 1 << 14


def value(a, b, c, d, t, u):
    # Return numerator of r at i,i or i,rho or rho,rho. Denominators 2,sqrt(3),3.
    if not t:
        return a * a + b * b + c * c + d * d - u * (a * b + c * d)
    assert u
    x, y = d - a - c, -c - b
    return 3 + 2 * (x * x - x * y + y * y)


def orbit(t, u, radius):
    limit = 3 * radius
    cut = (2 * radius, isqrt(3 * radius**2), 3 * radius)[t + u]
    reach = isqrt(4 * radius)
    hist = Counter()
    for c in range(-reach, reach + 1):
        for d in range(-reach, reach + 1):
            p = c * c - u * c * d + d * d
            if p > limit or gcd(c, d) != 1:
                continue
            if c:
                a = pow(d, -1, c)
                b = (a * d - 1) // c
            else:
                a, b = d, 0
            assert a * d - b * c == 1
            # All top rows are (a+k*c,b+k*d). Bound their norm by limit.
            q = 2 * (a * c + b * d) - u * (a * d + b * c)
            h = a * a - u * a * b + b * b
            disc = q * q - 4 * p * (h - limit)
            if disc < 0:
                continue
            w = isqrt(disc)
            for k in range(-((q + w) // (2 * p)), (w - q) // (2 * p) + 1):
                n = value(a + k * c, b + k * d, c, d, t, u)
                if n <= cut:
                    hist[n] += 1
    return hist


def check(t, u):
    sqrt3 = arb(3).sqrt()
    den = (arb(2), sqrt3, arb(3))[t + u]
    counts = orbit(t, u, R)
    assert (
        sorted(counts.items())[:3]
        == (
            [(2, 4), (3, 16), (6, 16)],
            [(2, 12), (4, 24), (8, 24)],
            [(3, 6), (5, 18), (11, 36)],
        )[t + u]
    )
    if t == u:
        e = 2 + t
        y = sqrt3 / 2 if t else arb(1)
        tau = acb(-arb(t) / 2, y)
        delta = abs(tau.modular_delta())
        assert (tau.modular_eta() ** 24).overlaps(tau.modular_delta())
        assert counts.pop(e) == 2 * e
        regular = -3 * arb(12).log() if t else -4 * arb(6).log()
        target = 4 * e * (1 - (4 * arb.pi() * y).log()) - 2 * e * delta.log() / 3
        target -= 2 * regular
        # Use the absolute leading coefficient of j(tau+z)-j(tau).
        if t:
            lead = (2 * arb.pi() / 3) ** 3 * 1728 * (1728 * delta).sqrt()
        else:
            lead = 1728 * arb.pi() ** 2 * (1728 * delta).root(3)
        gauge = regular + 2 * e * (2 * arb.pi()).log() + e * delta.log() / 3
        gauge -= 2 * lead.log()
        assert gauge.overlaps(-6 * arb(48).log() if t else -4 * arb(432).log())
    else:
        target = 8 * sqrt3 * (2 + sqrt3).log()
    total = arb(0)
    for n, count in counts.items():
        r = n / den
        total += count * (r * (2 / (r - 1)).log1p() - 2)
    bound = 144 * arb(R) / (R**2 - 1)
    assert 0 < target - total < bound < arb(1) / 100
    # A factor-of-two error cannot pass this independent enclosure.
    assert target / 2 < total < total + bound < 2 * target
    labels = ("i", "rho")
    print(
        labels[t],
        labels[u],
        "nonzero charges",
        sum(counts.values()),
        "shells",
        len(counts),
    )
    print("charge interval contains Green value and excludes factors 1/2,2")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    print("r cutoff", R, "positive remainder below 1/100")
    for pair in ((0, 0), (0, 1), (1, 1)):
        check(*pair)
