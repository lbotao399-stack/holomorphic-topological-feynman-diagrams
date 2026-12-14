"""Independent polynomial integrations for two_centers.md, equation (2).

The two-row integral uses oriented limits, with the lower limit
replaced by zero and result doubled by antisymmetry in the two rows.
Both rows are included for each of the D and J expectations.
"""

import sympy as s

x, y, z, w, a, t = s.symbols("x y z w a t")
v = 1 - t
dg = 3 * (x * w - y * z) * t * v
jg = s.Rational(6, 5) * (
    (x * t + y * v) ** 2 * (w * v - z * t) + (z * t + w * v) ** 2 * (x * t - y * v)
)


def avg(h):
    """E_{x,y} integral dt with x,y conditional on z,w."""
    out = 0
    for (i, j, k), c in s.Poly(h, x, y, t).terms():
        out += (
            c
            / (i + 1)
            / (j + 1)
            / (k + 1)
            * (1 - z) ** i
            * (1 - w) ** j
            * (w / (z + w)) ** (k + 1)
        )
    return out


def final(h):
    """Fold at w=z, write w=a*z and integrate the z polynomial first."""
    h *= 4 * (1 - z) * (1 - w)
    h = s.cancel((h + h.xreplace({z: w, w: z})).subs(w, z * a) * z)
    r = sum(v / (k + 1) for (k,), v in s.Poly(h, z).terms())
    return s.factor(r), s.integrate(r, (a, 0, 1))


p = (
    75 * a**8
    + 68 * a**7
    - 190 * a**6
    - 148 * a**5
    - 694 * a**4
    + 1476 * a**3
    - 338 * a**2
    - 100 * a
    - 77
)
tests = [
    (z**2 * w**2 / (z + w) ** 3, 2 * a**2 * (5 - 3 * a) / (15 * (1 + a) ** 3)),
    (avg(dg), (1 - a) ** 2 * (5 - 3 * a) * (a**2 + 4 * a + 1) / (60 * (1 + a) ** 3)),
    (
        s.Rational(6, 5) * z**3 * w**3 / (z + w) ** 4,
        4 * a**3 * (3 - 2 * a) / (25 * (1 + a) ** 4),
    ),
    (avg(jg), -p / (3150 * (1 + a) ** 4)),
]
results = []
for h, expected in tests:
    r, value = final(h)
    assert s.cancel(r - expected) == 0
    results.append(value)
D = sum(results[:2])
J = sum(results[2:])
assert D == (4 * s.log(2) - 2) / 15
assert J == (396 * s.log(2) - 253) / 1575
print("D_2 =", D)
print("J_2 =", J)
