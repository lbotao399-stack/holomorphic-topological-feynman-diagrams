"""Per-wall heat colour, physical descent, orientation and coefficient check."""

from itertools import product
from math import factorial

from sympy import I, expand, factor, pi, simplify, symbols
from sympy import Rational as Q

# Product of the interval edge forms N_j ds_(j+1) - D_j ds_j.
temporal = {}
for choices in product((0, 1), repeat=6):
    order = [(j + x) % 6 for j, x in enumerate(choices)]
    if len(set(order)) < 6:
        continue
    inversions = sum(order[i] > order[j] for i in range(6) for j in range(i + 1, 6))
    temporal[choices] = (-1) ** (inversions + choices.count(0))
assert temporal == {(0,) * 6: 1, (1,) * 6: -1}
print("interval wedge relative to zero mode", "N product minus D product")

a, t, u, v = symbols("a t u v")
h, b, K, M = symbols("hbar b kappa_squared M", nonzero=True)
L = a - t / 2
c4 = (t**2 - 2 * u) / 8
A2, A4, A6 = 60 * a, 36 * a**2, 30 * a**3
open_wheel = (
    A6 / 2
    - 5 * A4 * t / 8
    + A2 * (u / 16 + 5 * t**2 / 32)
    - 248 * (v / 504 + t * u / 192 + 5 * t**3 / 1152)
)
closed_wheel = Q(62, 63) * v - 7 * t * u / 6 + 5 * t**3 / 18
colour = open_wheel + closed_wheel / 2
assert expand(colour - 15 * L * (L**2 - c4)) == 0
print(
    "closed fraction forced by sixth trace",
    -open_wheel.coeff(v) / closed_wheel.coeff(v),
)
print("diagonal colour", factor(colour))
heat = -h * colour / (factorial(6) * (2 * pi * I) ** 5)
I4 = (2 * a - t) / (4 * pi) ** 2
X8 = (2 * u / 8 - (2 * t) ** 2 / 32) / (24 * (2 * pi) ** 3)
assert simplify(heat - I * h * (I4 * X8 + pi * I4**3 / 3)) == 0


# M is the positive cube root of 4 pi kappa_squared.
def reduce_root(expr):
    return simplify(expand(expr).subs(K, M**3 / (4 * pi)))


beta = K / (4 * pi**3 * M)
assert reduce_root(beta**3 - K**2 / (256 * pi**10)) == 0
g = -I * h * b**3 / (2 * K)
lam = I * h * b * beta / (48 * K)
for s in (-1, 1):
    rho = s * M / (8 * pi**2 * b)
    assert simplify(rho * L * b - s * M * I4) == 0
    cubic = reduce_root(s * g * rho**3 / 6)
    curvature = reduce_root(s * lam * rho)
    print("orientation", s, "cubic", cubic, "curvature", curvature)
    assert reduce_root(heat + cubic * L**3 + curvature * L * c4) == 0
    assert reduce_root(heat + 3 * cubic * L**3 + curvature * L * c4) != 0

ratio = reduce_root(lam**3 / (g * h**2))
assert ratio == -1 / (6 * 48**2 * (2 * pi * I) ** 10)
print("lambda^3/(g hbar^2)", ratio)
