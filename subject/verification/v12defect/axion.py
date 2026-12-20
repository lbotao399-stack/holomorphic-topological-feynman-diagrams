"""CP (12.0.2–9). Residue, global charge, and four real-space lifts."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial


def beta(m, n):
    return Fraction(factorial(m - 1) * factorial(n - 1), factorial(m + n - 1))


def disk(m, n, power, pole):
    # f=z^m bar(z)^n (1-|z|^2)^power on the disk, extended by 0.
    # dz wedge dbar z = -i ds dtheta for s=|z|^2. Divide by 2 pi i.
    if m - n != pole - 1:
        return Fraction()
    ans = power * beta(n + 1, power)
    if n:
        ans -= n * beta(n, power + 1)
    return ans


def level():
    tests = 0
    for m, n, power, pole in product(range(6), range(6), (3, 5, 8), (1, 2)):
        assert disk(m, n, power, pole) == (n == 0 and m == pole - 1)
        tests += 1
    # A wedge partial chi has a minus from form order and a minus from parts.
    bulk = 1 + (-1) * (-1)
    pole = -2 * disk(1, 0, 5, 2)
    levels = [-bulk / (pole * w) for w in (1, Fraction(1, 2))]
    assert levels == [1, 2]
    print(f"47  Simple and double Cauchy poles on {tests} disk tests.")
    print(
        "47  Level divided by C lambda_g C_YM/(2 pi i) = 1 unhalved, 2 exponentiated."
    )
    return levels


def multiply(left, right):
    ans = Counter()
    for m, x in left.items():
        for n, y in right.items():
            ans[tuple(sorted(m + n))] += x * y
    return ans


def incidence():
    # u,v are u1,u2 and U,V their conjugates. Z denotes bar z.
    one = multiply({"u": 1, "zV": 1}, {"U": 1, "Zv": 1})
    two = multiply({"v": 1, "zU": -1}, {"V": 1, "Zu": -1})
    expected = multiply({"uU": 1, "vV": 1}, {"": 1, "zZ": 1})
    one.update(two)
    assert one == expected
    # Vertical determinant. Here a,b are |v1|^2, |v2|^2 and d is epsilon h.
    det = multiply({"b": 1, "d": 1}, {"a": 1, "d": 1})
    det[("a", "b")] -= 1
    assert det == multiply({"d": 1}, {"a": 1, "b": 1, "d": 1})
    # Vertical mass under s -> s/(s+d), then Fubini-Study mass and log moment.
    charge = 2 * beta(2, 1)
    fs = beta(1, 1)
    assert charge == fs == 1
    # Product-current primitive D1 L2 + omega L1. Terms from dbar d.
    current = Counter({"D1D2": 1, "D1w": -1})
    current.update({"D1w": 1})  # w^2=0 on the one-dimensional base
    assert current == Counter({"D1D2": 1})
    # Integral_0^1 log(t) dt = d/dp (1/(1+p)) at 0.
    log_moment = Fraction(-1)
    pair = (1 + fs, log_moment)
    regular = (2 * fs, 0)
    assert pair[0] == regular[0] == 2 * charge
    print(
        "48  Incidence norm verified. Vertical source mass = 1. Fubini-Study mass = 1."
    )
    print(
        "48  Two global lifts, coefficients of (log norm^2, 1) in C/(2 pi i) = (2,-1), (2,0)."
    )
    return regular[0]


def sign(t):
    if len(set(t)) < len(t):
        return 0
    return (-1) ** sum(x > y for i, x in enumerate(t) for y in t[i + 1 :])


def coupling():
    # (Laurent exponent, basis letter, coefficient). Order u1,u2,bar u1,bar u2.
    lifts = (
        ((0, 0, 1), (1, 3, 1)),
        ((0, 1, 1), (1, 2, -1)),
        ((0, 2, 1), (-1, 1, -1)),
        ((0, 3, 1), (-1, 0, 1)),
    )
    projections = (
        ((0, 2, 1), (-1, 1, 1)),
        ((0, 3, 1), (-1, 0, -1)),
    )
    tests = 0
    for rho, j, k, derivative in product(range(4), range(2), range(2), range(4)):
        assert lifts[rho][0] == (0, rho, 1)
        coefficient = Fraction()
        for (p, a, x), (q, b, y), (r, c, z) in product(
            lifts[rho], projections[j], projections[k]
        ):
            if p + q + r == 0:
                coefficient += Fraction(x * y * z * sign((a, b, derivative, c)), 4)
        # d rho wedge J wedge dJ, including dJ before the second projected form.
        ref = sign((rho, j + 2, derivative, k + 2))
        assert coefficient == Fraction(ref, 2)
        if ref:
            factor = coefficient / ref
        tests += 1
    print(
        f"48  {tests} circle lifts and field slots. Exterior d rho wedge CS factor = {factor}."
    )
    return factor


if __name__ == "__main__":
    first, second = level()
    radial = 2 * incidence() * coupling()
    assert (radial / first, radial / second) == (2, 1)
    print(
        "48  Coefficient of log norm tr F^2 per level = -2 unhalved, -1 exponentiated."
    )
    print("48  Taking [7] (5.6.7) with its printed minus reverses both signs.")
