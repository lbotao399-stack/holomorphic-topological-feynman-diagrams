"""Independent orientation and character tests on the punctured annular source."""

from itertools import product
from collections import Counter
from fractions import Fraction
import json
import sympy as S


def angular():
    w, b = S.symbols("w1:4"), S.symbols("b1:4")
    s = sum(x * y for x, y in zip(w, b))
    rho = [x * y / s for x, y in zip(w, b)]
    n = [sum(y * S.diff(x, y) for y in b) for x in rho]
    assert all(S.cancel(x) == 0 for x in n)
    checks = 0
    for j in range(3):
        # In cyclic order, the unadjusted Cech class maps to +2 dbar(rho_u) dbar(rho_v) divided by the normal monomial .
        u, v = (j + 1) % 3, (j + 2) % 3
        for k in range(3):
            x, y = (k + 1) % 3, (k + 2) % 3
            mat = S.Matrix([[S.diff(rho[i], b[t]) for t in (x, y)] for i in (u, v)])
            assert S.cancel(mat.det() / S.prod(w) - b[k] / s**3) == 0
            checks += 1
    # Pull back d^3 bar w d^3 w in real orientation dx1 dy1 dx2 dy2 dx3 dy3.
    frame = S.zeros(6, 6)
    for k in range(3):
        frame[k, 2 * k], frame[k, 2 * k + 1] = 1, -S.I
        frame[k + 3, 2 * k], frame[k + 3, 2 * k + 1] = 1, S.I
    det = frame.det()
    assert det == 8 * S.I
    # Test a compact radial shell by integrating its polynomial transition on [1,2].
    r = S.Symbol("s")
    for m in range(1, 10):
        chi = S.integrate((r - 1) ** m * (2 - r) ** m, (r, 1, r))
        den = chi.subs(r, 2)
        rho_prime = S.diff(chi / den, r)
        # dV_E = pi^3 s^2 ds / 2 after integration on the unit sphere.
        assert S.integrate(-det * rho_prime / (2 * S.I) ** 3, (r, 1, 2)) == 1
    return dict(cech_minors=checks, real_frame=str(det), radial_shells=9)


def wedge(u, v):
    answer = Counter()
    for a, c in u.items():
        for b, d in v.items():
            if set(a).isdisjoint(b):
                sign = (-1) ** sum(i > j for i in a for j in b)
                answer[tuple(sorted(a + b))] += sign * c * d
    return {a: b for a, b in answer.items() if b}


def combine(*terms):
    total = Counter()
    for u in terms:
        total.update(u)
    return {a: b for a, b in total.items() if b}


def complement(x):
    ans = {}
    rule = {(): (-1, (0, 1)), (0,): (-1, (1,)), (1,): (1, (0,)), (0, 1): (1, ())}
    for factors, coeff in x.items():
        sign, form = rule[tuple(i for i in factors if i < 2)]
        ans[form + tuple(i for i in factors if i >= 2)] = sign * coeff
    return ans


def response():
    # 0,1 denote tangent vectors before complement, one-forms after it.
    # 2,3 are independent odd parameters, sorted after both tangent entries.
    e, f = {(0,): 1}, {(1,): 1}
    count = 0
    for p, q, u, v in product(range(-2, 3), repeat=4):
        a, b = {(2,): p, (3,): q}, {(2,): u, (3,): v}
        flux = wedge(
            combine(e, {k: -z for k, z in a.items()}), combine(f, {k: -z for k, z in b.items()})
        )
        linear = combine(wedge(e, a), wedge(f, b))
        assert flux.get((2, 3), 0) == p * v - q * u
        square = {k: Fraction(z, 2) for k, z in wedge(linear, linear).items()}
        assert complement(flux) == combine({(): 1}, linear, square)
        count += 1
    # First sign is the scalar complement.  The next four factors are
    # the normal mark, (ig)^2, 1/(2 pi i)^2 and 1/Omega in g^2/pi^2 units.
    factor = -1 * Fraction(-1, 2) * (-1) * Fraction(-1, 4) * Fraction(1, 2)
    # Tr_End has multiplier 2N on traceless inputs. Raised jet trace gives 8.
    assert factor * 2 / 8 == Fraction(1, 64)
    return dict(bilinear_tests=count, coefficient_per_rank=str(factor * 2 / 8))


if __name__ == "__main__":
    print(json.dumps(dict(normal=angular(), tangent=response()), indent=2))
