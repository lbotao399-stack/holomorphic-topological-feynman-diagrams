"""Compare the M2 compact period, fractional residue and ordinary currents."""

from collections import defaultdict
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial, prod
from pathlib import Path

spec = spec_from_file_location("period", Path(__file__).with_name("period.py"))
period = module_from_spec(spec)
spec.loader.exec_module(period)


def binomial(order, k):
    return prod(order - i for i in range(k)) / F(factorial(k))


def add(out, p, coeff):
    for term, c in p.items():
        out[term] += coeff * c


def clean(p):
    return {m: c for m, c in p.items() if c}


def derivative(p):
    # Jet of derivative order r-1 is (r-1)! times creator J_{-r}.
    out = defaultdict(F)
    for term, c in p.items():
        for k, (i, r) in enumerate(term):
            key = tuple(sorted((*term[:k], (i, r + 1), *term[k + 1 :])))
            out[key] += r * c
    return clean(out)


def product(N, order, shift, degree):
    """Product of exp(-shift phi) partial^order exp(shift phi) on distinct sheets."""
    current = [{(): F(1)}] + [{} for _ in range(degree)]
    for i in range(N):
        bell = [{(): F(1)}]
        for _ in range(degree):
            p = defaultdict(F)
            add(p, derivative(bell[-1]), 1)
            for term, v in bell[-1].items():
                p[((i, 1),) + term] += shift * v
            bell.append(clean(p))
        new = [defaultdict(F) for _ in current]
        for drop, p in enumerate(bell):
            b = binomial(order, drop)
            if not b:
                continue
            for h in range(degree - drop + 1):
                if not p:
                    break
                for used in range(degree - drop - h + 1):
                    multi = b * binomial(i * order - used, h)
                    if multi:
                        dest = new[used + drop + h]
                        for x, v in current[used].items():
                            for y, w in p.items():
                                dest[x + y] += multi * v * w
                p = derivative(p)
        current = [clean(p) for p in new]
    return current


def no_centre(p, N):
    # Evaluate only on sum J=0, with J_N eliminated at every oscillator order.
    out = defaultdict(F)
    for word, v in p.items():
        partial = {(): v}
        for i, r in word:
            tmp = defaultdict(F)
            choices = [(i, 1)] if i < N - 1 else [(j, -1) for j in range(N - 1)]
            for mon, coeff in partial.items():
                for j, sign in choices:
                    tmp[tuple(sorted((*mon, (j, r))))] += sign * coeff
            partial = tmp
        add(out, partial, 1)
    return clean(out)


def check(N, level):
    a = F(level - 1, N)
    c = F(-5, 3)
    kappa = c**2 / (a + 1)
    C, d = c / kappa, c - kappa / c
    residue = product(N, a, C, level)[level]
    den = period.rising(-(N - 1) * a, level)
    if a.denominator == 1:
        assert not residue and not den
        print("N", N, "level", level, "differential product, divisor zero")
        return
    state, _ = period.screened(N, level, -a, c, kappa)
    assert state and den
    assert residue == {k: den * v for k, v in state.items()}
    assert period.action(state, level, [F(0)] * N, kappa, d) == {
        (0, mon): v for mon, v in state.items()
    } | {
        (s, mon): -kappa
        * level
        * (-d) ** (s - 2)
        * F(factorial(N - 2), factorial(N - s))
        * v
        for s in range(2, N + 1)
        for mon, v in state.items()
    }
    # Test the full polynomials before eliminating the last sheet.
    for r in range(1, level + 1):
        out = defaultdict(F)
        for term, coeff in residue.items():
            for k, (_, t) in enumerate(term):
                if r == t:
                    out[term[:k] + term[k + 1 :]] += coeff
        assert not clean(out)
    if level in (2, 3):
        ordinary = product(N, F(1), 1 / d, 3)
        u2 = {k: v * d**2 for k, v in ordinary[2].items()}
        want = defaultdict(F)
        if level == 2:
            add(want, u2, -F(N + 1, N - 1) / kappa)
        else:
            factor = N**2 * C**3 / (2 * (N - 1) * (N - 2))
            add(want, ordinary[3], factor * d**3)
            add(want, derivative(u2), -factor * d * (N - 2) / 2)
        assert no_centre(state, N) == no_centre(want, N)
    print(
        "N",
        N,
        "level",
        level,
        "divisor",
        den,
        "terms",
        len(state),
        "centred, all mode eigenvalues and residue agree",
    )


if __name__ == "__main__":
    for N in range(2, 8):
        for level in range(2, 5):
            check(N, level)
    for N, level in [(2, 8), (3, 7), (3, 8), (4, 6), (5, 5)]:
        check(N, level)
