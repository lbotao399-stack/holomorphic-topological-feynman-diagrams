"""BV backreaction at the puncture. Only standard-library exact arithmetic."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial
import json


def atom(powers, mask, coeff=1):
    return {(powers, mask): coeff}


def add(*terms):
    d = Counter()
    for x, c in terms:
        for k, z in x.items():
            d[k] += z * c
    return {k: z for k, z in d.items() if z}


def mul(x, y):
    d = Counter()
    for (p, m), x0 in x.items():
        for (q, n), y0 in y.items():
            if m & n:
                continue
            i = sum((n & (b - 1)).bit_count() for b in bits if m & b)
            d[tuple(a+b for a, b in zip(p, q)), m | n] += (-1)**i * x0 * y0
    return {k: z for k, z in d.items() if z}


def shift(p, i, n):
    return p[:i]+(p[i]+n,)+p[i+1:]


def odd(x, i):
    return {(p, m ^ (1 << i)): z*(-1)**(m & ((1 << i)-1)).bit_count()
            for (p, m), z in x.items() if m & (1 << i)}


def even(x, i):
    return {(shift(p, i, -1), m): z*p[i] for (p, m), z in x.items() if p[i]}


def div(x):
    return add(*((even(odd(x, i), i), 1) for i in range(5)))


def bracket(x, y, degree):
    # Degree here includes the parity of every coefficient.
    assert all(m.bit_count() % 2 == degree for _, m in x)
    s = (-1)**degree
    return add((div(mul(x, y)), -s), (mul(div(x), y), s), (mul(x, div(y)), 1))


bits = tuple(1 << i for i in range(7))
zero = (0,)*5
flux = atom((0, 0, -1, -1, -1), 3)
# Odd generators in order: two tangent, three normal, two coefficient ghosts.
# Even powers in order: two tangent, three Laurent (or d theta on forms).
tangent = {0: (-1, 3), 1: (-1, 2), 2: (1, 1), 3: (1, 0)}


def dictionary(x):
    d = {}
    for (p, m), c in x.items():
        a = tuple(-1-b for b in p[2:])
        s, j = tangent[m & 3]
        coef = Fraction(s*(-1)**sum(a)*c, factorial(a[0])*factorial(a[1])*factorial(a[2]))
        d[p[:2]+a, (m & ~3) | j] = coef
    return d


def exterior(x):
    # Odd de Rham differential on tangent superspace.
    z = [(mul(atom(zero, 1 << i), even(x, i)), 1) for i in (0, 1)]
    z += [(mul(atom(shift(zero, i, 1), 0), odd(x, i)), 1) for i in (2, 3, 4)]
    return add(*z)


def waves(ghost):
    for mask, a, b in product(range(8), range(3), range(3)):
        yield atom((a, b, 0, 0, 0), (mask << 2) | (ghost if mask.bit_count() % 2 == 0 else 0))


def laurent():
    count = nonzero = tangent_terms = normal_terms = 0
    assert dictionary(flux) == atom(zero, 0)
    for x in waves(32):
        a = bracket(x, flux, 1)
        assert not div(a) and dictionary(a) == exterior(x)
        for y in waves(64):
            b = bracket(y, a, 1)
            assert b == bracket(x, bracket(y, flux, 1), 1)
            assert b == div(mul(y, a)) and not div(b)
            form = dictionary(b)
            assert form == mul(exterior(y), exterior(x)) and not exterior(form)
            for i in (2, 3, 4):
                w = atom(shift(zero, i, 1), 0, -1)
                assert dictionary(bracket(w, b, 0)) == odd(form, i)
            count += 1
            nonzero += bool(b)
            tangent_terms += any((m & 3) == 3 for p, m in form)
            normal_terms += any(sum(p[2:]) for p, m in form)
    return dict(pairs=count, nonzero=nonzero, tangent_top=tangent_terms,
                with_normal_derivative=normal_terms, translations=3*count)


def angular():
    # On the unit ball: integral of d^3 bar w d^3 w is -(2i)^3 pi^3/6.
    # The radial form has coefficient -2. Stokes differentiates its three terms.
    assert Fraction(-2*3*(-1), 6) == 1
    # Unit-sphere phase selection, then the Dirichlet moment.
    count = 0
    powers = list(product(range(4), repeat=3))
    for a, b in product(powers, repeat=2):
        # Pair normal derivative a of U with the monomial w^b.
        # d_w^a U = (-1)^|a| (3)...(|a|+2) bar w^a U at unit radius.
        u = Fraction((-1)**sum(a)*factorial(sum(a)+2), 2)
        moment = Fraction(2, factorial(sum(a)+2))
        for n in a:
            moment *= factorial(n)
        link = u*moment if a == b else 0
        residue = (-1)**sum(a) if a == b else 0
        for n in a:
            residue *= factorial(n)
        assert link == residue
        count += 1
    return dict(unit_residue=1, multipole_pairings=count)


def color():
    # Compute directly on a traceless integral basis and one central generator.
    rows = {}
    for n in range(2, 7):
        basis = [{(i, j): 1} for i, j in product(range(n), repeat=2) if i != j]
        basis.extend({(i, i): 1, (i+1, i+1): -1} for i in range(n-1))
        basis.append({(i, i): 1 for i in range(n)})
        units = list(product(range(n), repeat=2))
        def action(x):
            entries = Counter()
            for (i, j), z in x.items():
                for r in range(n):
                    entries[(i, r), (j, r)] += z
                    entries[(r, j), (r, i)] -= z
            return entries
        ad = list(map(action, basis))
        hits = 0
        for i, j in product(range(n*n), repeat=2):
            h = sum(z*ad[j][b, a] for (a, b), z in ad[i].items())
            t = sum(basis[i].get((a, b), 0)*basis[j].get((b, a), 0) for a, b in units)
            assert h == (2*n*t if max(i, j) < n*n-1 else 0)
            # Units: g^2/pi^2. Sign from complement, mark, (ig)^2, (2pi i)^2.
            coeff = (-1)*Fraction(-1, 2)*(-1)*Fraction(-1, 4)*Fraction(1, 2)*h
            if max(i, j) < n*n-1:
                assert coeff == Fraction(n, 64)*8*t
            hits += bool(h)
        rows[n] = dict(pairs=n**4, nonzero=hits)
    return rows


if __name__ == '__main__':
    print(json.dumps(dict(link=angular(), brackets=laurent(), trace=color()), indent=2))
