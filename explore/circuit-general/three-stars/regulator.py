"""Exact integration of a combined three-star numerator by two Euler identities.

See regulator.md. Each moment is continued with the *same* factor
(4*x*y-(1-x-y)**2)**s. The rational functions in s below are exact
pairs of polynomials. No Laurent truncation occurs during reduction.
"""
from collections import defaultdict
from functools import cache
from math import comb, factorial

from flint import fmpq as Q, fmpq_poly as Poly


S = Poly([0, 1])


def rational(p, q):
    """Reduce a fraction in Q(s). A missing dictionary entry means zero."""
    if not q:
        raise ZeroDivisionError('Identically singular regulator pivot')
    if not p:
        return None
    common = p.gcd(q)
    p, q = p // common, q // common
    top = q.leading_coefficient()
    return p / top, q / top


def multiply(a, b):
    if isinstance(b, tuple):
        return rational(a[0]*b[0], a[1]*b[1])
    return rational(a[0]*b, a[1])


def divide(a, b):
    if isinstance(b, tuple):
        return rational(a[0]*b[1], a[1]*b[0])
    return rational(a[0], a[1]*b)


def accumulate(mapping, key, term):
    if term is None:
        return
    if key not in mapping:
        mapping[key] = term
        return
    p, q = mapping[key]
    r, d = term
    common = q.gcd(d)
    total = rational(p*(d // common) + r*(q // common), q*(d // common))
    if total:
        mapping[key] = total
    else:
        del mapping[key]


# (power of the triangle, log x degree, log y degree). The triangular
# recurrence only lowers the first index or the sum of the last two.
ORDER = sorted(((k, i, j) for k in range(4) for i in range(4-k)
                for j in range(4-k-i)), key=lambda t: (t[0], t[1]+t[2], t[1]),
               reverse=True)


def collapse(level, data):
    """Send all powers (x^m, y^n) to m=n=-1 at fixed level.

    Cells have labels (m+1,n+1). Solve a forward identity for positive
    first coordinate, a backward one for negative. Exchange x,y if the
    first coordinate already vanishes. Distances strictly decrease,
    apart from lower entries of ORDER in the same cell.
    """
    cells = defaultdict(dict)
    distance = 0
    for (a, b, k, i, j), value in data.items():
        cells[a, b][k, i, j] = value
        distance = max(distance, abs(a)+abs(b))
    for d in range(distance, 0, -1):
        for a, b in list(cells):
            if abs(a)+abs(b) != d:
                continue
            swap = a == 0
            r, n = (b, a) if swap else (a, b)
            forward = r > 0
            m = r-1 if forward else r
            dest = r-1 if forward else r+1
            current = cells.pop((a, b))
            near = cells[(n, dest) if swap else (dest, n)]
            left, right = (current, near) if forward else (near, current)
            for k, i0, j0 in ORDER:
                coeff = current.pop((k, i0, j0), None)
                if not coeff:
                    continue
                i, j = (j0, i0) if swap else (i0, j0)
                w = S + Q(level) - Q(k, 2)
                lhs = (m+n+w)*(m+n+2*w)
                rhs = m*(m+w)
                value = divide(coeff, lhs if forward else -rhs)

                def add(target, degree, u, v, factor):
                    if u >= 0 and v >= 0 and factor:
                        key = (degree, v, u) if swap else (degree, u, v)
                        accumulate(target, key, multiply(value, factor))

                if forward:
                    add(right, k, i, j, rhs)
                else:
                    add(left, k, i, j, -lhs)
                # All logarithmic derivatives of the quadratic coefficients.
                for di, dj in ((1, 0), (0, 1), (2, 0), (0, 2), (1, 1)):
                    if i >= di and j >= dj:
                        count = comb(i, di)*comb(j, dj)
                        factor = 2*(m+n)+3*w if di+dj == 1 else 2
                        add(left, k, i-di, j-dj, -count*factor)
                add(right, k, i-1, j, i*(2*m+w))
                add(right, k, i-2, j, i*(i-1))
                # k/2 times [(2m+n+2w) d_n - m d_m] on the lower moment.
                if k:
                    add(right, k-1, i, j+1, Q(k, 2)*(2*m+n+2*w))
                    add(right, k-1, i+1, j, -Q(k, 2)*m)
                    add(right, k-1, i-1, j+1, k*i)
                    add(right, k-1, i, j, Q(k, 2)*(j-i))
            if current:
                raise ArithmeticError('Incomplete collapse')
    if set(cells) - {(0, 0)}:
        raise ArithmeticError('Nonzero cell survived')
    return cells[0, 0]


@cache
def shift(level, term):
    """At (-1,-1), a row at level+1 in terms of rows at level."""
    discriminant = [(0, 0, -1), (1, 0, 2), (0, 1, 2),
                    (2, 0, -1), (0, 2, -1), (1, 1, 2)]
    row = {(x, y, *term): (Poly(c), Poly(1)) for x, y, c in discriminant}
    return collapse(level, row)


def transport(level, data):
    """Move to level one by the discriminant identity in either direction."""
    while level < 1:
        new = {}
        for term in ORDER:
            if term not in data:
                continue
            row = shift(level, term)
            factor = divide(data[term], row[term])
            new[term] = factor
            for key, (num, den) in row.items():
                accumulate(data, key, multiply(factor, (-num, den)))
        if data:
            raise ArithmeticError('Discriminant substitution failed')
        data = new
        level += 1
    while level > 1:
        new = {}
        for term, factor in data.items():
            for key, value in shift(level-1, term).items():
                accumulate(new, key, multiply(factor, value))
        data = new
        level -= 1
    return data


def reduce_moments(q, terms):
    """Consume the complete terms of combine.from_record, before angular integration."""
    levels = defaultdict(dict)
    for m, n, d, k, i, j, c in terms:
        if (k, i, j) not in ORDER:
            raise ValueError('Expected a polynomial of total degree at most three')
        # Input Delta = -D. Each moment includes the measure dx dy / pi.
        weight = Q(c)*((-1)**(d % 2))*Q(factorial(q-1), factorial(2*q-2))
        accumulate(levels[q-1+d], (m+1, n+1, k, i, j), rational(Poly(weight), Poly(1)))
    out = {}
    for level, data in levels.items():
        fixed = transport(level, collapse(level, data))
        for (k, i, j), factor in fixed.items():
            # x <-> y symmetry at m=n=-1.
            accumulate(out, (k, min(i, j), max(i, j)), factor)
    return out


def valuation(poly):
    return next(i for i in range(poly.degree()+1) if poly[i])


def coefficients(num, den, bound):
    """All Laurent coefficients through the requested inclusive exponent."""
    t = valuation(den)
    start = valuation(num)-t
    out = {}
    for power in range(start, bound+1):
        product = sum(out[k]*den[power+t-k] for k in range(start, power))
        out[power] = (num[power+t]-product)/den[t]
    return out


def equations(data):
    """Unknowns (k,i,j,h) are level-one moment Laurent coefficients at order h."""
    out = defaultdict(dict)
    for (k, i, j), fraction in data.items():
        # At (-1,-1), all k>0 are holomorphic. With no triangle only
        # infinity can diverge, with pole order at most i+j+1.
        lowest = 0 if k else -1-i-j
        terms = coefficients(*fraction, -lowest)
        for power in range(min(terms, default=0)+lowest, 1):
            for a, b in terms.items():
                if a+lowest <= power and b:
                    out[power][k, i, j, power-a] = b
    return dict(sorted(out.items()))


def add_multiple(row, other, factor):
    for key, v in other.items():
        value = row.get(key, Q(0)) + factor*v
        if value:
            row[key] = value
        else:
            row.pop(key, None)


class Calibration:
    """Eliminate moment symbols while retaining every input equation used."""

    def __init__(self):
        self.rows = {}
        self.values = {}
        self.insert('gamma', {(0, 0, 1, 1): Q(1), (0, 0, 0, 2): Q(1),
                              (0, 0, 0, 1): Q(1), (0, 0, 0, 0): Q(-2)},
                    {'1': '8', 'z3': '-8'})

    def clear(self, row):
        remaining, witness = dict(row), {}
        for pivot, (basis, provenance) in self.rows.items():
            if pivot in remaining:
                coefficient = remaining[pivot]
                add_multiple(remaining, basis, -coefficient)
                add_multiple(witness, provenance, coefficient)
        return remaining, witness

    def evaluate(self, witness):
        result = {}
        for source, coeff in witness.items():
            add_multiple(result, self.values[source], coeff)
        return result

    def insert(self, label, row, value):
        if label in self.values:
            raise ValueError('Repeated calibration equation')
        self.values[label] = {key: Q(x) for key, x in value.items() if Q(x)}
        residual, witness = self.clear(row)
        if not residual:
            if self.evaluate(witness) != self.values[label]:
                raise ArithmeticError(f'Inconsistent calibration equation {label}')
            return
        pivot = max(residual)
        scale = residual[pivot]
        reduced = {k: x/scale for k, x in residual.items()}
        source = {k: -x/scale for k, x in witness.items()}
        source[label] = 1/scale
        self.rows[pivot] = reduced, source

    def reference(self, block):
        moments = reduce_moments(block['q'], block['terms'])
        rows = equations(moments)
        if 0 not in rows and block['expect']:
            raise ArithmeticError('Missing constant coefficient')
        for power, row in rows.items():
            label = f"q{block['q']}.{block['index']}.{power}"
            self.insert(label, row, {} if power < 0 else block['expect'])

    def solve(self, q, terms):
        moments = reduce_moments(q, terms)
        result, proof = {}, {}
        for power, row in equations(moments).items():
            residual, witness = self.clear(row)
            if residual:
                raise ArithmeticError(f'Unresolved moment at power {power}: {residual}')
            value = self.evaluate(witness)
            if power == 0:
                result = value
            elif value:
                raise ArithmeticError(f'Uncancelled pole of order {-power}: {value}')
            proof[power] = witness
        return result, proof
