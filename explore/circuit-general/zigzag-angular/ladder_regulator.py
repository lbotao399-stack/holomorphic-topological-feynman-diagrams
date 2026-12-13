"""Euler equations for the last real integral of the ladder products.

All coefficient arithmetic takes place in Q(s) until the last extraction.
This final integration uses neither the complex-boundary finite parts nor
any table of simple-pole primitives. See ladder_regulator.md.
"""
from collections import defaultdict
from functools import cache
from heapq import heappop, heappush
from math import comb
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'three-stars'))
from regulator import S, Poly, accumulate, coefficients, multiply, divide, rational

PLANE = fmpq_mpoly_ctx.get(('x', 'y'))
X, Y = PLANE.gens()
DISCRIMINANT = [(0, 0, -1), (1, 0, 2), (0, 1, 2),
                (2, 0, -1), (0, 2, -1), (1, 1, 2)]


@cache
def powers(n, odd):
    """z^n+b^n or (z^n-b^n)/(z-b), b=conjugate(z), x=z*b."""
    if n == 0:
        return PLANE.constant(0 if odd else 2)
    if n == 1:
        return PLANE.constant(1) if odd else 1+X-Y
    return (1+X-Y)*powers(n-1, odd)-X*powers(n-2, odd)


def plane_to_real(rows):
    """Combine conjugate plane rows and integrate over both half-planes at once."""
    table = {tuple(row[:-1]): Q(row[-1]) for row in rows}
    if len(table) != len(rows):
        raise ValueError('Duplicate plane monomial')
    groups = defaultdict(dict)
    for (a, h, b, j, r, k, i, l, letters), c in table.items():
        if j != h or set(letters)-set('GKgk'):
            raise ValueError('Unsupported plane factor')
        delta = k + letters.upper().count('K') - r
        odd = delta % 2
        if table.get((b, h, a, j, r, k, i, l, letters)) != (-1)**odd*c:
            raise ArithmeticError('Missing or incorrect reflected coefficient')
        if a >= b:
            level = (delta+odd)//2
            group = groups[level, h, k, i, l, letters, odd]
            group[a, b] = c*((-1)**(level % 2))
    output = defaultdict(dict)
    for (level, h, k, i, j, letters, odd), group in groups.items():
        base = min(b for a, b in group)
        poly = PLANE.constant(0)
        for (a, b), c in group.items():
            pair = powers(a-b, odd) if a != b else PLANE.constant(1)
            poly += c*pair*X**(b-base)
        for (a, b), val in poly.terms():
            key = (int(a)+base+1, int(b)+h+1, k, i, j, letters)
            accumulate(output[level], key, rational(Poly(val), Poly(1)))
    return output


def weight(key):
    k, i, j, letters = key
    return 2*k+i+j+sum(3 if t in 'Gg' else 4 for t in letters)


@cache
def lower(k, letters):
    """Both Euler derivative sources, after removing the diagonal term.

    Each yielded row comprises the axis (x=0,y=1), offsets in x,y, the
    new triangle power and two extra log powers, remaining letters and
    an exact scalar. Lowercase letters use the reflected ladder.
    """
    terms = []
    if k:
        terms.append((0, 0, 0, k-1, 1, 0, letters, Q(k)))
        terms.append((1, 0, 0, k-1, 0, 1, letters, Q(k)))
    for pos, letter in enumerate(letters):
        rest = letters[:pos]+letters[pos+1:]

        def add(axis, degree, p, q, extra, polynomial):
            if letter.islower():
                # The reflected K is divided by z-b, hence the minus.
                sign = -1 if letter == 'k' else 1
                polynomial = [(dy, dx, sign*c) for dx, dy, c in polynomial]
                extra = extra.lower()
                p, q = q, p
                axis = 1-axis
            label = ''.join(sorted(rest+extra))
            for dx, dy, c in polynomial:
                terms.append((axis, dx, dy, degree, p, q, label, Q(c)))

        if letter in 'Gg':
            add(0, k, 1, 1, '', [(0, 1, -1)])
            add(1, k, 1, 1, '', [(1, 0, Q(-1, 2)), (0, 1, Q(-1, 2)), (0, 0, Q(1, 2))])
            add(1, k+1, 0, 0, '', [(a, b, Q(c, 2)) for a, b, c in DISCRIMINANT])
        elif letter in 'Kk':
            add(0, k+1, 1, 0, '', [(0, 1, Q(1, 2))])
            add(1, k, 0, 0, 'G', [(0, 0, Q(-3, 2))])
            add(1, k, 2, 1, '', [(0, 0, Q(1, 4))])
            add(1, k+1, 1, 0, '', [(1, 0, Q(1, 4)), (0, 1, Q(1, 4)), (0, 0, Q(-1, 4))])
        else:
            raise ValueError('Invalid ladder factor')
    return terms


def collapse(level, data):
    """Process decreasing weight, then decreasing distance to powers (-1,-1)."""
    work, queue, out = {}, [], {}

    def submit(a, b, k, i, j, letters, value):
        if not value:
            return
        key = (-weight((k, i, j, letters)), -abs(a)-abs(b), a, b, k, i, j, letters)
        if key not in work:
            heappush(queue, key)
        accumulate(work, key, value)

    for key, value in data.items():
        submit(*key, value)
    while queue:
        key = heappop(queue)
        coeff = work.pop(key, None)
        if coeff is None:
            continue
        _, _, a, b, k, i, j, letters = key
        if a == b == 0:
            accumulate(out, (k, i, j, letters), coeff)
            continue
        # The integer coordinates are one plus the actual exponents.
        # Solve for a shift of the first axis unless only the second differs.
        swap = a == 0
        r, n = (b, a) if swap else (a, b)
        forward = r > 0
        m = r-1 if forward else r
        x, y = (n, m) if swap else (m, n)
        u, v = (n, m+1) if swap else (m+1, n)
        w = S + Q(level) - Q(k+letters.upper().count('K'), 2)
        lhs = (m+n+w)*(m+n+2*w)
        rhs = m*(m+w)
        value = divide(coeff, lhs if forward else -rhs)
        if forward:
            submit(x, y, k, i, j, letters, multiply(value, rhs))
        else:
            submit(u, v, k, i, j, letters, multiply(value, -lhs))

        # Derivatives of the coefficients insert all lower log powers.
        for di, dj in ((1, 0), (0, 1), (2, 0), (0, 2), (1, 1)):
            if i < di or j < dj:
                continue
            count = comb(i, di)*comb(j, dj)
            factor = -count*(2*(m+n)+3*w if di+dj == 1 else 2)
            submit(u, v, k, i-di, j-dj, letters, multiply(value, factor))
            if (di if swap else dj) == 0:
                factor = count*(2*m+w if di+dj == 1 else 2)
                submit(x, y, k, i-di, j-dj, letters, multiply(value, factor))

        for axis, dx, dy, degree, p, q, label, c in lower(k, letters):
            same = axis == int(swap)
            scalar = -m if same else 2*m+n+2*w
            dm, dn = (-1, 0) if same else (2, 1)
            if swap:
                dm, dn = dn, dm
            scale = c/2
            submit(x+dx, y+dy, degree, i+p, j+q, label, multiply(value, scalar*scale))
            if i and dm:
                submit(x+dx, y+dy, degree, i+p-1, j+q, label, multiply(value, dm*i*scale))
            if j and dn:
                submit(x+dx, y+dy, degree, i+p, j+q-1, label, multiply(value, dn*j*scale))
    return out


@cache
def shift(level, term):
    """One row of the triangular shift from level+1 to level."""
    return collapse(level, {(x, y, *term): (Poly(c), Poly(1))
                            for x, y, c in DISCRIMINANT})


def transport(level, data):
    """Multiply by the discriminant or invert the triangular change over Q(s)."""
    while level < 1:
        new = {}
        while data:
            term = max(data, key=weight)
            row = shift(level, term)
            factor = divide(data[term], row[term])
            new[term] = factor
            for key, (num, den) in row.items():
                accumulate(data, key, multiply(factor, (-num, den)))
        data = new
        level += 1
    while level > 1:
        new = {}
        for term, factor in data.items():
            for key, pair in shift(level-1, term).items():
                accumulate(new, key, multiply(factor, pair))
        data = new
        level -= 1
    return data


def equations(rows):
    """All pole and finite equations as exact rows in level-one moment coefficients."""
    reduced = {}
    for level, data in plane_to_real(rows).items():
        for (k, i, j, letters), factor in transport(level, collapse(level, data)).items():
            reflected = ''.join(sorted(letters.swapcase()))
            if (reflected, j, i) < (letters, i, j):
                if letters.upper().count('K') % 2:
                    factor = -factor[0], factor[1]
                i, j, letters = j, i, reflected
            accumulate(reduced, (k, i, j, letters), factor)
    out = defaultdict(dict)
    for (k, i, j, letters), fraction in reduced.items():
        # G grows at most cubically in the logarithm at infinity. A
        # triangle or K/(z-b) forces convergence at the base point.
        low = 0 if k or 'K' in letters.upper() else -1-i-j-3*len(letters)
        terms = coefficients(*fraction, -low)
        for power in range(min(terms, default=0)+low, 1):
            for e, c in terms.items():
                if e+low <= power and c:
                    key = (k, i, j, power-e)
                    if letters:
                        key += (letters,)
                    out[power][key] = c
    return dict(sorted(out.items()))
