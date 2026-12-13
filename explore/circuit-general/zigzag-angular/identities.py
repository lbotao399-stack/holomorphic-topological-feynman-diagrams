"""Verify all convergent two-loop triangle spectra from dimension 4 through 14.

This file takes the candidate coefficient lists from spectral.py. It does
not use the residue derivation to check them. The independent Poisson
equations and endpoint tests are explained in identities.md.

    python -B identities.py
"""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path
import json
import sys

from spectral import A, B, C, L, Q, W, X, Y, spec, spectral, swap

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'three-stars'))
from star import star

ZERO = C.constant(0)
H = A*B*W


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def valid(q, t):
    a, b, c, d, e = t
    return (0 <= min(t) and max(t) < q and a+b+c > q and c+d+e > q
            and b+c+d < 2*q and sum(t) > 2*q)


@lru_cache(None)
def states(q):
    return [t for t in product(range(1, q), repeat=5) if valid(q, t)]


def step(t, up=(), down=()):
    return tuple(x + up.count(i) - down.count(i) for i, x in enumerate(t))


def alpha(q, a):
    return Q(factorial(q-a-1), factorial(a-1))


def key(q, t):
    a, b, c, d, e = t
    return spec(q, a, c, e, b, d)


def factor(q, t):
    return prod(alpha(q, t[j]) for j in (0, 2, 4))


def scale(c, vector):
    return tuple(c*v for v in vector)


def add(*vectors):
    return tuple(sum(row, ZERO) for row in zip(*vectors, strict=True))


def equal(left, right, message):
    check(all(a == b for a, b in zip(left, right, strict=True)), message)


@lru_cache(None)
def candidate(q, poles, end):
    p = spectral(q, poles, end)
    check(p[0] + swap(p[0]) == ZERO, 'rational reflection')
    for i in range(1, len(p)):
        other = sum(p[j]*L**(j-i)*Q(1, factorial(j-i)) for j in range(i, len(p)))
        check(swap(p[i]) == (-1)**i*other, 'polylogarithm reflection')
    return p


@lru_cache(None)
def common(q, poles, end):
    # D_q = A^(q-2) B^(q-1) W^(2q-3). Return the six coefficients of D_q F.
    p = candidate(q, poles, end)
    return (p[0],) + scale(B**(q-1), p[1:])


@lru_cache(None)
def triangle(q, u, v, w):
    """Express the lower-loop triangle in the word basis, retaining its denominator."""
    p, i, j, r = star(q, u, v, w)
    out = [ZERO]*6
    for powers, coefficient in p.terms():
        a, b, k, l, t = map(int, powers)
        check(l+t <= 1, 'one-loop word degree')
        z = coefficient*A**a*B**b*L**k
        if t:
            out[2] += 2*z
            out[1] -= L*z
        elif l:
            out[1] -= W*z
        else:
            out[0] += W*z
    return out, i, j, 2*r+1


def value(q, t):
    if min(t):
        return scale(factor(q, t), common(q, *key(q, t)))
    # A missing radial power leaves a two-denominator convolution.
    a, b, c, d, e = t
    if not b:
        h = a+c-q
        ratio = alpha(q, a)*alpha(q, c)/alpha(q, h)
        p, i, j, w = triangle(q, d, h, e)
    else:
        check(not d, 'unexpected vanishing path power')
        h = c+e-q
        ratio = alpha(q, c)*alpha(q, e)/alpha(q, h)
        p, i, j, w = triangle(q, b, a, h)
    check(i <= q-2 and j <= q-1 and w <= 2*q-3, 'triangle denominator')
    return scale(ratio*A**(q-2-i)*B**(q-1-j)*W**(2*q-3-w), p)


def differentiate(p, a, b, w, axis):
    """Derivative in X or Y, increasing every denominator exponent by one."""
    other = Y if axis == 0 else X
    jet = other*B*W
    pole = A*(1-other)*W
    power = -a*jet + b*pole + (2*axis-1)*w*A*B
    out = []
    for n, v in enumerate(p):
        r = H*v.derivative(axis) + jet*v.derivative(2) + power*v
        if not n:
            if axis == 0:
                r += pole*p[1]
            else:
                r += pole*sum(c*L**(k-1)*Q(1, factorial(k-1))
                              for k, c in enumerate(p) if k)
        if axis == 0 and n and n+1 < len(p):
            r += jet*p[n+1]
        out.append(r)
    return out


@lru_cache(None)
def partials(q, poles, end):
    p = common(q, poles, end)
    return tuple(differentiate(p, q-2, q-1, 2*q-3, axis) for axis in (0, 1))


@lru_cache(None)
def laplace(q, poles, end):
    """D_q H^2 times one fourth of the radial Laplacian."""
    dx, dy = partials(q, poles, end)
    dxy = differentiate(dy, q-1, q, 2*q-2, 0)
    return add(dxy, scale(-(q-1)*A*B, add(dx, scale(-1, dy))))


def poisson(q, count):
    for t in states(q):
        a, b, c, d, e = t
        left = scale(factor(q, t), laplace(q, *key(q, t)))
        if e < q-1:
            right = scale(e*(e+1-q)*H**2, value(q, step(t, (4,))))
            count['raised'] += 1
        else:
            p, m, n, w = triangle(q, b, a, c)
            exponents = (q-d-m, q+1-n, 2*q-1-w)
            pos = prod(x**max(r, 0) for x, r in zip((A, B, W), exponents))
            neg = prod(x**max(-r, 0) for x, r in zip((A, B, W), exponents))
            left = scale(neg, left)
            right = scale(-pos*Q(1, factorial(q-2)), p)
            count['contracted'] += 1
        equal(left, right, ('Poisson', q, t))


@lru_cache(None)
def series(n, length):
    """Coefficients of X^r, and of Y^r times powers of L, ignoring signs."""
    return tuple((Q(1, r**n), tuple(Q(1, r**j * factorial(n-j)) for j in range(1, n+1)))
                 for r in range(1, length+1))


@lru_cache(None)
def local_log(order, k):
    return (-sum((X**i + Y**i)*Q(1, i) for i in range(1, order+1)))**k


def growth(q, poles, end):
    p = candidate(q, poles, end)
    # At z=1 every word has a factor B^(q-1) and at most logarithmic growth.
    # Substitute X -> 1-X, Y -> 1-Y in the rational term and expand L.
    order = 2*q-3
    local = defaultdict(dict)
    for powers, v in p[0].compose(1-X, 1-Y, L).terms():
        i, j, k = map(int, powers)
        if i+j+k <= order:
            local[k][i, j, 0] = v
    if local:
        test = sum(C.from_dict(d)*local_log(order, k) for k, d in local.items())
        check(all(sum(t) > order for t, _ in test.terms()), ('unit', q, poles, end))

    # At zero test total powers <= low. At infinity test powers >= high
    # using the reciprocal expression for S_n. The word part still has
    # to be multiplied by B^(q-1), of degree 2*(q-1).
    low = 2*q-5
    high = 6*q-9
    gate = high-2*(q-1)
    origin = defaultdict(Q)
    infinity = defaultdict(Q)
    for n, v in enumerate(p[1:], 1):
        for powers, a in v.terms():
            i, j, k = map(int, powers)
            if i+j < low:
                for r, (u, coeffs) in enumerate(series(n, low-i-j), 1):
                    origin[i+r, j, k] += a*u
                    for t, m in enumerate(coeffs, 1):
                        origin[i, j+r, k+n-t] -= (-1)**t*a*m
            if i+j >= gate:
                infinity[i, j, k+n] -= a*Q(1, factorial(n))
                for r, (u, coeffs) in enumerate(series(n, i+j-gate), 1):
                    infinity[i-r, j, k] += (-1)**(n+1)*a*u
                    for t, m in enumerate(coeffs, 1):
                        infinity[i, j-r, k+n-t] += a*m
    if low >= 0:
        val = p[0] + C.from_dict(dict(origin))*B**(q-1)
        check(all(t[0]+t[1] > low for t, _ in val.terms()), ('zero', q, poles, end))
    shift = max(0, -min((min(i, j) for i, j, k in infinity), default=0))
    tail = {(i+shift, j+shift, k): v for (i, j, k), v in infinity.items() if v}
    val = p[0]*A**shift + C.from_dict(tail)*B**(q-1)
    check(all(t[0]+t[1] < high+2*shift for t, _ in val.terms()),
          ('infinity', q, poles, end))


def shifts(q, count):
    for t in states(q):
        a, b, c, d, e = t
        reflected = (e, 2*q-c-d-e, c, 2*q-a-b-c, a)
        if min(reflected) > 0:
            p = sum(reflected)-2*q-e
            equal(scale(A**max(-p, 0), value(q, t)),
                  scale(A**max(p, 0), value(q, reflected)), ('inversion', q, t))
            count['inversion'] += 1
            for side in range(2):
                i, j, k, l, m = t if side == 0 else t[::-1]
                h = i+j+k-q
                u = (q-j, q-i, h, l, m)
                if side:
                    u = u[::-1]
                p = q-i-j if side else 0
                g = alpha(q, i)*alpha(q, j)*alpha(q, k)/alpha(q, h)
                equal(scale(A**max(-p, 0), value(q, t)),
                      scale(g*A**max(p, 0), value(q, u)), ('split', q, t, side))
                count['split'] += 1
        for i, j, k in ((0, 1, 3), (4, 3, 1)):
            if t[i]+1 >= q or c+1 >= q:
                continue
            row = [(t, 2*q-t[i]-2*t[j]-c),
                   (step(t, (i,), (j,)), -t[i]),
                   (step(t, (i,)), t[i]*(A if i else 1)),
                   (step(t, (2,), (j,)), -c),
                   (step(t, (2,), (k,)), c)]
            if all(valid(q, u) for u, _ in row):
                total = add(*(scale(v, value(q, u)) for u, v in row))
                check(not any(total), ('radial', q, t, i))
                count['radial'] += 1


def dimension(q, count):
    # Edge indices 0..4 denote powers a,b,c,d,e. The four rows give the
    # Gaussian determinant, and the three negative squared-distance derivatives.
    rows = [((0, 3), (0, 4), (1, 3), (1, 4), (0, 2), (1, 2), (2, 3), (2, 4)),
            ((0, 2, 4),),
            ((0, 1, 2), (0, 1, 3), (0, 1, 4), (0, 2, 3)),
            ((4, 3, 2), (4, 3, 1), (4, 3, 0), (4, 2, 1))]
    for t in states(q-1):
        dx, dy = partials(q-1, *key(q-1, t))
        g = factor(q-1, t)
        da = scale(g, add(scale(X-1, dx), scale(1-Y, dy)))
        db = scale(g, add(scale(-X, dx), scale(Y, dy)))
        lifted = scale(H*W, value(q-1, t))
        ds = add(scale(2*(q-1)-sum(t), lifted), scale(-A, da), scale(-B, db))
        answers = (lifted, scale(-1, db), scale(-1, ds), scale(-1, da))
        for j, row in enumerate(rows):
            actual = add(*(scale(prod(t[i] for i in r), value(q, step(t, r))) for r in row))
            equal(answers[j], actual, ('dimension shift', q, t, j))
            count['dimension'] += 1


def run():
    results = {}
    for q in range(2, 8):
        spectra = sorted({key(q, t) for t in states(q)})
        counts = defaultdict(int, powers=len(states(q)), spectra=len(spectra))
        for poles, end in spectra:
            growth(q, poles, end)
        poisson(q, counts)
        shifts(q, counts)
        if q > 2:
            dimension(q, counts)
        results[str(q)] = dict(counts)
        print(q, results[str(q)], flush=True)
        for method in (candidate, common, partials, laplace):
            method.cache_clear()
    return results


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='Save the checked counts')
    args = parser.parse_args()
    receipt = HERE / 'identities.json'
    results = run()
    if args.write:
        receipt.write_text(json.dumps(results, sort_keys=True, indent=2)+'\n')
    else:
        check(results == json.loads(receipt.read_text()), 'receipt mismatch')
