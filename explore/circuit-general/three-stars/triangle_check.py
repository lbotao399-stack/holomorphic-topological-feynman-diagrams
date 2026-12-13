"""Exact controls for the one-loop formulas and full polynomial contraction."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
import gzip
import json
from math import factorial, prod
from pathlib import Path
import sys

from flint import fmpq as Q

from combine import aggregate, combine, topology
from star import A, B, D, ctx, norm, partial, star

HERE = Path(__file__).resolve().parent


def require(test, what):
    if not test:
        raise ArithmeticError(what)


def laplacian(q, u, v, w):
    """Apply one quarter of the Euclidean Laplacian at z to a whole triangle."""
    value = star(q, u, v, w)
    da, db = partial(value, 0), partial(value, 1)
    daa, dab, dbb = partial(da, 0), partial(da, 1), partial(db, 1)
    p = B*daa.p + A*dbb.p + (A+B-1)*dab.p + q*D*(B*da.p + A*db.p)
    left = norm(p, value.a+1, value.b+1, value.d+2)
    if w == q-1:
        right = norm(ctx.constant(Q(-1, factorial(q-2))), u, v)
    else:
        other = star(q, u, v, w+1)
        right = norm(w*(w+1-q)*other.p, other.a, other.b, other.d)
    require(left == right, f'Laplacian failed at {(q, u, v, w)}')


def check_formulas():
    count = 0
    for q in range(2, 8):
        for u, v, w in product(range(1, q), repeat=3):
            if u+v+w > q:
                laplacian(q, u, v, w)
                count += 1
    return count


def check_graphical():
    """Compare with the separate single-valued integration and kernel solver."""
    sys.path.insert(0, str(HERE.parent/'graphical'))
    import gf
    import sv
    from rat import R
    count = 0
    for q in range(2, 8):
        lam = q-1
        cases = product(range(1, q), repeat=3) if q <= 4 else (
            (lam, lam, lam), (lam-1, lam, lam), (1, 1, lam), (2, 3, lam),
            (lam, lam-1, lam-1), (lam-1, lam-1, lam))
        for u, v, w in cases:
            if u+v+w <= q:
                continue
            direct = gf.VD.rational(lam, gf.edge_factor(u, v))
            edges = [('z', '0', u), ('z', '1', v)]
            for j in range(q-w):
                name = 'u%d' % j
                edges = [(name if a == 'z' else a, b, power) for a, b, power in edges]
                edges.append(('z', name, lam))
                bound = gf.bounds_for(edges, lam)
                direct = gf.append_particular(direct).symmetrize()
                direct, _ = gf.fix_kernel(direct, bound)
            factor = Fraction(factorial(lam-1)**(q-w)*factorial(q-w-1), factorial(w-1))
            explicit = direct.explicit().scale(factor)
            p, a, b, d = star(q, u, v, w)
            derived = sv.SVF()
            for powers, c in p.terms():
                m, n, i, j, k = map(int, powers)
                r = gf.edge_factor(a-m, b-n)*R({(0, 0): Fraction(str(c))}, (0, 0, 0, 0, 2*d+k))
                require(i+j+k <= 1, 'Unexpected transcendental degree')
                if k:
                    derived += sv.SVF.rat(r, '01') - sv.SVF.rat(r, '10')
                else:
                    derived += sv.SVF.rat(r, '0' if i else '1' if j else '')
            require((explicit-derived).iszero(), f'Graphical check failed at {(q, u, v, w)}')
            count += 1
    return count


def check_combination(path):
    """Substitute formal rational values before and after aggregating every original row."""
    record = json.loads(gzip.decompress(path.read_bytes()))
    arms, _ = topology(record['core_edges'])
    q = record['q']
    weights, denominator = aggregate(record)
    combined = combine(q, weights, denominator)
    for point in ((2, 3, 5, -1, 4), (3, 1, -2, 4, 7)):
        x, y, logx, logy, t = map(Q, point)
        delta = (1-x-y)**2 - 4*x*y
        values = {}
        direct = Q(0)
        for powers, c in record['terms']:
            beta = [q-k for k in powers]
            term = int(c)*prod(factorial(k-1) for k in beta)
            for z, h0, h1 in arms:
                key = (beta[h0], beta[h1], beta[z])
                if key not in values:
                    p, a, b, d = star(q, *key)
                    values[key] = p(*point) / (x**a*y**b*delta**d)
                term *= values[key]
            direct += term
        direct /= record['denominator'] * factorial(q-1)
        obtained = sum(Q(c)*x**m*y**n*delta**d*t**k*logx**i*logy**j
                       for m, n, d, k, i, j, c in combined)
        require(direct == obtained, f'Contraction differs at {point}')
    return dict(index=record['index'], original=len(record['terms']), products=len(weights),
                distinct_stars=len(values), combined=len(combined), formal_points=2)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('archives', type=Path, nargs='*')
    parser.add_argument('--graphical', action='store_true')
    args = parser.parse_args()
    print('Exact Laplacian identities', check_formulas(), flush=True)
    if args.graphical:
        print('Graphical functions', check_graphical(), flush=True)
    for archive in args.archives:
        print(json.dumps(check_combination(archive)), flush=True)
