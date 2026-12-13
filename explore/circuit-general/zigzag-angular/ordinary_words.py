"""Exact circular finite parts on the complex plane for simple-pole words.

labels(i,j,k,l,n,p,q,factor) uses measure dRe(z) dIm(z)/pi and integrand
  z^i (z-1)^j b^k (b-1)^l F^n X^p Y^q factor, b=conjugate(z).
The pole pairs (i,j) and (k,l) are each (-1,0) or (0,-1).
The last argument is a string of up to two letters from G,K,g,k. Lower
case means evaluation at 1-z. The maximum numerator weight is eight
with SV_WMAX=9, six with SV_WMAX=7.

Shuffle gives F=P01-P10, G=P010 and K=P0100-P0010. For poles a,c in
{0,1}, a z primitive of P_w/((z-a)(b-c)) is P_{wa}/(b-c). Stokes gives
the regularized value of P_{wa} at infinity minus its value at c. The
regularized value at zero is zero because wa is nonempty. At infinity
1/(b-c) has leading coefficient 1/b. In each local chart all remaining
terms of the polylogarithm have nonnegative powers, so only these
constant terms are needed. Use disks of radius eps at zero and one and
radius 1/eps for the outer boundary as in ../three-stars/ordinary.md.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
import json
from operator import index
import os
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE/'graphical'))
os.environ.setdefault('SV_WMAX', '9')
import mzv
import sv
from boundary_words import word_product

if sv.WMAX < 7:
    raise RuntimeError('The ordinary word primitives require SV_WMAX >= 7')

POLES = {(-1, 0): '0', (0, -1): '1'}
WEIGHT = {'': 0, 'G': 3, 'K': 4}


@lru_cache(None)
def _boundary(primitive, c):
    value = sv.trans_inv(primitive).get('', {})
    if c == '1':
        value = mzv.add(value, sv.value_at_1(primitive), -1)
    return value


@lru_cache(None)
def _integral(a, c, n, p, q, factor):
    if len(factor) > 2 or any(h not in 'GKgk' for h in factor):
        raise ValueError('Use up to two letters from G,K,g,k')
    weight = 2*n+p+q+sum(WEIGHT[h.upper()] for h in factor)
    if min(n, p, q) < 0 or weight > min(8, sv.WMAX-1):
        raise ValueError(f'Use nonnegative powers and numerator weight <= {min(8, sv.WMAX-1)}')
    out = {}
    for w, label, multiplicity in word_product(n, p, q, factor):
        out = mzv.add(out, mzv.mul({label: multiplicity}, _boundary(w+a, c)))
    return tuple(sorted(('*'.join(m) or '1', Fraction(v)) for m, v in out.items() if v))


def labels(i, j, k, l, n=0, p=0, q=0, factor=''):
    """Return a fresh string-keyed dictionary of rational coefficients."""
    try:
        a, c = POLES[i, j], POLES[k, l]
    except KeyError as error:
        raise ValueError('Expected a single simple pole in each variable') from error
    return dict(_integral(a, c, index(n), index(p), index(q), ''.join(sorted(factor))))


def cases(extended=False):
    factors, limit = WEIGHT, 6
    if extended:
        if sv.WMAX < 9:
            raise ValueError('The extended checks require SV_WMAX >= 9')
        factors = {''.join(fs): sum(WEIGHT[h.upper()] for h in fs)
                   for r in range(3) for fs in combinations_with_replacement('GKgk', r)}
        limit = 8
    for factor, d in factors.items():
        for n in range((limit-d)//2+1):
            for p in range(limit+1-d-2*n):
                for q in range(limit+1-d-2*n-p):
                    for (i, j), (k, l) in product(POLES, repeat=2):
                        yield i, j, k, l, n, p, q, factor


def check(extended=False):
    """Rebuild the unsimplified factors and compare both primitive directions."""
    import expand
    import rat
    sys.path.insert(0, str(BASE/'three-stars'))
    import ordinary
    poly = lambda w: sv.SVF.rat(rat.ONE, w)
    x, y = poly('0'), poly('1')
    s2, s3, s4 = (poly(w).scale(-1) for w in ('10', '100', '1000'))
    f = s2.scale(2)+x*y
    g = s3.scale(2)-x*s2
    k4 = s4.scale(6)-(x*s3).scale(3)+(x*x*s2).scale(Fraction(1, 2))
    assert (f.swap()+f).iszero() and (g.swap()-g).iszero() and (k4.swap()+k4).iszero()
    atoms = {'G': g, 'K': k4, 'g': expand.svf_1mz(g), 'k': expand.svf_1mz(k4)}
    outputs, channels = Counter(), Counter()
    overlap = nonzero = 0
    for args in cases(extended):
        i, j, k, l, n, p, q, factor = args
        value = labels(*args)
        outputs[factor or 'unit'] += 1
        nonzero += int(bool(value))
        channels.update(value.keys())
        if not factor and n+p+q <= 3:
            assert value == ordinary.labels(i, j, k, l, n, p, q)
            overlap += 1
        swap = labels(k, l, i, j, n, p, q, factor)
        assert value == {m: (-1)**(n+factor.upper().count('K'))*v for m, v in swap.items()}
        reflected = labels(j, i, l, k, n, q, p, factor.swapcase())
        assert value == {m: (-1)**n*v for m, v in reflected.items()}, args
        h = poly('')
        for name in factor:
            h = h*atoms[name]
        for atom, power in ((x, p), (y, q), (f, n)):
            for _ in range(power):
                h = h*atom
        integrand = h.mulrat(rat.x_power(i)*rat.xm1_power(j)*
                             rat.y_power(k)*rat.ym1_power(l))
        for inverse, derivative, local, outer in (
                ('int_z', 'dz', (0, 0, -1), (0, 0, 1)),
                ('int_zb', 'dzb', (0, -1, 0), (0, 1, 0))):
            primitive = getattr(integrand, inverse)()
            assert (getattr(primitive, derivative)()-integrand).iszero()
            zero = expand.expand0(primitive, -1).get(local, {})
            one = expand.expand0(expand.svf_1mz(primitive), -1).get(local, {})
            inf = expand.expand0(expand.svf_inv(primitive), 1).get(outer, {})
            result = mzv.add(mzv.add(inf, one), zero, -1)
            assert value == {'*'.join(m) or '1': v for m, v in result.items()}, (args, inverse)
    assert overlap == 80
    return dict(by_factor=dict(outputs), total=sum(outputs.values()), nonzero=nonzero,
                both_primitives=sum(outputs.values()), previous_table=overlap,
                channel_counts=dict(sorted(channels.items())))


if __name__ == '__main__':
    if sys.argv[1:] == ['--table']:
        table = [[args, {m: str(c) for m, c in labels(*args).items()}] for args in cases()]
        print(json.dumps(table, separators=(',', ':')))
    else:
        print(json.dumps(check('--extended' in sys.argv[1:]), indent=2))
