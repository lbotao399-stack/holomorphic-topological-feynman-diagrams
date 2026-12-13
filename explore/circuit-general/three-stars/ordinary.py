"""Finite-part plane periods with poles only at zero, one, infinity.

ordinary(i,j,k,l,n,p,q) returns the exact coefficient dictionary in mzv.py
format. labels(...) instead uses '1', 'z3', 'z3*z3', ... keys. The measure
is dRe(z) dIm(z)/pi. Excise radius eps circles at 0,1 and cut off the plane
at radius 1/eps about 0, retaining the coefficient of eps^0 log(eps)^0.
Integrand: z^i (z-1)^j b^k (b-1)^l (P01-P10)^n P0^p P1^q, b=conj(z).
Here P0=log(z*b), P1=log((1-z)*(1-b)), P01-P10=4i D(z).

A single-valued z primitive H gives the integral by Stokes. In the local
coordinates u=z, 1-z, 1/z respectively, the finite part is
  -[u^0 v^-1] H(u) + [u^0 v^-1] H(1-u) + [u^0 v^1] H(1/u),
v=conj(u), always with logarithms set to zero. In the tensor expansion
the separate log u and log v occur only as log(uv), so we may take their
constant terms separately. In particular no finite-part transformation
is assumed under any change that would distort the excised disks.
"""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import os
import sys
from operator import index

# Weight six in the integrand, at most seven after taking the primitive.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'graphical'))
os.environ.setdefault('SV_WMAX', '7')
import expand
import mzv
import rat
import sv
from sv import SVF

if sv.WMAX < 7:
    raise RuntimeError('The cubic Bloch–Wigner term requires SV_WMAX >= 7')



@lru_cache(None)
def product(n, p, q):
    """Shuffle expansion in the graphical word convention."""
    h = SVF.rat(rat.ONE)
    for power, atom in ((n, SVF.rat(rat.ONE, '01')-SVF.rat(rat.ONE, '10')),
                        (p, SVF.rat(rat.ONE, '0')), (q, SVF.rat(rat.ONE, '1'))):
        for _ in range(power):
            h = h * atom
    return h


@lru_cache(20000)
def _rational(i, j):
    return rat.x_power(i)*rat.xm1_power(j)


@lru_cache(25000)
def _coeffs(r, target):
    """Univariate Laurent terms through target, with their L-word offsets."""
    assert r.den[1] == r.den[3] == r.den[4] == 0 and all(not b for a, b in r.num)
    return tuple((target-a, c) for (a, _), c in expand._rat_series(r, target).items())


@lru_cache(100000)
def _moment(r, w, target):
    terms = _coeffs(r, target)
    if not terms:
        return 0
    series = expand._L_series(w, max(k for k, _ in terms))
    return sum(v * series.get((0, k), 0) for k, v in terms)


@lru_cache(500)
def _tensor(w):
    return tuple((s, v, c) for (s, v), c in sv.tensor(w).items())


def _holomorphic_slice(h):
    """Take [u^0 log^0(u)] and leave a linear combination of L_s(v)."""
    out = {}
    for w, m, r in h.terms():
        for s, v, c in _tensor(w):
            a = _moment(r, v, 0)
            if a:
                out[s] = mzv.add(out.get(s, {}), mzv.mul(c, {m: a}))
    return tuple((s, c) for s, c in out.items() if c)


@lru_cache(4096)
def _charts(i, j, n, p, q):
    f = product(n, p, q).mulrat(_rational(i, j))
    h = f.int_z()
    if h.has_w_poles() or not (h.dz()-f).iszero():
        raise ArithmeticError('incorrect z primitive')
    return tuple(_holomorphic_slice(a) for a in (h, expand.svf_1mz(h), expand.svf_inv(h)))


@lru_cache(100000)
def _ordinary(i, j, k, l, n, p, q):
    if min(n, p, q) < 0 or n+p+q > 3:
        raise ValueError('n,p,q must be nonnegative and sum to at most three')
    if i == k and j == l and n % 2:
        return ()
    s = _rational(k, l)
    result = {}
    for chart, r, power, sign in zip(_charts(i, j, n, p, q),
                                    (s, expand.r_1mx(s), expand.r_inv(s)),
                                    (-1, -1, 1), (-1, 1, 1)):
        for w, c in chart:
            m = _moment(r, w, power)
            if m:
                result = mzv.add(result, c, sign*m)
    return tuple(sorted((key, Fraction(v)) for key, v in result.items() if v))


def ordinary(i, j, k, l, n=0, p=0, q=0):
    """Return a fresh exact mzv dictionary. Arguments are integer powers."""
    return dict(_ordinary(*map(index, (i, j, k, l, n, p, q))))


def labels(i, j, k, l, n=0, p=0, q=0):
    return {'*'.join(m) or '1': v for m, v in ordinary(i, j, k, l, n, p, q).items()}


def reference(i, j, k, l, n=0, p=0, q=0):
    """Slow unsplit replay using the complete single-valued logarithmic expansion."""
    u = _rational(i, j)*_rational(k, l).swap()
    h = product(n, p, q).mulrat(u).int_z()
    zero = expand.expand0(h, -1).get((0, 0, -1), {})
    one = expand.expand0(expand.svf_1mz(h), -1).get((0, 0, -1), {})
    inf = expand.expand0(expand.svf_inv(h), 1).get((0, 0, 1), {})
    return mzv.add(mzv.add(inf, one), zero, -1)


def simple_table():
    """All twenty rows, each ordered as 00, 01, 10, 11."""
    poles = [(-1, 0), (0, -1)]
    for n in range(4):
        for p in range(4-n):
            for q in range(4-n-p):
                yield ((n, p, q), [labels(*a, *b, n, p, q) for a in poles for b in poles])


def check():
    """Exact primitive, residue, antiholomorphic primitive and disk checks."""
    from math import factorial, comb
    from itertools import product as cartesian
    from collections import Counter

    counts = Counter()

    # For z^i b^k/(z-1) log^p|z|^2 only one of r<1 and r>1
    # contributes angular mean. Its finite radial part is the expression
    # below, including zero for the pure logarithmic radial primitive.
    for i, k, p in cartesian(range(-3, 4), range(-3, 4), range(4)):
        c = Fraction(-(-1)**p * factorial(p), (k+1)**(p+1)) if k != -1 else 0
        assert ordinary(i, -1, k, 0, 0, p) == ({(): c} if c else {})
        assert not ordinary(i, 0, k, 0, 0, p)
        counts['elementary'] += 2

    # Complete Laurent expansions in the original graphical library.
    # The antiholomorphic primitive gives an independent boundary calculation.
    for n, p, q in cartesian(range(4), repeat=3):
        if n+p+q > 3:
            continue
        for i, j, k, l in ((-1, 0, -1, 0), (-1, 0, 0, -1),
                           (0, -1, -1, 0), (0, -1, 0, -1), (-1, -1, -1, -1),
                           (-2, 1, -2, 1), (2, -3, 0, -1), (0, 0, 0, 0),
                           (2, 1, -2, 1), (-1, -2, 1, -2)):
            args = i, j, k, l, n, p, q
            a = ordinary(*args)
            assert a == reference(*args), ('reference', args)
            f = product(n, p, q).mulrat(_rational(i, j)*_rational(k, l).swap())
            h = f.int_zb()
            assert (h.dzb() - f).iszero()
            zero = expand.expand0(h, -1).get((0, -1, 0), {})
            one = expand.expand0(expand.svf_1mz(h), -1).get((0, -1, 0), {})
            inf = expand.expand0(expand.svf_inv(h), 1).get((0, 1, 0), {})
            assert a == mzv.add(mzv.add(inf, one), zero, -1), ('conjugate primitive', args)
            assert a == mzv.scal(ordinary(k, l, i, j, n, p, q), (-1)**n)
            counts['both_primitives_and_conjugation'] += 1
            # Inversion deforms the cut at 1. Require local integrability there.
            if j+l+n+p >= -1:
                b = {}
                for r in range(q+1):
                    t = ordinary(-2-i-j, j, -2-k-l, l, n, p+r, q-r)
                    b = mzv.add(b, t, (-1 if (j+l+n+p+r) & 1 else 1)*comb(q,r))
                assert a == b, ('inversion', args, a, b)
                counts['inversion'] += 1
            # Reflection deforms the outer cut. Require integrability at infinity.
            if i+j+k+l-n < -2:
                sgn = -1 if (i+j+k+l+n) & 1 else 1
                assert a == mzv.scal(ordinary(j, i, l, k, n, q, p), sgn)
                counts['reflection'] += 1

    for args, value in (((-1, 0, 0, -1, 1), {'z3': -6}),
                        ((-1, -1, -1, -1, 2), {'z5': -40}),
                        ((-1, 0, 0, -1, 3), {'z7': 63})):
        assert labels(*args) == value
        counts['zeta_values'] += 1
    counts['simple_pole_entries'] = sum(len(row) for _, row in simple_table())
    assert counts['simple_pole_entries'] == 80
    return dict(counts)


if __name__ == '__main__':
    import json
    if sys.argv[1:] == ['--table']:
        table = {str(k): [{m: str(c) for m, c in x.items()} for x in row]
                 for k, row in simple_table()}
        print(json.dumps(table, indent=2))
    else:
        print(json.dumps(check(), indent=2))
