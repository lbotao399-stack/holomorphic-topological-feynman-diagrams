"""Independent local and global exact checks for boundary.py."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from itertools import product
from math import comb, factorial
from random import Random

from boundary import boundary, parts


def choose(a, k):
    if a < 0:
        return (-1)**k * comb(k-a-1,k)
    return comb(a,k)


@lru_cache(maxsize=None)
def angular(a, r):
    """Sum the residue at zero and half the two equal residues at t=+/-1."""
    if r == 0:
        return Fraction(a == 0)
    inner = (-1)**r*comb(r-1-a,r-1) if a <= 0 else 0
    # Around t=1 expand t^(2a-1)/(t^2-1)^r=(1+s)^(2a-1)/(s^r*(2+s)^r).
    return inner + sum(Fraction(choose(2*a-1,r-1-u)*choose(-r,u), 2**(r+u))
                       for u in range(r))


def multiply(x,y,d):
    result = defaultdict(Fraction)
    for (a,b), u in x.items():
        for (c,e), v in y.items():
            if a+b+c+e <= d:
                result[a+c,b+e] += u*v
    return {k:v for k,v in result.items() if v}


def reference(i,j,k,l,r,n,p,q):
    """Use three direct charts z, z-1, z^(-1) and bivariate Taylor products."""
    values = []
    for chart in (0,1,2):
        if chart == 0:
            a, c, s, js, ls, t, log, vanishes = i,k,(-1)**((j+l)&1),j,l,-1,q,p
        elif chart == 1:
            a, c, s, js, ls, t, log, vanishes = j,l,1,i,k,1,p,q
        else:
            a, c, s, js, ls, t, log, vanishes = i+j,k+l,1,j,l,-1,q,p
        direction = -1 if chart == 2 else 1
        d = direction*(r-1-a-c)
        if vanishes or d < n+log:
            values.append(Fraction(0))
            continue
        # Rational factors (1+t*x)^js and (1+t*y)^ls.
        result = {(u,v):s*choose(js,u)*choose(ls,v)*t**(u+v)
                  for u in range(d+1) for v in range(d+1-u)}
        f, g = {}, {}
        for m in range(1,d+1):
            f[m,0] = Fraction((2 if chart == 0 else -2)*(-t)**m,m*m)
            f[0,m] = -f[m,0]
            g[m,0] = g[0,m] = Fraction(-(-t)**m,m)
        for factor in [f]*n+[g]*log:
            result = multiply(result,factor,d)
        values.append(sum((v*angular(a+direction*u,r)
                           for (u,b),v in result.items() if u+b==d), Fraction(0)))
    return tuple(values)


def swap(term):
    i,j,k,l,r,n,p,q = term
    return (k,l,i,j,r,n,p,q), (-1)**(r+n)


def dz(term):
    i,j,k,l,r,n,p,q = term
    if i:
        yield i,(i-1,j,k,l,r,n,p,q)
    if j:
        yield j,(i,j-1,k,l,r,n,p,q)
    if r:
        yield -r,(i,j,k,l,r+1,n,p,q)
    if n:
        yield n,(i,j-1,k,l,r,n-1,p+1,q)
        yield -n,(i-1,j,k,l,r,n-1,p,q+1)
    if p:
        yield p,(i-1,j,k,l,r,n,p-1,q)
    if q:
        yield q,(i,j-1,k,l,r,n,p,q-1)


def mixed(term):
    """Integral of the b derivative of the z derivative of the given term."""
    return sum(c*swap(t)[1]*boundary(*swap(t)[0]) for c,t in dz(term))



@lru_cache(maxsize=None)
def half_gamma(m):
    """Gamma(m+1/2) divided by sqrt(pi), for arbitrary integer m."""
    if m < 0:
        return Fraction((-4)**(-m)*factorial(-m), factorial(-2*m))
    return Fraction(factorial(2*m),4**m*factorial(m))


@lru_cache(maxsize=None)
def disk(a,c,r):
    """Direct area moments on the strip-cut unit disk at radial degree -2."""
    assert a+c-r == -2
    total = Fraction(0)
    for u in range(a+1):
        for v in range(c+1):
            x, y = a+c-u-v, u+v-r
            if x%2 or y%2:
                continue
            coef = comb(a,u)*comb(c,v)*(-1)**((v+y//2)&1)
            total += coef*half_gamma(x//2)*half_gamma(y//2)
    return total/(1<<r)


def disk_test():
    """For polynomial numerators the outer and zero disks have equal constants."""
    count = nonzero = 0
    for i,j,k,l in product(range(4),repeat=4):
        for r in range(1,14):
            # Expand at 1 before differentiating. Only a+c = r-1 contributes.
            value = Fraction(0)
            for u in range(i+1):
                a,c = u+j,r-1-u-j
                if not l <= c <= l+k:
                    continue
                diff = -r*disk(a,c,r+1)
                if a:
                    diff += a*disk(a-1,c,r)
                value -= comb(i,u)*comb(k,c-l)*diff
            assert value == boundary(i,j,k,l,r)
            if j == l == 0:
                assert value == Fraction((-1)**(r+1)*comb(k,r-1),2)
            nonzero += int(bool(value))
            count += 1
    return count,nonzero


def test():
    assert boundary(0,0,0,0,1) == Fraction(1,2)
    assert parts(0,0,-1,0,0) == (1,0,1)
    assert parts(0,0,0,-1,0) == (0,1,1)
    # The deleted strip leaves the finite part -1/2 on each disk for
    # d_z(1/(z-b)) = 1/(4 Im(z)^2). Both disk subtractions have this sign.
    assert parts(0,0,0,0,1) == (Fraction(-1,2),)*3
    rng = Random(4368)
    degrees = [(n,p,q) for n in range(4) for p in range(4-n) for q in range(4-n-p)]
    count = mixed_count = degree_count = 0
    nonzero = [0,0,0]
    for n,p,q in degrees:
        for turn in range(96):
            i,j,k,l = (rng.randint(-4,4) for _ in range(4))
            r = turn%12
            term = (i,j,k,l,r,n,p,q)
            if turn < 24:
                values = parts(*term)
                assert values == reference(*term), (term,values,reference(*term))
                assert boundary(*term) == values[2]-values[0]-values[1]
                count += 1
                for a,v in enumerate(values):
                    nonzero[a] += int(bool(v))
            reflected,sign = swap(term)
            assert mixed(term) == sign*mixed(reflected), term
            mixed_count += 1
            assert (boundary(i+1,j,k,l,r,n,p,q)-boundary(i,j+1,k,l,r,n,p,q)
                    == boundary(*term))
            if r:
                assert (boundary(i+1,j,k,l,r,n,p,q)-boundary(i,j,k+1,l,r,n,p,q)
                        == boundary(i,j,k,l,r-1,n,p,q))
                degree_count += 1
            degree_count += 1
    disk_cases,disk_nonzero = disk_test()
    return dict(direct_disk_integrals=disk_cases,disk_nonzero=disk_nonzero,
                direct_angular_cases=count,nonzero_by_circle=nonzero,
                mixed_derivative_commutations=mixed_count, rational_identities=degree_count)


def ordinary_test():
    """Independent single-valued primitive at r=0, when ordinary.py is present."""
    from ordinary import labels
    count = 0
    for n,p,q in ((0,0,0),(0,1,0),(0,0,2),(1,0,0),(1,1,0),(1,0,1),(2,0,0)):
        for i,j,k,l in ((0,-1,-2,2),(1,0,1,0),(-1,0,-1,1),(2,-1,1,-2)):
            term = (i,j,k,l,0,n,p,q)
            result = defaultdict(Fraction)
            for c,t in dz(term):
                for key,value in labels(*t[:4],*t[5:]).items():
                    result[key] += c*value
            result['1'] -= boundary(*term)
            assert not any(result.values()), (term, result)
            count += 1
    return count


if __name__ == '__main__':
    import sys
    result = test()
    if '--ordinary' in sys.argv:
        result['ordinary_single_valued_comparisons'] = ordinary_test()
    print(json.dumps(result,indent=2))
