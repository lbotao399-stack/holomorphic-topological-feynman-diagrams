"""Check the two upper weights directly, before any multiple-zeta evaluations."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial
import json
import os
import sys

os.environ.setdefault('SV_WMAX','9')
from spectral import L, spec, spectral
from multiply import Z, B, A, E, W, C, reference, star
from integrate_z5 import divisions, lower


def supported(coeff, offset, end, both):
    for powers,c in coeff.terms():
        truth = [offset <= int(n) <= end+offset for n in powers[:2]]
        assert (all(truth) if both else any(truth)), (powers,offset,end,both)


def paths(q):
    degree = q-2
    signatures = set()
    for powers in product(range(1,q),repeat=5):
        h,s = spec(q,*powers)
        if max(h)-min(h) <= degree:
            signatures.add((h,s))
    active = 0
    for h,s in sorted(signatures):
        p = spectral(q,h,s)
        for i,c in enumerate(p):
            assert all(i+int(t[2])<=4 for t,_ in c.terms())
        end = s+degree-1
        top = p[4]/6
        active += bool(top)
        supported(top,degree,end,True)
        # Remove K in the original logarithm and S_j expansion.
        after = p[3]+3*L*top, p[2]-L**2*top/2, p[1]
        for power,c in enumerate(after):
            assert all(int(t[2])<=power for t,_ in c.terms())
            for i in range(power):
                c = c.derivative(2)
            supported(c,degree,end,False)
    return len(signatures),active


def triangles(q):
    degree = q-2
    count = 0
    zero = C.constant(0)
    for u,v,w in product(range(1,q),repeat=3):
        t = 2*q-u-v-w
        if t >= q:
            continue
        p,a,b,d = star.star(q,u,v,w)
        assert all(sum(map(int,m[2:]))<=1 for m,_ in p.terms())
        if t <= 0:
            assert all(not p.derivative(i) for i in (2,3,4))
            continue
        end = t+degree-1
        for axis in (2,3,4):
            x,y = (E,A) if axis == 2 else (A,E)
            c = p.derivative(axis).compose(x,y,zero,zero,zero)
            if axis == 4:
                target = c*W**(2*degree)
            else:
                target = c*A**degree*W**(2*degree+1)
            numerator,rest = divmod(target,x**a*y**b*W**(2*d))
            assert not rest
            supported(numerator,0 if axis==4 else degree,end,axis==4)
        count += 1
    return count


def primitives():
    count = 0
    for r in range(3,42,2):
        terms = []
        for i in range(r-1):
            value = sum(Fraction(comb(i,j)*(-1)**((j-r+1)&1), j-r+1)
                        for j in range(i+1))
            assert value == Fraction((-1)**(r+i)*factorial(i)*factorial(r-2-i),
                                     factorial(r-1))
            terms.append(value)
        assert not any(a+b for a,b in zip(terms,reversed(terms)))
        count += len(terms)
    return count


def weight(n,p,q,s):
    return 2*n+p+q+sum(3 if c=='G' else 4 for c in s)


def top_equations(q):
    """Replay only weights eight and seven on the actual scalar rows."""
    count = eight = seven = 0
    for item in reference(q,'V7_3'):
        count += 1
        ordinary, exceptional = Counter(),Counter()

        def row7(i,j,k,l,r,n,x,y,factor,c):
            assert weight(n,x,y,factor)==7
            for (a,b,h,d,s),v in divisions(i,j,k,l,r):
                if s==0 and -1 in (a,b) and -1 in (h,d):
                    ordinary[a,b,h,d,n,x,y,factor] += c*v
                if s==1 and -1 in (h,d):
                    if (n+factor.count('K'))%2:
                        exceptional[h,d,n,x,y,factor] += c*v
                    else:
                        ordinary[h,d,h,d,n,x,y,factor] += c*v/2

        for i,j,k,l,r,n,x,y,factor,c in item['rows']:
            height = weight(n,x,y,factor)
            if height == 8:
                eight += 1
                assert (n,x,y,factor) == (2,0,0,'K')
                for (a,b,h,d,s),v in divisions(i,j,k,l,r):
                    assert s>=2 and a==b==0
                    for ii,jj,nn,xx,yy,ff,e in lower(n,x,y,factor):
                        row7(ii,jj,h,d,s-1,nn,xx,yy,ff,Fraction(c)*v*e/(s-1))
            if height == 7:
                seven += 1
                row7(i,j,k,l,r,n,x,y,factor,Fraction(c))
        assert not any(ordinary.values()),(item['index'],ordinary)
        assert not any(exceptional.values()),(item['index'],exceptional)
    return dict(orbits=count, degree_eight_rows=eight, degree_seven_rows=seven)


if __name__ == '__main__':
    last = int(sys.argv[1]) if len(sys.argv)>1 else 7
    output = []
    for q in range(2,last+1):
        total,active = paths(q)
        stars = triangles(q)
        output.append(dict(q=q, spectra=total, nonzero_weight_four=active, triangles=stars))
    print(json.dumps(dict(levels=output, primitive_checks=primitives(),
                          controls={q:top_equations(q) for q in (3,4)}),indent=2))
