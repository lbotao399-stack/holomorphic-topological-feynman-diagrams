"""Symbolic checks on the angular pairing, log monodromy and formal diagonal."""
from itertools import product
import json
from math import comb, factorial
import sys

from flint import fmpq as Q, fmpq_mpoly_ctx
from spectral import X, Y, L, spec, spectral, angular


def weights(last=14):
    checked = 0
    for q in range(2,last+1):
        d = q-2
        for h in range(-d,d+1):
            expected = ((-1)**d*factorial(d)*h *
                        sum(comb(d-h,j)*comb(d+h,d-j)*X**j*Y**(d-j)
                            for j in range(d+1)))
            a = angular(q,h,5)[5]
            assert a == expected
            other = angular(q,-h,5)[5]
            if h >= 0:
                assert not X**h*a+Y**h*other
            checked += 1
    return checked


def translations():
    # c=4 pi i can be treated as a polynomial indeterminate. The action of
    # either loop may include arbitrary additive constants on G and g.
    ring = fmpq_mpoly_ctx.get(('X','Y','L','M','G','g','c','u','v','r','s'))
    x,y,l,m,G,g,c,u,v,r,s = variables = ring.gens()
    A = (x+c,y,l,m-c*y/2,G-c*l+u,g+c*y**2/4+v,c,u,v,r,s)
    B = (x,y+c,l-c*x/2,m,G+c*x**2/4+r,g-c*m+s,c,u,v,r,s)
    def comm(P,R):
        return tuple(f.compose(*P)-e.compose(*R) for e,f in zip(P[:6],R[:6]))
    shifts = comm(A,B)
    assert shifts == (0,0,-c**2/2,c**2/2,c**3/4,-c**3/4)
    C = tuple(a+b for a,b in zip(variables[:6],shifts))+variables[6:]
    assert comm(C,A) == (0,0,0,0,c**3/2,0)
    assert comm(C,B) == (0,0,0,0,0,-c**3/2)


ring = fmpq_mpoly_ctx.get(('b','t','U','V','J'))
b,t,U,V,J = ring.gens()
z = b*(1+(b-1)*t)


def chart(d):
    """Solve the formal z equations in Q[b,U,V,J][[t]] to order d-1."""
    logs = [U], [V]
    for n in range(1,d):
        for row,r in zip(logs,(b-1,b)):
            row.append(Q((-1)**(n+1),n)*r**n)
    x,y = logs
    f,g,k = [0],[J],[0]
    def div(row,r,n):
        return sum((-1)**(n-i)*r**(n-i+1)*row[i] for i in range(n+1))
    fg,kg = [],[]
    for n in range(d-1):
        fg.append((f[n]+sum(x[i]*y[n-i] for i in range(n+1)))/2)
        kg.append((3*g[n]-sum(x[i]*fg[n-i] for i in range(n+1)))/2)
        f.append(div(x,b,n)/(n+1)-div(y,b-1,n)/(n+1))
        g.append(div(fg,b-1,n)/(n+1))
        k.append(div(kg,b-1,n)/(n+1))
    return tuple(sum(term*t**i for i,term in enumerate(row)) for row in (x,y,f,g,k))


def truncated(p,d):
    return ring.from_dict({m:c for m,c in p.terms() if m[1]<d})


def poles(q):
    d = 2*q-3
    signatures = set()
    for indices in product(range(1,q),repeat=5):
        h,s = spec(q,*indices)
        if s in h and max(h)-min(h)<q-1:
            signatures.add((h,s))
    x,y,f,g,k = chart(d)
    base = ((1-z)*(1-b))**(q-1)
    for h,s in sorted(signatures):
        p = spectral(q,h,s)
        assert not p[5]
        for degree,coeff in enumerate(p):
            assert all(int(m[2])+degree <= 4 for m,c in coeff.terms())
        k0 = p[4]/6
        g0 = (p[3]+3*L*k0)/2
        f0 = (p[2]+L*g0-L**2*k0/2)/2
        y0 = -p[1]-L*f0
        def local(poly):
            return truncated(poly.compose(z,b,x),d)
        other = sum(truncated(local(poly)*var,d)
                    for poly,var in ((k0,k),(g0,g),(f0,f),(y0,y)))
        assert not truncated(local(p[0])+base*other,d), (q,h,s)
    return dict(q=q, distinct_spectra=len(signatures),
                negative_laurent_coefficients=d*len(signatures))


if __name__ == '__main__':
    last = int(sys.argv[1]) if len(sys.argv)>1 else 7
    translations()
    print(json.dumps(dict(translation_commutators=3, angular_identities=weights(),
                          path_tests=[poles(q) for q in range(2,last+1)]),indent=2))
