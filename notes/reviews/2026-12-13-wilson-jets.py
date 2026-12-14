"""Independent controls of the Wilson angular and jet reductions."""
from math import comb, factorial, prod
from pathlib import Path
import sys
import json
from itertools import combinations, product
from functools import cache
from flint import fmpq as Q, fmpq_poly as Poly

HERE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(HERE/"explore/circuit-general/rational-pole-closure/wilson/perpendicular"))
from moments import cross
sys.path.pop(0)


@cache
def beta(q,a,k):
    # Return the rational coefficient with a factor pi understood when a+k is odd.
    def g(t):
        if t%2:
            j=t//2
            return Q(factorial(2*j),4**j*factorial(j))
        return Q(factorial(t//2-1))
    return (-2)**k*comb(q+k-1,k)*g(a+k)*g(2*q-a+k)/(2*g(2*q+2*k))


def angular():
    for k in range(80):
        assert (k+1)*beta(1,1,k+1)==(k*beta(1,1,k-1) if k else -1)
    count=0
    for q in range(2,30):
        for k in range(40):
            for a in range(1,2*q-2):
                A=beta(q,a,k)
                B=beta(q,a+1,k-1) if k else Q(0)
                C=beta(q,a+2,k)
                D=beta(q-1,a,k)
                assert A+2*B+C==D and (2*q-2)*(B+C)==a*D
                assert (k+1)*beta(q,a,k+1)==-2*q*beta(q+1,a+1,k)
                count+=1
    return count


def divided():
    # Check the full numerator after clearing every candidate linear pole.
    x=Poly([0,1])
    count=0
    for L in range(2,41):
        f=prod(x+j for j in range(1,L))/factorial(L-1)
        for d in range(1,L):
            factors=[2*x+d+n for n in range(L+1)]
            den=prod(factors)
            w=sum((-1)**n*comb(L,n)*(den//r) for n,r in enumerate(factors))
            assert w==factorial(L)
            g=den.gcd(f)
            num=f//g
            div=den//g
            assert div.degree()==num.degree()+2
            residues=Q(0)
            for n in range(L+1):
                t=Q(-d-n,2)
                assert bool(div(t))==bool(not (d+n)%2)
                if not div(t):
                    residues+=num(t)/div.derivative()(t)
            assert not residues
            count+=1
    return count


def dirichlet():
    # Test product moments before any chamber sum. The Dirichlet density of a
    # parent shape is a convex combination of four one-step increases.
    count=0
    V=tuple(range(4))
    triples=[(t,i) for t in combinations(V,3) for i in t]
    for m in product(range(1,6),repeat=4):
        if sum(m)>8:
            continue
        up=[tuple(x+int(i==j) for i,x in enumerate(m)) for j in V]
        for t in triples:
            for u in triples:
                a=cross(m,t,u)
                b=[cross(v,t,u) for v in up]
                for k in range(3):
                    assert sum(w*y[k] for w,y in zip(m,b))==sum(m)*a[k]
                assert a==cross(m,u,t)
                count+=1
    return count


if __name__=="__main__":
    print(json.dumps(dict(angle_coefficients=angular(),half_poles=divided(),
                          shape_identities=dirichlet()),indent=2))
