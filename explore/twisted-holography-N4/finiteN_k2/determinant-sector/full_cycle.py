"""Expand the new relative cycle in original X,b,c,m,alpha,beta variables."""
import hashlib
import json
from itertools import combinations, permutations
from math import factorial, comb
from pathlib import Path
from flint import fmpq
import polarized as p
from native_check import multiply, one


def parity(perm):
    return sum(perm[i]>perm[j] for i in range(len(perm)) for j in range(i+1,len(perm)))&1


def minor(rows, cols):
    q=p.DIM
    terms=[]
    for perm in permutations(range(len(cols))):
        term=one()
        for i,j in enumerate(perm):
            term=p.even_m(term,q*rows[i]+cols[j])
        terms.append(p.scale(term,-1 if parity(perm) else 1))
    return p.add(*terms)


def exterior_minor(r):
    """det(X) * (beta^T X^{-T} alpha)^r, using complementary minors."""
    q=p.DIM
    terms=[]
    for I in combinations(range(q),r):
        for J in combinations(range(q),r):
            left=[i for i in range(q) if i not in I]
            right=[j for j in range(q) if j not in J]
            term=minor(left,right)
            mask=sum(1<<i for i in I)+sum(1<<(q+j) for j in J)
            sign=(-1)**(r*(r-1)//2+sum(I)+sum(J))
            terms.append({(ex,mask):c*sign*factorial(r) for (ex,_),c in term.items()})
    return p.add(*terms)


def left_relative(poly):
    q=p.DIM
    return p.add(*(p.even_m(p.odd_d(poly,i),q*q+i) for i in range(q)))


def normal_form(poly):
    return [[list(a),mask,str(c)] for (a,mask),c in sorted(poly.items())]


def digest(poly):
    encoded=json.dumps(normal_form(poly),separators=(',',':')).encode()
    return hashlib.sha256(encoded).hexdigest()


def run(q,b=1):
    p.set_dimension(q)
    N=q-b-1
    assert N>=0
    det=minor(list(range(q)),list(range(q)))
    G=[]
    for i in range(q):
        for j in range(q):
            term=minor([a for a in range(q) if a!=i],[b for b in range(q) if b!=j])
            term=p.even_m(p.even_m(term,q*q+i),q*q+q+j)
            G.append(p.scale(term,(-1)**(i+j)))
    G=p.add(*G)
    Gprevious=one()
    for _ in range(b-1):Gprevious=multiply(Gprevious,G)
    Gpower=multiply(Gprevious,G)
    Dprevious=multiply(det,Gprevious)
    cycle=[]; primitive=[]; counts=[]
    for a in range(N+b+1):
        endpoint=left_relative(exterior_minor(a+1))
        C=multiply(Gpower,endpoint)
        E=multiply(Dprevious,endpoint)
        for _ in range(N-a+b):
            C=p.even_m(C,q*q+2*q)
            E=p.even_m(E,q*q+2*q)
        cycle.append(p.scale(C,fmpq((-1)**a*comb(a+b,b),a+1)))
        primitive.append(p.scale(E,fmpq((-1)**a*(N+2*b+1)*comb(a+b-1,b-1),a+1)))
        counts.append(dict(a=a,cycle_monomials=len(C),primitive_monomials=len(E)))
    C=p.add(*cycle); E=p.add(*primitive)
    DC=p.delta(C); RE=p.relative(E)
    assert C and DC and E and DC==RE
    assert not p.delta(DC)
    assert all(sum(ex[q*q:q*q+2*q])==2*b+1 for ex,mask in C)
    for ex,mask in C:
        for i in range(q):
            assert sum(ex[q*i+j] for j in range(q))+ex[q*q+i]+(mask>>i&1)==b+1
        for j in range(q):
            assert sum(ex[q*i+j] for i in range(q))+ex[q*q+q+j]+(mask>>(q+j)&1)==b+1
        assert ex[-1]+sum(mask>>(q+j)&1 for j in range(q))-sum(ex[q*q:q*q+q])==N
    return dict(N=N,external_dimension=q,rectangle_width=b+1,letters=(b+1)*q,
                ghost_number=-2*b-1,
                cycle_monomials=len(C),primitive_monomials=len(E),
                original_ward_coefficients=len(DC),
                cycle_sha256=digest(C),primitive_sha256=digest(E),
                original_ward_sha256=digest(DC),summands=counts,
                identity='Delta cycle = R primitive',status='PASS')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--max-dimension',type=int,default=4)
    args=parser.parse_args()
    cases=[]
    for q in range(2,args.max_dimension+1):
        case=run(q);cases.append(case);print(json.dumps(case,sort_keys=True),flush=True)
    case=run(3,2);cases.append(case);print(json.dumps(case,sort_keys=True),flush=True)
    Path(__file__).with_name('full_cycle.json').write_text(json.dumps(dict(status='PASS',cases=cases),indent=2,sort_keys=True)+'\n')
