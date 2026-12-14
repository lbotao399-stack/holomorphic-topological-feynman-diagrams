"""Exact character, alternating polynomial, shear, and support checks."""
from fractions import Fraction
from itertools import combinations, permutations, product
from collections import Counter
import json


def sign(indices):
    return (-1)**sum(i>j for i,j in combinations(indices,2))


def index_checks():
    found=[]
    for r,c,a in product(range(7),range(2),range(7)):
        m=10-r-c
        for b in range(2*m+1):
            i=a+b
            if 3*(1-i)+2*a-2*r!=-15:
                continue
            if b:
                axis=min(2*m-4-2*s+3+Fraction(i,2)-min(a,3)
                         for s in range(m-1))
                center=2*m-2-3*m+2*(m-2+i)+6-i+r-a
                assert min(axis,center)>0
            else:
                degree,odd=divmod(4*(m-2+i)+5*(1-i)+25,2)
                assert not odd
                found.append([m,r,c,a,degree])
    assert found==[[4,6,0,6,16],[3,6,1,6,14]]
    exceptional=[]
    for v in range(2,11):
        z=10-v
        for a,q in product(range(5),range(z,5*z+1)):
            i=a+q+4*(v-2)
            bound=2*(v-2)-10-2+i-1
            assert bound>=-5
            if bound==-5:
                exceptional.append([v,z,a,q,i])
                shift=-10-(i-1)+v*3+z
                assert shift+25==22
    assert exceptional==[[2,8,0,8,8]]
    return found, exceptional


def polynomial_tests():
    # Work in degree eight of the three minors on balanced four-tuples.
    perms=list(permutations(range(4)))
    columns=((1,0,0),(0,1,0),(0,0,1),(-1,-1,-1))
    order=[(0,1),(0,2),(1,2)]

    def pair(i,j):
        x,y=columns[i],columns[j]
        return tuple(x[a]*y[b]-x[b]*y[a] for a,b in order)

    def trace(g):
        # Matrix columns describe the three images.
        A=[pair(g[i],g[j]) for i,j in order]
        value=0
        for p in range(9):
            for q in range(9-p):
                powers=(p,q,8-p-q)
                expansion=Counter({(0,0,0):1})
                for f,k in zip(A,powers):
                    for _ in range(k):
                        nxt=Counter()
                        for alpha,M in expansion.items():
                            for j,c in enumerate(f):
                                if c and alpha[j]<powers[j]:
                                    beta=list(alpha)
                                    beta[j]+=1
                                    nxt[tuple(beta)]+=c*M
                        expansion=nxt
                value+=expansion[powers]
        return value

    char=[trace(g) for g in perms]
    assert sum(t*sign(g) for t,g in zip(char,perms))==24
    assert char[0]==45
    a=((1,2),(3,-1),(2,7),(-6,-8))
    b=((1,2),(3,-1),(-4,-1))

    def bracket(p,q):
        return p[0]*q[1]-p[1]*q[0]

    def four(row):
        f=[bracket(*pq) for pq in combinations(row,2)]
        x=1
        for p in f:
            x*=p
        return x*sum(p*p for p in f)

    def three(row):
        p,q,r=row
        return bracket(p,q)**2*bracket(q,r)**2*bracket(r,p)**3

    for points,F in ((a,four),(b,three)):
        assert F(points)
        for g in permutations(range(len(points))):
            assert F(tuple(points[k] for k in g))==sign(g)*F(points)
    assert three(b)==bracket(*b[:2])**7
    return dict(character=char,alternating=1,values=[four(a),three(b)])


def shear():
    # The trace and six mixed torsions use exterior labels 0,1,...,6.
    # A single extra ordinary quadratic uses label 7.
    # A shear h sends trace to -h and an off-diagonal quadratic to the missing axis.
    labels=tuple(range(1,7))

    def act(h,word):
        out=Counter()
        for k,j in enumerate(word):
            if j in (0,7):
                image=h if j==0 else (h+3 if h<=3 else h-3)
                new=word[:k]+(image,)+word[k+1:]
                if len(set(new))!=len(new):
                    continue
                coeff=-1
                out[tuple(sorted(new))]+=sign(new)*coeff
        return dict(out)

    records=[]
    for h in labels:
        rest=tuple(i for i in labels if i!=h)
        A=act(h,(0,)+rest)
        B=act(h+3 if h<=3 else h-3,(0,)+rest+(7,))
        assert abs(A[labels])==abs(B[(0,)+labels])==1
        assert len(B)==1
        records.append([h,A[labels],B[(0,)+labels]])
    return records


if __name__=='__main__':
    rank2,rank1=index_checks()
    print(json.dumps(dict(rank_two=rank2,rank_one=rank1,
                          polynomials=polynomial_tests(),shears=shear()),indent=2))
