"""Polynomial moments of the real angle lifts on monochromatic branches."""
from fractions import Fraction as F
from itertools import permutations,product
from math import comb,factorial
import json
from pathlib import Path
import sys
from factor import archive,connected


def coefficient(g,marks=None,chambers=False):
    n=len(g)
    root,=[i for i,p in enumerate(g,2) if p==(0,1)]
    assert connected(g) and all(a<=1 and (b<2 or b==root or g[b-2][0]==a) for a,b in g)
    if marks is None:marks=[(0,0)]*n
    assert len(marks)==n and all(min(p)>=0 for p in marks)
    # Use 0,1 for the two root angles. All other angle variables
    # have their original vertex labels.
    parent={}
    powers={0:(marks[root-2][0],0),1:(marks[root-2][1],0)}
    for i,(a,b) in enumerate(g,2):
        if i==root:continue
        parent[i]=a if b==root else b
        powers[i]=marks[i-2]
    if chambers:
        return direct(parent,powers)

    def visit(i):
        a,b=powers[i]
        p=[F(0)]*a+[F(1)]
        for j,t in parent.items():
            if i==t:p=multiply(p,visit(j))
        if i<=1:return p
        # Piecewise primitives of s^(b+1) and (s-1)^(b+1).
        high=[(-1)**(b+1-j)*comb(b+1,j) for j in range(b+2)]
        low=[0]*(b+1)+[1]
        U=primitive(multiply(p,low))
        V=primitive(multiply(p,high))
        return [(v-u-(sum(V) if j==0 else 0))/(b+1)
                for j,(u,v) in enumerate(zip(U,V))]

    return sum(primitive(multiply(primitive(visit(0)),visit(1))))


def multiply(p,q):
    c=[F(0)]*(len(p)+len(q)-1)
    for i,u in enumerate(p):
        for j,v in enumerate(q):c[i+j]+=u*v
    return c


def primitive(p):
    return [F(0)]+[u/(j+1) for j,u in enumerate(p)]


def direct(parent,powers):
    total=F(0)
    for order in permutations(powers):
        if order.index(0)>order.index(1):continue
        options=[]
        for i in order:
            a,b=powers[i]
            if i<=1:options.append([(a,1)])
            elif order.index(i)<order.index(parent[i]):
                options.append([(a+b+1,F(-1,b+1))])
            else:
                options.append([(a+j,F((-1)**(b+2-j)*comb(b+1,j),b+1))
                                for j in range(b+2)])
        for word in product(*options):
            degree=0
            value=F(1)
            for exponent,c in word:
                degree+=exponent+1
                value=value*c/degree
            total+=value
    return total


def two(a,b,path=False):
    g=[(0,1)]
    for u,L in enumerate([a,b]):
        p=2
        for _ in range(L):
            g.append((u,p))
            if path:p=len(g)+1
    return tuple(g)


def exercise():
    out={}
    for n in range(1,6):
        count=0
        for g,v in archive(n).items():
            roots=[i for i,p in enumerate(g,2) if p==(0,1)]
            if len(roots)!=1 or not connected(g):continue
            if not all(a<=1 and (b<2 or b==roots[0] or g[b-2][0]==a) for a,b in g):continue
            assert coefficient(g)==v
            count+=1
            marks=[(j%3,1) for j in range(n)]
            value=coefficient(g,marks)
            assert value==coefficient(g,marks,True) and (-1)**(n-1)*value>0
            marks=[(j%2,j%3) for j in range(n)]
            assert coefficient(g,marks)==coefficient(g,marks,True)
        out[n]=count
    B=[F(1)]
    def moment(j):
        return F(0) if j%2 else F(1,(j+1)*2**j)
    for n in range(1,19):
        B.append(-sum(comb(n+1,i)*u for i,u in enumerate(B))/F(n+1))
        for b in range(n):
            a=n-1-b
            star=(moment(b)/2**(a+1)-moment(n))/(a+1)
            path=(-1)**b*B[n]/factorial(n) if n>1 else F(1,2)
            assert coefficient(two(a,b))==star
            assert coefficient(two(a,b,True))==path
    marks=[(0,0),(0,1),(0,1)]
    g=two(1,1)
    assert coefficient(g)==0
    raised=coefficient(g,marks)
    assert raised==coefficient(g,marks,True)
    return dict(orbit_counts=out,ordered_angle_tests=2*sum(out.values()),
                star_and_chain_tests=2*sum(range(1,19)),
                double_insertion_010212=str(raised))


if __name__=='__main__':
    s=json.dumps(exercise(),indent=2)+'\n'
    print(s,end='')
    if '--write' in sys.argv:Path('angles.json').write_text(s)
    else:assert s==Path('angles.json').read_text()
