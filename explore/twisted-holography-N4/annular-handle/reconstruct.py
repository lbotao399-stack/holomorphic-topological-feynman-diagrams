"""Reconstruct higher Ward operations by splitting off a first derivative.

Rational SU(2) units, Taylor jets. No two- or higher-loop formulas.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial
import json

def eps(i,j,k):
    if i==j or i==k or j==k: return 0
    return 1 if (j-i)%3==1 else -1

def sub(a,b):
    return a[0]-b[0],a[1]-b[1]

def plus(a,b):
    return a[0]+b[0],a[1]+b[1]

def total(ins):
    n=len(ins)-1
    return n+sum(i for _,i,_ in ins), n+sum(j for _,_,j in ins)

def compatible(n,x,y):
    return min(x+y)>=0 and min(sum(x),sum(y))>=n

@cache
def bridge(i,j,k,l):
    # 2 int_{0<t<s<1} s^i (1-s)^j t^k (1-t)^l ds dt
    return sum(Q(2*(-1)**r*comb(l,r)*factorial(i+k+r+1)*factorial(j),
                 (k+r+1)*factorial(i+k+r+j+2)) for r in range(l+1))

@cache
def moment(a,b,x,y):
    # Taylor variables in two coordinates share the two bridge positions.
    result=0
    for h,k,sig in [(0,1,1),(1,0,-1)]:
        if x[h]==0 or y[k]==0: continue
        u=list(x)
        u[h]-=1
        v=list(y)
        v[k]-=1
        if plus(u,v)!=plus(a,b): continue
        for i in range(min(u[0],a[0])+1):
            for j in range(min(u[1],a[1])+1):
                l,r=a[0]-i,a[1]-j
                if l>v[0] or r>v[1]: continue
                z=comb(u[0],i)*comb(u[1],j)*comb(v[0],l)*comb(v[1],r)
                w=bridge(i+j,sum(u)-i-j,l+r,sum(v)-l-r)
                result+=sig*x[h]*y[k]*z*w
    return result

@cache
def subsets(n,k):
    return [(s,tuple(i for i in range(n) if i not in s))
            for s in combinations(range(n),k)]

def W(ins,X,Y):
    n=len(ins)-1
    if not compatible(n,X[1:],Y[1:]) or X==Y:return 0
    return solve(tuple(sorted(ins)),X,Y)

def residual(ins,X,Y,Z):
    # The specified cyclic Ward row with merger [X,Y] omitted.
    n=len(ins)-1
    answer=0
    for t,(U,V,P) in enumerate(((X,Y,Z),(Y,Z,X),(Z,X,Y))):
        if t and U[0]!=V[0]:
            D=3-U[0]-V[0]
            answer-=eps(D,U[0],V[0])*W(ins,P,(D,*plus(U[1:],V[1:])))
        if compatible(n,U[1:],V[1:]):
            for i,c in enumerate(ins):
                new=sub(c[1:],P[1:])
                if min(new)<0 or c[0]==P[0]:continue
                D=3-c[0]-P[0]
                adj=ins[:i]+((D,*new),)+ins[i+1:]
                answer-=eps(c[0],P[0],D)*W(adj,U,V)
        for b in range(1,n):
            if sum(P[1:])<b or min(sum(U[1:]),sum(V[1:]))<n-b:continue
            for left,right in subsets(len(ins),b+1):
                first=tuple(ins[i] for i in left)
                h=sub(total(first),P[1:])
                if min(h)<0 or sum(h)<b:continue
                rest=tuple(ins[i] for i in right)
                for D in range(3):
                    mid=(D,*h)
                    w=W(first,mid,P)
                    if w:answer+=w*W(rest+(mid,),U,V)
    return answer

@cache
def solve(ins,X,Y):
    n=len(ins)-1
    x,y=X[1:],Y[1:]
    assert plus(x,y)==total(ins)
    if n==1:
        a,b=ins
        # brackets of SU(2) contracted on the repeated color
        def color(a,b):
            return int(a[0]==b[0] and X[0]==Y[0])-int(a[0]==Y[0] and b[0]==X[0])
        return (color(a,b)*moment(a[1:],b[1:],x,y)
                +color(b,a)*moment(b[1:],a[1:],x,y))*Q(1,2)
    h=(1,0) if x[0] else (0,1)
    return -residual(ins,((X[0]+1)%3,*h),((X[0]+2)%3,*sub(x,h)),Y)

def splits(total,small):
    for i,j in product(range(total[0]+1),range(total[1]+1)):
        y=sub(total,(i,j))
        if min(y)>=0 and min(i+j,sum(y))>=small:
            yield (i,j),y

def check(n,m):
    rows=nonzero=inputs=outputs=0
    values=Counter()
    letters=[(d,i,j) for d,i,j in product(range(3),range(m+1),range(m+1)) if i+j<=m]
    for ins in combinations_with_replacement(letters,n+1):
        w=total(ins)
        if sum(w)-2*n!=m: continue
        inputs+=1
        for x,y in splits(w,n):
            for i,j in product(range(3),repeat=2):
                a,b=(i,*x),(j,*y)
                v=W(ins,a,b)
                assert v==-W(ins,b,a)
                outputs+=1
                if v:values[str(v)]+=1
        for x,r in splits(w,0):
            for y,z in splits(r,0):
                for i,j,k in product(range(3),repeat=3):
                    X,Y,Z=(i,*x),(j,*y),(k,*z)
                    if not X<Y<Z:continue
                    left=0
                    if i!=j:
                        D=3-i-j
                        left=eps(D,i,j)*W(ins,(D,*plus(x,y)),Z)
                    right=residual(ins,X,Y,Z)
                    assert left+right==0,(ins,X,Y,Z,left,right)
                    rows+=1
                    if left:nonzero+=1
    return dict(n=n,m=m,inputs=inputs,ordered_pairs=outputs,
                ordered_nonzero=sum(values.values()),values=dict(values),
                ward_triples=rows,nonzero_first_merger=nonzero)

if __name__=='__main__':
    cases=[(n,m) for n,stop in ((1,2),(2,2),(3,1),(4,0)) for m in range(stop+1)]
    print(json.dumps([check(n,m) for n,m in cases],indent=2,sort_keys=True))
